# Zero-allocation matrix-free forward-mode `jvp!` (`V = J_F(x) * Q`, `v = J_F(x) * q`) and
# reverse-mode `vjp!` (`W = A * J_F(x)`, `w = transpose(J_F(x)) * a`) directly over the primal
# `eval` `InstructionSequence` (without materializing or compiling the `m × n` Jacobian).

mutable struct DirectionalADWorkspace{T}
    jvp_vec::Vector{T}       # 1-lane JVP tangent scratch (non-x slots stay permanently 0)
    jvp_mat::Matrix{T}       # multi-lane JVP scratch: (lane_cap, tape_len), stride-1 in lane
    vjp_vec::Vector{T}       # 1-lane VJP adjoint scratch (branchless accumulation, memset cleared)
    vjp_mat::Matrix{T}       # multi-lane VJP scratch: (lane_cap, tape_len), stride-1 in lane
    undo::Vector{T}          # forward-tape undo log for register-reused `vjp!` (empty when SSA)
    uncompacted::Bool        # true for uncompacted SSA sequences (`compact = false`): skip undo log
    is_x_slot::BitVector     # true iff slot is a variable slot or written by `x_instrs`
    x_instrs::Vector{Instruction}
    n_x::Int                 # number of active x-instructions (excluding trailing OP_STOP)
end

function DirectionalADWorkspace{T}(
        seq::InstructionSequence;
        lanes::Int = 4,
        uncompacted::Bool = false,
    ) where {T}
    tape_len = seq.tape_space_needed
    x_instrs = seq.has_stages ? seq.x_instrs : seq.instructions
    n_x = isempty(x_instrs) ? 0 : length(x_instrs) - 1
    is_x = falses(tape_len)
    for k in seq.variables_range
        is_x[k] = true
    end
    for idx in 1:n_x
        is_x[Int(x_instrs[idx].output)] = true
    end
    cap = max(lanes, 1)
    return DirectionalADWorkspace{T}(
        zeros(T, tape_len), zeros(T, cap, tape_len),
        zeros(T, tape_len), zeros(T, cap, tape_len),
        uncompacted ? T[] : Vector{T}(undef, n_x),
        uncompacted, is_x, x_instrs, n_x,
    )
end

@inline function _ensure_jvp_lanes!(ws::DirectionalADWorkspace{T}, c::Int) where {T}
    size(ws.jvp_mat, 1) < c && (ws.jvp_mat = zeros(T, c, length(ws.jvp_vec)))
    return ws.jvp_mat
end
@inline function _ensure_vjp_lanes!(ws::DirectionalADWorkspace{T}, c::Int) where {T}
    size(ws.vjp_mat, 1) < c && (ws.vjp_mat = zeros(T, c, length(ws.vjp_vec)))
    return ws.vjp_mat
end

@inline function _ad_prepare_primal_inputs!(
        I::Interpreter{Vector{T}}, x::AbstractVector, t_val, p::Union{Nothing, AbstractVector},
    ) where {T}
    seq = I.sequence
    n_p = length(seq.parameters_range)
    if n_p > 0
        p === nothing && throw(ArgumentError("Expected $n_p parameters, got `nothing`"))
        length(p) >= n_p || throw(DimensionMismatch("Expected at least $n_p parameters, got $(length(p))"))
    end
    return _load_tape_inputs!(I, x, t_val, p)
end

# Exact local unary derivative df/da for all non-polynomial unary OpTypes
# (using exact left-half-plane branch cut `sqrt(a - 1) * sqrt(a + 1)` for OP_ACOSH).
@noinline function _ad_unary_deriv(op::OpType, va::T, vo::T) where {T}
    if op === OP_CB
        s = op_sqr(va); return op_add(op_add(s, s), s)
    elseif op === OP_INV
        return op_neg(op_sqr(vo))
    elseif op === OP_INVSQR
        return op_div(op_neg(op_add(vo, vo)), va)
    elseif op === OP_SQRT
        return op_inv(op_add(vo, vo))
    elseif op === OP_CBRT
        s = op_sqr(vo); return op_inv(op_add(op_add(s, s), s))
    elseif op === OP_EXP
        return vo
    elseif op === OP_EXPM1
        return op_exp(va)
    elseif op === OP_LOG
        return op_inv(va)
    elseif op === OP_LOG1P
        return op_inv(op_add(one(T), va))
    elseif op === OP_SIN
        return op_cos(va)
    elseif op === OP_COS
        return op_neg(op_sin(va))
    elseif op === OP_TAN
        return op_add(one(T), op_sqr(vo))
    elseif op === OP_SINH
        return op_cosh(va)
    elseif op === OP_COSH
        return op_sinh(va)
    elseif op === OP_TANH
        return op_sub(one(T), op_sqr(vo))
    elseif op === OP_ASIN
        return op_inv(op_sqrt(op_sub(one(T), op_sqr(va))))
    elseif op === OP_ACOS
        return op_neg(op_inv(op_sqrt(op_sub(one(T), op_sqr(va)))))
    elseif op === OP_ATAN
        return op_inv(op_add(one(T), op_sqr(va)))
    elseif op === OP_ASINH
        return op_inv(op_sqrt(op_add(one(T), op_sqr(va))))
    elseif op === OP_ACOSH
        return op_inv(op_mul(op_sqrt(op_sub(va, one(T))), op_sqrt(op_add(va, one(T)))))
    elseif op === OP_ATANH
        return op_inv(op_sub(one(T), op_sqr(va)))
    else
        error("Unexpected unary OpType $op in directional AD")
    end
end

@noinline function _ad_pow_int_deriv(va::T, vo::T, p::Int) where {T}
    p == 0 && return zero(T)
    p == 1 && return one(T)
    p == 2 && return op_add(va, va)
    p == -1 && return op_neg(op_sqr(vo))
    return p * op_pow_int(va, p - 1)
end

@noinline function _ad_eval_unary(op::OpType, va::T) where {T}
    if op === OP_IDENTITY
        return va
    elseif op === OP_NEG
        return op_neg(va)
    elseif op === OP_SQR
        return op_sqr(va)
    elseif op === OP_CB
        return op_cb(va)
    elseif op === OP_INV
        return op_inv(va)
    elseif op === OP_INVSQR
        return op_invsqr(va)
    elseif op === OP_SQRT
        return op_sqrt(va)
    elseif op === OP_CBRT
        return op_cbrt(va)
    elseif op === OP_EXP
        return op_exp(va)
    elseif op === OP_EXPM1
        return op_expm1(va)
    elseif op === OP_LOG
        return op_log(va)
    elseif op === OP_LOG1P
        return op_log1p(va)
    elseif op === OP_SIN
        return op_sin(va)
    elseif op === OP_COS
        return op_cos(va)
    elseif op === OP_TAN
        return op_tan(va)
    elseif op === OP_SINH
        return op_sinh(va)
    elseif op === OP_COSH
        return op_cosh(va)
    elseif op === OP_TANH
        return op_tanh(va)
    elseif op === OP_ASIN
        return op_asin(va)
    elseif op === OP_ACOS
        return op_acos(va)
    elseif op === OP_ATAN
        return op_atan(va)
    elseif op === OP_ASINH
        return op_asinh(va)
    elseif op === OP_ACOSH
        return op_acosh(va)
    elseif op === OP_ATANH
        return op_atanh(va)
    else
        error("Unsupported unary OpType $op in directional AD")
    end
end

@noinline function _ad_vjp_fwd_cold!(tape::Vector{T}, op::OpType, a1::Int, a2::Int, o::Int) where {T}
    @inbounds if op === OP_DIV
        tape[o] = op_div(tape[a1], tape[a2])
    elseif op === OP_POW
        tape[o] = op_pow(tape[a1], tape[a2])
    elseif op === OP_POW_INT
        tape[o] = op_pow_int(tape[a1], a2)
    else
        tape[o] = _ad_eval_unary(op, tape[a1])
    end
    return nothing
end

@noinline function _execute_vjp_forward!(tape::Vector{T}, ws::DirectionalADWorkspace{T}) where {T}
    instrs = ws.x_instrs
    undo = ws.undo
    save_undo = !ws.uncompacted
    @inbounds for idx in 1:ws.n_x
        instr = instrs[idx]
        op = instr.op
        a1 = Int(instr.input[1]); a2 = Int(instr.input[2])
        a3 = Int(instr.input[3]); a4 = Int(instr.input[4])
        o = Int(instr.output)
        save_undo && (undo[idx] = tape[o])
        if op === OP_MULADD
            tape[o] = op_muladd(tape[a1], tape[a2], tape[a3])
        elseif op === OP_MUL
            tape[o] = op_mul(tape[a1], tape[a2])
        elseif op === OP_ADD
            tape[o] = op_add(tape[a1], tape[a2])
        elseif op === OP_SUB
            tape[o] = op_sub(tape[a1], tape[a2])
        elseif op === OP_MULMULADD
            tape[o] = op_mulmuladd(tape[a1], tape[a2], tape[a3], tape[a4])
        elseif op === OP_MULSUB
            tape[o] = op_mulsub(tape[a1], tape[a2], tape[a3])
        elseif op === OP_SUBMUL
            tape[o] = op_submul(tape[a1], tape[a2], tape[a3])
        elseif op === OP_MULMULSUB
            tape[o] = op_mulmulsub(tape[a1], tape[a2], tape[a3], tape[a4])
        elseif op === OP_SQR
            tape[o] = op_sqr(tape[a1])
        elseif op === OP_ADD3
            tape[o] = op_add3(tape[a1], tape[a2], tape[a3])
        elseif op === OP_ADD4
            tape[o] = op_add4(tape[a1], tape[a2], tape[a3], tape[a4])
        elseif op === OP_MUL3
            tape[o] = op_mul3(tape[a1], tape[a2], tape[a3])
        elseif op === OP_MUL4
            tape[o] = op_mul4(tape[a1], tape[a2], tape[a3], tape[a4])
        elseif op === OP_NEG
            tape[o] = op_neg(tape[a1])
        elseif op === OP_CB
            tape[o] = op_cb(tape[a1])
        elseif op === OP_POW_INT
            tape[o] = op_pow_int(tape[a1], a2)
        elseif op === OP_IDENTITY
            tape[o] = tape[a1]
        else
            _ad_vjp_fwd_cold!(tape, op, a1, a2, o)
        end
    end
    return nothing
end

@noinline function _ad_jvp_pow_vec!(
        tape::Vector{T}, tang::Vector{T}, is_x::BitVector, a1::Int, a2::Int, o::Int
    ) where {T}
    @inbounds begin
        va, vb = tape[a1], tape[a2]
        ta_l = tang[a1]; tb_l = tang[a2]
        vo = op_pow(va, vb); tape[o] = vo
        acc = (is_x[a1] && !iszero(ta_l)) ? op_mul(op_mul(vb, op_pow(va, op_sub(vb, one(T)))), ta_l) : zero(T)
        is_x[a2] && !iszero(tb_l) && (acc = op_muladd(op_mul(vo, op_log(va)), tb_l, acc))
        tang[o] = acc
    end
    return nothing
end

@noinline function _ad_jvp_pow_mat!(
        tape::Vector{T}, tang::Matrix{T}, c::Int, is_x::BitVector, a1::Int, a2::Int, o::Int
    ) where {T}
    @inbounds begin
        va, vb = tape[a1], tape[a2]
        vo = op_pow(va, vb); tape[o] = vo
        has_a = false
        if is_x[a1]
            for l in 1:c
                !iszero(tang[l, a1]) && (has_a = true; break)
            end
        end
        has_b = false
        if is_x[a2]
            for l in 1:c
                !iszero(tang[l, a2]) && (has_b = true; break)
            end
        end
        da = has_a ? op_mul(vb, op_pow(va, op_sub(vb, one(T)))) : zero(T)
        db = has_b ? op_mul(vo, op_log(va)) : zero(T)
        for l in 1:c
            acc = (has_a && !iszero(tang[l, a1])) ? op_mul(da, tang[l, a1]) : zero(T)
            has_b && !iszero(tang[l, a2]) && (acc = op_muladd(db, tang[l, a2], acc))
            tang[l, o] = acc
        end
    end
    return nothing
end

@noinline function _execute_jvp_vec!(tape::Vector{T}, tang::Vector{T}, ws::DirectionalADWorkspace{T}) where {T}
    instrs = ws.x_instrs
    @inbounds for idx in 1:ws.n_x
        instr = instrs[idx]
        op = instr.op
        a1 = Int(instr.input[1]); a2 = Int(instr.input[2])
        a3 = Int(instr.input[3]); a4 = Int(instr.input[4])
        o = Int(instr.output)
        if op === OP_MULADD
            va, vb, vc = tape[a1], tape[a2], tape[a3]
            tape[o] = op_muladd(va, vb, vc)
            tang[o] = op_add(op_mulmuladd(vb, tang[a1], va, tang[a2]), tang[a3])
        elseif op === OP_MUL
            va, vb = tape[a1], tape[a2]
            tape[o] = op_mul(va, vb)
            tang[o] = op_mulmuladd(vb, tang[a1], va, tang[a2])
        elseif op === OP_ADD
            tape[o] = op_add(tape[a1], tape[a2])
            tang[o] = op_add(tang[a1], tang[a2])
        elseif op === OP_SUB
            tape[o] = op_sub(tape[a1], tape[a2])
            tang[o] = op_sub(tang[a1], tang[a2])
        elseif op === OP_MULMULADD
            va, vb, vc, vd = tape[a1], tape[a2], tape[a3], tape[a4]
            tape[o] = op_mulmuladd(va, vb, vc, vd)
            tang[o] = op_add(op_mulmuladd(vb, tang[a1], va, tang[a2]), op_mulmuladd(vd, tang[a3], vc, tang[a4]))
        elseif op === OP_MULSUB
            va, vb, vc = tape[a1], tape[a2], tape[a3]
            tape[o] = op_mulsub(va, vb, vc)
            tang[o] = op_sub(op_mulmuladd(vb, tang[a1], va, tang[a2]), tang[a3])
        elseif op === OP_SUBMUL
            va, vb, vc = tape[a1], tape[a2], tape[a3]
            tape[o] = op_submul(va, vb, vc)
            tang[o] = op_sub(tang[a3], op_mulmuladd(vb, tang[a1], va, tang[a2]))
        elseif op === OP_MULMULSUB
            va, vb, vc, vd = tape[a1], tape[a2], tape[a3], tape[a4]
            tape[o] = op_mulmulsub(va, vb, vc, vd)
            tang[o] = op_sub(op_mulmuladd(vb, tang[a1], va, tang[a2]), op_mulmuladd(vd, tang[a3], vc, tang[a4]))
        elseif op === OP_SQR
            va = tape[a1]; da = op_add(va, va)
            tape[o] = op_sqr(va)
            tang[o] = op_mul(da, tang[a1])
        elseif op === OP_ADD3
            tape[o] = op_add3(tape[a1], tape[a2], tape[a3])
            tang[o] = op_add3(tang[a1], tang[a2], tang[a3])
        elseif op === OP_ADD4
            tape[o] = op_add4(tape[a1], tape[a2], tape[a3], tape[a4])
            tang[o] = op_add4(tang[a1], tang[a2], tang[a3], tang[a4])
        elseif op === OP_MUL3
            va, vb, vc = tape[a1], tape[a2], tape[a3]
            ab = op_mul(va, vb)
            tape[o] = op_mul(ab, vc)
            tang[o] = op_muladd(ab, tang[a3], op_mul(vc, op_mulmuladd(vb, tang[a1], va, tang[a2])))
        elseif op === OP_MUL4
            va, vb, vc, vd = tape[a1], tape[a2], tape[a3], tape[a4]
            ab = op_mul(va, vb); cd = op_mul(vc, vd)
            tape[o] = op_mul(ab, cd)
            tang[o] = op_mulmuladd(
                cd, op_mulmuladd(vb, tang[a1], va, tang[a2]),
                ab, op_mulmuladd(vd, tang[a3], vc, tang[a4])
            )
        elseif op === OP_NEG
            tape[o] = op_neg(tape[a1])
            tang[o] = op_neg(tang[a1])
        elseif op === OP_IDENTITY
            tape[o] = tape[a1]
            tang[o] = tang[a1]
        elseif op === OP_DIV
            va, vb = tape[a1], tape[a2]
            inv_b = op_inv(vb); vo = op_mul(va, inv_b); tape[o] = vo
            ta_l = tang[a1]; tb_l = tang[a2]
            tang[o] = (iszero(ta_l) && iszero(tb_l)) ? zero(T) : op_mul(op_submul(vo, tb_l, ta_l), inv_b)
        elseif op === OP_POW
            _ad_jvp_pow_vec!(tape, tang, ws.is_x_slot, a1, a2, o)
        else
            va = tape[a1]
            vo = op === OP_POW_INT ? op_pow_int(va, a2) : _ad_eval_unary(op, va)
            tape[o] = vo
            ta_v = tang[a1]
            if iszero(ta_v)
                tang[o] = zero(T)
            else
                da = op === OP_POW_INT ? _ad_pow_int_deriv(va, vo, a2) : _ad_unary_deriv(op, va, vo)
                tang[o] = op_mul(da, ta_v)
            end
        end
    end
    return nothing
end

@noinline function _execute_jvp_mat!(
        tape::Vector{T}, tang::Matrix{T}, c::Int, ws::DirectionalADWorkspace{T}
    ) where {T}
    instrs = ws.x_instrs
    @inbounds for idx in 1:ws.n_x
        instr = instrs[idx]
        op = instr.op
        a1 = Int(instr.input[1]); a2 = Int(instr.input[2])
        a3 = Int(instr.input[3]); a4 = Int(instr.input[4])
        o = Int(instr.output)
        if op === OP_MULADD
            va, vb, vc = tape[a1], tape[a2], tape[a3]
            tape[o] = op_muladd(va, vb, vc)
            for l in 1:c
                tang[l, o] = op_add(op_mulmuladd(vb, tang[l, a1], va, tang[l, a2]), tang[l, a3])
            end
        elseif op === OP_MUL
            va, vb = tape[a1], tape[a2]
            tape[o] = op_mul(va, vb)
            for l in 1:c
                tang[l, o] = op_mulmuladd(vb, tang[l, a1], va, tang[l, a2])
            end
        elseif op === OP_ADD
            tape[o] = op_add(tape[a1], tape[a2])
            for l in 1:c
                tang[l, o] = op_add(tang[l, a1], tang[l, a2])
            end
        elseif op === OP_SUB
            tape[o] = op_sub(tape[a1], tape[a2])
            for l in 1:c
                tang[l, o] = op_sub(tang[l, a1], tang[l, a2])
            end
        elseif op === OP_MULMULADD
            va, vb, vc, vd = tape[a1], tape[a2], tape[a3], tape[a4]
            tape[o] = op_mulmuladd(va, vb, vc, vd)
            for l in 1:c
                tang[l, o] = op_add(
                    op_mulmuladd(vb, tang[l, a1], va, tang[l, a2]),
                    op_mulmuladd(vd, tang[l, a3], vc, tang[l, a4])
                )
            end
        elseif op === OP_MULSUB
            va, vb, vc = tape[a1], tape[a2], tape[a3]
            tape[o] = op_mulsub(va, vb, vc)
            for l in 1:c
                tang[l, o] = op_sub(op_mulmuladd(vb, tang[l, a1], va, tang[l, a2]), tang[l, a3])
            end
        elseif op === OP_SUBMUL
            va, vb, vc = tape[a1], tape[a2], tape[a3]
            tape[o] = op_submul(va, vb, vc)
            for l in 1:c
                tang[l, o] = op_sub(tang[l, a3], op_mulmuladd(vb, tang[l, a1], va, tang[l, a2]))
            end
        elseif op === OP_MULMULSUB
            va, vb, vc, vd = tape[a1], tape[a2], tape[a3], tape[a4]
            tape[o] = op_mulmulsub(va, vb, vc, vd)
            for l in 1:c
                tang[l, o] = op_sub(
                    op_mulmuladd(vb, tang[l, a1], va, tang[l, a2]),
                    op_mulmuladd(vd, tang[l, a3], vc, tang[l, a4])
                )
            end
        elseif op === OP_SQR
            va = tape[a1]; da = op_add(va, va)
            tape[o] = op_sqr(va)
            for l in 1:c
                tang[l, o] = op_mul(da, tang[l, a1])
            end
        elseif op === OP_ADD3
            tape[o] = op_add3(tape[a1], tape[a2], tape[a3])
            for l in 1:c
                tang[l, o] = op_add3(tang[l, a1], tang[l, a2], tang[l, a3])
            end
        elseif op === OP_ADD4
            tape[o] = op_add4(tape[a1], tape[a2], tape[a3], tape[a4])
            for l in 1:c
                tang[l, o] = op_add4(tang[l, a1], tang[l, a2], tang[l, a3], tang[l, a4])
            end
        elseif op === OP_MUL3
            va, vb, vc = tape[a1], tape[a2], tape[a3]
            ab = op_mul(va, vb); da = op_mul(vb, vc); db = op_mul(va, vc)
            tape[o] = op_mul(ab, vc)
            for l in 1:c
                tang[l, o] = op_muladd(ab, tang[l, a3], op_mulmuladd(da, tang[l, a1], db, tang[l, a2]))
            end
        elseif op === OP_MUL4
            va, vb, vc, vd = tape[a1], tape[a2], tape[a3], tape[a4]
            ab = op_mul(va, vb); cd = op_mul(vc, vd)
            da = op_mul(vb, cd); db = op_mul(va, cd); dc = op_mul(ab, vd); dd = op_mul(ab, vc)
            tape[o] = op_mul(ab, cd)
            for l in 1:c
                tang[l, o] = op_add(
                    op_mulmuladd(da, tang[l, a1], db, tang[l, a2]),
                    op_mulmuladd(dc, tang[l, a3], dd, tang[l, a4])
                )
            end
        elseif op === OP_NEG
            tape[o] = op_neg(tape[a1])
            for l in 1:c
                tang[l, o] = op_neg(tang[l, a1])
            end
        elseif op === OP_IDENTITY
            tape[o] = tape[a1]
            for l in 1:c
                tang[l, o] = tang[l, a1]
            end
        elseif op === OP_DIV
            va, vb = tape[a1], tape[a2]
            inv_b = op_inv(vb); vo = op_mul(va, inv_b); tape[o] = vo
            for l in 1:c
                ta_l = tang[l, a1]; tb_l = tang[l, a2]
                tang[l, o] = (iszero(ta_l) && iszero(tb_l)) ? zero(T) : op_mul(op_submul(vo, tb_l, ta_l), inv_b)
            end
        elseif op === OP_POW
            _ad_jvp_pow_mat!(tape, tang, c, ws.is_x_slot, a1, a2, o)
        else
            va = tape[a1]
            vo = op === OP_POW_INT ? op_pow_int(va, a2) : _ad_eval_unary(op, va)
            tape[o] = vo
            any_nz = false
            for l in 1:c
                !iszero(tang[l, a1]) && (any_nz = true; break)
            end
            if any_nz
                da = op === OP_POW_INT ? _ad_pow_int_deriv(va, vo, a2) : _ad_unary_deriv(op, va, vo)
                for l in 1:c
                    ta_l = tang[l, a1]
                    tang[l, o] = iszero(ta_l) ? zero(T) : op_mul(da, ta_l)
                end
            else
                for l in 1:c
                    tang[l, o] = zero(T)
                end
            end
        end
    end
    return nothing
end

@noinline function _ad_vjp_pow_vec!(
        tape::Vector{T}, adj::Vector{T}, is_x::BitVector, a1::Int, a2::Int, o::Int, vo::T
    ) where {T}
    @inbounds begin
        g = adj[o]; adj[o] = zero(T)
        if !iszero(g)
            va, vb = tape[a1], tape[a2]
            ha, hb = is_x[a1], is_x[a2]
            da = ha ? op_mul(vb, op_pow(va, op_sub(vb, one(T)))) : zero(T)
            db = hb ? op_mul(vo, op_log(va)) : zero(T)
            ha && (adj[a1] = op_muladd(g, da, adj[a1]))
            hb && (adj[a2] = op_muladd(g, db, adj[a2]))
        end
    end
    return nothing
end

@noinline function _ad_vjp_pow_mat!(
        tape::Vector{T}, adj::Matrix{T}, c::Int, is_x::BitVector, a1::Int, a2::Int, o::Int, vo::T
    ) where {T}
    @inbounds begin
        any_nz = false
        for l in 1:c
            !iszero(adj[l, o]) && (any_nz = true; break)
        end
        if any_nz
            va, vb = tape[a1], tape[a2]
            ha, hb = is_x[a1], is_x[a2]
            da = ha ? op_mul(vb, op_pow(va, op_sub(vb, one(T)))) : zero(T)
            db = hb ? op_mul(vo, op_log(va)) : zero(T)
            for l in 1:c
                g = adj[l, o]; adj[l, o] = zero(T)
                iszero(g) && continue
                ha && (adj[l, a1] = op_muladd(g, da, adj[l, a1]))
                hb && (adj[l, a2] = op_muladd(g, db, adj[l, a2]))
            end
        end
    end
    return nothing
end

@noinline function _execute_vjp_backward_vec!(
        tape::Vector{T}, adj::Vector{T}, ws::DirectionalADWorkspace{T}
    ) where {T}
    instrs = ws.x_instrs
    undo = ws.undo
    restore_undo = !ws.uncompacted
    @inbounds for idx in ws.n_x:-1:1
        instr = instrs[idx]
        op = instr.op
        a1 = Int(instr.input[1]); a2 = Int(instr.input[2])
        a3 = Int(instr.input[3]); a4 = Int(instr.input[4])
        o = Int(instr.output)
        vo = tape[o]
        restore_undo && (tape[o] = undo[idx])
        if op === OP_MULADD
            va, vb = tape[a1], tape[a2]
            g = adj[o]; adj[o] = zero(T)
            adj[a1] = op_muladd(g, vb, adj[a1]); adj[a2] = op_muladd(g, va, adj[a2]); adj[a3] = op_add(adj[a3], g)
        elseif op === OP_MUL
            va, vb = tape[a1], tape[a2]
            g = adj[o]; adj[o] = zero(T)
            adj[a1] = op_muladd(g, vb, adj[a1]); adj[a2] = op_muladd(g, va, adj[a2])
        elseif op === OP_ADD
            g = adj[o]; adj[o] = zero(T)
            adj[a1] = op_add(adj[a1], g); adj[a2] = op_add(adj[a2], g)
        elseif op === OP_SUB
            g = adj[o]; adj[o] = zero(T)
            adj[a1] = op_add(adj[a1], g); adj[a2] = op_sub(adj[a2], g)
        elseif op === OP_MULMULADD
            va, vb, vc, vd = tape[a1], tape[a2], tape[a3], tape[a4]
            g = adj[o]; adj[o] = zero(T)
            adj[a1] = op_muladd(g, vb, adj[a1]); adj[a2] = op_muladd(g, va, adj[a2])
            adj[a3] = op_muladd(g, vd, adj[a3]); adj[a4] = op_muladd(g, vc, adj[a4])
        elseif op === OP_MULSUB
            va, vb = tape[a1], tape[a2]
            g = adj[o]; adj[o] = zero(T)
            adj[a1] = op_muladd(g, vb, adj[a1]); adj[a2] = op_muladd(g, va, adj[a2]); adj[a3] = op_sub(adj[a3], g)
        elseif op === OP_SUBMUL
            va, vb = tape[a1], tape[a2]
            g = adj[o]; adj[o] = zero(T)
            adj[a1] = op_submul(g, vb, adj[a1]); adj[a2] = op_submul(g, va, adj[a2]); adj[a3] = op_add(adj[a3], g)
        elseif op === OP_MULMULSUB
            va, vb, vc, vd = tape[a1], tape[a2], tape[a3], tape[a4]
            g = adj[o]; adj[o] = zero(T)
            adj[a1] = op_muladd(g, vb, adj[a1]); adj[a2] = op_muladd(g, va, adj[a2])
            adj[a3] = op_submul(g, vd, adj[a3]); adj[a4] = op_submul(g, vc, adj[a4])
        elseif op === OP_SQR
            va = tape[a1]; da = op_add(va, va)
            g = adj[o]; adj[o] = zero(T)
            adj[a1] = op_muladd(g, da, adj[a1])
        elseif op === OP_ADD3
            g = adj[o]; adj[o] = zero(T)
            adj[a1] = op_add(adj[a1], g); adj[a2] = op_add(adj[a2], g); adj[a3] = op_add(adj[a3], g)
        elseif op === OP_ADD4
            g = adj[o]; adj[o] = zero(T)
            adj[a1] = op_add(adj[a1], g); adj[a2] = op_add(adj[a2], g); adj[a3] = op_add(adj[a3], g); adj[a4] = op_add(adj[a4], g)
        elseif op === OP_MUL3
            va, vb, vc = tape[a1], tape[a2], tape[a3]
            da = op_mul(vb, vc); db = op_mul(va, vc); dc = op_mul(va, vb)
            g = adj[o]; adj[o] = zero(T)
            adj[a1] = op_muladd(g, da, adj[a1]); adj[a2] = op_muladd(g, db, adj[a2]); adj[a3] = op_muladd(g, dc, adj[a3])
        elseif op === OP_MUL4
            va, vb, vc, vd = tape[a1], tape[a2], tape[a3], tape[a4]
            ab0 = op_mul(va, vb); cd0 = op_mul(vc, vd)
            da = op_mul(vb, cd0); db = op_mul(va, cd0); dc = op_mul(ab0, vd); dd = op_mul(ab0, vc)
            g = adj[o]; adj[o] = zero(T)
            adj[a1] = op_muladd(g, da, adj[a1]); adj[a2] = op_muladd(g, db, adj[a2])
            adj[a3] = op_muladd(g, dc, adj[a3]); adj[a4] = op_muladd(g, dd, adj[a4])
        elseif op === OP_NEG
            g = adj[o]; adj[o] = zero(T)
            adj[a1] = op_sub(adj[a1], g)
        elseif op === OP_IDENTITY
            g = adj[o]; adj[o] = zero(T)
            adj[a1] = op_add(adj[a1], g)
        elseif op === OP_DIV
            g = adj[o]; adj[o] = zero(T)
            if !iszero(g)
                inv_b = op_inv(tape[a2])
                gi = op_mul(g, inv_b)
                adj[a1] = op_add(adj[a1], gi)
                adj[a2] = op_submul(gi, vo, adj[a2])
            end
        elseif op === OP_POW
            _ad_vjp_pow_vec!(tape, adj, ws.is_x_slot, a1, a2, o, vo)
        else
            g = adj[o]; adj[o] = zero(T)
            if !iszero(g)
                da = op === OP_POW_INT ? _ad_pow_int_deriv(tape[a1], vo, a2) : _ad_unary_deriv(op, tape[a1], vo)
                adj[a1] = op_muladd(g, da, adj[a1])
            end
        end
    end
    return nothing
end

@noinline function _execute_vjp_backward_mat!(
        tape::Vector{T}, adj::Matrix{T}, c::Int, ws::DirectionalADWorkspace{T}
    ) where {T}
    instrs = ws.x_instrs
    undo = ws.undo
    restore_undo = !ws.uncompacted
    @inbounds for idx in ws.n_x:-1:1
        instr = instrs[idx]
        op = instr.op
        a1 = Int(instr.input[1]); a2 = Int(instr.input[2])
        a3 = Int(instr.input[3]); a4 = Int(instr.input[4])
        o = Int(instr.output)
        vo = tape[o]
        restore_undo && (tape[o] = undo[idx])
        if op === OP_MULADD
            va, vb = tape[a1], tape[a2]
            for l in 1:c
                g = adj[l, o]; adj[l, o] = zero(T)
                adj[l, a1] = op_muladd(g, vb, adj[l, a1]); adj[l, a2] = op_muladd(g, va, adj[l, a2]); adj[l, a3] = op_add(adj[l, a3], g)
            end
        elseif op === OP_MUL
            va, vb = tape[a1], tape[a2]
            for l in 1:c
                g = adj[l, o]; adj[l, o] = zero(T)
                adj[l, a1] = op_muladd(g, vb, adj[l, a1]); adj[l, a2] = op_muladd(g, va, adj[l, a2])
            end
        elseif op === OP_ADD
            for l in 1:c
                g = adj[l, o]; adj[l, o] = zero(T)
                adj[l, a1] = op_add(adj[l, a1], g); adj[l, a2] = op_add(adj[l, a2], g)
            end
        elseif op === OP_SUB
            for l in 1:c
                g = adj[l, o]; adj[l, o] = zero(T)
                adj[l, a1] = op_add(adj[l, a1], g); adj[l, a2] = op_sub(adj[l, a2], g)
            end
        elseif op === OP_MULMULADD
            va, vb, vc, vd = tape[a1], tape[a2], tape[a3], tape[a4]
            for l in 1:c
                g = adj[l, o]; adj[l, o] = zero(T)
                adj[l, a1] = op_muladd(g, vb, adj[l, a1]); adj[l, a2] = op_muladd(g, va, adj[l, a2])
                adj[l, a3] = op_muladd(g, vd, adj[l, a3]); adj[l, a4] = op_muladd(g, vc, adj[l, a4])
            end
        elseif op === OP_MULSUB
            va, vb = tape[a1], tape[a2]
            for l in 1:c
                g = adj[l, o]; adj[l, o] = zero(T)
                adj[l, a1] = op_muladd(g, vb, adj[l, a1]); adj[l, a2] = op_muladd(g, va, adj[l, a2]); adj[l, a3] = op_sub(adj[l, a3], g)
            end
        elseif op === OP_SUBMUL
            va, vb = tape[a1], tape[a2]
            for l in 1:c
                g = adj[l, o]; adj[l, o] = zero(T)
                adj[l, a1] = op_submul(g, vb, adj[l, a1]); adj[l, a2] = op_submul(g, va, adj[l, a2]); adj[l, a3] = op_add(adj[l, a3], g)
            end
        elseif op === OP_MULMULSUB
            va, vb, vc, vd = tape[a1], tape[a2], tape[a3], tape[a4]
            for l in 1:c
                g = adj[l, o]; adj[l, o] = zero(T)
                adj[l, a1] = op_muladd(g, vb, adj[l, a1]); adj[l, a2] = op_muladd(g, va, adj[l, a2])
                adj[l, a3] = op_submul(g, vd, adj[l, a3]); adj[l, a4] = op_submul(g, vc, adj[l, a4])
            end
        elseif op === OP_SQR
            va = tape[a1]; da = op_add(va, va)
            for l in 1:c
                g = adj[l, o]; adj[l, o] = zero(T)
                adj[l, a1] = op_muladd(g, da, adj[l, a1])
            end
        elseif op === OP_ADD3
            for l in 1:c
                g = adj[l, o]; adj[l, o] = zero(T)
                adj[l, a1] = op_add(adj[l, a1], g); adj[l, a2] = op_add(adj[l, a2], g); adj[l, a3] = op_add(adj[l, a3], g)
            end
        elseif op === OP_ADD4
            for l in 1:c
                g = adj[l, o]; adj[l, o] = zero(T)
                adj[l, a1] = op_add(adj[l, a1], g); adj[l, a2] = op_add(adj[l, a2], g); adj[l, a3] = op_add(adj[l, a3], g); adj[l, a4] = op_add(adj[l, a4], g)
            end
        elseif op === OP_MUL3
            va, vb, vc = tape[a1], tape[a2], tape[a3]
            da = op_mul(vb, vc); db = op_mul(va, vc); dc = op_mul(va, vb)
            for l in 1:c
                g = adj[l, o]; adj[l, o] = zero(T)
                adj[l, a1] = op_muladd(g, da, adj[l, a1]); adj[l, a2] = op_muladd(g, db, adj[l, a2]); adj[l, a3] = op_muladd(g, dc, adj[l, a3])
            end
        elseif op === OP_MUL4
            va, vb, vc, vd = tape[a1], tape[a2], tape[a3], tape[a4]
            ab0 = op_mul(va, vb); cd0 = op_mul(vc, vd)
            da = op_mul(vb, cd0); db = op_mul(va, cd0); dc = op_mul(ab0, vd); dd = op_mul(ab0, vc)
            for l in 1:c
                g = adj[l, o]; adj[l, o] = zero(T)
                adj[l, a1] = op_muladd(g, da, adj[l, a1]); adj[l, a2] = op_muladd(g, db, adj[l, a2])
                adj[l, a3] = op_muladd(g, dc, adj[l, a3]); adj[l, a4] = op_muladd(g, dd, adj[l, a4])
            end
        elseif op === OP_NEG
            for l in 1:c
                g = adj[l, o]; adj[l, o] = zero(T)
                adj[l, a1] = op_sub(adj[l, a1], g)
            end
        elseif op === OP_IDENTITY
            for l in 1:c
                g = adj[l, o]; adj[l, o] = zero(T)
                adj[l, a1] = op_add(adj[l, a1], g)
            end
        elseif op === OP_DIV
            any_nz = false
            for l in 1:c
                !iszero(adj[l, o]) && (any_nz = true; break)
            end
            if any_nz
                inv_b = op_inv(tape[a2])
                for l in 1:c
                    g = adj[l, o]; adj[l, o] = zero(T)
                    iszero(g) && continue
                    gi = op_mul(g, inv_b)
                    adj[l, a1] = op_add(adj[l, a1], gi)
                    adj[l, a2] = op_submul(gi, vo, adj[l, a2])
                end
            end
        elseif op === OP_POW
            _ad_vjp_pow_mat!(tape, adj, c, ws.is_x_slot, a1, a2, o, vo)
        else
            any_nz = false
            for l in 1:c
                !iszero(adj[l, o]) && (any_nz = true; break)
            end
            if any_nz
                da = op === OP_POW_INT ? _ad_pow_int_deriv(tape[a1], vo, a2) : _ad_unary_deriv(op, tape[a1], vo)
                for l in 1:c
                    g = adj[l, o]; adj[l, o] = zero(T)
                    iszero(g) && continue
                    adj[l, a1] = op_muladd(g, da, adj[l, a1])
                end
            end
        end
    end
    return nothing
end

##########################################################################
## Core Interpreter-Level `execute_jvp!` and `execute_vjp!`
##########################################################################

@inline function _ad_write_primal!(u, seq::InstructionSequence, tape)
    u === nothing && return nothing
    seq.all_u_assigned || zero!(u)
    @inbounds for (i, k) in seq.u_assignments
        u[i] = tape[k]
    end
    return nothing
end

function execute_jvp!(
        u::Union{Nothing, AbstractVector},
        v_out::AbstractVector,
        I::Interpreter{Vector{T}},
        ws::DirectionalADWorkspace{T},
        x::AbstractVector,
        q::AbstractVector,
        t_val = nothing,
        p::Union{Nothing, AbstractVector} = nothing,
    ) where {T}
    seq = I.sequence
    vars_range = seq.variables_range
    n, m = length(vars_range), seq.output_dim
    length(x) == n || throw(DimensionMismatch("Expected $n variables, got $(length(x))"))
    length(q) == n || throw(DimensionMismatch("Expected direction vector of length $n, got $(length(q))"))
    length(v_out) == m || throw(DimensionMismatch("Expected JVP output of length $m, got $(length(v_out))"))
    u === nothing || length(u) == m || throw(DimensionMismatch("Expected residual output of length $m, got $(length(u))"))

    _ad_prepare_primal_inputs!(I, x, t_val, p)
    tang = ws.jvp_vec
    @inbounds for (j, k) in enumerate(vars_range)
        tang[k] = q[j]
    end
    _execute_jvp_vec!(I.tape, tang, ws)

    seq.all_u_assigned || zero!(v_out)
    @inbounds for (i, k) in seq.u_assignments
        v_out[i] = tang[k]
    end
    _ad_write_primal!(u, seq, I.tape)
    return v_out
end

function execute_jvp!(
        u::Union{Nothing, AbstractVector},
        V::AbstractMatrix,
        I::Interpreter{Vector{T}},
        ws::DirectionalADWorkspace{T},
        x::AbstractVector,
        Q::Union{AbstractMatrix, LinearAlgebra.UniformScaling},
        t_val = nothing,
        p::Union{Nothing, AbstractVector} = nothing,
    ) where {T}
    seq = I.sequence
    vars_range = seq.variables_range
    n, m = length(vars_range), seq.output_dim
    nQ, c = Q isa LinearAlgebra.UniformScaling ? (n, n) : size(Q)
    length(x) == n || throw(DimensionMismatch("Expected $n variables, got $(length(x))"))
    nQ == n || throw(DimensionMismatch("Expected Q with $n rows, got $nQ"))
    size(V) == (m, c) || throw(DimensionMismatch("Expected V of size ($m, $c), got $(size(V))"))
    u === nothing || length(u) == m || throw(DimensionMismatch("Expected residual output of length $m, got $(length(u))"))

    _ad_prepare_primal_inputs!(I, x, t_val, p)
    seq.all_u_assigned || zero!(V)
    if c == 1
        tang = ws.jvp_vec
        @inbounds for (j, k) in enumerate(vars_range)
            tang[k] = Q[j, 1]
        end
        _execute_jvp_vec!(I.tape, tang, ws)
        @inbounds for (i, k) in seq.u_assignments
            V[i, 1] = tang[k]
        end
    else
        tang = _ensure_jvp_lanes!(ws, c)
        @inbounds for (j, k) in enumerate(vars_range), l in 1:c
            tang[l, k] = Q[j, l]
        end
        _execute_jvp_mat!(I.tape, tang, c, ws)
        @inbounds for (i, k) in seq.u_assignments, l in 1:c
            V[i, l] = tang[l, k]
        end
    end
    _ad_write_primal!(u, seq, I.tape)
    return V
end

function execute_vjp!(
        u::Union{Nothing, AbstractVector},
        w_out::AbstractVector,
        I::Interpreter{Vector{T}},
        ws::DirectionalADWorkspace{T},
        x::AbstractVector,
        a::AbstractVector,
        t_val = nothing,
        p::Union{Nothing, AbstractVector} = nothing,
    ) where {T}
    seq = I.sequence
    vars_range = seq.variables_range
    n, m = length(vars_range), seq.output_dim
    length(x) == n || throw(DimensionMismatch("Expected $n variables, got $(length(x))"))
    length(a) == m || throw(DimensionMismatch("Expected cotangent vector of length $m, got $(length(a))"))
    length(w_out) == n || throw(DimensionMismatch("Expected VJP output of length $n, got $(length(w_out))"))
    u === nothing || length(u) == m || throw(DimensionMismatch("Expected residual output of length $m, got $(length(u))"))

    _ad_prepare_primal_inputs!(I, x, t_val, p)
    _execute_vjp_forward!(I.tape, ws)
    _ad_write_primal!(u, seq, I.tape)

    adj = ws.vjp_vec
    fill!(adj, zero(T))
    @inbounds for (i, k) in seq.u_assignments
        adj[k] = op_add(adj[k], convert(T, a[i]))
    end
    _execute_vjp_backward_vec!(I.tape, adj, ws)
    @inbounds for (j, k) in enumerate(vars_range)
        w_out[j] = adj[k]
    end
    return w_out
end

function execute_vjp!(
        u::Union{Nothing, AbstractVector},
        W::AbstractMatrix,
        I::Interpreter{Vector{T}},
        ws::DirectionalADWorkspace{T},
        x::AbstractVector,
        A::Union{AbstractMatrix, LinearAlgebra.UniformScaling},
        t_val = nothing,
        p::Union{Nothing, AbstractVector} = nothing,
    ) where {T}
    seq = I.sequence
    vars_range = seq.variables_range
    n, m = length(vars_range), seq.output_dim
    is_us = A isa LinearAlgebra.UniformScaling
    c, mA = is_us ? (m, m) : size(A)
    length(x) == n || throw(DimensionMismatch("Expected $n variables, got $(length(x))"))
    mA == m || throw(DimensionMismatch("Expected A with $m columns, got $mA"))
    size(W) == (c, n) || throw(DimensionMismatch("Expected W of size ($c, $n), got $(size(W))"))
    u === nothing || length(u) == m || throw(DimensionMismatch("Expected residual output of length $m, got $(length(u))"))

    _ad_prepare_primal_inputs!(I, x, t_val, p)
    _execute_vjp_forward!(I.tape, ws)
    _ad_write_primal!(u, seq, I.tape)

    if c == 1
        adj = ws.vjp_vec
        fill!(adj, zero(T))
        if is_us
            λ = convert(T, A.λ)
            @inbounds for (i, k) in seq.u_assignments
                i == 1 && (adj[k] = op_add(adj[k], λ))
            end
        else
            @inbounds for (i, k) in seq.u_assignments
                adj[k] = op_add(adj[k], convert(T, A[1, i]))
            end
        end
        _execute_vjp_backward_vec!(I.tape, adj, ws)
        @inbounds for (j, k) in enumerate(vars_range)
            W[1, j] = adj[k]
        end
        return W
    end

    adj = _ensure_vjp_lanes!(ws, c)
    fill!(adj, zero(T))
    if is_us
        λ = convert(T, A.λ)
        @inbounds for (i, k) in seq.u_assignments
            adj[i, k] = op_add(adj[i, k], λ)
        end
    else
        @inbounds for (i, k) in seq.u_assignments, l in 1:c
            adj[l, k] = op_add(adj[l, k], convert(T, A[l, i]))
        end
    end
    _execute_vjp_backward_mat!(I.tape, adj, c, ws)
    @inbounds for (j, k) in enumerate(vars_range), l in 1:c
        W[l, j] = adj[l, k]
    end
    return W
end

##########################################################################
## Uncompacted SSA `DirectionalEvaluator{T}` (Zero-Allocation JVP & VJP)
##########################################################################

"""
    DirectionalEvaluator{T}(S_or_H; max_lanes::Int = 8)

Zero-allocation matrix-free forward (`jvp!`) and reverse (`vjp!`) directional AD evaluator
backed by an uncompacted SSA `InstructionSequence` (`compact = false`).
"""
mutable struct DirectionalEvaluator{T}
    interp::Interpreter{Vector{T}}
    primal::Vector{T}
    lanes::Matrix{T}
    dep_x::BitVector
    ws::DirectionalADWorkspace{T}
end

function DirectionalEvaluator{T}(S_or_H::Union{System, Homotopy}; max_lanes::Int = 8) where {T}
    seq = instruction_sequence(S_or_H; compact = false)
    interp = interpreter(
        Vector{T}, seq;
        variables = Symbol.(variables(S_or_H)), parameters = Symbol.(parameters(S_or_H))
    )
    ws = DirectionalADWorkspace{T}(seq; lanes = max_lanes, uncompacted = true)
    return DirectionalEvaluator{T}(interp, interp.tape, ws.jvp_mat, ws.is_x_slot, ws)
end

DirectionalEvaluator(S_or_H; kwargs...) = DirectionalEvaluator{ComplexF64}(S_or_H; kwargs...)

function Base.show(io::IO, D::DirectionalEvaluator{T}) where {T}
    return print(
        io, "DirectionalEvaluator{", T, "} for ",
        _count_noun(D.interp.sequence.output_dim, "equation"), " in ",
        _count_noun(length(D.interp.variables), "variable"), " with ",
        _count_noun(size(D.lanes, 1), "lane")
    )
end

"""
    jvp!(u, V, evaluator, x, Q, p = nothing)
    jvp!(u, V, evaluator, x, Q, t, p = nothing)

Store `J(x) * Q` in `V` for a direction vector or matrix `Q`. Use a
`ModelKit.DirectionalEvaluator` for a system or a homotopy. Supply `t` for a
homotopy. Pass `nothing` for `u` to omit the function value.
"""
function jvp!(
        u::Union{Nothing, AbstractVector}, V::AbstractVecOrMat, de::DirectionalEvaluator{T},
        x::AbstractVector, Q::Union{AbstractVecOrMat, LinearAlgebra.UniformScaling},
        p::Union{Nothing, AbstractVector} = nothing, t = nothing,
    ) where {T}
    res = execute_jvp!(u, V, de.interp, de.ws, x, Q, t, p)
    de.ws.jvp_mat !== de.lanes && (de.lanes = de.ws.jvp_mat)
    return res
end
jvp!(
    u::Union{Nothing, AbstractVector}, V::AbstractVecOrMat, de::DirectionalEvaluator{T},
    x::AbstractVector, Q::Union{AbstractVecOrMat, LinearAlgebra.UniformScaling},
    t::Number, p::Union{Nothing, AbstractVector} = nothing
) where {T} =
    jvp!(u, V, de, x, Q, p, t)

"""
    vjp!(u, W, evaluator, x, A, p = nothing)
    vjp!(u, W, evaluator, x, A, t, p = nothing)

Store `A * J(x)` in `W` for a matrix `A`, or `transpose(J(x)) * A` for a
vector `A`. Supply `t` for a homotopy. Pass `nothing` for `u` to omit the
function value.
"""
vjp!(
    u::Union{Nothing, AbstractVector}, W::AbstractVecOrMat, de::DirectionalEvaluator{T},
    x::AbstractVector, A::Union{AbstractVecOrMat, LinearAlgebra.UniformScaling},
    p::Union{Nothing, AbstractVector} = nothing, t = nothing
) where {T} =
    execute_vjp!(u, W, de.interp, de.ws, x, A, t, p)
vjp!(
    u::Union{Nothing, AbstractVector}, W::AbstractVecOrMat, de::DirectionalEvaluator{T},
    x::AbstractVector, A::Union{AbstractVecOrMat, LinearAlgebra.UniformScaling},
    t::Number, p::Union{Nothing, AbstractVector} = nothing
) where {T} =
    vjp!(u, W, de, x, A, p, t)
