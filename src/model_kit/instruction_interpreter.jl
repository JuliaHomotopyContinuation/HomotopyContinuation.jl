@noinline function _exec_fused_dot_run!(
        tape::Vector{T}, instructions::Vector{_FusedInstruction}, dot_args::Vector{Int32},
        lo::Int, hi::Int,
    ) where {T}
    @inbounds for k in lo:hi
        ins = instructions[k]
        pp1 = Int(ins.input[1]); pp2 = Int(ins.input[2])
        np1 = Int(ins.input[3]); np2 = Int(ins.input[4])
        pt1 = Int(ins.input[5]); pt2 = Int(ins.input[6])
        nt1 = Int(ins.input[7]); nt2 = Int(ins.input[8])
        acc = zero(T)
        p = pp1
        if T === ComplexF64 && p + 3 <= pp2
            acc1 = op_mul(tape[Int(dot_args[p])], tape[Int(dot_args[p + 1])])
            acc2 = op_mul(tape[Int(dot_args[p + 2])], tape[Int(dot_args[p + 3])])
            p += 4
            while p + 3 <= pp2
                acc1 = op_muladd(tape[Int(dot_args[p])], tape[Int(dot_args[p + 1])], acc1)
                acc2 = op_muladd(tape[Int(dot_args[p + 2])], tape[Int(dot_args[p + 3])], acc2)
                p += 4
            end
            acc = op_add(acc1, acc2)
        elseif p <= pp2
            acc = op_mul(tape[Int(dot_args[p])], tape[Int(dot_args[p + 1])])
            p += 2
        end
        while p <= pp2
            acc = op_muladd(tape[Int(dot_args[p])], tape[Int(dot_args[p + 1])], acc)
            p += 2
        end
        p = np1
        if T === ComplexF64 && p + 3 <= np2
            nacc1 = op_mul(tape[Int(dot_args[p])], tape[Int(dot_args[p + 1])])
            nacc2 = op_mul(tape[Int(dot_args[p + 2])], tape[Int(dot_args[p + 3])])
            p += 4
            while p + 3 <= np2
                nacc1 = op_muladd(tape[Int(dot_args[p])], tape[Int(dot_args[p + 1])], nacc1)
                nacc2 = op_muladd(tape[Int(dot_args[p + 2])], tape[Int(dot_args[p + 3])], nacc2)
                p += 4
            end
            acc = op_sub(acc, op_add(nacc1, nacc2))
        end
        while p <= np2
            acc = op_submul(tape[Int(dot_args[p])], tape[Int(dot_args[p + 1])], acc)
            p += 2
        end
        for q in pt1:pt2
            acc = op_add(acc, tape[Int(dot_args[q])])
        end
        for q in nt1:nt2
            acc = op_sub(acc, tape[Int(dot_args[q])])
        end
        tape[Int(ins.output)] = acc
    end
    return nothing
end

@noinline function _exec_fused_dot_c_run!(
        tape::Vector{T}, instructions::Vector{_FusedInstruction}, dot_args::Vector{Int32},
        consts::Vector{ComplexF64}, lo::Int, hi::Int,
    ) where {T}
    @inbounds for k in lo:hi
        ins = instructions[k]
        i0 = Int(ins.input[1]); i1 = Int(ins.input[2])
        i2 = Int(ins.input[3]); i3 = Int(ins.input[4])
        i4 = Int(ins.input[5]); i5 = Int(ins.input[6])
        i6 = Int(ins.input[7])
        acc = zero(T)
        p = i0
        if p < i1
            acc = op_mul(tape[Int(dot_args[p])], tape[Int(dot_args[p + 1])])
            p += 2
            while p < i1
                acc = op_muladd(tape[Int(dot_args[p])], tape[Int(dot_args[p + 1])], acc)
                p += 2
            end
        elseif p < i2
            acc = op_mul(consts[Int(dot_args[p])], tape[Int(dot_args[p + 1])])
            p += 2
        end
        while p < i2
            acc = op_muladd(consts[Int(dot_args[p])], tape[Int(dot_args[p + 1])], acc)
            p += 2
        end
        if p < i4
            while p < i3
                acc = op_submul(tape[Int(dot_args[p])], tape[Int(dot_args[p + 1])], acc)
                p += 2
            end
            while p < i4
                acc = op_submul(consts[Int(dot_args[p])], tape[Int(dot_args[p + 1])], acc)
                p += 2
            end
        end
        if p < i6
            while p < i5
                acc = op_add(acc, tape[Int(dot_args[p])])
                p += 1
            end
            while p < i6
                acc = op_sub(acc, tape[Int(dot_args[p])])
                p += 1
            end
        end
        tape[Int(ins.output)] = acc
    end
    return nothing
end

@noinline function _exec_fused_inv_run!(
        tape::Vector{T}, instructions::Vector{_FusedInstruction}, lo::Int, hi::Int,
    ) where {T}
    @inbounds begin
        k = lo
        while k + 3 <= hi
            ins1 = instructions[k];     i1 = Int(ins1.input[1]); o1 = Int(ins1.output)
            ins2 = instructions[k + 1]; i2 = Int(ins2.input[1]); o2 = Int(ins2.output)
            ins3 = instructions[k + 2]; i3 = Int(ins3.input[1]); o3 = Int(ins3.output)
            ins4 = instructions[k + 3]; i4 = Int(ins4.input[1]); o4 = Int(ins4.output)
            if (i2 != o1) & (i3 != o1) & (i3 != o2) & (i4 != o1) & (i4 != o2) & (i4 != o3)
                r1, r2, r3, r4 = _op_inv4(tape[i1], tape[i2], tape[i3], tape[i4])
                tape[o1] = r1; tape[o2] = r2; tape[o3] = r3; tape[o4] = r4
            else
                tape[o1] = op_inv(tape[i1])
                tape[o2] = op_inv(tape[i2])
                tape[o3] = op_inv(tape[i3])
                tape[o4] = op_inv(tape[i4])
            end
            k += 4
        end
        while k <= hi
            ins = instructions[k]
            tape[Int(ins.output)] = op_inv(tape[Int(ins.input[1])])
            k += 1
        end
    end
    return nothing
end

# Generate one loop per operation pattern at package load.
let
    branches = Tuple{Expr, Expr}[]
    push!(
        branches, (
            :(code == $_CODE_DOT), quote
                _exec_fused_dot_run!(tape, instructions, program.dot_args, lo, hi)
            end,
        )
    )
    push!(
        branches, (
            :(code == $_CODE_DOT_C), quote
                _exec_fused_dot_c_run!(tape, instructions, program.dot_args, program.consts, lo, hi)
            end,
        )
    )
    push!(
        branches, (
            :(code == $_CODE_INV), quote
                _exec_fused_inv_run!(tape, instructions, lo, hi)
            end,
        )
    )
    push!(
        branches, (
            :(code == $_CODE_C2), quote
                consts = program.consts
                for k in lo:hi
                    ins = instructions[k]
                    tape[Int(ins.output)] = op_muladd(
                        consts[Int(ins.input[3])], tape[Int(ins.input[4])],
                        op_mul(consts[Int(ins.input[1])], tape[Int(ins.input[2])]),
                    )
                end
            end,
        )
    )
    push!(
        branches, (
            :(code == $_CODE_C3), quote
                consts = program.consts
                for k in lo:hi
                    ins = instructions[k]
                    tape[Int(ins.output)] = op_muladd(
                        consts[Int(ins.input[1])], tape[Int(ins.input[2])],
                        op_muladd(
                            consts[Int(ins.input[5])], tape[Int(ins.input[6])],
                            op_mul(consts[Int(ins.input[3])], tape[Int(ins.input[4])]),
                        ),
                    )
                end
            end,
        )
    )
    push!(
        branches, (
            :(code == $_CODE_C4), quote
                consts = program.consts
                for k in lo:hi
                    ins = instructions[k]
                    tape[Int(ins.output)] = op_add(
                        op_muladd(
                            consts[Int(ins.input[3])], tape[Int(ins.input[4])],
                            op_mul(consts[Int(ins.input[1])], tape[Int(ins.input[2])])
                        ),
                        op_muladd(
                            consts[Int(ins.input[7])], tape[Int(ins.input[8])],
                            op_mul(consts[Int(ins.input[5])], tape[Int(ins.input[6])])
                        ),
                    )
                end
            end,
        )
    )
    push!(
        branches, (
            :(code == $_CODE_C2A), quote
                consts = program.consts
                for k in lo:hi
                    ins = instructions[k]
                    tape[Int(ins.output)] = op_add(
                        op_muladd(
                            consts[Int(ins.input[3])], tape[Int(ins.input[4])],
                            op_mul(consts[Int(ins.input[1])], tape[Int(ins.input[2])])
                        ),
                        tape[Int(ins.input[5])],
                    )
                end
            end,
        )
    )
    for (i, pattern) in enumerate(_FUSED_OPS)
        op = pattern[1]
        op === OP_POW_INT && continue
        args = Expr[]
        j = 0
        for k in 1:arity(op)
            sub = pattern[k + 1]
            if sub === OP_STOP
                j += 1
                push!(args, :(tape[Int(ins.input[$j])]))
            else
                operands = [:(tape[Int(ins.input[$(j + l)])]) for l in 1:arity(sub)]
                push!(args, Expr(:call, :(ModelKit.$(op_call(sub))), operands...))
                j += arity(sub)
            end
        end
        @assert j <= 8
        push!(
            branches, (
                :(code == $(UInt8(i))), quote
                    for k in lo:hi
                        ins = instructions[k]
                        tape[Int(ins.output)] = $(Expr(:call, :(ModelKit.$(op_call(op))), args...))
                    end
                end,
            )
        )
    end
    @eval @noinline function _exec_fused!(tape::Vector{T}, program::_FusedProgram) where {T <: _FastPolynomialScalar}
        instructions = program.instructions
        lo = 1
        @inbounds for run in program.runs
            hi = Int(run.stop)
            code = run.op
            $(nested_ifs(branches))
            lo = hi + 1
        end
        return nothing
    end
end

# Build an `op_call(op)` expression qualified on `ModelKit` for `@eval` inside `Kernels`.
function _kernel_op_call_expr(op::OpType, arg_fn, a2_sym::Symbol)
    f = :(ModelKit.$(op_call(op)))
    return op === OP_POW_INT ? :($f($(arg_fn(1)), $a2_sym)) :
        :($f($([arg_fn(k) for k in 1:arity(op)]...)))
end

# Compile the instruction interpreter loop once per tape type via `@eval` (not `@generated`)
# so Julia does not retain uncompressed per-specialization `Core.CodeInfo` ASTs in the pkgimage.
# Pure-polynomial loops (`execute_instructions_poly!`) omit rational/transcendental ops so
# polynomial workloads never pull `extended_transcendental.jl` or transcendental `acb_op_*!`
# into the pkgimage; non-polynomial systems dispatch to `execute_instructions!` behind
# `Base.inferencebarrier` with 0 B heap allocations (both arguments are heap references).
let
    arg_syms = (:arg₁, :arg₂, :arg₃, :arg₄)
    mk_rle_branches(ops) = map(ops) do op
        na = arity(op)
        unpack = [:($(arg_syms[k]) = Int(instr.input[$k])) for k in 1:na]
        call = _kernel_op_call_expr(op, k -> :(tape[$(arg_syms[k])]), :arg₂)
        body = quote
            for k in i1:i2
                instr = instructions[k]
                $(unpack...)
                tape[Int(instr.output)] = $call
            end
        end
        (:(op == $op), body)
    end
    mk_acb_rle_branches(ops) = map(ops) do op
        na = arity(op)
        f = :(ModelKit.$(acb_op_call(op)))
        unpack = [:($(arg_syms[k]) = instr.input[$k]) for k in 1:na]
        call = if op === OP_POW_INT
            :($f(tape[o], tape[arg₁], arg₂, m))
        else
            :($f(tape[o], $([:(tape[$(arg_syms[k])]) for k in 1:na]...), m))
        end
        body = quote
            for k in i1:i2
                instr = instructions[k]
                $(unpack...)
                o = instr.output
                $call
            end
        end
        (:(op == $op), body)
    end
    for (fname, ops) in (
            (:execute_instructions_poly!, collect(HOT_OPS)),
            (:execute_instructions!, ordered_ops()),
        )
        @eval @noinline function $fname(tape, instructions::Vector{Instruction}, runs::Vector{OpRun})
            @inbounds for r in 1:length(runs)
                run = runs[r]
                op = run.op
                i1 = Int(run.start)
                i2 = Int(run.stop)
                $(nested_ifs(mk_rle_branches(ops)))
            end
            return tape
        end
        @eval @noinline function $fname(
                tape::Arblib.AcbRefVector, instructions::Vector{Instruction},
                runs::Vector{OpRun}, m::Tuple{Arblib.Acb, Arblib.Acb}
            )
            @inbounds begin
                (isempty(tape) || isempty(runs)) && return tape
                for r in 1:length(runs)
                    run = runs[r]
                    op = run.op
                    i1 = Int(run.start)
                    i2 = Int(run.stop)
                    $(nested_ifs(mk_acb_rle_branches(ops)))
                end
            end
            return tape
        end
    end
end

@inline function _exec_stage!(I::Interpreter, instrs::Vector{Instruction}, runs::Vector{OpRun})
    isempty(runs) && return nothing
    if I.sequence.is_poly_ops
        @inbounds execute_instructions_poly!(I.tape, instrs, runs)
    else
        @cold execute_instructions!(I.tape, instrs, runs)
    end
    return nothing
end
@inline function _exec_stage!(I::Interpreter{Arblib.AcbRefVector}, instrs::Vector{Instruction}, runs::Vector{OpRun})
    isempty(runs) && return nothing
    m = I.acb_scratch::Tuple{Arblib.Acb, Arblib.Acb}
    if I.sequence.is_poly_ops
        @inbounds execute_instructions_poly!(I.tape, instrs, runs, m)
    else
        @cold execute_instructions!(I.tape, instrs, runs, m)
    end
    return nothing
end

@inline _val_egal(a::T, b::T) where {T} = isbitstype(T) ? (a === b) : false
@noinline _val_egal(a::Union{Acb, AcbRef}, b::Union{Acb, AcbRef}) = Bool(Arblib.equal(a, b))

# Native polynomial tapes can compare parameters bitwise. Stop at
# the first change, then use a contiguous copy even for wide SIMD values.
@inline function _load_parameters!(
        I::Interpreter{Vector{T}}, parameters::Vector{T},
        inputs
    ) where {T <: _FastPolynomialScalar}
    changed = !I.p_valid
    if !changed
        @inbounds for i in 1:length(inputs)
            if parameters[i] !== I.p_cache[i]
                changed = true
                break
            end
        end
    end
    _copy_tape_range!(I.tape, inputs, parameters)
    changed && copyto!(I.p_cache, 1, parameters, 1, length(inputs))
    return changed
end

@inline function _load_parameters!(I::Interpreter, parameters::AbstractArray, inputs)
    tape = I.tape
    pc = I.p_cache
    changed = !I.p_valid
    @inbounds for (i, k) in enumerate(inputs)
        tape[k] = parameters[i]
        if !changed && !_val_egal(pc[i], tape[k])
            changed = true
        end
    end
    if changed
        @inbounds for (i, k) in enumerate(inputs)
            pc[i] = tape[k]
        end
    end
    return changed
end

@inline function _sync_param_stage!(I::Interpreter, parameters::AbstractArray)
    seq = I.sequence
    changed = _load_parameters!(I, parameters, seq.parameters_range)
    if changed
        seq.has_param_stage && _exec_stage!(I, seq.param_instrs, seq.param_runs)
        I.p_valid = true
        I.t_valid = false
    end
    return changed
end

@inline function _sync_t_stage!(I::Interpreter, continuation_parameter, p_changed::Bool)
    seq = I.sequence
    ti = seq.continuation_parameter_index
    ti === nothing && return false
    tape = I.tape
    @inbounds tape[ti] = continuation_parameter
    seq.has_t_stage || return false
    tc = I.t_cache
    changed = p_changed || !I.t_valid || !_val_egal(@inbounds(tc[1]), @inbounds(tape[ti]))
    if changed
        @inbounds tc[1] = tape[ti]
        _exec_stage!(I, seq.t_instrs, seq.t_runs)
        I.t_valid = true
    end
    return changed
end

@inline function _copy_tape_range!(tape::Vector{T}, r::UnitRange{Int}, src::Vector{T}) where {T}
    n = length(r)
    n > 0 && @inbounds copyto!(tape, first(r), src, 1, n)
    return nothing
end
@noinline function _copy_tape_range!(tape::Vector{T}, r::UnitRange{Int}, src::AbstractArray) where {T}
    @inbounds for (i, k) in enumerate(r)
        tape[k] = src[i]
    end
    return nothing
end
@noinline function _copy_tape_range!(tape::AbstractVector, r::UnitRange{Int}, src::AbstractArray)
    @inbounds for (i, k) in enumerate(r)
        tape[k] = src[i]
    end
    return nothing
end

# Load parameters, continuation parameter `t`, and variables `x` into `I.tape` (synchronizing
# cached Stage 2/3a invariant sub-stages when `seq.has_stages`). Caller validates bounds.
@inline function _load_tape_inputs!(I::Interpreter{V}, x::AbstractArray, t_val, parameters) where {V}
    seq = I.sequence
    params_range = seq.parameters_range
    if !seq.has_stages
        if parameters !== nothing
            _copy_tape_range!(I.tape, params_range, parameters)
        end
        if t_val !== nothing && !isnothing(seq.continuation_parameter_index)
            @inbounds I.tape[seq.continuation_parameter_index] = t_val
        end
    else
        p_changed = if parameters !== nothing
            if (seq.has_param_stage || seq.has_t_stage) && !isempty(params_range)
                _sync_param_stage!(I, parameters)
            else
                _copy_tape_range!(I.tape, params_range, parameters)
                false
            end
        else
            false
        end
        t_val !== nothing && _sync_t_stage!(I, t_val, p_changed)
    end
    _copy_tape_range!(I.tape, seq.variables_range, x)
    return nothing
end

@inline function _extract_jacobian!(U::Matrix, seq::InstructionSequence, tape)
    if size(U, 1) == seq.output_dim
        @inbounds for (j, k) in seq.U_assignments
            U[j] = tape[k]
        end
    else
        @inbounds for (r, c, k) in seq.U_rc_assignments
            U[r, c] = tape[k]
        end
    end
    return nothing
end
@inline function _extract_jacobian!(U::AbstractMatrix, seq::InstructionSequence, tape)
    @inbounds for (r, c, k) in seq.U_rc_assignments
        U[r, c] = tape[k]
    end
    return nothing
end

# Fast-path execution when parameters have already been packed directly into `I.tape[params_range]`.
@noinline function execute_preloaded_p!(
        u::Vector{T},
        U::Union{Nothing, Matrix{T}},
        I::Interpreter{Vector{T}},
        x::Vector{T};
        structural_zeros_clean::Bool = false,
    ) where {T <: _BatchScalar}
    seq = I.sequence
    _copy_tape_range!(I.tape, seq.variables_range, x)
    _exec_fused!(I.tape, I.fused::_FusedProgram)
    if U !== nothing
        seq.all_U_assigned || structural_zeros_clean || zero!(U)
        _extract_jacobian!(U, seq, I.tape)
    end
    seq.all_u_assigned || zero!(u)
    @inbounds for (i, k) in seq.u_assignments
        u[i] = I.tape[k]
    end
    return nothing
end

for has_parameters in (true, false),
        has_continuation_parameter in (true, false),
        has_second_output in (true, false)

    @eval @noinline function execute!(
            u::Union{Nothing, AbstractArray},
            $((has_second_output ? (:(U::AbstractArray),) : ())...),
            I::Interpreter,
            x::AbstractArray,
            $((has_continuation_parameter ? (:continuation_parameter,) : ())...),
            $(has_parameters ? :(parameters::AbstractArray) : :(parameters::Nothing));
            structural_zeros_clean::Bool = false,
        )
        seq = I.sequence
        checkbounds(x, 1:length(seq.variables_range))
        isnothing(parameters) || checkbounds(parameters, 1:length(seq.parameters_range))
        isnothing(u) || checkbounds(u, 1:seq.output_dim)
        $(
            has_second_output ?
                :(checkbounds(U, 1:seq.output_dim, 1:length(seq.variables_range))) : :()
        )

        _load_tape_inputs!(I, x, $(has_continuation_parameter ? :continuation_parameter : :nothing), parameters)
        if !WASM_BUILD && I.fused !== nothing && I.tape isa Vector{<:_FastPolynomialScalar}
            tape = I.tape
            if tape isa Vector{ComplexF64}
                _exec_fused!(tape, I.fused)
            elseif tape isa Vector{ComplexVec8}
                _exec_fused!(tape, I.fused)
            elseif tape isa Vector{ComplexVec2}
                @cold _exec_fused!(tape, I.fused)
            elseif tape isa Vector{ComplexVec4}
                @cold _exec_fused!(tape, I.fused)
            end
        elseif !seq.has_stages
            _exec_stage!(I, seq.instructions, seq.all_runs)
        else
            _exec_stage!(I, seq.x_instrs, seq.x_runs)
        end
        $(
            has_second_output ? quote
                    seq.all_U_assigned || structural_zeros_clean || zero!(U)
                    _extract_jacobian!(U, seq, I.tape)
                    if !isnothing(u)
                        seq.all_u_assigned || zero!(u)
                        @inbounds for (i, k) in seq.u_assignments
                            u[i] = I.tape[k]
                    end
                end
                end : quote
                    seq.all_u_assigned || zero!(u)
                    @inbounds for (i, k) in seq.u_assignments
                        u[i] = I.tape[k]
                end
                end
        )
        return u
    end
end


taylor_coefficient(v::Number, k) = k == 0 ? v : zero(v)
taylor_coefficient(v::ComplexVec, k) = k == 0 ? v : zero(v)
taylor_coefficient(v::Tuple, k) = k < length(v) ? v[k + 1] : zero(v[1])
taylor_coefficient(v::TruncatedTaylorSeries, k) = taylor_coefficient(v.val, k)

for K in 1:TAYLOR_MAX_ORDER
    elems = [:(tape[$k, a]) for k in 1:(K + 1)]
    @eval @inline _tape_series(tape, a::Int, ::Val{$K}) =
        @inbounds TruncatedTaylorSeries(($(elems...),))
end
@inline _tape_series(tape, a::Int, ::Val{K}) where {K} =
    TruncatedTaylorSeries(ntuple(k -> @inbounds(tape[k, a]), Val(K + 1)))

for K in 1:TAYLOR_MAX_ORDER
    writes = [k < K ? :(L <= $k && (tape[$(k + 1), o] = v[$(k + 1)])) : :(tape[$(K + 1), o] = v[$(K + 1)]) for k in 0:K]
    @eval @inline function _store_taylor!(tape, o::Int, v::Tuple, L::Int, ::Val{$K})
        @inbounds begin
            $(writes...)
        end
        return nothing
    end
end
@inline function _store_taylor!(tape, o::Int, v::Tuple, L::Int, ::Val{K}) where {K}
    @inbounds for k in L:K
        tape[k + 1, o] = v[k + 1]
    end
    return nothing
end

# Pure scalar pass for all degree-0 (x-only / const) ops in linear pass k = 1.
# Polynomial systems use `execute_scalar_k1_poly!` so transcendental ops stay cold.
let
    arg_syms = (:a₁, :a₂, :a₃, :a₄)
    mk_branches(ops) = map(ops) do sop
        call = _kernel_op_call_expr(sop, k -> :(tape[1, $(arg_syms[k])]), :a₂)
        (
            :(op == $sop), quote
                tape[1, o] = $call; tape[2, o] = z
            end,
        )
    end
    for (fname, ops) in (
            (:execute_scalar_k1_poly!, collect(HOT_OPS)),
            (:execute_scalar_k1!, ordered_ops()),
        )
        @eval @noinline function $fname(tape::Matrix{T}, instructions::Vector{Instruction}) where {T}
            k = 0
            z = zero(T)
            @inbounds while true
                instr = instructions[k += 1]
                op = instr.op
                a₁ = Int(instr.input[1]); a₂ = Int(instr.input[2])
                a₃ = Int(instr.input[3]); a₄ = Int(instr.input[4])
                o = Int(instr.output)
                $(nested_ifs(mk_branches(ops), :(break)))
            end
            return tape
        end
    end
end

@noinline function _exec_taylor_pow_int!(tape::Matrix{T}, a₁::Int, a₂::Int, o::Int, V::Val{K}, L::Int) where {T, K}
    r = taylor_op_pow_int(V, _tape_series(tape, a₁, V), a₂)
    _store_taylor!(tape, o, r.val, L, V)
    return nothing
end

# Keep the products in the linear Taylor kernel so intermediate series stay local.
# Match the grouping of taylor_op_cb, taylor_op_mul3 and taylor_op_mul4 exactly.
@noinline function _exec_lin_poly_fallback!(tape, op, a₁, a₂, a₃, a₄, o, V::Val{K}, L::Int) where {K}
    # Only parameter and time quotients reach this kernel. Their lower
    # coefficients stay valid as the predictor adds rows for the variables.
    if op === OP_DIV
        @inbounds begin
            q = view(tape, :, o)
            y = _tape_series(tape, a₂, V).val
            inv_y0 = @inline op_inv(y[1])
            K == 1 && (q[1] = op_mul(tape[1, a₁], inv_y0))
            q[K + 1] = _quotient_coeff(tape[K + 1, a₁], y, q, inv_y0, K)
        end
        return nothing
    end
    if op === OP_POW_INT
        _exec_taylor_pow_int!(tape, a₁, a₂, o, V, L)
        return nothing
    end
    x = _tape_series(tape, a₁, V)
    r = if op === OP_CB
        taylor_op_cb(V, x)
    elseif op === OP_MUL3
        taylor_op_mul3(V, x, _tape_series(tape, a₂, V), _tape_series(tape, a₃, V))
    elseif op === OP_MUL4
        taylor_op_mul4(V, x, _tape_series(tape, a₂, V), _tape_series(tape, a₃, V), _tape_series(tape, a₄, V))
    else
        return nothing
    end
    return _store_taylor!(tape, o, r.val, L, V)
end

# ComplexVec stores W real parts followed by W imaginary parts. Load a
# pair from each half of a single element, with the stride fixed by W.
@inline function _load_cv2(p::Ptr{ComplexVec{W}}, idx::Int, hoff::Int) where {W}
    q = Ptr{UInt8}(p) + (idx - 1) * sizeof(ComplexVec{W}) + hoff
    return ComplexVec2(
        unsafe_load(Ptr{NTuple{2, Float64}}(q)),
        unsafe_load(Ptr{NTuple{2, Float64}}(q + W * sizeof(Float64))),
    )
end
@inline function _store_cv2(p::Ptr{ComplexVec{W}}, idx::Int, hoff::Int, v::ComplexVec2) where {W}
    q = Ptr{UInt8}(p) + (idx - 1) * sizeof(ComplexVec{W}) + hoff
    unsafe_store!(Ptr{NTuple{2, Float64}}(q), v.r)
    unsafe_store!(Ptr{NTuple{2, Float64}}(q + W * sizeof(Float64)), v.i)
    return nothing
end

@inline function _exec_lin_dot(
        tape::Matrix{T},
        p0::Vector{T},
        p0_off::Int,
        scalars::Vector{ComplexF64},
        args::Vector{Int32},
        sp::_LinDotSpec,
    ) where {T <: _BatchScalar}
    return @inbounds begin
        acc = zero(T)
        j = Int(sp.i0)
        if j < Int(sp.i3)
            e = Int(sp.i1)
            while j < e
                acc = op_muladd(tape[Int(args[j])], tape[Int(args[j + 1])], acc)
                j += 2
            end
            e = Int(sp.i2)
            while j < e
                acc = op_muladd(p0[p0_off + Int(args[j])], tape[Int(args[j + 1])], acc)
                j += 2
            end
            e = Int(sp.i3)
            while j < e
                acc = op_muladd(scalars[Int(args[j])], tape[Int(args[j + 1])], acc)
                j += 2
            end
        end
        if j < Int(sp.i6)
            e = Int(sp.i4)
            while j < e
                acc = op_submul(tape[Int(args[j])], tape[Int(args[j + 1])], acc)
                j += 2
            end
            e = Int(sp.i5)
            while j < e
                acc = op_submul(p0[p0_off + Int(args[j])], tape[Int(args[j + 1])], acc)
                j += 2
            end
            e = Int(sp.i6)
            while j < e
                acc = op_submul(scalars[Int(args[j])], tape[Int(args[j + 1])], acc)
                j += 2
            end
        end
        if j < Int(sp.i12)
            e = Int(sp.i7)
            while j < e
                acc = op_add(acc, tape[Int(args[j])])
                j += 1
            end
            e = Int(sp.i8)
            while j < e
                acc = op_add(acc, p0[p0_off + Int(args[j])])
                j += 1
            end
            e = Int(sp.i9)
            while j < e
                acc = op_add(acc, scalars[Int(args[j])])
                j += 1
            end
            e = Int(sp.i10)
            while j < e
                acc = op_sub(acc, tape[Int(args[j])])
                j += 1
            end
            e = Int(sp.i11)
            while j < e
                acc = op_sub(acc, p0[p0_off + Int(args[j])])
                j += 1
            end
            e = Int(sp.i12)
            while j < e
                acc = op_sub(acc, scalars[Int(args[j])])
                j += 1
            end
        end
        acc
    end
end

@noinline function _exec_lin_dot_run!(
        tape::Matrix{T}, instructions::Vector{LinTaylorInstr},
        p0::Vector{T}, p0_off::Int, scalars::Vector{ComplexF64},
        dot_specs::Vector{_LinDotSpec}, dot_args::Vector{Int32},
        lo::Int, hi::Int, row_hi::Int,
    ) where {T <: _BatchScalar}
    @inbounds for k in lo:hi
        instr = instructions[k]
        o = Int(instr.output)
        tape[row_hi + 4 * (o - 1)] = _exec_lin_dot(
            tape, p0, p0_off, scalars, dot_args,
            dot_specs[Int(instr.input[1])]
        )
    end
    return nothing
end

@noinline function _exec_lin_dot2_run!(
        tape::Matrix{T}, instructions::Vector{LinTaylorInstr},
        p0::Vector{T}, p0_off::Int, scalars::Vector{ComplexF64},
        dot_specs::Vector{_LinDotSpec}, dot_args::Vector{Int32},
        lo::Int, hi::Int, row_lo::Int,
    ) where {T <: _BatchScalar}
    @inbounds for k in lo:hi
        instr = instructions[k]
        o = Int(instr.output)
        base = row_lo + 4 * (o - 1)
        tape[base] = _exec_lin_dot(
            tape, p0, p0_off, scalars, dot_args,
            dot_specs[Int(instr.input[1])]
        )
        tape[base + 1] = _exec_lin_dot(
            tape, p0, p0_off, scalars, dot_args,
            dot_specs[Int(instr.input[2])]
        )
    end
    return nothing
end

@noinline function _exec_lin_dot2_acc_run!(
        tape::Matrix{T}, instructions::Vector{LinTaylorInstr},
        p0::Vector{T}, p0_off::Int, scalars::Vector{ComplexF64},
        dot_specs::Vector{_LinDotSpec}, dot_args::Vector{Int32},
        lo::Int, hi::Int, row_lo::Int,
    ) where {T <: _BatchScalar}
    @inbounds for k in lo:hi
        instr = instructions[k]
        o = Int(instr.output)
        base = row_lo + 4 * (o - 1)
        tape[base] = op_add(
            tape[base],
            _exec_lin_dot(tape, p0, p0_off, scalars, dot_args, dot_specs[Int(instr.input[1])])
        )
        tape[base + 1] = _exec_lin_dot(
            tape, p0, p0_off, scalars, dot_args,
            dot_specs[Int(instr.input[2])]
        )
    end
    return nothing
end

@noinline function _exec_lin_dot2_ppair_run!(
        tape::Matrix{T}, instructions::Vector{LinTaylorInstr},
        p0::Vector{T}, p0_off::Int, scalars::Vector{ComplexF64},
        args::Vector{Int32}, lo::Int, hi::Int, row_lo::Int, nc::Int, ::Val{ACC},
    ) where {T <: _BatchScalar, ACC}
    z = zero(T)
    @inbounds for k in lo:hi
        instr = instructions[k]
        o = Int(instr.output)
        base = row_lo + 4 * (o - 1)
        p_lo = Int(instr.input[1])
        p_mid = Int(instr.input[2])
        p_hi = Int(instr.input[3])
        init_pi = Int(instr.input[4])
        if init_pi > 0
            pinit = p0[p0_off + init_pi]
            acc_lo = ACC ? op_add(tape[base], pinit) : pinit
            acc_hi = T(scalars[nc + init_pi])
        elseif init_pi < 0
            pi0 = -init_pi
            pinit = p0[p0_off + pi0]
            acc_lo = ACC ? op_sub(tape[base], pinit) : op_neg(pinit)
            acc_hi = T(-scalars[nc + pi0])
        else
            acc_lo = ACC ? tape[base] : z
            acc_hi = z
        end
        j = p_lo
        while j < p_mid
            pi = Int(args[j])
            v = tape[Int(args[j + 1])]
            acc_lo = op_muladd(p0[p0_off + pi], v, acc_lo)
            acc_hi = op_muladd(scalars[nc + pi], v, acc_hi)
            j += 2
        end
        while j < p_hi
            pi = Int(args[j])
            v = tape[Int(args[j + 1])]
            acc_lo = op_submul(p0[p0_off + pi], v, acc_lo)
            acc_hi = op_submul(scalars[nc + pi], v, acc_hi)
            j += 2
        end
        tape[base] = acc_lo
        tape[base + 1] = acc_hi
    end
    return nothing
end

@noinline function _exec_k1s_inv_run!(
        tape::Matrix{T}, instructions::Vector{LinTaylorInstr}, lo::Int, hi::Int,
    ) where {T <: _BatchScalar}
    @inbounds begin
        k = lo
        while k + 3 <= hi
            ins1 = instructions[k];     i1 = Int(ins1.input[1]); o1 = Int(ins1.output)
            ins2 = instructions[k + 1]; i2 = Int(ins2.input[1]); o2 = Int(ins2.output)
            ins3 = instructions[k + 2]; i3 = Int(ins3.input[1]); o3 = Int(ins3.output)
            ins4 = instructions[k + 3]; i4 = Int(ins4.input[1]); o4 = Int(ins4.output)
            p1 = 1 + 4 * (i1 - 1); q1 = 1 + 4 * (o1 - 1)
            p2 = 1 + 4 * (i2 - 1); q2 = 1 + 4 * (o2 - 1)
            p3 = 1 + 4 * (i3 - 1); q3 = 1 + 4 * (o3 - 1)
            p4 = 1 + 4 * (i4 - 1); q4 = 1 + 4 * (o4 - 1)
            if (i2 != o1) & (i3 != o1) & (i3 != o2) & (i4 != o1) & (i4 != o2) & (i4 != o3)
                r1, r2, r3, r4 = _op_inv4(tape[p1], tape[p2], tape[p3], tape[p4])
                tape[q1] = r1; tape[q2] = r2; tape[q3] = r3; tape[q4] = r4
            else
                tape[q1] = _op_inv_inline(tape[p1])
                tape[q2] = _op_inv_inline(tape[p2])
                tape[q3] = _op_inv_inline(tape[p3])
                tape[q4] = _op_inv_inline(tape[p4])
            end
            k += 4
        end
        while k <= hi
            ins = instructions[k]
            tape[1 + 4 * (Int(ins.output) - 1)] = _op_inv_inline(tape[1 + 4 * (Int(ins.input[1]) - 1)])
            k += 1
        end
    end
    return nothing
end

@noinline function _exec_lin_inv_k1_run!(
        tape::Matrix{T}, instructions::Vector{LinTaylorInstr}, lo::Int, hi::Int,
    ) where {T <: _BatchScalar}
    @inbounds begin
        k = lo
        while k + 3 <= hi
            ins1 = instructions[k];     i1 = Int(ins1.input[1]); o1 = Int(ins1.output)
            ins2 = instructions[k + 1]; i2 = Int(ins2.input[1]); o2 = Int(ins2.output)
            ins3 = instructions[k + 2]; i3 = Int(ins3.input[1]); o3 = Int(ins3.output)
            ins4 = instructions[k + 3]; i4 = Int(ins4.input[1]); o4 = Int(ins4.output)
            p1 = 1 + 4 * (i1 - 1); q1 = 1 + 4 * (o1 - 1)
            p2 = 1 + 4 * (i2 - 1); q2 = 1 + 4 * (o2 - 1)
            p3 = 1 + 4 * (i3 - 1); q3 = 1 + 4 * (o3 - 1)
            p4 = 1 + 4 * (i4 - 1); q4 = 1 + 4 * (o4 - 1)
            if (i2 != o1) & (i3 != o1) & (i3 != o2) & (i4 != o1) & (i4 != o2) & (i4 != o3)
                y1, y2, y3, y4 = _op_inv4(tape[p1], tape[p2], tape[p3], tape[p4])
                tape[q1] = y1; tape[q1 + 1] = op_mul(op_neg(op_mul(y1, tape[p1 + 1])), y1)
                tape[q2] = y2; tape[q2 + 1] = op_mul(op_neg(op_mul(y2, tape[p2 + 1])), y2)
                tape[q3] = y3; tape[q3 + 1] = op_mul(op_neg(op_mul(y3, tape[p3 + 1])), y3)
                tape[q4] = y4; tape[q4 + 1] = op_mul(op_neg(op_mul(y4, tape[p4 + 1])), y4)
            else
                for (p, q) in ((p1, q1), (p2, q2), (p3, q3), (p4, q4))
                    y0 = _op_inv_inline(tape[p])
                    tape[q] = y0
                    tape[q + 1] = op_mul(op_neg(op_mul(y0, tape[p + 1])), y0)
                end
            end
            k += 4
        end
        while k <= hi
            ins = instructions[k]
            p = 1 + 4 * (Int(ins.input[1]) - 1)
            q = 1 + 4 * (Int(ins.output) - 1)
            y0 = _op_inv_inline(tape[p])
            tape[q] = y0
            tape[q + 1] = op_mul(op_neg(op_mul(y0, tape[p + 1])), y0)
            k += 1
        end
    end
    return nothing
end

# Zero-division incremental `OP_INV` Taylor recurrence at K = 2 (`y0` already on tape[1, o]).
@noinline function _exec_lin_inv_k2_run!(
        tape::Matrix{T}, instructions::Vector{LinTaylorInstr}, lo::Int, hi::Int, ::Val{D1},
    ) where {T <: _BatchScalar, D1}
    @inbounds for k in lo:hi
        ins = instructions[k]
        p = 1 + 4 * (Int(ins.input[1]) - 1)
        q = 1 + 4 * (Int(ins.output) - 1)
        y0 = tape[q]
        x1 = tape[p + 1]
        y1 = op_mul(op_neg(op_mul(y0, x1)), y0)
        y2 = if D1 == 1
            op_mul(op_neg(op_mul(y1, x1)), y0)
        else
            op_mul(op_neg(op_mulmuladd(y0, tape[p + 2], y1, x1)), y0)
        end
        tape[q + 1] = y1
        tape[q + 2] = y2
    end
    return nothing
end

# Zero-division incremental `OP_INV` Taylor recurrence at K = 3 (`y0, y1` already on tape[1:2, o]).
@noinline function _exec_lin_inv_k3_run!(
        tape::Matrix{T}, instructions::Vector{LinTaylorInstr}, lo::Int, hi::Int, ::Val{D1},
    ) where {T <: _BatchScalar, D1}
    @inbounds for k in lo:hi
        ins = instructions[k]
        p = 1 + 4 * (Int(ins.input[1]) - 1)
        q = 1 + 4 * (Int(ins.output) - 1)
        y0 = tape[q]
        y1 = tape[q + 1]
        x1 = tape[p + 1]
        if D1 == 1
            y2 = op_mul(op_neg(op_mul(y1, x1)), y0)
            y3 = op_mul(op_neg(op_mul(y2, x1)), y0)
        elseif D1 == 2
            x2 = tape[p + 2]
            y2 = op_mul(op_neg(op_mulmuladd(y0, x2, y1, x1)), y0)
            y3 = op_mul(op_neg(op_mulmuladd(y1, x2, y2, x1)), y0)
        else
            x2 = tape[p + 2]
            x3 = tape[p + 3]
            y2 = op_mul(op_neg(op_mulmuladd(y0, x2, y1, x1)), y0)
            y3 = op_mul(op_neg(op_muladd(y0, x3, op_mulmuladd(y1, x2, y2, x1))), y0)
        end
        tape[q + 2] = y2
        tape[q + 3] = y3
    end
    return nothing
end

# Compile-time AST generator for `execute_linear_k1!`, `execute_linear_k2!`, `execute_linear_k3!`
# (5-row general `TaylorTape`) and `execute_linear_k1_4!`, `execute_linear_k2_4!`, `execute_linear_k3_4!`
# (4-row `ComplexVec` batch predictor tape). Uses fused `op_mulmuladd` product trees,
# 2-lane NEON (`ComplexVec{2}`) fused `lo + hi` updates for shared-read `!high_only` ops (zero
# stack spills + half the L1 loads), `_LIN_DOT`/`_LIN_DOT2` for flattened sum-of-products trees,
# and precomputed RLE `(stop, code)` runs for counted inner loops.
let
    arg_syms = (:a₁, :a₂, :a₃, :a₄)

    # Fused-tree product combiner: uses `op_mulmuladd` (which maps to fused 4-product
    # `_dd_dot4`/`_qdp_sum4` in DD/QD, higher ILP on SIMD, and bit-exact upstream rounding).
    function emit_prod_tree(pairs::Vector{Tuple{Any, Any}})
        n = length(pairs)
        n == 0 && return nothing
        n == 1 && return :(op_mul($(pairs[1][1]), $(pairs[1][2])))
        n == 2 && return :(op_mulmuladd($(pairs[1][1]), $(pairs[1][2]), $(pairs[2][1]), $(pairs[2][2])))
        n == 3 && return :(
            op_muladd(
                $(pairs[1][1]), $(pairs[1][2]),
                op_mulmuladd($(pairs[2][1]), $(pairs[2][2]), $(pairs[3][1]), $(pairs[3][2]))
            )
        )
        return :(
            op_add(
                op_mulmuladd($(pairs[1][1]), $(pairs[1][2]), $(pairs[2][1]), $(pairs[2][2])),
                op_mulmuladd($(pairs[3][1]), $(pairs[3][2]), $(pairs[4][1]), $(pairs[4][2]))
            )
        )
    end

    function emit_lin_comb_tree(p_pairs, q_pairs, c_expr, op::OpType)
        if op === OP_MUL
            return emit_prod_tree(p_pairs)
        elseif op === OP_MULADD
            c_expr === nothing && return emit_prod_tree(p_pairs)
            isempty(p_pairs) && return c_expr
            length(p_pairs) == 1 && return :(op_muladd($(p_pairs[1][1]), $(p_pairs[1][2]), $c_expr))
            return :(op_add($(emit_prod_tree(p_pairs)), $c_expr))
        elseif op === OP_MULSUB
            c_expr === nothing && return emit_prod_tree(p_pairs)
            isempty(p_pairs) && return :(op_neg($c_expr))
            length(p_pairs) == 1 && return :(op_mulsub($(p_pairs[1][1]), $(p_pairs[1][2]), $c_expr))
            return :(op_sub($(emit_prod_tree(p_pairs)), $c_expr))
        elseif op === OP_SUBMUL # c - a*b
            c_expr === nothing && return isempty(p_pairs) ? nothing : :(op_neg($(emit_prod_tree(p_pairs))))
            isempty(p_pairs) && return c_expr
            length(p_pairs) == 1 && return :(op_submul($(p_pairs[1][1]), $(p_pairs[1][2]), $c_expr))
            return :(op_sub($c_expr, $(emit_prod_tree(p_pairs))))
        elseif op === OP_MULMULADD
            isempty(q_pairs) && return emit_prod_tree(p_pairs)
            isempty(p_pairs) && return emit_prod_tree(q_pairs)
            (length(p_pairs) == 1 && length(q_pairs) == 1) &&
                return :(op_mulmuladd($(p_pairs[1][1]), $(p_pairs[1][2]), $(q_pairs[1][1]), $(q_pairs[1][2])))
            return :(op_add($(emit_prod_tree(p_pairs)), $(emit_prod_tree(q_pairs))))
        else # OP_MULMULSUB
            isempty(q_pairs) && return emit_prod_tree(p_pairs)
            isempty(p_pairs) && return :(op_neg($(emit_prod_tree(q_pairs))))
            (length(p_pairs) == 1 && length(q_pairs) == 1) &&
                return :(op_mulmulsub($(p_pairs[1][1]), $(p_pairs[1][2]), $(q_pairs[1][1]), $(q_pairs[1][2])))
            return :(op_sub($(emit_prod_tree(p_pairs)), $(emit_prod_tree(q_pairs))))
        end
    end

    # Generate a two-row update or only the highest coefficient for the predictor.
    function emit_case(
            K::Int, op::OpType, bounds::Tuple, high_only::Bool, stride::Int,
            hoist_reads::Bool, allow_2lane::Bool = false, prune_zero::Bool = false
        )
        reads = Dict{Tuple{Int, Int}, Int}()
        function use(slot::Int, deg::Int)
            reads[(slot, deg)] = get(reads, (slot, deg), 0) + 1
            return Symbol(:_t_, slot, :_, deg)
        end
        function row_rhs(m::Int)
            if op === OP_IDENTITY
                return use(1, m)
            elseif op === OP_NEG
                return :(op_neg($(use(1, m))))
            elseif op === OP_ADD
                (m > bounds[1] && m > bounds[2]) && return :_z_val
                m > bounds[1] && return use(2, m)
                m > bounds[2] && return use(1, m)
                return :(op_add($(use(1, m)), $(use(2, m))))
            elseif op === OP_SUB
                if prune_zero
                    (m > bounds[1] && m > bounds[2]) && return :_z_val
                    m > bounds[1] && return :(op_neg($(use(2, m))))
                    m > bounds[2] && return use(1, m)
                end
                return :(op_sub($(use(1, m)), $(use(2, m))))
            elseif op === OP_ADD3
                if prune_zero
                    terms = [use(j, m) for j in 1:3 if m <= bounds[j]]
                    isempty(terms) && return :_z_val
                    length(terms) == 1 && return terms[1]
                    length(terms) == 2 && return :(op_add($(terms[1]), $(terms[2])))
                end
                return :(op_add3($(use(1, m)), $(use(2, m)), $(use(3, m))))
            elseif op === OP_ADD4
                if prune_zero
                    terms = [use(j, m) for j in 1:4 if m <= bounds[j]]
                    isempty(terms) && return :_z_val
                    length(terms) == 1 && return terms[1]
                    length(terms) == 2 && return :(op_add($(terms[1]), $(terms[2])))
                    length(terms) == 3 && return :(op_add3($(terms[1]), $(terms[2]), $(terms[3])))
                end
                return :(op_add4($(use(1, m)), $(use(2, m)), $(use(3, m)), $(use(4, m))))
            elseif op === OP_SQR
                da = bounds[1]
                off = Tuple{Any, Any}[]
                diag = nothing
                for i in 0:(m ÷ 2)
                    j = m - i
                    (i <= da && j <= da) || continue
                    if i == j
                        diag = :(op_sqr($(use(1, i))))
                    else
                        xi = use(1, i)
                        push!(
                            off, (
                                :(
                                    let _s = $xi
                                        op_add(_s, _s)
                                    end
                                ), use(1, j),
                            )
                        )
                    end
                end
                if diag === nothing
                    return emit_prod_tree(off)
                elseif isempty(off)
                    return diag
                else
                    return :(op_muladd($(off[1][1]), $(off[1][2]), $diag))
                end
            else
                da, db = bounds[1], bounds[2]
                p_pairs = Tuple{Any, Any}[(use(1, i), use(2, m - i)) for i in 0:m if i <= da && (m - i) <= db]
                q_pairs = Tuple{Any, Any}[]
                c_expr = nothing
                if op === OP_MULMULADD || op === OP_MULMULSUB
                    dc, dd = bounds[3], bounds[4]
                    q_pairs = Tuple{Any, Any}[(use(3, i), use(4, m - i)) for i in 0:m if i <= dc && (m - i) <= dd]
                elseif op === OP_MULADD || op === OP_MULSUB || op === OP_SUBMUL
                    m <= bounds[3] && (c_expr = use(3, m))
                end
                return emit_lin_comb_tree(p_pairs, q_pairs, c_expr, op)
            end
        end

        e_lo = high_only ? nothing : row_rhs(K - 1)
        e_hi = row_rhs(K)

        # Process two lanes at a time so operands shared between rows K and K+1
        # can stay in registers for both updates.
        n_shared = count(>(1), values(reads))
        if allow_2lane && !WASM_BUILD && !high_only && e_lo !== nothing && 1 <= n_shared <= 10
            inlines2 = Dict{Symbol, Any}(:_z_val => :(zero(ComplexVec2)))
            preludes2 = Expr[]
            for ((slot, deg), cnt) in sort!(collect(reads))
                sym = Symbol(:_t_, slot, :_, deg)
                texpr = :(_load_cv2(p_tape, $(deg + 1) + $stride * ($(arg_syms[slot]) - 1), hoff))
                if cnt == 1
                    inlines2[sym] = texpr
                else
                    push!(preludes2, :($sym = $texpr))
                end
            end
            subst2(x) = x isa Symbol ? get(inlines2, x, x) :
                x isa Expr ? Expr(x.head, map(subst2, x.args)...) : x
            return quote
                for h in 0:(sizeof(T) ÷ sizeof(ComplexVec2) - 1)
                    hoff = h * 2 * sizeof(Float64)
                    $(preludes2...)
                    _store_cv2(p_tape, $K + $stride * (o - 1), hoff, $(subst2(e_lo)))
                    _store_cv2(p_tape, $(K + 1) + $stride * (o - 1), hoff, $(subst2(e_hi)))
                end
            end
        end

        tape_ref(row, col) = :(tape[$row + $stride * ($col - 1)])

        # For scalar tapes (`hoist_reads = true`), hoist multi-use reads into local vars.
        # Inline SIMD reads to reduce register pressure across both rows.
        inlines = Dict{Symbol, Any}(:_z_val => :(zero(T)))
        preludes = Expr[]
        for ((slot, deg), cnt) in sort!(collect(reads))
            sym = Symbol(:_t_, slot, :_, deg)
            texpr = tape_ref(deg + 1, arg_syms[slot])
            if !hoist_reads || cnt == 1
                inlines[sym] = texpr
            else
                push!(preludes, :($sym = $texpr))
            end
        end
        subst(x) = x isa Symbol ? get(inlines, x, x) :
            x isa Expr ? Expr(x.head, map(subst, x.args)...) : x
        return quote
            $(preludes...)
            $(high_only ? nothing : :($(tape_ref(K, :o)) = $(subst(e_lo))))
            $(tape_ref(K + 1, :o)) = $(subst(e_hi))
        end
    end

    function emit_run_loop(rhs)
        return quote
            for k in lo:hi
                instr = instructions[k]
                a₁ = Int(instr.input[1]); a₂ = Int(instr.input[2])
                a₃ = Int(instr.input[3]); a₄ = Int(instr.input[4])
                o = Int(instr.output)
                $rhs
            end
        end
    end

    # General 5-row TaylorTape kernels (scalar ComplexF64/DD/QD and 5-row ComplexVec).
    # Top 12 frequency-ordered specs stay inline in the hot loop; ranks 13..end are
    # outlined per run to break LLVM's superlinear cost on giant switches.
    const_hot_cut = 12
    for (K, fname, cold_fname) in (
            (1, :execute_linear_k1!, :_exec_lin_k1_cold!),
            (2, :execute_linear_k2!, :_exec_lin_k2_cold!),
            (3, :execute_linear_k3!, :_exec_lin_k3_cold!),
        )
        specs = _LIN_PASS_SPECS[K]
        n = length(specs)
        @assert n < _LIN_INV_D2
        hot_branches = [
            (:(c == $(UInt8(i))), emit_run_loop(emit_case(K, op, b, false, TAYLOR_MAX_ORDER + 1, true)))
                for (i, (op, b)) in enumerate(specs) if i <= const_hot_cut
        ]
        cold_branches = [
            (:(c == $(UInt8(i))), emit_run_loop(emit_case(K, op, b, false, TAYLOR_MAX_ORDER + 1, true)))
                for (i, (op, b)) in enumerate(specs) if i > const_hot_cut
        ]
        fb = emit_run_loop(:(_exec_lin_poly_fallback!(tape, instr.op, a₁, a₂, a₃, a₄, o, Val($K), $(K - 1))))
        @eval @noinline function $cold_fname(
                tape::Matrix{T}, instructions::Vector{LinTaylorInstr},
                lo::Int, hi::Int, c::UInt8
            ) where {T}
            @inbounds $(nested_ifs(cold_branches, fb))
            return nothing
        end
        @eval @noinline function $fname(
                tape::Matrix{T}, instructions::Vector{LinTaylorInstr},
                runs::Vector{Tuple{Int32, UInt8}}
            ) where {T}
            size(tape, 1) == TAYLOR_MAX_ORDER + 1 || throw(DimensionMismatch("invalid Taylor tape stride"))
            lo = 1
            @inbounds for (stop, c) in runs
                hi = Int(stop)
                $(nested_ifs(hot_branches, :($cold_fname(tape, instructions, lo, hi, c))))
                lo = hi + 1
            end
            return tape
        end
    end

    # Dedicated 4-row stride-4 RLE kernel for `k1s_fast` (dot-flattened, zero dead row-2 writes!).
    let k1s_branches = Tuple{Expr, Expr}[]
        push!(
            k1s_branches, (
                :(c == $_LIN_DOT),
                :(_exec_lin_dot_run!(tape, instructions, p0, p0_off, scalars, dot_specs, dot_args, lo, hi, 1)),
            )
        )
        push!(
            k1s_branches, (
                :(c == $_K1S_INV),
                :(_exec_k1s_inv_run!(tape, instructions, lo, hi)),
            )
        )
        for (i, sop) in enumerate(HOT_OPS)
            call = _kernel_op_call_expr(sop, k -> :(tape[1 + 4 * ($(arg_syms[k]) - 1)]), :a₂)
            push!(k1s_branches, (:(c == $(UInt8(i))), emit_run_loop(:(tape[1 + 4 * (o - 1)] = $call))))
        end
        @eval @noinline function execute_k1_scalar_4!(
                tape::Matrix{T}, instructions::Vector{LinTaylorInstr},
                runs::Vector{Tuple{Int32, UInt8}},
                p0::Vector{T}, p0_off::Int, scalars::Vector{ComplexF64},
                dot_specs::Vector{_LinDotSpec}, dot_args::Vector{Int32},
                zero_cols::Vector{Int32},
            ) where {T <: _BatchScalar}
            size(tape, 1) == 4 || throw(DimensionMismatch("invalid 4-row Taylor tape stride"))
            lo = 1
            @inbounds for (stop, c) in runs
                hi = Int(stop)
                $(nested_ifs(k1s_branches))
                lo = hi + 1
            end
            if !isempty(zero_cols)
                z = zero(T)
                @inbounds for o in zero_cols
                    tape[2 + 4 * (Int(o) - 1)] = z
                end
            end
            return tape
        end
    end

    # Dedicated 4-row ComplexVec batch predictor kernels (stride 4 = `<< 2`, zero-spill!).
    # All `!needs_lower` polynomial ops are already lowered to `_LIN_DOT`, so no `high_only`
    # duplicate switch is needed; ranks 13..end are outlined per run.
    for (K, fname, cold_fname) in (
            (1, :execute_linear_k1_4!, :_exec_lin_k1_4_cold!),
            (2, :execute_linear_k2_4!, :_exec_lin_k2_4_cold!),
            (3, :execute_linear_k3_4!, :_exec_lin_k3_4_cold!),
        )
        specs = _LIN_PASS_SPECS[K]
        hot_branches = Tuple{Expr, Expr}[]
        dot_body = :(_exec_lin_dot_run!(tape, instructions, p0, p0_off, scalars, dot_specs, dot_args, lo, hi, $(K + 1)))
        dot2_body = :(_exec_lin_dot2_run!(tape, instructions, p0, p0_off, scalars, dot_specs, dot_args, lo, hi, $K))
        dot2_acc_body = :(_exec_lin_dot2_acc_run!(tape, instructions, p0, p0_off, scalars, dot_specs, dot_args, lo, hi, $K))
        dot2_pp_body = :(_exec_lin_dot2_ppair_run!(tape, instructions, p0, p0_off, scalars, dot_args, lo, hi, $K, nc, Val(false)))
        dot2_ppa_body = :(_exec_lin_dot2_ppair_run!(tape, instructions, p0, p0_off, scalars, dot_args, lo, hi, $K, nc, Val(true)))
        push!(hot_branches, (:(c == $_LIN_DOT), dot_body))
        push!(hot_branches, (:(c == $_LIN_DOT2), dot2_body))
        push!(hot_branches, (:(c == $_LIN_DOT2_ACC), dot2_acc_body))
        push!(hot_branches, (:(c == $_LIN_DOT2_PPAIR), dot2_pp_body))
        push!(hot_branches, (:(c == $_LIN_DOT2_PPAIR_ACC), dot2_ppa_body))
        if K == 1
            push!(hot_branches, (:(c == $_LIN_INV), :(_exec_lin_inv_k1_run!(tape, instructions, lo, hi))))
        elseif K == 2
            push!(hot_branches, (:(c == $_LIN_INV_D1), :(_exec_lin_inv_k2_run!(tape, instructions, lo, hi, Val(1)))))
            push!(hot_branches, (:(c == $_LIN_INV), :(_exec_lin_inv_k2_run!(tape, instructions, lo, hi, Val(2)))))
        else
            push!(hot_branches, (:(c == $_LIN_INV_D1), :(_exec_lin_inv_k3_run!(tape, instructions, lo, hi, Val(1)))))
            push!(hot_branches, (:(c == $_LIN_INV_D2), :(_exec_lin_inv_k3_run!(tape, instructions, lo, hi, Val(2)))))
            push!(hot_branches, (:(c == $_LIN_INV), :(_exec_lin_inv_k3_run!(tape, instructions, lo, hi, Val(3)))))
        end
        for (i, (op, b)) in enumerate(specs)
            i <= const_hot_cut || continue
            push!(hot_branches, (:(c == $(UInt8(i))), emit_run_loop(emit_case(K, op, b, false, 4, false, true, true))))
        end
        cold_branches = [
            (:(c == $(UInt8(i))), emit_run_loop(emit_case(K, op, b, false, 4, false, true, true)))
                for (i, (op, b)) in enumerate(specs) if i > const_hot_cut
        ]
        fb = emit_run_loop(:(_exec_lin_poly_fallback!(tape, instr.op, a₁, a₂, a₃, a₄, o, Val($K), $(K - 1))))
        @eval @noinline function $cold_fname(
                tape::Matrix{T}, instructions::Vector{LinTaylorInstr},
                lo::Int, hi::Int, c::UInt8
            ) where {T <: _BatchScalar}
            GC.@preserve tape begin
                p_tape = pointer(tape)
                @inbounds $(nested_ifs(cold_branches, fb))
            end
            return nothing
        end
        @eval @noinline function $fname(
                tape::Matrix{T}, instructions::Vector{LinTaylorInstr},
                runs::Vector{Tuple{Int32, UInt8}},
                p0::Vector{T}, p0_off::Int, scalars::Vector{ComplexF64},
                dot_specs::Vector{_LinDotSpec}, dot_args::Vector{Int32}, nc::Int
            ) where {T <: _BatchScalar}
            size(tape, 1) == 4 || throw(DimensionMismatch("invalid 4-row Taylor tape stride"))
            lo = 1
            GC.@preserve tape begin
                p_tape = pointer(tape)
                @inbounds for (stop, c) in runs
                    hi = Int(stop)
                    $(nested_ifs(hot_branches, :($cold_fname(tape, instructions, lo, hi, c))))
                    lo = hi + 1
                end
            end
            return tape
        end
    end

    function emit_cauchy_chain(p_pairs, acc, sub::Bool)
        for (a, b) in p_pairs
            if acc === nothing
                acc = sub ? :(op_neg(op_mul($a, $b))) : :(op_mul($a, $b))
            else
                acc = sub ? :(op_submul($a, $b, $acc)) : :(op_muladd($a, $b, $acc))
            end
        end
        return acc
    end

    # Direct 2-row `_execute_taylor_pair!` for curved-arc and incremental passes K = 1..3.
    # Emits only row `K` (when `!high_only`) and row `K+1` directly using the same Cauchy
    # `op_muladd`/`op_submul` chain as `taylor.jl` (bit-exact parity with
    # `execute_taylor_tape_poly!`, zero `TruncatedTaylorSeries` tuple construction), and
    # slices `_BatchScalar` tapes into 2-lane `ComplexVec2` updates to cut IR ~8x and
    # eliminate register spills.
    function emit_pair_update(K::Int, op::OpType, bounds::Tuple, is_batch::Bool)
        function build_rows(high_only::Bool)
            reads = Dict{Tuple{Int, Int}, Int}()
            function use(slot::Int, deg::Int)
                reads[(slot, deg)] = get(reads, (slot, deg), 0) + 1
                return Symbol(:_t_, slot, :_, deg)
            end
            function row_rhs(m::Int)
                if op === OP_IDENTITY
                    return use(1, m)
                elseif op === OP_NEG
                    return :(op_neg($(use(1, m))))
                elseif op === OP_ADD
                    return :(op_add($(use(1, m)), $(use(2, m))))
                elseif op === OP_SUB
                    return :(op_sub($(use(1, m)), $(use(2, m))))
                elseif op === OP_ADD3
                    return :(op_add3($(use(1, m)), $(use(2, m)), $(use(3, m))))
                elseif op === OP_ADD4
                    return :(op_add4($(use(1, m)), $(use(2, m)), $(use(3, m)), $(use(4, m))))
                elseif op === OP_SQR
                    if m == 0
                        return :(op_sqr($(use(1, 0))))
                    elseif m == 1
                        return :(
                            let _p = op_mul($(use(1, 0)), $(use(1, 1)))
                                op_add(_p, _p)
                            end
                        )
                    elseif m == 2
                        return :(op_muladd(2, op_mul($(use(1, 0)), $(use(1, 2))), op_sqr($(use(1, 1)))))
                    else
                        return :(
                            let _p = op_muladd($(use(1, 1)), $(use(1, 2)), op_mul($(use(1, 0)), $(use(1, 3))))
                                op_add(_p, _p)
                            end
                        )
                    end
                else
                    da, db = bounds[1], bounds[2]
                    p_pairs = Tuple{Any, Any}[(use(1, i), use(2, m - i)) for i in 0:m if i <= da && (m - i) <= db]
                    if op === OP_MUL
                        return emit_cauchy_chain(p_pairs, nothing, false)
                    elseif op === OP_MULADD
                        acc = m <= bounds[3] ? use(3, m) : nothing
                        return emit_cauchy_chain(p_pairs, acc, false)
                    elseif op === OP_MULSUB
                        acc = m <= bounds[3] ? :(op_neg($(use(3, m)))) : nothing
                        return emit_cauchy_chain(p_pairs, acc, false)
                    elseif op === OP_SUBMUL
                        acc = m <= bounds[3] ? use(3, m) : nothing
                        return emit_cauchy_chain(p_pairs, acc, true)
                    else # OP_MULMULADD || OP_MULMULSUB
                        dc, dd = bounds[3], bounds[4]
                        q_pairs = Tuple{Any, Any}[(use(3, i), use(4, m - i)) for i in 0:m if i <= dc && (m - i) <= dd]
                        acc = emit_cauchy_chain(p_pairs, nothing, false)
                        return emit_cauchy_chain(q_pairs, acc, op === OP_MULMULSUB)
                    end
                end
            end

            e_lo = high_only ? nothing : row_rhs(K - 1)
            e_hi = row_rhs(K)

            if is_batch && !WASM_BUILD && op !== OP_IDENTITY
                inlines2 = Dict{Symbol, Any}()
                preludes2 = Expr[]
                for ((slot, deg), cnt) in sort!(collect(reads))
                    sym = Symbol(:_t_, slot, :_, deg)
                    texpr = :(_load_cv2(p_tape, $(deg + 1) + stride * ($(arg_syms[slot]) - 1), hoff))
                    if cnt == 1
                        inlines2[sym] = texpr
                    else
                        push!(preludes2, :($sym = $texpr))
                    end
                end
                subst2(x) = x isa Symbol ? get(inlines2, x, x) :
                    x isa Expr ? Expr(x.head, map(subst2, x.args)...) : x
                return quote
                    for h in 0:(sizeof(T) ÷ sizeof(ComplexVec2) - 1)
                        hoff = h * 2 * sizeof(Float64)
                        $(preludes2...)
                        $(high_only ? nothing : :(_store_cv2(p_tape, $K + stride * (o - 1), hoff, $(subst2(e_lo)))))
                        _store_cv2(p_tape, $(K + 1) + stride * (o - 1), hoff, $(subst2(e_hi)))
                    end
                end
            end

            inlines = Dict{Symbol, Any}()
            preludes = Expr[]
            for ((slot, deg), cnt) in sort!(collect(reads))
                sym = Symbol(:_t_, slot, :_, deg)
                texpr = :(tape[$(deg + 1), $(arg_syms[slot])])
                if is_batch || cnt == 1
                    inlines[sym] = texpr
                else
                    push!(preludes, :($sym = $texpr))
                end
            end
            subst(x) = x isa Symbol ? get(inlines, x, x) :
                x isa Expr ? Expr(x.head, map(subst, x.args)...) : x
            return quote
                $(preludes...)
                $(high_only ? nothing : :(tape[$K, o] = $(subst(e_lo))))
                tape[$(K + 1), o] = $(subst(e_hi))
            end
        end

        return quote
            if high_only
                $(build_rows(true))
            else
                $(build_rows(false))
            end
        end
    end

    function emit_pair_branches(K::Int, is_batch::Bool)
        return map(collect(HOT_OPS)) do op
            rhs = if op === OP_POW_INT
                :(_exec_taylor_pow_int!(tape, a₁, a₂, o, Val($K), high_only ? $K : $(K - 1)))
            elseif op in (OP_CB, OP_MUL3, OP_MUL4)
                :(_exec_lin_poly_fallback!(tape, $op, a₁, a₂, a₃, a₄, o, Val($K), high_only ? $K : $(K - 1)))
            elseif op === OP_MUL
                quote
                    if a₁ <= scalar_end
                        $(emit_pair_update(K, OP_MUL, (0, K, 0, 0), is_batch))
                    elseif a₂ <= scalar_end
                        $(emit_pair_update(K, OP_MUL, (K, 0, 0, 0), is_batch))
                    else
                        $(emit_pair_update(K, OP_MUL, (K, K, 0, 0), is_batch))
                    end
                end
            elseif op in (OP_MULADD, OP_MULSUB, OP_SUBMUL)
                quote
                    if a₁ <= scalar_end
                        $(emit_pair_update(K, op, (0, K, K, 0), is_batch))
                    else
                        $(emit_pair_update(K, op, (K, K, K, 0), is_batch))
                    end
                end
            elseif op in (OP_MULMULADD, OP_MULMULSUB)
                quote
                    if a₁ <= scalar_end && a₃ <= scalar_end
                        $(emit_pair_update(K, op, (0, K, 0, K), is_batch))
                    else
                        $(emit_pair_update(K, op, (K, K, K, K), is_batch))
                    end
                end
            else
                emit_pair_update(K, op, (K, K, K, K), is_batch)
            end
            (
                :(op == $op), quote
                    while true
                        instr = instructions[k += 1]
                        a₁ = Int(instr.input[1]); a₂ = Int(instr.input[2])
                        a₃ = Int(instr.input[3]); a₄ = Int(instr.input[4])
                        o = Int(instr.output)
                        $rhs
                        instructions[k + 1].op == $op || break
                    end
                end,
            )
        end
    end

    for K in 1:3
        @eval @noinline function _execute_taylor_pair!(
                tape::Matrix{T}, instructions::Vector{Instruction}, ::Val{$K}, scalar_end::Int,
                high_only::Bool = false,
            ) where {T}
            k = 0
            @inbounds while true
                op = instructions[k + 1].op
                $(nested_ifs(emit_pair_branches(K, false), :(break)))
            end
            return tape
        end
        if !WASM_BUILD
            @eval @noinline function _execute_taylor_pair!(
                    tape::Matrix{T}, instructions::Vector{Instruction}, ::Val{$K}, scalar_end::Int,
                    high_only::Bool = false,
                ) where {T <: _BatchScalar}
                stride = size(tape, 1)
                k = 0
                GC.@preserve tape begin
                    p_tape = pointer(tape)
                    @inbounds while true
                        op = instructions[k + 1].op
                        $(nested_ifs(emit_pair_branches(K, true), :(break)))
                    end
                end
                return tape
            end
        end
    end
end

# Only inline compact 1/2-arg polynomial ops into `execute_taylor_tape!`; ops that are
# already `@noinline` (3/4-arg at K >= 2, cb/mul3/mul4, div/inv, transcendentals) are called
# directly without double-trampolining via `_taylor_op_invoke`.
const _FAST_TAYLOR_OPS = (OP_IDENTITY, OP_NEG, OP_ADD, OP_SUB, OP_MUL, OP_SQR)

let
    series(a) = :(_tape_series(tape, $a, V))
    scalar(a) = :(tape[1, $a])
    args = (:a₁, :a₂, :a₃, :a₄)
    function mk_call(f, op, n, scalar_mask, do_inline)
        cargs = ((scalar_mask & (1 << (j - 1))) != 0 ? scalar(args[j]) : series(args[j]) for j in 1:n)
        if do_inline
            return :(@inline $f(V, $(cargs...)))
        elseif op in _FAST_TAYLOR_OPS
            return :(_taylor_op_invoke($f, V, $(cargs...)))
        else
            return :($f(V, $(cargs...)))
        end
    end
    function mk_branches(ops, specialize_f64::Bool)
        return map(ops) do op
            if op === OP_POW_INT
                return (
                    :(op == $op),
                    :(_exec_taylor_pow_int!(tape, a₁, a₂, o, V, L)),
                )
            end
            f = :(ModelKit.$(taylor_op_call(op)))
            n = arity(op)
            do_inline = specialize_f64 && (op in _FAST_TAYLOR_OPS)
            r = if !do_inline || n == 1
                mk_call(f, op, n, 0, do_inline)
            else
                nested_ifs(
                    [(:($(args[j]) ≤ scalar_end), mk_call(f, op, n, 1 << (j - 1), true)) for j in 1:n],
                    mk_call(f, op, n, 0, true)
                )
            end
            (
                :(op == $op), quote
                    r = $r; _store_taylor!(tape, o, r.val, L, V)
                end,
            )
        end
    end

    for (fname, ops) in (
            (:execute_taylor_tape_poly!, collect(HOT_OPS)),
            (:execute_taylor_tape!, ordered_ops()),
        )
        for (sig, br) in (
                (:(tape::Matrix{ComplexF64}), mk_branches(ops, true)),
                (:tape, mk_branches(ops, false)),
            )
            @eval @noinline function $fname($sig, instructions, V::Val{K}, L::Int, scalar_end) where {K}
                k = 0
                @inbounds while true
                    instr = instructions[k += 1]
                    op = instr.op
                    a₁ = Int(instr.input[1]); a₂ = Int(instr.input[2])
                    a₃ = Int(instr.input[3]); a₄ = Int(instr.input[4])
                    o = Int(instr.output)
                    $(nested_ifs(br, :(break)))
                end
                return tape
            end
        end
    end
end

@noinline function _exec_taylor_tape_full!(
        I::TaylorTape{T},
        ::Val{K},
        is_inc::Bool,
        p_or_t_taylor::Bool,
    ) where {T, K}
    seq = I.sequence
    scalar_end = p_or_t_taylor ? last(seq.constants_range) : last(seq.parameters_range)
    L = is_inc ? (K - 1) : 0
    execute_taylor_tape!(I.tape, I.instructions, Val(K), L, scalar_end)
    return nothing
end

@noinline function _run_linear_taylor!(
        ::Val{K},
        I::TaylorTape{T},
        x::TaylorVector{K},
        t,
        p,
        incremental::Bool,
    ) where {K, T}
    seq = I.sequence
    tape = I.tape
    vars = seq.variables_range
    ti = seq.continuation_parameter_index
    z = zero(T)
    xd = x.data
    if !seq.is_poly_ops
        p_or_t_taylor = (p isa TaylorVector{2} || !isnothing(t))
        if K == 1 || !incremental || I.dirty_high[]
            if I.dirty_high[]
                @inbounds for j in axes(tape, 2)
                    tape[2, j] = z; tape[3, j] = z; tape[4, j] = z; tape[5, j] = z
                end
                I.dirty_high[] = false
            end
            @inbounds for (i, j) in enumerate(vars)
                for k in 1:K
                    tape[k, j] = xd[k, i]
                end
                tape[K + 1, j] = z
            end
            if p isa TaylorVector{2}
                pd = p.data
                @inbounds for (i, j) in enumerate(seq.parameters_range)
                    tape[1, j] = pd[1, i]; tape[2, j] = pd[2, i]
                    K >= 2 && (tape[3, j] = z)
                    K >= 3 && (tape[4, j] = z)
                end
            elseif !isnothing(p)
                @inbounds for (i, j) in enumerate(seq.parameters_range)
                    tape[1, j] = p[i]; tape[2, j] = z
                    K >= 2 && (tape[3, j] = z)
                    K >= 3 && (tape[4, j] = z)
                end
            end
            if !isnothing(ti) && !isnothing(t)
                @inbounds begin
                    tape[1, ti] = t[1]; tape[2, ti] = t[2]
                    K >= 2 && (tape[3, ti] = z)
                    K >= 3 && (tape[4, ti] = z)
                end
            end
            @cold _exec_taylor_tape_full!(I, Val(K), false, p_or_t_taylor)
        else
            @inbounds for (i, j) in enumerate(vars)
                tape[K, j] = xd[K, i]; tape[K + 1, j] = z
            end
            @inbounds for j in seq.parameters_range
                tape[K + 1, j] = z
            end
            !isnothing(ti) && (@inbounds tape[K + 1, ti] = z)
            @cold _exec_taylor_tape_full!(I, Val(K), true, p_or_t_taylor)
        end
        return nothing
    end
    if K == 1 || !incremental || I.dirty_high[]
        I.slope_tag[] = (UInt(0), 0)
        if I.dirty_high[]
            @inbounds for j in axes(tape, 2)
                tape[2, j] = z; tape[3, j] = z; tape[4, j] = z; tape[5, j] = z
            end
            I.dirty_high[] = false
        end
        @inbounds for (i, j) in enumerate(vars)
            tape[1, j] = xd[1, i]; tape[2, j] = z
        end
        if p isa TaylorVector{2}
            pd = p.data
            @inbounds for (i, j) in enumerate(seq.parameters_range)
                tape[1, j] = pd[1, i]; tape[2, j] = pd[2, i]
            end
        elseif !isnothing(p)
            @inbounds for (i, j) in enumerate(seq.parameters_range)
                tape[1, j] = p[i]; tape[2, j] = z
            end
        end
        if !isnothing(ti) && !isnothing(t)
            @inbounds begin
                tape[1, ti] = t[1]; tape[2, ti] = t[2]
            end
        end
        execute_scalar_k1_poly!(tape, I.lin_k1_scalar)
        execute_linear_k1!(tape, I.lin_k1_mixed, I.lin_runs[1])
        if K >= 2
            @inbounds for (i, j) in enumerate(vars)
                tape[2, j] = xd[2, i]; tape[3, j] = z
            end
            execute_linear_k2!(tape, I.lin_k2, I.lin_runs[2])
        end
        if K >= 3
            @inbounds for (i, j) in enumerate(vars)
                tape[3, j] = xd[3, i]; tape[4, j] = z
            end
            execute_linear_k3!(tape, I.lin_k3, I.lin_runs[3])
        end
    elseif K == 2
        @inbounds for (i, j) in enumerate(vars)
            tape[2, j] = xd[2, i]; tape[3, j] = z
        end
        execute_linear_k2!(tape, I.lin_k2, I.lin_runs[2])
    else # K == 3
        @inbounds for (i, j) in enumerate(vars)
            tape[3, j] = xd[3, i]; tape[4, j] = z
        end
        execute_linear_k3!(tape, I.lin_k3, I.lin_runs[3])
    end
    return nothing
end

# Fast batch linear predictor entry point: operates on the compacted 4-row tape
# (variables in `1:nv`), reads `p0` directly from `W.p8`, and keeps uniform chord
# slopes + constants in the tiny L1d-resident `I.pred_scalars::Vector{ComplexF64}`.
function execute_linear_predictor_fast!(
        u::AbstractVector{T},
        ::Val{K},
        I::TaylorTape{T},
        x::TaylorVector{K, T},
        p0::Vector{T},
        p_slope_sc::Vector{ComplexF64},
        slope_tag::Tuple{UInt, Int},
        incremental::Bool,
        p0_off::Int = 0,
    ) where {T <: _BatchScalar, K}
    seq = I.sequence
    tape = I.tape
    nv = length(seq.variables_range)
    z = zero(T)
    xd = x.data
    r1, r2, r3 = I.lin_runs
    ds, da = I.lin_dot_specs, I.lin_dot_args
    sc = I.pred_scalars
    nc = length(seq.constants_range)
    if K == 1 || !incremental || I.dirty_high[]
        if I.dirty_high[]
            nrows = size(tape, 1)
            @inbounds for j in axes(tape, 2)
                tape[2, j] = z; tape[3, j] = z; tape[4, j] = z
                nrows >= 5 && (tape[5, j] = z)
            end
            I.dirty_high[] = false
            I.slope_tag[] = (UInt(0), 0)
        end
        @inbounds for i in 1:nv
            tape[1, i] = xd[1, i]; tape[2, i] = z
        end
        live_p = I.pred_live_params
        if I.slope_tag[] == slope_tag
            @inbounds for (pi, col) in live_p
                tape[1, Int(col)] = p0[p0_off + Int(pi)]
            end
        else
            np = length(seq.parameters_range)
            @inbounds for i in 1:np
                sc[nc + i] = p_slope_sc[i]
            end
            @inbounds for (pi, col) in live_p
                c = Int(col)
                pidx = Int(pi)
                tape[1, c] = p0[p0_off + pidx]
                tape[2, c] = T(p_slope_sc[pidx])
            end
            I.slope_tag[] = slope_tag
        end
        !isempty(I.lin_k1s_runs) && execute_k1_scalar_4!(
            tape, I.lin_k1s_fast, I.lin_k1s_runs,
            p0, p0_off, sc, ds, da, I.lin_k1_zero_cols
        )
        execute_linear_k1_4!(tape, I.lin_k1_mixed, r1, p0, p0_off, sc, ds, da, nc)
        if K >= 2
            @inbounds for i in 1:nv
                tape[2, i] = xd[2, i]; tape[3, i] = z
            end
            execute_linear_k2_4!(tape, I.lin_k2, r2, p0, p0_off, sc, ds, da, nc)
        end
        if K >= 3
            @inbounds for i in 1:nv
                tape[3, i] = xd[3, i]; tape[4, i] = z
            end
            execute_linear_k3_4!(tape, I.lin_k3, r3, p0, p0_off, sc, ds, da, nc)
        end
    elseif K == 2
        @inbounds for i in 1:nv
            tape[2, i] = xd[2, i]; tape[3, i] = z
        end
        execute_linear_k2_4!(tape, I.lin_k2, r2, p0, p0_off, sc, ds, da, nc)
    else # K == 3
        @inbounds for i in 1:nv
            tape[3, i] = xd[3, i]; tape[4, i] = z
        end
        execute_linear_k3_4!(tape, I.lin_k3, r3, p0, p0_off, sc, ds, da, nc)
    end
    outputs = I.outputs
    @inbounds for i in eachindex(outputs)
        o = outputs[i]
        u[i] = o == 0 ? z : tape[K + 1, o]
    end
    return u
end

const _EMPTY_CV2 = ComplexVec2[]
const _EMPTY_CV4 = ComplexVec4[]
const _EMPTY_CV8 = ComplexVec8[]
@inline _empty_batch_vec(::Type{ComplexVec2}) = _EMPTY_CV2
@inline _empty_batch_vec(::Type{ComplexVec4}) = _EMPTY_CV4
@inline _empty_batch_vec(::Type{ComplexVec8}) = _EMPTY_CV8

# Zero-parameter batch linear predictor entry point for `AbstractLinearBlendHomotopy`
# (`TotalDegreeHomotopy`, `MultiHomogeneousHomotopy`, `CoefficientHomotopy`): routes
# `ComplexVec` `F(x)` Taylor passes through the compacted 4-row stride-4 kernels.
function execute_linear_predictor_fast!(
        u::Union{Vector{T}, TaylorVector{4, T}},
        ::Val{K},
        I::TaylorTape{T},
        x::TaylorVector{K, T},
        incremental::Bool,
    ) where {T <: _BatchScalar, K}
    seq = I.sequence
    _check_taylor_bounds(u, seq, x, nothing)
    tape = I.tape
    nv = length(seq.variables_range)
    z = zero(T)
    xd = x.data
    r1, r2, r3 = I.lin_runs
    ds, da = I.lin_dot_specs, I.lin_dot_args
    sc = I.pred_scalars
    nc = length(seq.constants_range)
    p0 = _empty_batch_vec(T)
    if K == 1 || !incremental || I.dirty_high[]
        if I.dirty_high[]
            nrows = size(tape, 1)
            @inbounds for j in axes(tape, 2)
                tape[2, j] = z; tape[3, j] = z; tape[4, j] = z
                nrows >= 5 && (tape[5, j] = z)
            end
            I.dirty_high[] = false
        end
        @inbounds for i in 1:nv
            tape[1, i] = xd[1, i]; tape[2, i] = z
        end
        !isempty(I.lin_k1s_runs) && execute_k1_scalar_4!(
            tape, I.lin_k1s_fast, I.lin_k1s_runs,
            p0, 0, sc, ds, da, I.lin_k1_zero_cols
        )
        !isempty(r1) && execute_linear_k1_4!(tape, I.lin_k1_mixed, r1, p0, 0, sc, ds, da, nc)
        if K >= 2
            @inbounds for i in 1:nv
                tape[2, i] = xd[2, i]; tape[3, i] = z
            end
            !isempty(r2) && execute_linear_k2_4!(tape, I.lin_k2, r2, p0, 0, sc, ds, da, nc)
        end
        if K >= 3
            @inbounds for i in 1:nv
                tape[3, i] = xd[3, i]; tape[4, i] = z
            end
            !isempty(r3) && execute_linear_k3_4!(tape, I.lin_k3, r3, p0, 0, sc, ds, da, nc)
        end
    elseif K == 2
        @inbounds for i in 1:nv
            tape[2, i] = xd[2, i]; tape[3, i] = z
        end
        !isempty(r2) && execute_linear_k2_4!(tape, I.lin_k2, r2, p0, 0, sc, ds, da, nc)
    else # K == 3
        @inbounds for i in 1:nv
            tape[3, i] = xd[3, i]; tape[4, i] = z
        end
        !isempty(r3) && execute_linear_k3_4!(tape, I.lin_k3, r3, p0, 0, sc, ds, da, nc)
    end
    outputs = I.outputs
    if u isa TaylorVector{4, T}
        ud = u.data
        @inbounds for i in eachindex(outputs)
            o = outputs[i]
            if o == 0
                for r in 1:(K + 1)
                    ud[r, i] = z
                end
            else
                for r in 1:(K + 1)
                    ud[r, i] = tape[r, o]
                end
            end
        end
    else
        @inbounds for i in eachindex(outputs)
            o = outputs[i]
            u[i] = o == 0 ? z : tape[K + 1, o]
        end
    end
    return u
end

@noinline function _check_taylor_dims(nu::Int, nx::Int, np::Int, seq::InstructionSequence)
    nv = length(seq.variables_range)
    nv > 0 && nx < nv && throw(BoundsError("variables", 1:nv))
    if np < 0
        isempty(seq.parameters_range) || throw(ArgumentError("System/Homotopy requires parameters"))
    else
        npr = length(seq.parameters_range)
        npr > 0 && np < npr && throw(BoundsError("parameters", 1:npr))
    end
    seq.output_dim > 0 && nu < seq.output_dim && throw(BoundsError("output", 1:seq.output_dim))
    return nothing
end
@inline function _check_taylor_bounds(u, seq::InstructionSequence, x, p)
    return _check_taylor_dims(length(u), length(x), isnothing(p) ? -1 : length(p), seq)
end

"""
    execute_taylor!(u, ::Val{K}, I::TaylorTape, x, t, p; incremental = false,
                    assign_highest_order_only = u isa Vector)

Compute the Taylor series of order `K` of the outputs at `x` (coefficients of `x` beyond
those given are zero), continuation parameter `t` (`nothing` or a tuple) and parameters
`p`. With `incremental = true`, the previous call must have been order `K-1` at the same
base point with the same coefficients 0:K-2 of `x`, `t` and `p`; only coefficients `K-1`
and `K` of `x` are read.
"""
@noinline function _execute_taylor_simd_high!(
        ::Val{K},
        I::TaylorTape{T},
        xd::Matrix{T},
        t::Union{Nothing, Tuple{T, T}},
        p::Union{Nothing, TaylorVector{2, T}, AbstractVector{T}},
    ) where {K, T <: ComplexVec}
    seq = I.sequence
    tape = I.tape
    z = zero(T)
    I.dirty_high[] = true
    p_or_t_taylor = (p isa TaylorVector{2, T} || !isnothing(t))
    scalar_end = p_or_t_taylor ?
        last(seq.constants_range) : last(seq.parameters_range)
    ti = seq.continuation_parameter_index
    @inbounds for k in 0:K
        for (i, j) in enumerate(seq.variables_range)
            tape[k + 1, j] = k < size(xd, 1) ? xd[k + 1, i] : z
        end
        if !isnothing(p)
            for (i, j) in enumerate(seq.parameters_range)
                tape[k + 1, j] = p isa TaylorVector{2, T} ? (k <= 1 ? p.data[k + 1, i] : z) : (k == 0 ? p[i] : z)
            end
        end
        if !isnothing(ti) && !isnothing(t)
            tape[k + 1, ti] = k == 0 ? t[1] : (k == 1 ? t[2] : z)
        end
    end
    if seq.is_poly_ops
        execute_taylor_tape_poly!(tape, I.instructions, Val(K), 0, scalar_end)
    else
        @cold _exec_taylor_tape_full!(I, Val(K), false, p_or_t_taylor)
    end
    return nothing
end

# Dedicated SIMD linear-parameter / linear-t fast path for `ComplexVec`: avoids compiling
# the 6 generic `execute_taylor_tape!` specializations (never reached by the batch tracker).
function execute_taylor!(
        u::Union{Vector{T}, TaylorVector{4, T}},
        ::Val{K},
        I::TaylorTape{T},
        x::TaylorVector{K, T},
        t::Union{Nothing, Tuple{T, T}},
        p::Union{Nothing, TaylorVector{2, T}, AbstractVector{T}},
        incremental::Bool,
        assign_highest_order_only::Bool,
    ) where {K, T <: ComplexVec}
    seq = I.sequence
    tape = I.tape
    _check_taylor_bounds(u, seq, x, p)
    z = zero(T)
    if K > 3
        @cold _execute_taylor_simd_high!(Val(K), I, x.data, t, p)
    else
        _run_linear_taylor!(Val(K), I, x, t, p, incremental)
    end
    if u isa TaylorVector{4, T}
        ud = u.data
        if assign_highest_order_only
            @inbounds for (i, j) in enumerate(I.outputs)
                ud[K + 1, i] = j == 0 ? z : tape[K + 1, j]
            end
        else
            @inbounds for (i, j) in enumerate(I.outputs)
                for r in 1:(K + 1)
                    ud[r, i] = j == 0 ? z : tape[r, j]
                end
            end
        end
    else
        @inbounds for (i, j) in enumerate(I.outputs)
            u[i] = j == 0 ? z : tape[K + 1, j]
        end
    end
    return u
end

@noinline function _execute_taylor_general!(
        ::Val{K},
        I::TaylorTape{T},
        x::AbstractArray,
        t,
        p,
        incremental::Bool,
    ) where {K, T}
    seq = I.sequence
    tape = I.tape
    vars = seq.variables_range
    ti = seq.continuation_parameter_index
    I.dirty_high[] = true
    p_is_taylor = !(isnothing(p) || p isa AbstractVector{<:Number} || p isa AbstractVector{<:ComplexVec})
    t_is_taylor = !(isnothing(t) || t isa Number || t isa ComplexVec)
    p_or_t_taylor = p_is_taylor || t_is_taylor
    scalar_end = p_or_t_taylor ? last(seq.constants_range) : last(seq.parameters_range)
    if incremental && K > 1
        @inbounds for (i, j) in enumerate(vars)
            tape[K, j] = taylor_coefficient(x[i], K - 1)
            tape[K + 1, j] = taylor_coefficient(x[i], K)
        end
        if p_is_taylor
            @inbounds for (i, j) in enumerate(seq.parameters_range)
                tape[K + 1, j] = taylor_coefficient(p[i], K)
            end
        elseif !isnothing(p)
            @inbounds for j in seq.parameters_range
                tape[K + 1, j] = zero(T)
            end
        end
        if !isnothing(ti)
            @inbounds tape[K + 1, ti] = t_is_taylor ? taylor_coefficient(t, K) :
                !isnothing(t) ? zero(T) : tape[K + 1, ti]
        end
        if seq.is_poly_ops && K <= 3 && T <: _FastPolynomialScalar
            _execute_taylor_pair!(tape, I.instructions, Val(K), scalar_end, false)
        elseif seq.is_poly_ops
            execute_taylor_tape_poly!(tape, I.instructions, Val(K), K - 1, scalar_end)
        else
            @cold _exec_taylor_tape_full!(I, Val(K), true, p_or_t_taylor)
        end
    else
        @inbounds for k in 0:K
            for (i, j) in enumerate(vars)
                tape[k + 1, j] = taylor_coefficient(x[i], k)
            end
            if !isnothing(p)
                for (i, j) in enumerate(seq.parameters_range)
                    tape[k + 1, j] = taylor_coefficient(p[i], k)
                end
            end
            if !isnothing(t) && !isnothing(ti)
                tape[k + 1, ti] = taylor_coefficient(t, k)
            end
        end
        if seq.is_poly_ops && K == 1 && T <: _FastPolynomialScalar
            _execute_taylor_pair!(tape, I.instructions, Val(K), scalar_end, false)
        elseif seq.is_poly_ops
            execute_taylor_tape_poly!(tape, I.instructions, Val(K), 0, scalar_end)
        else
            @cold _exec_taylor_tape_full!(I, Val(K), false, p_or_t_taylor)
        end
    end
    return nothing
end

function execute_taylor!(
        u::AbstractArray,
        ::Val{K},
        I::TaylorTape{T},
        x::AbstractArray,
        t,
        p,
        incremental::Bool,
        assign_highest_order_only::Bool,
    ) where {K, T}
    1 ≤ K ≤ TAYLOR_MAX_ORDER || throw(ArgumentError("Taylor order must be in 1:$TAYLOR_MAX_ORDER"))
    _check_taylor_bounds(u, I.sequence, x, p)
    t_lin_type = isnothing(t) || (t isa Tuple{Any, Any})
    p_lin_type = (p isa TaylorVector{2}) || isnothing(p) || (p isa AbstractVector{<:Number})
    if T === ComplexF64 && t_lin_type && p_lin_type &&
            (x isa TaylorVector{K}) && (1 ≤ K ≤ 3)
        _run_linear_taylor!(Val(K), I, x, t, p, incremental)
    else
        _execute_taylor_general!(Val(K), I, x, t, p, incremental)
    end
    tape = I.tape
    @inbounds for (i, j) in enumerate(I.outputs)
        if assign_highest_order_only
            u[i] = j == 0 ? zero(T) : tape[K + 1, j]
        else
            u[i] = TruncatedTaylorSeries(ntuple(k -> j == 0 ? zero(T) : tape[k, j], Val(K + 1)))
        end
    end
    return u
end

@inline function execute_taylor!(
        u::AbstractArray,
        V::Val{K},
        I::TaylorTape,
        x::AbstractArray,
        t,
        p;
        incremental::Bool = false,
        assign_highest_order_only::Bool = u isa Vector,
    ) where {K}
    return execute_taylor!(u, V, I, x, t, p, incremental, assign_highest_order_only)
end
