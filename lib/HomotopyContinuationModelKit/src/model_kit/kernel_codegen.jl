module _KernelCodegen

Base.Experimental.@optlevel 0

using ..ModelKit:
    ModelKit,
    HOT_OPS,
    OP_ADD, OP_ADD3, OP_ADD4, OP_CB, OP_IDENTITY, OP_MUL, OP_MUL3, OP_MUL4,
    OP_MULADD, OP_MULMULADD, OP_MULMULSUB, OP_MULSUB, OP_NEG, OP_POW_INT,
    OP_SQR, OP_STOP, OP_SUB, OP_SUBMUL,
    OpType, TAYLOR_MAX_ORDER, WASM_BUILD,
    _CODE_C2, _CODE_C2A, _CODE_C3, _CODE_C4, _CODE_DOT, _CODE_DOT_C, _CODE_INV,
    _FUSED_OPS, _K1S_INV,
    _LIN_DOT, _LIN_DOT2, _LIN_DOT2_ACC, _LIN_DOT2_PPAIR, _LIN_DOT2_PPAIR_ACC,
    _LIN_INV, _LIN_INV_D1, _LIN_INV_D2, _LIN_PASS_SPECS,
    acb_op_call, arity, nested_ifs, op_call, ordered_ops, taylor_op_call

function _kernel_op_call_expr(op::OpType, arg_fn, a2_sym::Symbol)
    f = :(ModelKit.$(op_call(op)))
    return op === OP_POW_INT ? :($f($(arg_fn(1)), $a2_sym)) :
        :($f($([arg_fn(k) for k in 1:arity(op)]...)))
end

function build_exec_fused_expr()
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
    return quote
        @noinline function _exec_fused!(tape::Vector{T}, program::_FusedProgram) where {T <: _FastPolynomialScalar}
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
end

function build_rle_exprs()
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
    exprs = Expr[]
    for (fname, ops) in (
            (:execute_instructions_poly!, collect(HOT_OPS)),
            (:execute_instructions!, ordered_ops()),
        )
        push!(
            exprs,
            quote
                @noinline function $fname(tape, instructions::Vector{Instruction}, runs::Vector{OpRun})
                    @inbounds for r in 1:length(runs)
                        run = runs[r]
                        op = run.op
                        i1 = Int(run.start)
                        i2 = Int(run.stop)
                        $(nested_ifs(mk_rle_branches(ops)))
                    end
                    return tape
                end
                @noinline function $fname(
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
            end,
        )
    end
    return Expr(:block, exprs...)
end

function build_scalar_k1_exprs()
    arg_syms = (:a₁, :a₂, :a₃, :a₄)
    mk_branches(ops) = map(ops) do sop
        call = _kernel_op_call_expr(sop, k -> :(tape[1, $(arg_syms[k])]), :a₂)
        (
            :(op == $sop), quote
                tape[1, o] = $call; tape[2, o] = z
            end,
        )
    end
    exprs = Expr[]
    for (fname, ops) in (
            (:execute_scalar_k1_poly!, collect(HOT_OPS)),
            (:execute_scalar_k1!, ordered_ops()),
        )
        push!(
            exprs,
            quote
                @noinline function $fname(tape::Matrix{T}, instructions::Vector{Instruction}) where {T}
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
            end,
        )
    end
    return Expr(:block, exprs...)
end

function _emit_prod_tree(pairs::Vector{Tuple{Any, Any}})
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

function _emit_lin_comb_tree(p_pairs, q_pairs, c_expr, op::OpType)
    if op === OP_MUL
        return _emit_prod_tree(p_pairs)
    elseif op === OP_MULADD
        c_expr === nothing && return _emit_prod_tree(p_pairs)
        isempty(p_pairs) && return c_expr
        length(p_pairs) == 1 && return :(op_muladd($(p_pairs[1][1]), $(p_pairs[1][2]), $c_expr))
        return :(op_add($(_emit_prod_tree(p_pairs)), $c_expr))
    elseif op === OP_MULSUB
        c_expr === nothing && return _emit_prod_tree(p_pairs)
        isempty(p_pairs) && return :(op_neg($c_expr))
        length(p_pairs) == 1 && return :(op_mulsub($(p_pairs[1][1]), $(p_pairs[1][2]), $c_expr))
        return :(op_sub($(_emit_prod_tree(p_pairs)), $c_expr))
    elseif op === OP_SUBMUL
        c_expr === nothing && return isempty(p_pairs) ? nothing : :(op_neg($(_emit_prod_tree(p_pairs))))
        isempty(p_pairs) && return c_expr
        length(p_pairs) == 1 && return :(op_submul($(p_pairs[1][1]), $(p_pairs[1][2]), $c_expr))
        return :(op_sub($c_expr, $(_emit_prod_tree(p_pairs))))
    elseif op === OP_MULMULADD
        isempty(q_pairs) && return _emit_prod_tree(p_pairs)
        isempty(p_pairs) && return _emit_prod_tree(q_pairs)
        (length(p_pairs) == 1 && length(q_pairs) == 1) &&
            return :(op_mulmuladd($(p_pairs[1][1]), $(p_pairs[1][2]), $(q_pairs[1][1]), $(q_pairs[1][2])))
        return :(op_add($(_emit_prod_tree(p_pairs)), $(_emit_prod_tree(q_pairs))))
    else
        isempty(q_pairs) && return _emit_prod_tree(p_pairs)
        isempty(p_pairs) && return :(op_neg($(_emit_prod_tree(q_pairs))))
        (length(p_pairs) == 1 && length(q_pairs) == 1) &&
            return :(op_mulmulsub($(p_pairs[1][1]), $(p_pairs[1][2]), $(q_pairs[1][1]), $(q_pairs[1][2])))
        return :(op_sub($(_emit_prod_tree(p_pairs)), $(_emit_prod_tree(q_pairs))))
    end
end

function _emit_case(
        K::Int, op::OpType, bounds::Tuple, high_only::Bool, stride::Int,
        hoist_reads::Bool, allow_2lane::Bool = false, prune_zero::Bool = false
    )
    arg_syms = (:a₁, :a₂, :a₃, :a₄)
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
                return _emit_prod_tree(off)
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
            return _emit_lin_comb_tree(p_pairs, q_pairs, c_expr, op)
        end
    end

    e_lo = high_only ? nothing : row_rhs(K - 1)
    e_hi = row_rhs(K)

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

function _emit_run_loop(rhs)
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

function build_linear_and_pair_exprs()
    arg_syms = (:a₁, :a₂, :a₃, :a₄)
    exprs = Expr[]

    for (K, fname) in (
            (1, :execute_linear_k1!),
            (2, :execute_linear_k2!),
            (3, :execute_linear_k3!),
        )
        specs = _LIN_PASS_SPECS[K]
        @assert length(specs) < _LIN_INV_D2
        hot_branches = [
            (:(c == $(UInt8(i))), _emit_run_loop(_emit_case(K, op, b, false, TAYLOR_MAX_ORDER + 1, true)))
                for (i, (op, b)) in enumerate(specs)
        ]
        push!(
            exprs,
            quote
                @noinline function $fname(
                        tape::Matrix{T}, instructions::Vector{LinTaylorInstr},
                        runs::Vector{Tuple{Int32, UInt8}}
                    ) where {T}
                    size(tape, 1) == TAYLOR_MAX_ORDER + 1 || throw(DimensionMismatch("invalid Taylor tape stride"))
                    lo = 1
                    @inbounds for (stop, c) in runs
                        hi = Int(stop)
                        $(nested_ifs(hot_branches, :(@cold(_exec_lin_poly_fallback_run!(tape, instructions, lo, hi, Val($K)))::Nothing)))
                        lo = hi + 1
                    end
                    return tape
                end
            end,
        )
    end

    k1s_branches = Tuple{Expr, Expr}[]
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
        push!(k1s_branches, (:(c == $(UInt8(i))), _emit_run_loop(:(tape[1 + 4 * (o - 1)] = $call))))
    end
    push!(
        exprs,
        quote
            @noinline function execute_k1_scalar_4!(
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
        end,
    )

    for (K, fname) in (
            (1, :execute_linear_k1_4!),
            (2, :execute_linear_k2_4!),
            (3, :execute_linear_k3_4!),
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
            push!(hot_branches, (:(c == $(UInt8(i))), _emit_run_loop(_emit_case(K, op, b, false, 4, false, true, true))))
        end
        push!(
            exprs,
            quote
                @noinline function $fname(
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
                            $(nested_ifs(hot_branches, :(@cold(_exec_lin_poly_fallback_run!(tape, instructions, lo, hi, Val($K)))::Nothing)))
                            lo = hi + 1
                        end
                    end
                    return tape
                end
            end,
        )
    end

    return Expr(:block, exprs...)
end

const _FAST_TAYLOR_OPS = (OP_IDENTITY, OP_NEG, OP_ADD, OP_SUB, OP_MUL, OP_SQR)

function build_taylor_tape_exprs()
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
                    mk_call(f, op, n, 0, true),
                )
            end
            (
                :(op == $op), quote
                    r = $r; _store_taylor!(tape, o, r.val, L, V)
                end,
            )
        end
    end
    exprs = Expr[]
    for (fname, ops) in (
            (:execute_taylor_tape_poly!, collect(HOT_OPS)),
            (:execute_taylor_tape!, ordered_ops()),
        )
        sigs = fname === :execute_taylor_tape_poly! ?
            ((:(tape::Matrix{ComplexF64}), mk_branches(ops, true)), (:tape, mk_branches(ops, false))) :
            ((:tape, mk_branches(ops, false)),)
        for (sig, br) in sigs
            push!(
                exprs,
                quote
                    @noinline function $fname($sig, instructions, V::Val{K}, L::Int, scalar_end) where {K}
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
                end,
            )
        end
    end
    return Expr(:block, exprs...)
end

end # module _KernelCodegen
