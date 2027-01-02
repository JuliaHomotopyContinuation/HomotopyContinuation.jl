# Static SLP analysis (read-only metadata for TaylorTape specialization).
# Structural system analysis (`SystemAnalysis`, `analyze_system`) lives in `system.jl`.

"""
    TapeAnalysis

A data structure for the dependencies and degrees of the intermediate results of a `TaylorTape` or an
`InstructionSequence`. The intermediate result with index `c` has the following properties:

* `dep_x[c]`, `dep_p[c]`, `dep_t[c]`: whether it depends on the variables, the parameters or the continuation
  parameter `t`.
* `x_deg[c]`: its degree in the variables, or `-1` if it is not a polynomial in the variables.
* `p_deg_linear[c]`: its degree in the parameters, or `-1` if it is not a polynomial in the parameters.

The numbers `const_ops`, `x_only_ops`, `p_only_ops` and `mixed_ops` count the instructions which depend neither on
variables nor on parameters, only on variables, only on parameters, or on both.
"""
struct TapeAnalysis
    dep_x::BitVector
    dep_p::BitVector
    dep_t::BitVector
    x_deg::Vector{Int}
    p_deg_linear::Vector{Int}
    const_ops::Int
    x_only_ops::Int
    p_only_ops::Int
    mixed_ops::Int
end

function Base.show(io::IO, A::TapeAnalysis)
    return print(
        io, "TapeAnalysis of ", _count_noun(length(A.dep_x), "column"),
        " (constant operations: ", A.const_ops, ", variables only: ", A.x_only_ops,
        ", parameters only: ", A.p_only_ops, ", mixed: ", A.mixed_ops, ")"
    )
end

function _op_degree(op::OpType, ds::NTuple{4, Int}, pow_exp::Int32)
    if op === OP_IDENTITY || op === OP_NEG
        return ds[1]
    elseif op === OP_ADD || op === OP_SUB
        return _deg_add(ds[1], ds[2])
    elseif op === OP_ADD3
        return _deg_add(_deg_add(ds[1], ds[2]), ds[3])
    elseif op === OP_ADD4
        return _deg_add(_deg_add(ds[1], ds[2]), _deg_add(ds[3], ds[4]))
    elseif op === OP_MUL
        return _deg_mul(ds[1], ds[2])
    elseif op === OP_MUL3
        return _deg_mul(_deg_mul(ds[1], ds[2]), ds[3])
    elseif op === OP_MUL4
        return _deg_mul(_deg_mul(ds[1], ds[2]), _deg_mul(ds[3], ds[4]))
    elseif op === OP_SQR
        return _deg_pow(ds[1], 2)
    elseif op === OP_CB
        return _deg_pow(ds[1], 3)
    elseif op === OP_POW_INT
        return _deg_pow(ds[1], Int64(pow_exp))
    elseif op === OP_MULADD || op === OP_MULSUB || op === OP_SUBMUL
        return _deg_add(_deg_mul(ds[1], ds[2]), ds[3])
    elseif op === OP_MULMULADD || op === OP_MULMULSUB
        return _deg_add(_deg_mul(ds[1], ds[2]), _deg_mul(ds[3], ds[4]))
    elseif op === OP_DIV
        return ds[2] == 0 ? ds[1] : -1
    elseif op === OP_INV || op === OP_INVSQR
        return ds[1] == 0 ? 0 : -1
    else
        for k in 1:arity(op)
            ds[k] != 0 && return -1
        end
        return 0
    end
end

function _analyze_ssa(seq::InstructionSequence, instructions::Vector{Instruction}, ncols::Int)
    dep_x, dep_p, dep_t = falses(ncols), falses(ncols), falses(ncols)
    x_deg, p_deg = zeros(Int, ncols), zeros(Int, ncols)

    for j in seq.parameters_range
        dep_p[j] = true; p_deg[j] = 1
    end
    isnothing(seq.continuation_parameter_index) || (dep_t[seq.continuation_parameter_index] = true)
    for j in seq.variables_range
        dep_x[j] = true; x_deg[j] = 1
    end

    const_ops = x_only_ops = p_only_ops = mixed_ops = 0
    for instr in instructions
        op = instr.op
        op === OP_STOP && break
        o = Int(instr.output)
        na = arity(op)
        dx = dp = dt = false
        xd = ntuple(Val(4)) do k
            (k > na || should_use_index_not_reference(op, k)) ? 0 : x_deg[Int(instr.input[k])]
        end
        pd = ntuple(Val(4)) do k
            (k > na || should_use_index_not_reference(op, k)) ? 0 : p_deg[Int(instr.input[k])]
        end
        for k in 1:na
            should_use_index_not_reference(op, k) && continue
            a = Int(instr.input[k])
            dx |= dep_x[a]; dp |= dep_p[a]; dt |= dep_t[a]
        end
        dep_x[o] = dx; dep_p[o] = dp; dep_t[o] = dt
        x_deg[o] = _op_degree(op, xd, instr.input[2])
        p_deg[o] = _op_degree(op, pd, instr.input[2])

        if dx && dp
            mixed_ops += 1
        elseif dx
            x_only_ops += 1
        elseif dp
            p_only_ops += 1
        else
            const_ops += 1
        end
    end
    return TapeAnalysis(dep_x, dep_p, dep_t, x_deg, p_deg, const_ops, x_only_ops, p_only_ops, mixed_ops)
end

"""
    analyze_taylor_tape(T::TaylorTape)

Compute the dependencies and degrees of all intermediate results of `T`. Returns a `TapeAnalysis`.
"""
analyze_taylor_tape(T::TaylorTape) = _analyze_ssa(T.sequence, T.instructions, size(T.tape, 2))

"""
    analyze_sequence(seq::InstructionSequence)

Compute the dependencies and degrees of all intermediate results of `seq`. Returns a `TapeAnalysis`.
"""
function analyze_sequence(seq::InstructionSequence)
    instructions, _, n = _to_ssa_instructions(seq)
    return _analyze_ssa(seq, instructions, Int(n))
end

# Bound the number of expanded polynomial terms of `sys` up to `cap + 1` without expanding.
function estimate_expanded_terms(sys::System, cap::Int)
    eqs = isempty(definitions(sys)) ? expressions(sys) : inline_defs(sys)
    memo = Dict{Int32, Int}()
    function est(id::Int32)::Int
        haskey(memo, id) && return memo[id]
        nd = _node(id)
        val = if nd.kind === NK_VAR || nd.kind === NK_NUM || nd.kind === NK_CONST
            1
        elseif nd.kind === NK_ADD
            s = lit_iszero(nd.num) ? 0 : 1
            for (tid, _) in nd.add_terms
                s += est(tid)
                s > cap && (s = cap + 1; break)
            end
            max(1, s)
        elseif nd.kind === NK_MUL
            p = 1
            for (bid, bexp) in nd.mul_factors
                eb = est(bid)
                e = Int(bexp)
                t = if e <= 0 || eb <= 1
                    1
                elseif e == 1
                    eb
                else
                    b = Int128(1)
                    k = min(e, eb - 1)
                    for r in 1:k
                        b = div(b * (eb + e - r), r)
                        if b > cap
                            b = Int128(cap + 1)
                            break
                        end
                    end
                    Int(b)
                end
                p = min(cap + 1, Int(min(Int128(cap + 1), Int128(p) * Int128(t))))
                p > cap && break
            end
            p
        else
            cap + 1
        end
        memo[id] = val
        return val
    end
    tot = 0
    for e in eqs
        tot += est(e.id)
        tot > cap && return cap + 1
    end
    return tot
end
