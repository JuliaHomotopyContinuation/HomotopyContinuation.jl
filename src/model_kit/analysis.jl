# Static SLP analysis (read-only metadata for TaylorTape specialization).
# Structural system analysis (`SystemAnalysis`, `analyze_system`) lives in `system.jl`.

"""
    TapeAnalysis

Static per-SSA-column dependency and degree metadata for a `TaylorTape` (or SSA view of
an `InstructionSequence`):
- `dep_x[c]`, `dep_p[c]`, `dep_t[c]`: whether SSA column `c` depends on variables,
  parameters, or the continuation parameter `t`
- `x_deg[c]`: structural polynomial degree of column `c` in `x` (`-1` if non-polynomial)
- `p_deg_linear[c]`: structural polynomial degree of column `c` in linear parameters `p`
  (`-1` if non-polynomial in `p`)
- `const_ops`, `x_only_ops`, `p_only_ops`, `mixed_ops`: instruction counts by dependency class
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
    print(io, "TapeAnalysis of ", _count_noun(length(A.dep_x), "column"),
        " (constant operations: ", A.const_ops, ", variables only: ", A.x_only_ops,
        ", parameters only: ", A.p_only_ops, ", mixed: ", A.mixed_ops, ")")
end

function _op_degree(op::OpType, ds::NTuple{4,Int}, pow_exp::Int32)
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
        for k = 1:arity(op)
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
        for k = 1:na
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
    TapeAnalysis(dep_x, dep_p, dep_t, x_deg, p_deg, const_ops, x_only_ops, p_only_ops, mixed_ops)
end

"""
    analyze_taylor_tape(T::TaylorTape) -> TapeAnalysis

Analyze the SSA instruction graph of `T` for dependency classes and polynomial degrees.
"""
analyze_taylor_tape(T::TaylorTape) = _analyze_ssa(T.sequence, T.instructions, size(T.tape, 2))

"""
    analyze_sequence(seq::InstructionSequence) -> TapeAnalysis

Analyze `seq` in SSA form without allocating a numerical Taylor tape matrix.
"""
function analyze_sequence(seq::InstructionSequence)
    instructions, _, n = _to_ssa_instructions(seq)
    _analyze_ssa(seq, instructions, Int(n))
end
