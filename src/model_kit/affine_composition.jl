# A witness sweep uses the same equations with different slices and projections.
# Keep the programs before tape allocation. Only the output map and the last
# rows change. The lowering pass assigns fresh storage to each worker.
function _row_programs(F::System)
    return solver_cache!(F, :row_programs) do
        G = exact_system(F)
        _row_programs(G.expressions, G.variables, G.defs)
    end::Tuple{IntermediateRepresentation, IntermediateRepresentation}
end

function _row_programs(exprs, vars, defs)
    f = _best_ir(exprs, vars; defs, optimize_products = true)
    J = _colored_jacobian_ir(exprs, vars; defs, primal_ir = f)
    # Discard the construction dictionaries. Callers never mutate these programs.
    return map((f, J)) do ir
        IntermediateRepresentation(ir.statements, ir.assignments, length(exprs), _IRVN(), false)
    end
end

function _extend_rows(base, rows)
    ir = IntermediateRepresentation(copy(base.statements), Tuple{Int, IRArg}[], rows, _IRVN(), false)
    for (i, ref) in base.assignments
        col, row = divrem(i - 1, base.output_dim)
        _assign_ir_output!(ir, col * rows + row + 1, ref)
    end
    return ir
end

# Regeneration adds a single equation and possibly an extra variable. The
# existing equations have zero derivative in that variable. Only the new
# equation needs differentiation. Its statement references are local to it.
function _append_row(base, tail)
    rows = base.output_dim + 1
    ir = _extend_rows(base, rows)
    offset = length(base)
    offset32 = Int32(offset)
    shift_arg(x::IRArg) = x.kind === IR_REF ? _ir_ref(x.ref + offset32) : x
    for st in tail
        push!(
            ir.statements,
            IRStatement(st.op, IRStatementRef(st.target.i + offset), map(shift_arg, st.args))
        )
    end
    for (i, ref) in tail.assignments
        _assign_ir_output!(ir, i * rows, shift_arg(ref))
    end
    return ir
end

function _program_evaluator(G::System, programs)
    vars, params = Symbol.(G.variables), Symbol.(G.parameters)
    tapes = map(programs) do ir
        interpreter(Vector{ComplexF64}, ir; variables = vars, parameters = params)
    end
    return InterpretedSystem(G, TapeCache(tapes...))
end

function _appended_evaluator(G::System, F::System)
    tail = _row_programs(G.expressions[end:end], G.variables, G.defs)
    return _program_evaluator(G, map(_append_row, _row_programs(F), tail))
end

# The joint program stores [F; vec(J)]. Extend each column by the
# corresponding column of A. For a projection R use [R*F; A*x-b].
function _affine_rows(base::IntermediateRepresentation, x, A, b, R, jacobian)
    m = base.output_dim
    k = isnothing(R) ? m : size(R, 1)
    rows = k + length(b)
    if isnothing(R)
        ir = _extend_rows(base, rows)
    else
        ir = IntermediateRepresentation(copy(base.statements), Tuple{Int, IRArg}[], rows, _IRVN(), false)
        nz = [findall(!iszero, col) for col in eachcol(R)]
        cols = jacobian ? length(x) + 1 : 1
        values = fill(IR_EMPTY, k, cols)
        for (i, ref) in base.assignments
            col, row = divrem(i - 1, m)
            for h in nz[row + 1]
                a = _as_ir_arg(R[h, row + 1])
                values[h, col + 1] = muladd!(ir, a, ref, values[h, col + 1])
            end
        end
        for j in 1:cols, i in 1:k
            v = values[i, j]
            _ir_is_none(v) || _assign_ir_output!(ir, (j - 1) * rows + i, v)
        end
    end
    for i in eachindex(b)
        v = neg!(ir, _as_ir_arg(b[i]))
        for j in eachindex(x)
            aij = _as_ir_arg(A[i, j])
            v = muladd!(ir, aij, _ir_sym(x[j]), v)
            jacobian && !_ir_is_zero(aij) && _assign_ir_output!(ir, j * rows + k + i, aij)
        end
        _ir_is_none(v) || _assign_ir_output!(ir, k + i, v)
    end
    return ir
end

function _affine_evaluator(G::System, F::System, A, b, R = nothing)
    f, J = _row_programs(F)
    x = Symbol.(G.variables)
    return _program_evaluator(G, (_affine_rows(f, x, A, b, R, false), _affine_rows(J, x, A, b, R, true)))
end
