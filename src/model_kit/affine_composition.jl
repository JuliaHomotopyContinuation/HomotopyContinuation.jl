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
        IntermediateRepresentation(ir.statements, ir.assignments, length(exprs), nothing)
    end
end

function _extend_rows(base, rows)
    ir = IntermediateRepresentation(copy(base.statements), Tuple{Int, IRStatementArg}[], rows, nothing)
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
    shift(x) = x isa IRStatementRef ? IRStatementRef(x.i + length(base)) : x
    for st in tail
        push!(ir.statements, IRStatement(st.op, shift(st.target), map(shift, st.args)))
    end
    for (i, ref) in tail.assignments
        _assign_ir_output!(ir, i * rows, shift(ref))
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
        ir = IntermediateRepresentation(copy(base.statements), Tuple{Int, IRStatementArg}[], rows, nothing)
        nz = [findall(!iszero, col) for col in eachcol(R)]
        cols = jacobian ? length(x) + 1 : 1
        values = Matrix{IRStatementArg}(nothing, k, cols)
        for (i, ref) in base.assignments
            col, row = divrem(i - 1, m)
            for h in nz[row + 1]
                a = R[h, row + 1]
                values[h, col + 1] = muladd!(ir, a, ref, values[h, col + 1])
            end
        end
        for j in 1:cols, i in 1:k
            v = values[i, j]
            isnothing(v) || _assign_ir_output!(ir, (j - 1) * rows + i, v)
        end
    end
    for i in eachindex(b)
        v = neg!(ir, b[i])
        for j in eachindex(x)
            v = muladd!(ir, A[i, j], x[j], v)
            jacobian && !_ir_is_zero(A[i, j]) && _assign_ir_output!(ir, j * rows + k + i, A[i, j])
        end
        isnothing(v) || _assign_ir_output!(ir, k + i, v)
    end
    return ir
end

function _affine_evaluator(G::System, F::System, A, b, R = nothing)
    f, J = _row_programs(F)
    x = Symbol.(G.variables)
    return _program_evaluator(G, (_affine_rows(f, x, A, b, R, false), _affine_rows(J, x, A, b, R, true)))
end
