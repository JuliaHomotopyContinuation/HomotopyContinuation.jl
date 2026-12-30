# Exact structural multivariate Horner factoring & IR selection before InstructionSequence lowering.

function horner_factor_expressions(exprs::Vector{Expression}, vars::AbstractVector{Variable})
    rows, _, changed = _horner_rows(exprs, vars, nothing)
    return (rows, changed)
end

# Equations and definitions can use the same subexpressions. Factor each
# node once, with the same preferred variables for the whole system.
function _horner_rows(exprs, vars, defs)
    prefer = Set{Int}(Int(v.expr_id) for v in vars)
    isnothing(defs) || foreach(d -> push!(prefer, Int(first(d).expr_id)), defs)
    memo = Dict{Int, Expression}()
    rows = Expression[_horner_dag!(memo, e.id, prefer) for e in exprs]
    hdefs = isnothing(defs) ? nothing : Pair{Variable, Expression}[
            lhs => _horner_dag!(memo, rhs.id, prefer) for (lhs, rhs) in defs
        ]
    return (rows, hdefs, rows != exprs || hdefs != defs)
end

function _best_ir_in_arena(
        exprs::Vector{Expression},
        vars::Vector{Variable};
        defs::Vector{Pair{Variable, Expression}} = Pair{Variable, Expression}[],
        output_dim::Integer = length(exprs),
        optimize_products::Bool = false,
    )
    ir_raw = intermediate_representation(exprs; output_dim, defs, optimize_products)
    hexprs, hdefs, changed = _horner_rows(exprs, vars, defs)
    changed || return ir_raw
    ir_h = intermediate_representation(hexprs; output_dim, defs = hdefs, optimize_products)
    return length(ir_h) < length(ir_raw) ? ir_h : ir_raw
end

function _best_ir(
        exprs::Vector{Expression},
        vars::Vector{Variable};
        defs::Vector{Pair{Variable, Expression}} = Pair{Variable, Expression}[],
        output_dim::Integer = length(exprs),
        optimize_products::Bool = false,
    )
    return _with_arena_ir() do
        _best_ir_in_arena(exprs, vars; defs, output_dim, optimize_products)
    end
end

const _COLORED_AD_MN_THRESHOLD = 600

# Symbolic gradients visit each row separately and form the partial products
# of each monomial. Bound both the output size and the work of that search.
# Keep colored AD alone for high degrees and non-polynomial expressions.
function _try_symbolic_jacobian(exprs, n)
    length(exprs) * n <= 8192 || return false
    work = 0
    has_products = false
    degrees = Dict{Int, Int}()
    for ex in exprs
        # Children have smaller IDs than parents. Only the cost is per row.
        for id in sort!(collect(_reachable_dag_ids((ex.id,))))
            nd = _node(id)
            d = 0
            if nd.kind === NK_VAR
                d = 1
            elseif nd.kind === NK_MUL
                k = length(nd.mul_factors)
                work += k * k
                has_products |= k >= 3
                for (child, power) in nd.mul_factors
                    0 < power <= 8 || return false
                    d += degrees[Int(child)] * power
                end
            elseif nd.kind === NK_ADD
                work += length(nd.add_terms)
                for (child, _) in nd.add_terms
                    d = max(d, degrees[Int(child)])
                end
            elseif nd.kind === NK_UNARY || nd.kind === NK_POW
                return false
            end
            d <= 8 && work <= 32768 || return false
            degrees[Int(id)] = d
        end
    end
    return has_products
end

function _best_jacobian_ir_in_arena(
        exprs::Vector{Expression},
        vars::Vector{Variable};
        defs::Vector{Pair{Variable, Expression}} = Pair{Variable, Expression}[],
        optimize::Bool = true,
    )
    odim, n = length(exprs), length(vars)
    large = odim * n > _COLORED_AD_MN_THRESHOLD
    if !isempty(defs) || (large && !_try_symbolic_jacobian(exprs, n))
        return _colored_jacobian_ir(exprs, vars; defs, mode = :auto, in_arena = true)
    end
    ir_best = _colored_jacobian_ir(exprs, vars; defs, mode = :auto, in_arena = true)
    @inline function _pick!(exs)
        cand = intermediate_representation(exs; output_dim = odim)
        return length(cand) < length(ir_best) && (ir_best = cand)
    end
    # The derivatives of the Horner form are often as short as the best program below.
    if !optimize
        hexprs, _ = horner_factor_expressions(exprs, vars)
        _pick!(vcat(hexprs, vec(differentiate(hexprs, vars))))
        return ir_best
    end
    J_raw = vec(differentiate(exprs, vars))
    _pick!(vcat(exprs, J_raw))
    # Factoring thousands of derivatives and differentiating a second
    # time can cost more than building the original program.
    odim * n > 2048 && return ir_best
    hexprs, f_changed = horner_factor_expressions(exprs, vars)
    hJ_raw, jr_changed = horner_factor_expressions(J_raw, vars)
    (f_changed || jr_changed) && _pick!(vcat(hexprs, hJ_raw))
    if f_changed && !large
        J_h = vec(differentiate(hexprs, vars))
        _pick!(vcat(hexprs, J_h))
        hJ_h, jh_changed = horner_factor_expressions(J_h, vars)
        jh_changed && _pick!(vcat(hexprs, hJ_h))
    end
    return ir_best
end

function _best_jacobian_ir(
        exprs::Vector{Expression},
        vars::Vector{Variable};
        defs::Vector{Pair{Variable, Expression}} = Pair{Variable, Expression}[],
        optimize::Bool = true,
    )
    odim, n = length(exprs), length(vars)
    large = odim * n > _COLORED_AD_MN_THRESHOLD
    if !isempty(defs) || (large && !_try_symbolic_jacobian(exprs, n))
        return _colored_jacobian_ir(exprs, vars; defs, mode = :auto)
    end
    return _with_arena_ir() do
        _best_jacobian_ir_in_arena(exprs, vars; defs, optimize)
    end
end
