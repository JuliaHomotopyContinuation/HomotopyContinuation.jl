# Exact structural multivariate Horner factoring & IR selection before InstructionSequence lowering.

function horner_factor_expressions(exprs::Vector{Expression}, vars::AbstractVector{Variable})
    out = Vector{Expression}(undef, length(exprs))
    changed = false
    # All rows have the same preferred variables. Reuse shared subexpressions
    # and avoid constructing a new preference set for every Jacobian entry.
    prefer = Set{Int32}(v.expr_id for v in vars)
    memo = Dict{Int32, Expression}()
    for i in eachindex(exprs)
        fe = _horner_dag!(memo, exprs[i].id, prefer)
        out[i] = fe
        changed |= (fe.id != exprs[i].id)
    end
    return (out, changed)
end

function _best_ir(
        exprs::Vector{Expression},
        vars::Vector{Variable};
        defs::Vector{Pair{Variable, Expression}} = Pair{Variable, Expression}[],
        output_dim::Integer = length(exprs),
        optimize_products::Bool = false,
    )
    return with_arena() do
        ir_raw = intermediate_representation(exprs; output_dim, defs, optimize_products)
        pref = isempty(defs) ? vars : vcat(vars, Variable[first(d) for d in defs])
        hexprs, changed = horner_factor_expressions(exprs, pref)
        hdefs = defs
        if !isempty(defs)
            hd = Vector{Pair{Variable, Expression}}(undef, length(defs))
            for (i, (lhs, rhs)) in enumerate(defs)
                hr = horner(rhs, pref)
                hd[i] = lhs => hr
                changed |= (hr.id != rhs.id)
            end
            hdefs = hd
        end
        changed || return ir_raw
        ir_h = intermediate_representation(hexprs; output_dim, defs = hdefs, optimize_products)
        length(ir_h) < length(ir_raw) ? ir_h : ir_raw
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
    degrees = Dict{Int32, Int}()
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
                    d += degrees[child] * power
                end
            elseif nd.kind === NK_ADD
                work += length(nd.add_terms)
                for (child, _) in nd.add_terms
                    d = max(d, degrees[child])
                end
            elseif nd.kind === NK_UNARY || nd.kind === NK_POW
                return false
            end
            d <= 8 && work <= 32768 || return false
            degrees[id] = d
        end
    end
    return has_products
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
    return with_arena() do
        ir_best = _colored_jacobian_ir(exprs, vars; defs, mode = :auto)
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
        ir_best
    end
end
