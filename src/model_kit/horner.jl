# Exact structural multivariate Horner factoring & IR selection before InstructionSequence lowering.

function horner_factor_expressions(exprs::Vector{Expression}, vars::AbstractVector{Variable})
    out = Vector{Expression}(undef, length(exprs))
    changed = false
    for i in eachindex(exprs)
        fe = horner(exprs[i], vars)
        out[i] = fe
        changed |= (fe.id != exprs[i].id)
    end
    (out, changed)
end

function _best_ir(
    exprs::Vector{Expression},
    vars::Vector{Variable};
    defs::Vector{Pair{Variable,Expression}} = Pair{Variable,Expression}[],
    output_dim::Integer = length(exprs),
)
    with_arena() do
        ir_raw = intermediate_representation(exprs; output_dim, defs)
        pref = isempty(defs) ? vars : vcat(vars, Variable[first(d) for d in defs])
        hexprs, changed = horner_factor_expressions(exprs, pref)
        hdefs = defs
        if !isempty(defs)
            hd = Vector{Pair{Variable,Expression}}(undef, length(defs))
            for (i, (lhs, rhs)) in enumerate(defs)
                hr = horner(rhs, pref)
                hd[i] = lhs => hr
                changed |= (hr.id != rhs.id)
            end
            hdefs = hd
        end
        changed || return ir_raw
        ir_h = intermediate_representation(hexprs; output_dim, defs = hdefs)
        length(ir_h) < length(ir_raw) ? ir_h : ir_raw
    end
end

const _COLORED_AD_MN_THRESHOLD = 600

function _best_jacobian_ir(
    exprs::Vector{Expression},
    vars::Vector{Variable};
    defs::Vector{Pair{Variable,Expression}} = Pair{Variable,Expression}[],
)
    odim, n = length(exprs), length(vars)
    if !isempty(defs) || odim * n > _COLORED_AD_MN_THRESHOLD
        return _colored_jacobian_ir(exprs, vars; defs, mode = :auto)
    end
    with_arena() do
        ir_best = _colored_jacobian_ir(exprs, vars; defs, mode = :auto)
        @inline function _pick!(exs)
            cand = intermediate_representation(exs; output_dim = odim)
            length(cand) < length(ir_best) && (ir_best = cand)
        end
        J_raw = vec(differentiate(exprs, vars))
        _pick!(vcat(exprs, J_raw))
        hexprs, f_changed = horner_factor_expressions(exprs, vars)
        hJ_raw, jr_changed = horner_factor_expressions(J_raw, vars)
        (f_changed || jr_changed) && _pick!(vcat(hexprs, hJ_raw))
        if f_changed
            J_h = vec(differentiate(hexprs, vars))
            _pick!(vcat(hexprs, J_h))
            hJ_h, jh_changed = horner_factor_expressions(J_h, vars)
            jh_changed && _pick!(vcat(hexprs, hJ_h))
        end
        ir_best
    end
end
