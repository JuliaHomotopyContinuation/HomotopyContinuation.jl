# Cached immutable system-level geometric metadata (`SystemGeometry` via
# `ModelKit.solver_cache!(S, :geometry)`) plus task-private rational denominator evaluator
# (`DenomEvalState`) and shared deterministic two-point intrinsic row scales (`compute_row_ref!`).

function _extract_rational_denom_exprs(S::ModelKit.System)
    eqs = isempty(ModelKit.definitions(S)) ? ModelKit.expressions(S) : ModelKit.inline_defs(S)
    var_ids = Set{Int32}(v.var_id for v in ModelKit.variables(S))
    dep_cache = Dict{Int32, Bool}()
    denom_ids = Int32[]
    denom_set = Set{Int32}()

    function visit(id::Int32)::Bool
        cached = get(dep_cache, id, nothing)
        cached !== nothing && return cached
        nd = ModelKit.dag_node(id)
        k = nd.kind
        dep = false
        if k === ModelKit.NK_VAR
            dep = nd.aux in var_ids
        elseif k === ModelKit.NK_ADD
            for (tid, _) in nd.add_terms
                visit(tid) && (dep = true)
            end
        elseif k === ModelKit.NK_MUL
            for (bid, exp) in nd.mul_factors
                bdep = visit(bid)
                bdep && (dep = true)
                if exp < 0 && bdep && !(bid in denom_set)
                    push!(denom_set, bid)
                    push!(denom_ids, bid)
                end
            end
        elseif k === ModelKit.NK_POW
            bdep = visit(nd.aux)
            edep = visit(nd.aux2)
            dep = bdep || edep
            en = ModelKit.dag_node(nd.aux2)
            if bdep && en.kind === ModelKit.NK_NUM && ModelKit.lit_real_isneg(en.num) && !(nd.aux in denom_set)
                push!(denom_set, nd.aux)
                push!(denom_ids, nd.aux)
            end
        elseif k === ModelKit.NK_UNARY
            dep = visit(nd.aux2)
        end
        dep_cache[id] = dep
        return dep
    end

    for ex in eqs
        visit(ex.id)
    end
    return ModelKit.Expression[ModelKit.expr_from_id(id) for id in denom_ids]
end

struct SystemGeometry
    is_polynomial::Bool
    denom_seq::Union{Nothing, ModelKit.InstructionSequence}
    denom_vars::Vector{Symbol}
    denom_params::Vector{Symbol}
    n_denoms::Int
end

system_geometry(::ModelKit.InstructionSequence) = nothing

function system_geometry(S::ModelKit.System)::SystemGeometry
    return ModelKit.solver_cache!(S, :geometry) do
        ana = ModelKit.analyze_system(S)
        if ana.is_polynomial
            return SystemGeometry(true, nothing, Symbol[], Symbol[], 0)
        end
        dex = _extract_rational_denom_exprs(S)
        if isempty(dex)
            return SystemGeometry(false, nothing, Symbol[], Symbol[], 0)
        end
        dsys = ModelKit.System(dex, ModelKit.variables(S), ModelKit.parameters(S))
        seq = ModelKit.instruction_sequence(dsys; output_dim = length(dex))
        SystemGeometry(
            false, seq, Symbol.(ModelKit.variables(S)),
            Symbol.(ModelKit.parameters(S)), length(dex)
        )
    end::SystemGeometry
end

# Task-private mutable evaluator for rational denominators D_k(x; p) and 1st-order
# path derivatives d/dc D_k(x(c); p(c)), plus two-point σ-anchored reference magnitudes
# D_{k,ref}^σ and lazy CDisk evaluator for rigorous 0 ∉ D_k(X) regular-root checks.
mutable struct DenomEvalState
    geom::SystemGeometry
    eval::ModelKit.Interpreter{Vector{ComplexF64}}
    taylor::ModelKit.TaylorTape{ComplexF64}
    eval_ball::Base.RefValue{Union{Nothing, ModelKit.Interpreter{Vector{CDisk}}}}
    tx2::ModelKit.TaylorVector{2, ComplexF64}
    tp2::ModelKit.TaylorVector{2, ComplexF64}
    dtay::ModelKit.TaylorVector{2, ComplexF64}
    d0::Vector{ComplexF64}
    d_pert1::Vector{ComplexF64}
    d_pert2::Vector{ComplexF64}
    d_ref_sigma::Vector{Float64}
    xv::Vector{ComplexF64}
    xref1::Vector{ComplexF64}
    xref2::Vector{ComplexF64}
    p_buf::Vector{ComplexF64}
    dp_buf::Vector{ComplexF64}
    ball_x::Vector{CDisk}
    ball_d::Vector{CDisk}
end

function update_denom_sigma_ref!(
        ds::DenomEvalState, σ::Vector{Float64},
        q::Union{Nothing, Vector{ComplexF64}},
        coord_scale::Union{Nothing, Vector{Float64}},
        phase::Vector{ComplexF64}
    )
    n = length(σ)
    @inbounds for j in 1:n
        dj = coord_scale === nothing ? 1.0 : coord_scale[j]
        ds.xref1[j] = dj * (σ[j] * phase[j])
        ds.xref2[j] = dj * (σ[j] * conj(phase[j]))
    end
    ModelKit.execute!(ds.d_pert1, ds.eval, ds.xref1, q)
    ModelKit.execute!(ds.d_pert2, ds.eval, ds.xref2, q)
    @inbounds for i in eachindex(ds.d_ref_sigma)
        a1 = abs(ds.d_pert1[i])
        a2 = abs(ds.d_pert2[i])
        ds.d_ref_sigma[i] = max(isfinite(a1) ? a1 : 0.0, isfinite(a2) ? a2 : 0.0)
    end
    return ds
end

function DenomEvalState(
        geom::SystemGeometry, σ::Vector{Float64},
        q::Union{Nothing, Vector{ComplexF64}},
        coord_scale::Union{Nothing, Vector{Float64}},
        phase::Vector{ComplexF64}
    )
    seq = geom.denom_seq::ModelKit.InstructionSequence
    ev = ModelKit.interpreter(
        Vector{ComplexF64}, seq;
        variables = geom.denom_vars, parameters = geom.denom_params
    )
    tt = ModelKit.TaylorTape{ComplexF64}(seq)
    n = length(geom.denom_vars)
    np = length(geom.denom_params)
    k = geom.n_denoms
    ds = DenomEvalState(
        geom, ev, tt, Ref{Union{Nothing, ModelKit.Interpreter{Vector{CDisk}}}}(nothing),
        ModelKit.TaylorVector{2}(ComplexF64, n),
        ModelKit.TaylorVector{2}(ComplexF64, np),
        ModelKit.TaylorVector{2}(ComplexF64, k),
        Vector{ComplexF64}(undef, k),
        Vector{ComplexF64}(undef, k),
        Vector{ComplexF64}(undef, k),
        zeros(Float64, k),
        Vector{ComplexF64}(undef, n),
        Vector{ComplexF64}(undef, n),
        Vector{ComplexF64}(undef, n),
        Vector{ComplexF64}(undef, np),
        Vector{ComplexF64}(undef, np),
        Vector{CDisk}(undef, n),
        Vector{CDisk}(undef, k),
    )
    return update_denom_sigma_ref!(ds, σ, q, coord_scale, phase)
end

# Rigorous Euclidean disk zero-exclusion / interior-containment predicates.
@inline _box_excludes_zero(b::CDisk) = isfinite(b) && abs_down(b.m) > b.r
@inline _box_interior_contains_zero(b::CDisk) = isfinite(b) && abs_up(b.m) < b.r

# Rigorous ball-enclosure non-vanishing check 0 ∉ D_k(X; q) for certifying regular roots
# of rational systems (prevents removable 0/0 poles from ever certifying as regular).
function denom_enclosure_nonzero(
        ds::DenomEvalState, enc::AbstractVector{CDisk},
        q::Union{Nothing, Vector{ComplexF64}},
        coord_scale::Union{Nothing, Vector{Float64}}
    )
    ev_b = ds.eval_ball[]
    if ev_b === nothing
        ev_b = ModelKit.interpreter(Vector{CDisk}, ds.eval)
        ds.eval_ball[] = ev_b
    end
    @inbounds for j in eachindex(enc)
        if coord_scale === nothing
            ds.ball_x[j] = enc[j]
        else
            dj = coord_scale[j]
            ds.ball_x[j] = CDisk(dj) * enc[j]
        end
    end
    ModelKit.execute!(ds.ball_d, ev_b, ds.ball_x, q)
    @inbounds for i in eachindex(ds.ball_d)
        b = ds.ball_d[i]
        _box_excludes_zero(b) || return false
    end
    return true
end

# Shared deterministic two-point generic-point intrinsic row scales `row_ref[1:m]` at unit
# σ-scale: invariant under independent row scaling c_i and column scaling d_j, ensuring
# vanishing singular rows (∇F_i(x*) = 0) never divide by 0 across regularity, charts,
# tangent probing, and deflation.
function compute_row_ref!(
        row_ref::Vector{Float64}, F, q, σ::Vector{Float64},
        u_tmp::Vector{ComplexF64}, J_tmp::Matrix{ComplexF64}, x_tmp::Vector{ComplexF64}
    )
    m, n = size(F)
    fill!(row_ref, 0.0)
    for k in 1:2
        @inbounds for j in 1:n
            x_tmp[j] = σ[j] * cis(2π * (j + 0.37 * k) / (n + 1) + 0.29 * k)
        end
        ModelKit.evaluate_and_jacobian!(u_tmp, J_tmp, F, x_tmp, q)
        @inbounds for i in 1:m
            rm = row_ref[i]
            for j in 1:n
                a = abs(J_tmp[i, j]) * σ[j]
                if isfinite(a) && a > rm
                    rm = a
                end
            end
            row_ref[i] = rm
        end
    end
    @inbounds for i in 1:m
        row_ref[i] > 0.0 || (row_ref[i] = 1.0)
    end
    return row_ref
end
