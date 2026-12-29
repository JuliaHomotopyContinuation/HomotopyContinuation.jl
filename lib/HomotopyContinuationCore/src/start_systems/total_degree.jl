# Total-Degree Homotopy, Direct O(n) Start Kernel, SIMD,
# Unweighted ℙ^n Chart Compactification, and Memoryless Start Solutions Iterator.

##############################################################################
# 1. Exact 1D Power & Closed-Form 3-Jet (Division-Free, z₀ = 0 Safe)
##############################################################################

# Hot evaluation and Taylor kernels live in `StartSystems.Kernels` (`@optlevel 2`).
function _td_pow end
function _td_pow_jet end
function _td_blend_eval_and_jac! end
function _td_blend_taylor! end

##############################################################################
# 2. Memoryless Total-Degree Start Solutions Iterator
##############################################################################

"""
    TotalDegreeStartSolutionsIterator <: AbstractVector{Vector{ComplexF64}}

Memoryless O(1)-lookup start solutions iterator for `y_i^{d_i} - 1 = 0` (`i = 1..n`).
Stores only the `O(∑ d_i)` roots of unity `cispi(2k / d_i)` and decodes index `idx` in
mixed radix `(d_1, ..., d_n)` on demand.
"""
struct TotalDegreeStartSolutionsIterator <: AbstractVector{Vector{ComplexF64}}
    degrees::Vector{Int}
    roots::Vector{Vector{ComplexF64}}
    total::Int
end

Base.show(io::IO, it::TotalDegreeStartSolutionsIterator) =
    print(io, it.total, " total degree start solutions for degrees ", it.degrees)
Base.show(io::IO, ::MIME"text/plain", it::TotalDegreeStartSolutionsIterator) = show(io, it)

function TotalDegreeStartSolutionsIterator(degrees::AbstractVector{<:Integer})
    degs = Vector{Int}(undef, length(degrees))
    for (i, d) in zip(eachindex(degs), degrees)
        degs[i] = Int(d)
    end
    isempty(degs) && throw(ArgumentError("degrees cannot be empty"))
    prod128 = Int128(1)
    roots = Vector{Vector{ComplexF64}}(undef, length(degs))
    for i in eachindex(degs)
        d = degs[i]
        d >= 1 || throw(ArgumentError("Each equation degree must be ≥ 1, got d[$i] = $d"))
        prod128 = Base.checked_mul(prod128, Int128(d))
        prod128 > Int128(typemax(Int)) && throw(
            OverflowError(
                "Total-degree Bézout bound exceeds typemax(Int) ($(prod128))"
            )
        )
        roots[i] = ComplexF64[cispi(2 * k / d) for k in 0:(d - 1)]
    end
    return TotalDegreeStartSolutionsIterator(degs, roots, Int(prod128))
end

Base.size(it::TotalDegreeStartSolutionsIterator) = (it.total,)
Base.length(it::TotalDegreeStartSolutionsIterator) = it.total
Base.IndexStyle(::Type{TotalDegreeStartSolutionsIterator}) = IndexLinear()

function Base.getindex(it::TotalDegreeStartSolutionsIterator, idx::Int)
    @boundscheck (1 <= idx <= it.total || throw(BoundsError(it, idx)))
    n = length(it.degrees)
    y = Vector{ComplexF64}(undef, n)
    rem = idx - 1
    @inbounds for i in 1:n
        di = it.degrees[i]
        rem, k = fldmod(rem, di)
        y[i] = it.roots[i][k + 1]
    end
    return y
end

# Every total-degree start root has |y_j| == 1 exactly!
function compute_scale!(s::Vector{Float64}, ::TotalDegreeStartSolutionsIterator)
    fill!(s, 1.0)
    return s
end

##############################################################################
# 3. TotalDegreeHomotopy (F64, DD, QD, SIMD, Unweighted ℙ^n Chart)
##############################################################################

"""
    TotalDegreeHomotopy(F, degrees, γ; chart_spec = nothing)

Linear-in-`c` total-degree homotopy in the remaining-time convention (`c: 1 → 0`):
`H_i(y, c) = (1 - c) F_i(y) + c γ_i (y_i^{d_i} - 1)` (`γ_i ∈ S^1`).

Preserves `F`'s unexpanded DAG (including `defs`), evaluates the
diagonal start system directly in `O(n)` without a second `InterpretedSystem`, supports
SIMD batch tracking, `ComplexDF64`/`ComplexQD` rungs, and unweighted
`ℙ^n` projective chart compactification.
"""
struct TotalDegreeHomotopy{S} <: AbstractLinearBlendHomotopy
    F::S
    degrees::Vector{Int}
    γ::Vector{ComplexF64}
    chart_spec::Union{Nothing, ChartSpec}
    jac_subset_F::Bool
end

Base.show(io::IO, H::TotalDegreeHomotopy) =
    print(io, "TotalDegreeHomotopy(degrees = ", Printing.short_list(H.degrees), ")")

checkpoint_start_data(H::TotalDegreeHomotopy) =
    (:total_degree, Checkpoints.content_hash(H.F.system), H.degrees, H.γ)

function _td_jac_subset_F(F, chart_spec::Union{Nothing, ChartSpec})
    chart_spec === nothing || return false
    F isa ModelKit.InterpretedSystem || return false
    rv = ModelKit.analyze_system(F.system).row_vars
    @inbounds for i in eachindex(rv)
        i in rv[i] || return false
    end
    return true
end

function TotalDegreeHomotopy(
        F::ModelKit.InterpretedSystem,
        degrees::AbstractVector{<:Integer},
        γ::AbstractVector{ComplexF64};
        chart_spec::Union{Nothing, ChartSpec} = nothing,
    )
    m, n = size(F)
    m == n || throw(ArgumentError("TotalDegreeHomotopy requires a square system, got $m × $n"))
    length(degrees) == n || throw(DimensionMismatch("Expected $n degrees, got $(length(degrees))"))
    length(γ) == n || throw(DimensionMismatch("Expected $n γ phases, got $(length(γ))"))
    degs = Int[Int(d) for d in degrees]
    all(>=(1), degs) || throw(ArgumentError("All degrees must be ≥ 1, got $degs"))
    return TotalDegreeHomotopy(
        F, degs, Vector{ComplexF64}(γ), chart_spec,
        _td_jac_subset_F(F, chart_spec)
    )
end

function worker_homotopy(H::TotalDegreeHomotopy)
    return TotalDegreeHomotopy(ModelKit.worker_system(H.F), H.degrees, H.γ, H.chart_spec, H.jac_subset_F)
end

make_homotopy_work(::Type{E}, H::TotalDegreeHomotopy) where {E} =
    ModelKit.TaylorVector{4}(E, length(H.degrees))
@inline homotopy_work_type(::Type{E}, ::Type{<:TotalDegreeHomotopy}) where {E} =
    ModelKit.TaylorVector{4, E}

is_chart_homotopy(H::TotalDegreeHomotopy) = H.chart_spec !== nothing
@inline blend_taylor_buf(::TotalDegreeHomotopy, work) = work

function homotopy_chart_spec(
        H::TotalDegreeHomotopy, x::AbstractVector{ComplexF64},
        σ::Vector{Float64}; v::Union{Nothing, Vector{Float64}} = nothing,
        min_scaled::Float64 = 1.0e3, allow_weighted::Bool = true
    )
    n = length(x)
    piv = 1
    umax = -1.0
    @inbounds for j in 1:n
        uj = abs(x[j]) / σ[j]
        if uj > umax
            umax = uj
            piv = j
        end
    end
    umax > min_scaled || return nothing
    return ChartSpec([collect(1:n)], [piv], σ)
end

function chart_homotopy(
        H::TotalDegreeHomotopy, spec::ChartSpec,
        F_chart::ModelKit.InterpretedSystem, degs::Vector{Vector{Int}}
    )
    n = length(H.degrees)
    (length(spec.groups) == 1 && length(spec.groups[1]) == n && !is_weighted(spec)) ||
        return nothing
    length(degs) == n || return nothing
    if all(i -> degs[i][1] == H.degrees[i], 1:n)
        return TotalDegreeHomotopy(F_chart, H.degrees, H.γ; chart_spec = spec)
    end
    csys = certifiable(H.F)
    csys isa ModelKit.InterpretedSystem || return nothing
    S_adj = _align_chart_degrees(
        csys.system, F_chart.system, spec, degs, n, 1,
        (i, _) -> H.degrees[i]
    )
    S_adj === nothing && return nothing
    return TotalDegreeHomotopy(ModelKit.InterpretedSystem(S_adj), H.degrees, H.γ; chart_spec = spec)
end

function chart_homotopy(
        H::TotalDegreeHomotopy, spec::ChartSpec,
        F_chart::ModelKit.InterpretedSystem
    )
    n = length(H.degrees)
    (length(spec.groups) == 1 && length(spec.groups[1]) == n && !is_weighted(spec)) ||
        return nothing
    return TotalDegreeHomotopy(F_chart, H.degrees, H.γ; chart_spec = spec)
end

# `_td_blend_eval_and_jac!`, `_td_blend_taylor!`, `blend_eval_and_jac!`, and `blend_taylor!`
# for `TotalDegreeHomotopy` are defined in `StartSystems.Kernels` (`@optlevel 2`).

##############################################################################
# 4. Exact Total Degrees, `bezout_number`, `total_degree`, & Start Constructors
##############################################################################

function _exact_total_degrees(
        sys::ModelKit.System;
        supports::Union{Nothing, Vector{Matrix{Int32}}} = nothing
    )
    if supports !== nothing
        n = length(supports)
        degs = Vector{Int}(undef, n)
        for i in 1:n
            A = supports[i]
            dmax = 0
            @inbounds for col in 1:size(A, 2)
                s = 0
                for j in 1:size(A, 1)
                    s += Int(A[j, col])
                end
                s > dmax && (dmax = s)
            end
            degs[i] = dmax
        end
        return degs
    end
    ana = ModelKit.analyze_system(sys)
    if maximum(ana.total_degrees; init = 0) <= 30
        sc = extract_polynomial_support(sys; max_terms = 50_000)
        sc !== nothing && return _exact_total_degrees(sys; supports = sc[1])
    end
    return copy(ana.total_degrees)
end

function _checked_bezout_product(degs::AbstractVector{Int})
    p = Int128(1)
    for d in degs
        d == 0 && return 0
        try
            p = Base.checked_mul(p, Int128(d))
        catch
            bp = BigInt(1)
            for dd in degs
                bp *= BigInt(dd)
            end
            return bp
        end
    end
    return p <= Int128(typemax(Int)) ? Int(p) : BigInt(p)
end

"""
    bezout_number(F; target_parameters = nothing)

Return the total-degree Bézout bound `∏_i deg(f_i)` of polynomial system `F`.
Returns `0` if `F` contains an inconsistent nonzero constant equation.
"""
function bezout_number(
        F::StartSystemInput;
        target_parameters::Union{Nothing, AbstractVector} = nothing
    )
    sys = specialize_parameters(unwrap_modelkit_system(F), target_parameters)
    ana = check_polynomial_and_dims(sys)
    m, n = size(sys)
    if m > n
        S_sq = square_up(sys; mode = :matroid)
        sys = S_sq.squared.system
        ana = ModelKit.analyze_system(sys)
    end
    sc = extract_polynomial_support(sys; max_terms = 50_000)
    if sc !== nothing
        _check_degree_zero(sc[1], sc[2]) === :inconsistent && return 0
        return _checked_bezout_product(_exact_total_degrees(sys; supports = sc[1]))
    end
    _check_degree_zero_analysis(sys, ana) === :inconsistent && return 0
    return _checked_bezout_product(ana.total_degrees)
end

"""
    total_degree(F; options...)

A solver for the total degree start system and its start solutions. The same as
`solver_startsolutions(F; start_system = :total_degree, options...)`.

```julia
S, starts = total_degree(F)
results = track.(S, starts)
```
"""
total_degree(F; kwargs...) = solver_startsolutions(F; start_system = :total_degree, kwargs...)

"""
    total_degree_start_solutions(degrees)

An iterator over the solutions of `xᵢ^dᵢ = 1` for the given degrees `dᵢ`.
"""
total_degree_start_solutions(d) = TotalDegreeStartSolutionsIterator(d)

"""
    total_degree_start_system(F; target_parameters = nothing, scaling = :none, seed = nothing)
        -> (TotalDegreeHomotopy, TotalDegreeStartSolutionsIterator)

Construct the total-degree homotopy `H(x, c) = (1 - c) F(x) + c γ ⊙ (x^d - 1)` and its
memoryless start solutions iterator for polynomial system `F`.
Defaults to `scaling = :none` so `H(x, 0) = 0` is directly in `F`'s original coordinates.
"""
function total_degree_start_system(
        F::StartSystemInput;
        target_parameters::Union{Nothing, AbstractVector} = nothing,
        scaling::Symbol = :none,
        seed::Union{Nothing, Integer} = nothing
    )
    scaling in (:auto, :none) || throw(ArgumentError("scaling must be :auto or :none, got :$scaling"))
    sys = specialize_parameters(unwrap_modelkit_system(F), target_parameters)
    ana = check_polynomial_and_dims(sys)
    m, n = size(sys)
    m == n || throw(
        ArgumentError(
            "total_degree_start_system requires a square system (got $m × $n); use `solve` or `square_up` first."
        )
    )
    supports = nothing
    coeffs = nothing
    sc_ext = extract_polynomial_support(sys; max_terms = 50_000)
    if sc_ext !== nothing
        supports, coeffs = sc_ext
        _check_degree_zero(supports, coeffs) === :inconsistent &&
            throw(ArgumentError("System contains an inconsistent degree-0 equation (0 solutions)."))
    end
    if supports === nothing
        _check_degree_zero_analysis(sys, ana) === :inconsistent &&
            throw(ArgumentError("System contains an inconsistent degree-0 equation (0 solutions)."))
    end
    degs = _exact_total_degrees(sys; supports)
    sc = if scaling === :auto && supports !== nothing
        sc_obj, sc_cfs = compute_torus_scaling(supports, coeffs)
        sys_sc = build_scaled_system(sys, sc_obj; supports, scaled_coeffs = sc_cfs)
        (sc_obj, sys_sc)
    elseif scaling === :auto
        sc_obj = compute_dag_scaling(sys)
        sys_sc = build_scaled_system(sys, sc_obj)
        (sc_obj, sys_sc)
    else
        (identity_torus_scaling(n), sys)
    end
    F_sc = ModelKit.InterpretedSystem(sc[2])
    rng = seed === nothing ? Random.Xoshiro(0x70da1d36e2026001) : Random.Xoshiro(UInt64(hash(seed)))
    γ = ComplexF64[cis(2π * rand(rng)) for _ in 1:n]
    H = TotalDegreeHomotopy(F_sc, degs, γ)
    starts = TotalDegreeStartSolutionsIterator(degs)
    return H, starts
end
