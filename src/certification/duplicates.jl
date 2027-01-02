export DuplicateResult, duplicates!, nclusters

# Non-certified duplicate detection for an endpoint set, from Newton–Kantorovich balls.
#
# Per endpoint x, in a weighted max norm ‖v‖ = maxᵢ |vᵢ| / wᵢ shared by the whole set, after
# refining x by Newton's method (double-double residual; tracker endpoints can be far from
# the Kantorovich region in the set's norm, e.g. β ≈ 1e-8 with ω ≈ 5e7 on Steiner → real):
#   β = ‖J⁻¹ F(x)‖, the Newton update (≈ distance to the zero; with a Float64 residual it
#       is a sample of rounding noise, not an estimate of the error), and
#   ω ≈ sup ‖J(x)⁻¹ (J(y) - J(z))‖ / ‖y - z‖, the affine-covariant Lipschitz constant,
#       estimated from central second differences J(x)⁻¹(F(x + δ) + F(x - δ) - 2F(x)) / ‖δ‖²
#       along random directions δ with |δᵢ| = ρ wᵢ (extreme points of the norm ball).
# With h = βω ≤ 1/2, Kantorovich's theorem gives a zero in the ball B(x, r₋) that is the
# only zero in B(x, r₊):
#   r₋ = 2β / (1 + √(1 - 2h)) (≈ β),   r₊ = (1 + √(1 - 2h)) / ω (≈ 2/ω).
# ω is a directional (lower) estimate, so it is multiplied by a safety factor first.
#
# Decision for two endpoints at distance d:
#   distinct  d > r₋ᵢ + r₋ⱼ           (the balls holding the two zeros are disjoint)
#   same      d + r₋ᵢ ≤ r₊ⱼ (or i ↔ j) (i's zero lies in j's uniqueness ball)
#   unsure    neither, or both (the estimates contradict each other)
# and an endpoint with h > 1/2 is `unconverged` (unsure with every neighbour). Only pairs with
# d ≤ r₋ᵢ + r₋ⱼ can be anything but distinct; they are found by sorting a projection of the
# points, O(n log n) for well separated endpoints.

"""
    NewtonEstimate

The estimates from Newton's method at a point. Here, `β` is the norm of the Newton update and `ω` is an estimate for the Lipschitz constant of the Jacobian.
If `h = βω ≤ 1/2`, then by Kantorovich's theorem there is a zero within distance `r₋` of the point, and this is the only zero within distance `r₊`. Otherwise, `r₋ = Inf` and `r₊ = 0`.
For computing `h`, `r₋` and `r₊` the estimate `ω` is multiplied by a safety factor.
"""
struct NewtonEstimate
    β::Float64
    ω::Float64
    r₋::Float64
    r₊::Float64
end
is_converged(e::NewtonEstimate) = isfinite(e.r₋)

function NewtonEstimate(β, ω, safety)
    ω̂ = safety * ω
    h = β * ω̂
    (isfinite(h) && h ≤ 0.5) || return NewtonEstimate(β, ω, Inf, 0.0)
    s = sqrt(1 - 2h)
    return NewtonEstimate(β, ω, 2β / (1 + s), ω̂ > 0 ? (1 + s) / ω̂ : Inf)
end

"""
    endpoint_weights(xs)

Compute the weights for the weighted norm in which the points `xs` are compared. The weight of a coordinate is the median of its absolute values, but at least
`1e-8` times the maximum. If a coordinate is zero for all points, its weight is 1.
"""
function endpoint_weights(xs::AbstractVector{<:AbstractVector})
    return _coordinate_scales(xs) do m, hi
        hi > 0 ? max(m, 1.0e-8 * hi) : 1.0
    end
end

function _coordinate_scales(scale, xs::AbstractVector{<:AbstractVector})
    n = length(first(xs))
    return map(1:n) do i
        v = sort!([abs(x[i]) for x in xs])
        k = length(v)
        m = isodd(k) ? v[(k + 1) ÷ 2] : (v[k ÷ 2] + v[k ÷ 2 + 1]) / 2
        scale(m, v[end])
    end
end

# Use one buffer for all coordinates. Only the middle entries and the
# maximum affect the result, so the remaining entries can stay unordered.
function _coordinate_scales(scale, xs::Vector{Vector{ComplexF64}})
    n, k = length(first(xs)), length(xs)
    v = Vector{Float64}(undef, k)
    w = Vector{Float64}(undef, n)
    mid = (k + 1) ÷ 2
    for i in eachindex(w)
        for j in eachindex(xs)
            v[j] = abs(xs[j][i])
        end
        hi = maximum(v)
        m = if isodd(k)
            sort!(v)[mid]
        else
            sort!(v)
            (v[mid] + v[mid + 1]) / 2
        end
        w[i] = scale(m, hi)
    end
    return w
end

struct DuplicateCache{S}
    F::S
    u::Vector{ComplexF64}
    U::Matrix{ComplexF64}
    LU::SolverLU
    Δ::Vector{ComplexF64}
    y::Vector{ComplexF64}
    v::Vector{ComplexF64}
    s::Vector{ComplexF64}
    u2::Vector{ComplexF64}
    xd::Vector{ComplexDF64}
    pd::Vector{ComplexDF64}
    ud::Vector{ComplexDF64}
    phases::Matrix{ComplexF64}
    x4::Vector{ModelKit.ComplexVec4}
    p4::Vector{ModelKit.ComplexVec4}
    u4::Vector{ModelKit.ComplexVec4}
    p_cached::Vector{ComplexF64}
    p_valid::Base.RefValue{Bool}
end
function DuplicateCache(F; lu = nothing)
    m, n = size(F)
    m >= n || throw(ArgumentError("underdetermined systems (m < n) are not supported, got $m × $n"))
    np = length(ModelKit.parameters(F))
    z4 = zero(ModelKit.ComplexVec4)
    return DuplicateCache(
        F, zeros(ComplexF64, m), zeros(ComplexF64, m, n),
        isnothing(lu) ? solver_lu(F, m, n) : SolverLU(lu),
        zeros(ComplexF64, n), zeros(ComplexF64, n), zeros(ComplexF64, n),
        zeros(ComplexF64, m), zeros(ComplexF64, m),
        zeros(ComplexDF64, n), zeros(ComplexDF64, np), zeros(ComplexDF64, m), _probe_phases(n),
        fill(z4, n), fill(z4, np), fill(z4, m),
        zeros(ComplexF64, np), Ref(false)
    )
end

@inline function _sync_dup_params!(c::DuplicateCache, p)
    isnothing(p) && return nothing
    pc = c.p_cached
    if c.p_valid[] && length(pc) == length(p)
        same = true
        @inbounds for j in eachindex(pc, p)
            if !isequal(pc[j], ComplexF64(p[j]))
                same = false
                break
            end
        end
        same && return nothing
    end
    @inbounds for j in eachindex(pc, p)
        pj = ComplexF64(p[j])
        pc[j] = pj
        c.pd[j] = ComplexDF64(pj)
        c.p4[j] = ModelKit.ComplexVec4(pj)
    end
    c.p_valid[] = true
    return nothing
end

# Newton update Δ = J⁻¹ F(x) with the current LU and a double-double residual
function dd_update!(c::DuplicateCache, x, p)
    dd_residual!(c, x, p)
    return LinearAlgebra.ldiv!(c.Δ, c.LU, c.u)
end

wnorm(v, w) = maximum(i -> abs(v[i]) / w[i], eachindex(v); init = 0.0)

# fixed pseudo-random unit phases for the probe directions (deterministic)
probe_phase(i, k) = cis(2π * mod(0.7548776662466927 * i + 0.5698402909980532 * k, 1))

# Cache the two default directions. Extra probes use the same formula on demand.
_probe_phases(n) = [probe_phase(i, k) for i in 1:n, k in 1:2]
@inline probe_phase(phases::Matrix{ComplexF64}, i, k) =
    k <= size(phases, 2) ? phases[i, k] : probe_phase(i, k)

"""
    newton_estimate!(cache, x, p, w; refine = 3, probes = 2, ρ = 1e-4, safety = 4)

Refine the solution `x` of `F(x; p) = 0` in place with Newton's method and return a [`NewtonEstimate`](@ref). Here, `w` are the weights of the norm.

### Options

* `refine = 3`: The maximal number of Newton steps. Newton's method is stopped if the update is smaller than `1e-10`.
* `probes = 2`: The number of directions which are used to estimate `ω`.
* `ρ = 1e-4`: The distance from `x` at which the system is evaluated to estimate `ω`.
* `safety = 4`: The safety factor for `ω`.
"""
function newton_estimate!(
        c::DuplicateCache, x::AbstractVector, p, w;
        refine::Int = 3, probes::Int = 2, ρ::Float64 = 1.0e-4, safety::Float64 = 4.0
    )
    F = c.F
    _sync_dup_params!(c, p)
    prev = Inf
    nrm_final = nothing
    is_sq = size(c.U, 1) == size(c.U, 2)
    for k in 1:max(refine, 1)
        need_lu = true
        nrm = Inf
        if k > 1 && is_sq && prev <= 1.0e-4
            dd_update!(c, x, p)
            nrm_c = wnorm(c.Δ, w)
            if isfinite(nrm_c) && (nrm_c < 0.05 * prev || nrm_c <= 1.0e-12)
                need_lu = false
                nrm = nrm_c
            end
        end
        if need_lu
            jacobian_lu!(c, x, p) || return NewtonEstimate(Inf, Inf, Inf, 0.0)
            k > refine && break # refine = 0: estimate at x as given
            dd_update!(c, x, p)
            nrm = wnorm(c.Δ, w)
        end
        (isfinite(nrm) && nrm < prev) || break
        if F isa InterpretedSystem && x isa Vector{ComplexF64} && nrm ≤ 1.0e-10
            # At a stationary point the last solve already computed β.
            # Require equal coordinates, including the sign of a zero.
            unchanged = true
            @inbounds for i in eachindex(x, c.Δ)
                xi = x[i]
                x[i] = xi - c.Δ[i]
                unchanged &= isequal(xi, x[i])
            end
            unchanged && (nrm_final = nrm)
            break
        end
        x .-= c.Δ
        nrm ≤ 1.0e-10 && break
        prev = nrm
    end
    # β at the refined x (LU of the last Jacobian), plus the rounding floor of x itself
    # (two Float64 endpoints of the same zero differ by that)
    if isnothing(nrm_final)
        dd_update!(c, x, p)
        nrm_final = wnorm(c.Δ, w)
    end
    if size(c.U, 1) > size(c.U, 2) &&
            !LA.overdet_consistent_step(c.U, c.u, c.LU, w, nrm_final, 1.0e-8; endpoint = true)
        return NewtonEstimate(Inf, Inf, Inf, 0.0)
    end
    β = nrm_final + 4 * eps() * wnorm(x, w)
    ModelKit.evaluate!(c.u, F, x, p)
    ω = 0.0
    if !WASM_BUILD && probes == 2 && F isa InterpretedSystem && x isa Vector{ComplexF64}
        x4, p4, u4 = c.x4, c.p4, c.u4
        @inbounds for i in eachindex(x)
            xi = x[i]
            d1 = ρ * w[i] * c.phases[i, 1]
            d2 = ρ * w[i] * c.phases[i, 2]
            y1 = xi + d1; v1 = xi - d1
            y2 = xi + d2; v2 = xi - d2
            c.y[i] = y2
            c.v[i] = v2
            x4[i] = ModelKit.ComplexVec4(
                (real(y1), real(v1), real(y2), real(v2)),
                (imag(y1), imag(v1), imag(y2), imag(v2)),
            )
        end
        if isnothing(p)
            ModelKit.evaluate!(u4, F, x4, nothing)
        else
            ModelKit.evaluate!(u4, F, x4, p4)
        end
        inv_ρ2 = 1.0 / (ρ * ρ)
        for k in 1:2
            l1 = 2k - 1; l2 = 2k
            @inbounds for i in eachindex(c.s)
                ui = u4[i]
                c.s[i] = ComplexF64(ui.r[l1] + ui.r[l2], ui.i[l1] + ui.i[l2]) - 2 * c.u[i]
            end
            LinearAlgebra.ldiv!(c.Δ, c.LU, c.s)
            ω = max(ω, wnorm(c.Δ, w) * inv_ρ2)
        end
    else
        for k in 1:probes
            @inbounds for i in eachindex(x)
                δ = ρ * w[i] * probe_phase(c.phases, i, k)
                c.y[i] = x[i] + δ
                c.v[i] = x[i] - δ
            end
            ModelKit.evaluate!(c.s, F, c.y, p)
            ModelKit.evaluate!(c.u2, F, c.v, p)
            @inbounds for i in eachindex(c.s)
                c.s[i] = c.s[i] + c.u2[i] - 2 * c.u[i]
            end
            LinearAlgebra.ldiv!(c.Δ, c.LU, c.s)
            ω = max(ω, wnorm(c.Δ, w) / ρ^2)
        end
    end
    isfinite(β) && isfinite(ω) || return NewtonEstimate(Inf, Inf, Inf, 0.0)
    return NewtonEstimate(β, ω, safety)
end

"""
    newton_estimates!(F, xs, p = nothing; weights = endpoint_weights(xs), options...)

Refine all solutions `xs` of `F(x; p) = 0` in place and return a [`NewtonEstimate`](@ref) for each of them. The options are those of [`newton_estimate!`](@ref).
"""
function newton_estimates!(
        F, xs::AbstractVector{<:AbstractVector}, p = nothing;
        weights = endpoint_weights(xs), kwargs...
    )
    F = F isa System ? InterpretedSystem(F) : F
    p = isnothing(p) ? ComplexF64[] : Vector{ComplexF64}(p)
    c = DuplicateCache(F)
    return [newton_estimate!(c, x, p, weights; kwargs...) for x in xs]
end

"""
    DuplicateResult

The result of [`duplicates!`](@ref). It has the following fields:

* `cluster`: `cluster[i]` is the smallest index of a point that is considered equal to the `i`-th point.
* `unsure`: The pairs of points for which this could not be decided.
* `unconverged`: The indices of the points that are too far away from a zero according to the estimates.

All other pairs of points are considered distinct. Note that this is based on numerical estimates. Use [`certify`](@ref) for a proof.
"""
struct DuplicateResult
    cluster::Vector{Int}
    unsure::Vector{Tuple{Int, Int}}
    unconverged::Vector{Int}
end
"""
    nclusters(D::DuplicateResult)

Returns the number of distinct points.
"""
nclusters(D::DuplicateResult) = count(i -> D.cluster[i] == i, eachindex(D.cluster))

struct _EstimateBalls{V <: AbstractVector{<:AbstractVector}}
    points::V
    estimates::Vector{NewtonEstimate}
    weights::Vector{Float64}
end
@inline function _kd_store_coord(b::_EstimateBalls, id::Int, ax::Int32)::Float64
    z = @inbounds b.points[id][(ax + 1) >> 1]
    return isodd(ax) ? real(z) : imag(z)
end
@inline _kd_store_rad(b::_EstimateBalls, id::Int, ax::Int32)::Float64 =
    nextfloat(@inbounds(b.estimates[id].r₋ * b.weights[(ax + 1) >> 1]))

"""
    find_duplicates(xs, estimates; weights = endpoint_weights(xs))

Find the points in `xs` that are approximations of the same zero. Returns a [`DuplicateResult`](@ref). Here, `estimates` are the
[`NewtonEstimate`](@ref)s of the points, which have to be computed with the same `weights`.

Two points are distinct if their distance is larger than the sum of the radii `r₋`. They are equal if the ball of radius `r₋` around one of them is contained in the ball of radius `r₊` around
the other.
"""
function find_duplicates(
        xs::AbstractVector{<:AbstractVector}, est::AbstractVector{NewtonEstimate};
        weights = endpoint_weights(xs)
    )
    N = length(xs)
    w = weights
    n = length(w)
    length(est) == N && all(x -> length(x) >= n, xs) ||
        throw(DimensionMismatch("points, estimates and weights differ in length"))
    unconverged = Int[i for i in 1:N if !is_converged(est[i])]
    ids = Int32[i for i in 1:N if is_converged(est[i])]
    parent = collect(1:N)
    unsure = Tuple{Int, Int}[]
    scales = collect(Float64, w)
    for (i, j) in overlapping_boxes(_EstimateBalls(xs, collect(est), scales), ids, scales)
        ei, ej = est[i], est[j]
        xi, xj = xs[i], xs[j]
        d = 0.0
        for k in 1:n
            δ = xi[k] - xj[k]
            # The modulus is at most the sum of the parts, so most coordinates need no `hypot`.
            (abs(real(δ)) + abs(imag(δ))) * (1.0 + 1.0e-12) <= d * w[k] && continue
            d = max(d, abs(δ) / w[k])
        end
        distinct = d > ei.r₋ + ej.r₋
        same = d + ei.r₋ ≤ ej.r₊ || d + ej.r₋ ≤ ei.r₊
        if same && !distinct
            uf_union!(parent, i, j)
        elseif !distinct
            push!(unsure, (i, j))
        end
    end
    return DuplicateResult([uf_find(parent, i) for i in 1:N], sort!(unsure), unconverged)
end

"""
    duplicates!(F, xs, p = nothing; weights = endpoint_weights(xs), options...)

Find the points in `xs` that are approximations of the same solution of `F(x; p) = 0`. Returns a [`DuplicateResult`](@ref).
Note that the points are refined in place. This combines [`newton_estimates!`](@ref) and [`find_duplicates`](@ref).
"""
function duplicates!(
        F, xs::AbstractVector{<:AbstractVector}, p = nothing;
        weights = endpoint_weights(xs), kwargs...
    )
    est = newton_estimates!(F, xs, p; weights, kwargs...)
    return find_duplicates(xs, est; weights)
end

Base.show(io::IO, e::NewtonEstimate) = print(
    io, "NewtonEstimate(β = ", Printing.num(e.β),
    ", ω = ", Printing.num(e.ω), ", r₋ = ", Printing.num(e.r₋), ", r₊ = ", Printing.num(e.r₊), ")"
)

Base.show(io::IO, D::DuplicateResult) = print(
    io, "DuplicateResult(",
    Printing.count_string(nclusters(D), "cluster"), " of ", Printing.count_string(length(D.cluster), "point"), ")"
)

function Base.show(io::IO, ::MIME"text/plain", D::DuplicateResult)
    return Printing.block(io) do io
        println(io, "DuplicateResult:")
        println(io, " • points → ", length(D.cluster))
        println(io, " • clusters → ", nclusters(D))
        groups = Dict{Int, Vector{Int}}()
        for (i, c) in enumerate(D.cluster)
            push!(get!(groups, c, Int[]), i)
        end
        dups = sort!([g for g in values(groups) if length(g) > 1]; by = first)
        isempty(dups) || println(io, " • duplicate groups → ", Printing.short_list(dups; max = 6))
        isempty(D.unsure) || Printing.warnln(io, " • undecided pairs → " * Printing.short_list(D.unsure; max = 6))
        print(io, " • unconverged points → ", isempty(D.unconverged) ? "none" : Printing.short_list(D.unconverged))
    end
end
