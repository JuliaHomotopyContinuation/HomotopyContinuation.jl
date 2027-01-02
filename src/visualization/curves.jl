##########################################################################
## Real curves in ℝ³
##
## The curve is h({F = 0}). Take a random linear level ℓ = a ⋅ h. Between two
## consecutive critical or singular levels the real curve consists of arcs on
## which ℓ is monotone. Each arc is found at the middle level and tracked to
## both ends.
##########################################################################

const _REAL_TOL = 1.0e-5
const _SOLVE = (; show_progress = false, threading = false)

_isreal(v, tol = _REAL_TOL) = maximum(z -> abs(imag(z)), v; init = 0.0) < tol

_evaluate(h::System, x) = ComplexF64.(h(x))

function _jacobian(F::System, x)
    return geometry_jacobian(F, Vector{ComplexF64}(x))
end

# Solve S once at generic parameters. Keep one point of the component for each
# image point. These are the start points of the parameter homotopies.
function _starts(S, h, member, k, rng)
    q₀ = randn(rng, ComplexF64, k)
    generic = solve(S; target_parameters = q₀, seed = rand(rng, UInt32), _SOLVE...)
    starts, images = Vector{ComplexF64}[], Vector{ComplexF64}[]
    for r in results(generic; only_nonsingular = true)
        x = solution(r)
        y = _evaluate(h, x)
        any(z -> LinearAlgebra.norm(y - z) < 1.0e-6, images) && continue
        member(x) || continue
        push!(starts, x)
        push!(images, y)
    end
    return q₀, starts
end

# k equations whose solution set contains the variety {F = 0} of codimension k.
function _square(F::System, rng, k = nvariables(F) - 1)
    fs = expressions(F)
    length(fs) == k && return fs
    length(fs) > k || throw(ArgumentError("too few equations"))
    A = randn(rng, k, length(fs))
    return [sum(A[i, j] * fs[j] for j in eachindex(fs)) for i in 1:k]
end

# Points where the curve is singular (μ = 0) or ℓ is critical on it.
function _critical_points(G, ℓ, vars, rng)
    n = length(vars)
    λ = [ModelKit.unique_variable(Symbol(:λ, i), vars, Variable[]) for i in 1:(n - 1)]
    μ = ModelKit.unique_variable(:μ, vars, Variable[])
    rank = [
        sum(differentiate(G[i], vars[j]) * λ[i] for i in 1:(n - 1)) + μ * differentiate(ℓ, vars[j])
            for j in 1:n
    ]
    r = randn(rng, ComplexF64, n)
    chart = sum(r[i] * v for (i, v) in enumerate([λ; μ])) - 1
    R = solve(System([G; rank; chart], [vars; λ; μ]); seed = rand(rng, UInt32), _SOLVE...)
    return [solution(p)[1:n] for p in results(R)]
end

# Track one arc from the level `from` to the level `to`.
function _arc(S, x, from, to, critical)
    H = ParameterHomotopy(S, [from + 0.0im], [to + 0.0im])
    tracker = Tracker(H)
    arc = [x]
    # short segments, so that the points are dense enough to draw
    times = range(1.0, 0.0; length = 41)
    for k in 1:40
        t = times[k]
        for (y, s) in Iterators.drop(iterator(tracker, last(arc), times[k], times[k + 1]), 1)
            push!(arc, y)
            t = s
        end
        t == times[k + 1] || break
    end
    # the endgame gives the end point also where two arcs meet
    R = solve(S, [x]; start_parameters = [from + 0.0im], target_parameters = [to + 0.0im], _SOLVE...)
    ends = results(R)
    if !isempty(ends)
        push!(arc, solution(first(ends)))
    elseif !isempty(critical)
        d, i = findmin(c -> LinearAlgebra.norm(c - last(arc)), critical)
        d < 0.1 && push!(arc, critical[i])
    end
    return arc
end

# Split a polyline into the parts inside the box [-r, r]ᵐ.
function _clip(line, directions, r)
    parts, dirs = Vector{_Point}[], Vector{_Point}[]
    inside = false
    for (p, d) in zip(line, directions)
        if maximum(abs, p) <= r
            inside || (push!(parts, _Point[]); push!(dirs, _Point[]))
            push!(last(parts), p)
            push!(last(dirs), d)
            inside = true
        else
            inside = false
        end
    end
    return parts, dirs
end

function _direction(F, h, x)
    K = LA.nullspace(_jacobian(F, x); rtol = 1.0e-7)
    size(K, 2) == 1 || return Float64[]
    d = _jacobian(h, x) * K[:, 1]
    k = argmax(abs.(d))
    abs(d[k]) > 1.0e-10 || return Float64[]
    v = real.(d ./ d[k])
    return v ./ LinearAlgebra.norm(v)
end

"""
Trace the real curve h({F = 0}) in the box of radius `radius`. `member(x)` decides
whether a point belongs to the component. Return the arcs with their tangent
directions, and for each arc whether its preimage is real.
"""
function _real_curve(F::System, h::System, member, radius, rng)
    vars = variables(F)
    m = length(expressions(h))
    a = LinearAlgebra.normalize(randn(rng, m))
    ℓ = sum(a[k] * expressions(h)[k] for k in 1:m)
    G = _square(F, rng)

    critical = filter(x -> _isreal(_evaluate(h, x)), _critical_points(G, ℓ, vars, rng))
    ρ = radius * sum(abs, a)
    cuts = [real(sum(a .* _evaluate(h, x))) for x in critical]
    filter!(c -> abs(c) < ρ, cuts)
    levels = _Point([-ρ])
    for c in sort!([cuts; ρ])
        c - last(levels) > 1.0e-6 && push!(levels, c)
    end

    t = ModelKit.unique_variable(:t, vars, Variable[])
    S = System([G; ℓ - t], vars, [t])
    # the membership test is applied to the arcs, as their points are real
    t₀, xs₀ = _starts(S, h, _ -> true, 1, rng)
    lines, directions, real_preimage = Vector{_Point}[], Vector{_Point}[], Bool[]
    isempty(xs₀) && return lines, directions, real_preimage
    for i in 1:(length(levels) - 1)
        lo, hi = levels[i], levels[i + 1]
        mid = lo + (hi - lo) / 2
        R = solve(S, xs₀; start_parameters = t₀, target_parameters = [mid + 0.0im], _SOLVE...)
        starts = [solution(p) for p in results(R; only_nonsingular = true)]
        filter!(x -> _isreal(_evaluate(h, x)), starts)
        # a real preimage first, so that it represents its image point
        sort!(starts; by = x -> !_isreal(x, 1.0e-7))
        images = Vector{ComplexF64}[]
        for x in starts
            y = _evaluate(h, x)
            any(z -> LinearAlgebra.norm(y - z) < 1.0e-6, images) && continue
            member(x) || continue
            push!(images, y)
            left = _arc(S, x, mid, lo, critical)
            right = _arc(S, x, mid, hi, critical)
            arc = [reverse!(left); right[2:end]]
            parts, dirs = _clip(
                [real.(_evaluate(h, z)) for z in arc], [_direction(F, h, z) for z in arc], radius
            )
            append!(lines, parts)
            append!(directions, dirs)
            append!(real_preimage, fill(_isreal(x, 1.0e-7), length(parts)))
        end
    end
    return lines, directions, real_preimage
end
