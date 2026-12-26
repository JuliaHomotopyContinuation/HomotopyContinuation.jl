# Serial solver for a prepared polynomial family. One module instance
# owns the tracker's reusable work arrays. No worker tasks or Julia I/O.
const Point = Vector{ComplexF64}
const Leg = Tuple{Point, Point}
const path_budget = Ref(10000)
function set_path_budget(count::Int32)
    count > 0 || return Int32(-34)
    path_budget[] = Int(count)
    return Int32(0)
end

mutable struct Seed <: HomotopyContinuation.Random.AbstractRNG
    state::UInt32
end
function uniform!(r::Seed)
    r.state = 0x0019660d * r.state + 0x3c6ef35f
    return Float64(r.state) * 0x1p-32
end

struct Polynomial
    coefficients::Point
    target::Point
    degrees::Vector{Int}
    bound::Int
end

# Set the scale once, before making paths. The original, unscaled values
# remain available for the residual and interval calculations.
function polynomial(n, normalize = true)
    support = active[].support
    c = copy(active[].q)
    target = similar(c)
    degrees = zeros(Int, n)
    bound = 1
    for i in 1:n
        scale = 0.0
        for k in slots(support, i)
            z = c[k]
            isfinite(z) || return nothing
            if !iszero(z)
                degrees[i] = max(degrees[i], sum(support.powers[k]))
                scale = max(scale, abs(z))
            end
        end
        0 < scale < Inf && degrees[i] > 0 || return nothing
        # A separate scale per endpoint would change the parameter path.
        if !normalize
            scale = 1.0
        elseif HomotopyContinuation.EXTENDED_TRACKING
            scale = ldexp(1.0, exponent(scale))
        end
        for k in slots(support, i)
            z = c[k]
            v = z / scale
            if HomotopyContinuation.EXTENDED_TRACKING && v * scale != z
                return nothing
            end
            target[k] = v
        end
        # A supplied parameter start can still be tracked when enumeration
        # would exceed the 32-bit result ABI. -1 denotes an unknown bound.
        bound = 0 < bound <= typemax(Int32) ÷ degrees[i] ? bound * degrees[i] : -1
    end
    return Polynomial(c, target, degrees, bound)
end

function start_parameters(f, rng)
    support = active[].support
    a = zeros(ComplexF64, length(f.target))
    for i in eachindex(f.degrees)
        g = cis(2π * uniform!(rng))
        a[support.offsets[i]] = -g
        key = unit_power(length(f.degrees), i, f.degrees[i])
        for k in slots(support, i)
            support.powers[k] == key && (a[k] = g)
        end
    end
    return a
end

# A dense parameter vector includes slots for terms above the actual
# degree. Leave these slots zero on all three legs of a petal.
struct DegreeSampler
    degrees::Vector{Int}
end
function (sampler::DegreeSampler)(rng::Seed, p::Point)
    support = active[].support
    a = zeros(ComplexF64, length(p))
    for i in eachindex(sampler.degrees)
        scale = 0.0
        for k in slots(support, i)
            sum(support.powers[k]) > sampler.degrees[i] && continue
            z = complex(2uniform!(rng) - 1, 2uniform!(rng) - 1)
            a[k] = z
            scale = max(scale, abs(z))
        end
        for k in slots(support, i)
            a[k] /= scale
        end
    end
    return a
end

struct Root
    path::Vector{Point}
    index::Int
    loop::Int
    kind::Int32
    winding::Int32
    accuracy::Float64
    routes::Int32
    parts::Matrix{Float64}
    residual::Float64
    relative::Float64
    box::ProofBox
end
mutable struct Statistics
    legs::Int
    steps::Int
    failed::Int
    loops::Int
    unresolved::Int
    infinite::Int
end
Statistics() = Statistics(0, 0, 0, 0, 0, 0)
struct Result
    names::Vector{Int}
    degrees::Vector{Int}
    bound::Int
    roots::Vector{Root}
    stats::Statistics
    certified::Bool
end
Result() = Result(Int[], Int[], 0, Root[], Statistics(), false)

function residual(c, x)
    support = active[].support
    worst = relative = 0.0
    for i in eachindex(x)
        v = 0.0 + 0.0im
        size = 0.0
        for k in slots(support, i)
            z = c[k]
            iszero(z) && continue
            for j in eachindex(x)
                d = support.powers[k][j]
                if d <= 3
                    for _ in 1:d
                        z *= x[j]
                    end
                else
                    z *= positive_power(x[j], d)
                end
            end
            v += z
            size += abs(z)
        end
        err = abs(v)
        isfinite(size) && isfinite(err) || return Inf, Inf
        worst = max(worst, err)
        relative = max(relative, err / max(1.0, size))
    end
    return worst, relative
end

function components(n)
    return @static if HomotopyContinuation.EXTENDED_TRACKING
        a = zeros(2n, Int(endpoint_limbs()))
        for j in axes(a, 2), i in axes(a, 1)
            a[i, j] = coordinate_limb(Int32(i - 1), Int32(j - 1))
        end
        a
    else
        zeros(0, 0)
    end
end

function _parts_close(parts_a::Matrix{Float64}, parts_b::Matrix{Float64})
    size(parts_a) == size(parts_b) && size(parts_a, 2) >= 2 || return nothing
    n2, nlimbs = size(parts_a)
    tol = nlimbs >= 4 ? 1.0e-24 : 1.0e-13
    for i in 1:n2
        # Compare high+low limbs without cancelling the leading limb in Float64
        dh = parts_a[i, 1] - parts_b[i, 1]
        dl = parts_a[i, 2] - parts_b[i, 2]
        scale = max(1.0, abs(parts_a[i, 1]), abs(parts_b[i, 1]))
        abs(dh + dl) <= tol * scale || return false
    end
    return true
end

# Singular endpoints and ill-conditioned points may not have a Newton
# estimate. Retain them as numerical results. Never merge disjoint proofs.
function duplicate_index!(s, f, roots, x, box, parts)
    numerical_match = false
    if kind[] == 1
        p = s.pool
        cand = HomotopyContinuation.Monodromy.prepare_candidate(
            :kantorovich, :mild, false, false, p.scale, p.scale_init,
            nothing, s.duplicates, x, nothing, f.target
        )
        if cand.ok
            status, _, _ = HomotopyContinuation.Monodromy.commit_numerical_candidate!(p, cand, 1, Int[])
            numerical_match = status === :duplicate
        end
    end
    for (i, r) in enumerate(roots)
        if box.radius > 0 && r.box.radius > 0
            separate(box, r.box) && continue
        end
        ext_cmp = _parts_close(parts, r.parts)
        if ext_cmp !== nothing
            ext_cmp && return i
            continue
        end
        y = last(r.path)
        close = true
        for j in eachindex(x)
            close &= abs(x[j] - y[j]) <= 1.0e-7 * max(1.0, abs(y[j]), abs(x[j]))
        end
        (close || (numerical_match && HomotopyContinuation.Monodromy.wnorm_diff(x, y, s.pool.scale) <= 1.0e-7)) && return i
    end
    return 0
end

function path!(roots, stats, f, method, start, legs, index)
    n = length(start)
    s = active[]
    path = Point[start]
    for k in eachindex(legs)
        a, b = legs[k]
        copyto!(s.start, last(path))
        HomotopyContinuation.retarget_homotopy!(s.T.homotopy, a, b)
        count = k == length(legs) ? final!(s, method) : direct!(s)
        stats.legs += 1
        if count < 0
            stats.failed += 1
            stats.unresolved += count == -2
            stats.infinite += count == -3
            return Int(count)
        end
        stats.steps += count
        push!(path, copy(s.state.x))
    end
    x = last(path)
    err, rel = residual(f.coefficients, x)
    if !(rel <= 1.0e-10 && last(residual(f.target, x)) < 1.0e-10)
        stats.failed += 1
        return -5
    end
    box = if kind[] == 1
        @static if HomotopyContinuation.EXTENDED_TRACKING
            check_box!(s.proof, f.coefficients, x, extended[])
        else
            check_box!(s.proof, f.coefficients, x)
        end
    else
        ProofBox(x, 0.0, Int32(-1))
    end
    parts = components(n)
    existing = duplicate_index!(s, f, roots, x, box, parts)
    existing > 0 && return existing
    push!(
        roots,
        Root(
            path, index, stats.loops, kind[], winding[], accuracy[], s.E.routes,
            parts, err, rel, box
        )
    )
    return length(roots)
end

function finish(f, roots, stats)
    ok = !isempty(roots)
    for i in eachindex(roots)
        a = roots[i].box
        ok &= a.radius > 0
        for j in 1:(i - 1)
            ok &= separate(a, roots[j].box)
        end
    end
    return Result(variables[1:length(f.degrees)], f.degrees, f.bound, roots, stats, ok)
end

function reset_pool!(f)
    pool = active[].pool
    HomotopyContinuation.Monodromy.clear_pool!(pool)
    return copyto!(pool.p, f.target)
end

function start_points(f)
    unity = [ComplexF64[cispi(2 * k / d) for k in 0:(d - 1)] for d in f.degrees]
    return HomotopyContinuationCore.TotalDegreeStartSolutionsIterator(f.degrees, unity, f.bound)
end

# Use HomotopyContinuation's mixed-radix start iterator. A retry gets a new set of
# phases. Never combine two partial batches from different homotopies.
function _total_degree(f::Polynomial, rng::Seed, method::Int32)
    starts = start_points(f)
    best = Root[]
    stats = Statistics()
    for _ in 1:3
        reset_pool!(f)
        prev_failed = stats.failed
        prev_inf = stats.infinite
        legs = Leg[(start_parameters(f, rng), f.target)]
        roots = Root[]
        for i in 1:length(starts)
            path!(roots, stats, f, method, starts[i], legs, i - 1)
        end
        length(roots) > length(best) && (best = roots)
        non_inf_fail = (stats.failed - prev_failed) - (stats.infinite - prev_inf)
        (length(best) == f.bound || non_inf_fail == 0) && break
    end
    return finish(f, best, stats)
end

function _monodromy(f::Polynomial, rng::Seed, method::Int32)
    reset_pool!(f)
    roots = Root[]
    stats = Statistics()
    starts = start_points(f)
    for _ in 1:4
        legs = Leg[(start_parameters(f, rng), f.target)]
        path!(roots, stats, f, method, starts[1], legs, -1)
        # A singular endpoint cannot start a regular return path. Keep it
        # and look for a regular seed in this same start system. For example,
        # x³ - 3x + 2 and x³ - 1 share the root 1 for every choice of phase.
        if !isempty(roots) && first(roots).kind == 2
            for i in 2:length(starts)
                path!(roots, stats, f, method, starts[i], legs, -1)
                last(roots).kind == 1 && break
            end
            last(roots).kind == 2 && return finish(f, roots, stats)
        end
        isempty(roots) || break
    end
    sampler = DegreeSampler(f.degrees)
    stagnant = 0
    while 0 < length(roots) < f.bound && stats.loops < 24 && stagnant < 6
        stats.loops += 1
        before = length(roots)
        petal = HomotopyContinuation.Monodromy.make_petal_with_sampler(stats.loops, f.target, sampler, rng, false, 0)
        # New roots become starts on the next loop.
        for i in 1:length(roots)
            roots[i].kind == 1 || continue
            path!(roots, stats, f, method, last(roots[i].path), petal.legs, i - 1)
            length(roots) == f.bound && break
        end
        stagnant = length(roots) > before ? 0 : stagnant + 1
    end
    return finish(f, roots, stats)
end
