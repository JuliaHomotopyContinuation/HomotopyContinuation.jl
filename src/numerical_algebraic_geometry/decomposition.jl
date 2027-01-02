Base.@nospecializeinfer function _transport_records(
        W::WitnessSet, L::LinearSubspace;
        seed::Integer, workers::Int, @nospecialize(checkpoints), checkpoint_revision::Int,
        @nospecialize(intrinsic = :auto)
    )
    _transport_records_impl(W, L, UInt64(seed), workers, checkpoints, checkpoint_revision, intrinsic)
end

Base.@nospecializeinfer @noinline function _transport_records_impl(
        W::WitnessSet,
        L::LinearSubspace, seed::UInt64, workers::Int, @nospecialize(checkpoints),
        checkpoint_revision::Int, @nospecialize(intrinsic)
    )
    inputs = if !isnothing(checkpoints)
        key = (Checkpoints.content_hash(W.support), W.slice.A, W.slice.b, W.points, L.A, L.b, seed)
        intrinsic === :auto ? key : (key, intrinsic)
    end
    Checkpoints.geometry_stage(
        checkpoints, :move_slice, inputs,
        rs -> length(rs) == degree(W) && all(i -> rs[i].start == i, eachindex(rs));
        revision = checkpoint_revision
    ) do
        R = solve(
            W.support, W.points; start_subspace = W.slice, target_subspace = L, intrinsic,
            rng = Random.Xoshiro(seed), workers, verify = :all, targets = :all, certify = :none
        )
        R.records
    end
end

Base.@nospecializeinfer function _transport(
        W::WitnessSet, L::LinearSubspace;
        seed::Integer, workers::Int, @nospecialize(checkpoints), checkpoint_revision::Int,
        @nospecialize(intrinsic = :auto)
    )
    points, ok, _ = _transport_impl(W, L, UInt64(seed), workers, checkpoints, checkpoint_revision, intrinsic)
    points, ok
end

Base.@nospecializeinfer @noinline function _transport_impl(
        W::WitnessSet, L::LinearSubspace,
        seed::UInt64, workers::Int, @nospecialize(checkpoints), checkpoint_revision::Int,
        @nospecialize(intrinsic)
    )
    ambient_dim(W) == ambient_dim(L) && dim(W) == codim(L) ||
        throw(DimensionMismatch("incompatible target slice"))
    dim(W) == 0 && return copy.(W.points), true, W.records
    dim(W) == ambient_dim(W) && return _Point[L.u0], true, nothing
    records = _transport_records_impl(W, L, seed, workers, checkpoints, checkpoint_revision, intrinsic)
    chk = _OnSystemChecker(W.support, L)
    points = _Point[
        r.x for r in records if is_nonsingular(r) &&
            r.reverse ∉ (:mismatch, :failed) && _on_system(chk, r.x)
    ]
    points, length(points) == degree(W), records
end

"""
    move_slice(W, L; seed=0, threading=true, checkpoints=nothing, progress=false)

Track the witnesses to a new slice. Require one distinct regular endpoint
per start. An incomplete move throws an error and leaves `W` unchanged. If `W` is projective,
`L` must be a linear subspace without constant terms. Use `progress = true`
to show one panel for the move. `show_progress = false` also silences the
internal solve and certification.
"""
move_slice(W::WitnessSet, L::LinearSubspace; kwargs...) = _move_slice(W, L, true; kwargs...)

Base.@nospecializeinfer function _move_slice(
        W::WitnessSet, L::LinearSubspace, require_all::Bool;
        seed::Integer = 0,
        threading::Bool = true, workers::Int = default_workers(threading),
        @nospecialize(checkpoints = nothing), checkpoint_revision::Int = 1,
        certify_overdetermined::Bool = isnothing(W.square),
        @nospecialize(progress = nothing), @nospecialize(show_progress = nothing)
    )
    W.projective && !is_linear(L) && HCCore.affine_slice_error()
    option = Progress.option(progress, show_progress, false)
    Progress.with(option, :move_slice, W.system, seed) do
        _with_slice_blas(checkpoints) do
            _move_slice_impl(
                W, L, UInt64(seed), workers, checkpoints, checkpoint_revision,
                certify_overdetermined, require_all
            )
        end
    end
end

Base.@nospecializeinfer @noinline function _move_slice_impl(
        W::WitnessSet, L::LinearSubspace,
        seed::UInt64, workers::Int, @nospecialize(checkpoints), checkpoint_revision::Int,
        certify_overdetermined::Bool, require_all::Bool
    )
    points, ok, records = _transport_impl(W, L, seed, workers, checkpoints, checkpoint_revision, :auto)
    if !ok
        # A special affine slice can lose points at infinity (Breiding, Example 2.7).
        # Only drop those paths. Any other missing endpoint still invalidates the move.
        incomplete = ArgumentError("incomplete slice move ($(length(points))/$(degree(W)))")
        (require_all || W.projective || isempty(points)) && throw(incomplete)
        records = filter(records) do r
            !(is_at_infinity(r) && r.status === :at_infinity && r.reverse === :ok)
        end
        length(records) == length(points) || throw(incomplete)
    end
    square = _witness_square(W.support, L, certify_overdetermined || !ModelKit.is_polynomial(W.system))
    coverage = ok ? W.coverage : :partial
    V = _checked_set(W.system, W.support, L, points; coverage, workers, square, records)
    W.residual ? _residual_witness(V) : V
end

"""
    sample(W; seed = 0, kwargs...)

Move a witness set or pseudo-witness set to a fresh random slice and return the new set.
The keywords are those of [`move_slice`](@ref).
"""
Base.@nospecializeinfer function sample(@nospecialize(W); seed::Integer = 0, kwargs...)
    rng = Random.Xoshiro(UInt64(seed))
    slice = _random_slice(W, rng)
    move_slice(W, slice...; seed = rand(rng, UInt64), kwargs...)
end
_random_slice(W::WitnessSet, rng) =
    (rand_subspace(ambient_dim(W); codim = dim(W), affine = !W.projective, rng),)

# Every point in a positive-dimensional component is non-isolated.
# A uniqueness box of the unsliced equations can exclude the query even
# when the slice did not provide a complete set of witnesses. A nearby
# certified point alone is insufficient: the box must contain y itself.
function _isolated_query(W, y)
    dim(W) > 0 && size(W.support, 1) >= length(y) || return false
    c = only(certificates(certify(W.support, [y])))
    is_certified(c) || return false
    if !isnothing(c.arb_uniqueness)
        return all(i -> Bool(Arblib.contains(c.arb_uniqueness[i], Acb(y[i]))), eachindex(y))
    end
    return inside([CDisk(z, 0.0) for z in y], c.uniqueness)
end

@inline function _membership_check_record(
        r::PathResult, x_amb::Vector{ComplexF64},
        chk::_OnSystemChecker, @nospecialize(near), tol::Float64
    )
    r.reverse in (:mismatch, :failed) && return (false, false)
    if is_nonsingular(r) && _on_system(chk, x_amb)
        return (true, Bool(near(x_amb)))
    elseif r.status === :singular && r.kind === :singular && r.reverse === :ok &&
            !isnothing(r.endgame) &&
            r.endgame.confirmation in (:none, :singular_verified) &&
            isfinite(r.endgame.accuracy) && r.endgame.accuracy <= max(tol, 1.0e-8) &&
            _on_system(chk, x_amb; tol = max(tol, 1.0e-8))
        return (false, Bool(near(x_amb)))
    end
    return (false, false)
end

# As for slice monodromy, vary only the right hand side b = A*y.
struct _MembershipProof
    cache::CertifyCache
    A::Matrix{ComplexF64}
    p::Vector{ComplexF64}
end

# Never share mutable solver or certification workspaces between callers.
mutable struct _MembershipBatch
    pool::Union{Nothing, Base.RefValue{Any}}
    trace::Union{Nothing, Bool}
    proof::Union{Nothing, _MembershipProof}
    tried::Bool
end
function _MembershipBatch(W::WitnessSet)
    pool = 0 < degree(W) <= 8 ? Ref{Any}(nothing) : nothing
    return _MembershipBatch(pool, nothing, nothing, false)
end

# Each component has its own slice and its own trace verdict. Keep the
# component order used by _locate, including undecomposed witness sets.
_membership_batch(W::WitnessSet) = _MembershipBatch(W)
_membership_batch(D::NumericalIrreducibleDecomposition) = [_MembershipBatch(W) for W in D]

function _membership_trace(W, seed, workers, batch)
    isnothing(batch) && return _passes_trace_test(W, seed, workers)
    if isnothing(batch.trace)
        batch.trace = _passes_trace_test(W, seed, workers)
    end
    return batch.trace::Bool
end

# D distinct regular points persist under a small generic slice perturbation.
# If D attains the upper bound, no component of the expected dimension can be
# missing. A regular root of another square slice belongs to the represented set.
# A trace pass (or assume_complete) alone does not imply this for a component.
function _membership_proof(W::WitnessSet, seed::UInt64)
    0 < dim(W) < ambient_dim(W) && degree(W) > 0 && !W.residual &&
        W.coverage !== :partial && isnothing(W.square) && !isnothing(W.certification) &&
        length(W.support) == dim(W.slice) && ModelKit.is_polynomial(W.system) &&
        W.system == W.support || return nothing
    F = W.support
    degree(W) == checked_bezout_product(degrees(F)) || return nothing
    G, p = HCCore.slice_equations(F, W.slice)
    cache = certify_cache(G)
    # Recheck the current points and slice. Both contain mutable arrays.
    C = certify(
        G, W.points, p; cache, level = :mild, refine_solution = false,
        workers = 1, show_progress = false
    )
    ndistinct_certified(C) == degree(W) && distinctness_proven(C) || return nothing
    L = rand_subspace(
        zeros(ComplexF64, ambient_dim(W)); codim = dim(W), real = false,
        rng = Random.Xoshiro(seed)
    )
    return _MembershipProof(cache, L.A, HCCore.subspace_to_params(L))
end

function _membership_proof!(batch::_MembershipBatch, W, seed)
    if !batch.tried
        batch.proof = _membership_proof(W, seed)
        batch.tried = true
    end
    return batch.proof
end

function _certified_membership(proof::_MembershipProof, y, radius)
    (; cache, A, p) = proof
    m = length(y) - size(A, 1)
    LinearAlgebra.mul!(view(p, (length(A) + 1):length(p)), A, y)
    # Exclude only on an equation of the variety. The slice rows do not
    # constrain membership in the variety itself.
    for i in eachindex(y)
        cache.xb[i] = CDisk(y[i], radius)
    end
    ModelKit.execute!(cache.rb, cache.eval_ball, cache.xb, p)
    for i in 1:m
        z = cache.rb[i]
        isfinite(z) && abs_down(z.m) > z.r && return :nonmember
    end
    c = certify_endpoint!(
        cache, y, p, 1; level = :mild, refine_solution = false,
        real_system = false
    )
    is_certified(c) && isnothing(c.arb_enclosure) || return :inconclusive
    all(i -> disk_mag(c.enclosure[i] - CDisk(y[i])) <= radius, eachindex(y)) ||
        return :inconclusive
    return :member
end

function _membership_solver(H, workers)
    options, retrack, _, endgame, deflation, detours =
        resolve_solve_options(H, :all, :default, nothing, nothing, :none, :auto, nothing, :default)
    pool = build_solver_pool(H, options, retrack, :all, :none, endgame, workers)
    return (; H, pool, options, retrack, endgame, deflation, detours)
end

function _membership_move(solver, starts, workers)
    (; H, pool, options, retrack, endgame, deflation, detours) = solver
    return solve_core(
        H, starts; targets = :all, profile = :default, options, retrack,
        verify = :all, certify = :none, endgame, deflation, detours, expected = nothing,
        rtol = 1.0e-6, workers, pool
    )
end

# Reuse one private homotopy and solver pool for successive small membership moves.
# The same seed gives the same slice twist on every worker, as in the one-shot solve.
function _membership_records!(cache, W, L, seed, workers, intrinsic = :auto)
    if isnothing(cache[])
        H = linear_subspace_homotopy(W.support, W.slice, L; intrinsic, rng = Random.Xoshiro(seed))
        cache[] = _membership_solver(H, min(workers, degree(W)))
    else
        for H in cache[].pool.Hs
            retarget_subspaces!(unwrap_homotopy(H), W.slice, L; rng = Random.Xoshiro(seed))
        end
    end
    H = cache[].H
    ext = H isa ExtrinsicSubspaceHomotopy
    starts = ext ? W.points : _Point[start_coordinates(H, p) for p in W.points]
    R = _membership_move(cache[], starts, workers)
    return ext ? R.records : ambient_result(R, H, L, :none, :default; starts = W.points).records
end

function _membership_chunk!(regular, solver, coords, ci, chk, @nospecialize(near), tol)
    H = solver.H
    lo = (ci - 1) * BATCH_W + 1
    hi = min(length(coords), ci * BATCH_W)
    R = _membership_move(solver, coords[lo:hi], 1)
    for r in R.records
        x = H isa ExtrinsicSubspaceHomotopy ? r.x :
            (isnothing(r.x_ext) ? target_extrinsic(H, r.x) : ComplexF64.(target_extrinsic(H, r.x_ext)))
        is_reg, hit = _membership_check_record(r, x, chk, near, tol)
        hit && return true
        is_reg && push!(regular, x)
    end
    return false
end

Base.@nospecializeinfer @noinline function _transport_membership(
        W::WitnessSet, L::LinearSubspace,
        @nospecialize(near), tol::Float64, seed::UInt64, workers::Int, @nospecialize(checkpoints),
        checkpoint_revision::Int, @nospecialize(intrinsic), @nospecialize(cache = nothing)
    )
    dim(W) == 0 && return copy.(W.points), true, any(near, W.points)
    dim(W) == ambient_dim(W) && return _Point[L.u0], true, near(L.u0)
    D = degree(W)

    # Stop on the first verified match. Otherwise keep every endpoint in start order.
    if isnothing(checkpoints) && D > BATCH_W
        H = linear_subspace_homotopy(W.support, W.slice, L; intrinsic, rng = Random.Xoshiro(seed))
        coords = H isa ExtrinsicSubspaceHomotopy ? W.points : _Point[start_coordinates(H, s) for s in W.points]
        n_chunks = cld(D, BATCH_W)
        nw = D >= 48 ? max(1, min(workers, Threads.nthreads(:default), cld(n_chunks, 2))) : 1
        solver = _membership_solver(H, 1)
        chk = _OnSystemChecker(W.support, L)
        regular = sizehint!(_Point[], D)
        if nw == 1
            for ci in 1:n_chunks
                _membership_chunk!(regular, solver, coords, ci, chk, near, tol) && return _Point[], false, true
            end
        else
            found = Threads.Atomic{Bool}(false)
            parts = [_Point[] for _ in 1:n_chunks]
            work = [
                k == 1 ? (solver, chk) :
                    (_membership_solver(worker_homotopy(H), 1), _worker_on_system_checker(chk)) for k in 1:nw
            ]
            each_chunk(work, n_chunks) do (sw, cw), ci
                found[] && return
                _membership_chunk!(parts[ci], sw, coords, ci, cw, near, tol) && (found[] = true)
            end
            found[] && return _Point[], false, true
            foreach(part -> append!(regular, part), parts)
        end
        return regular, length(regular) == D, false
    end

    # A linear pair can require a new chart. Large shifts can change the coordinate system.
    records = if !isnothing(cache) && !(is_linear(W.slice) && is_linear(L)) &&
            !large_subspace_shift(W.slice, L)
        _membership_records!(cache, W, L, seed, workers, intrinsic)
    else
        _transport_records_impl(W, L, seed, workers, checkpoints, checkpoint_revision, intrinsic)
    end
    chk = _OnSystemChecker(W.support, L)
    regular = _Point[]
    matched = false
    for r in records
        is_reg, hit = _membership_check_record(r, r.x, chk, near, tol)
        is_reg && push!(regular, r.x)
        hit && (matched = true)
    end
    regular, length(regular) == D, matched
end

"""
    membership(W, x; assume_complete=false, tol=1e-8, ...)

Test whether the point `x` lies on the variety of `W`. A point off the equations is a
`:nonmember`. A match with a witness point gives `:member`. For a projective variety
every nonzero multiple of `x` gives the same result.

If the certified witnesses attain a degree bound, the solver can test a slice through
`x` directly. A certified root within tolerance gives `:member`. An equation that excludes
the entire tolerance region gives `:nonmember`. Otherwise the solver moves the witness
slice. A path that ends at `x` gives `:member`. To return `:nonmember` after a move, the
solver checks that every path arrived at a distinct regular point and none matched.
For a supplied or partial sample without a trace verdict, it also checks two slice
directions. `assume_complete = true` skips only this trace check.

The result is `:inconclusive` if the available evidence cannot decide membership.
The tolerance `tol` is numerical. A close match does not prove exact equality.
Use `progress` or `show_progress` to report the number of points checked.
"""
function membership(
        W::WitnessSet, x::AbstractVector;
        progress = nothing, show_progress = nothing, kwargs...
    )
    return _membership_one(W, progress, show_progress) do
        _membership_status(W, x; kwargs...)
    end
end

# Count each query once, even when it needs several component tests.
function _membership_one(f, W, progress, show_progress)
    option = Progress.option(progress, show_progress, false)
    return Progress.with(option, :membership, W.system, nothing, :membership) do
        answer = f()
        Progress.batch(:membership, 1, 1)
        answer
    end
end

Base.@nospecializeinfer function _membership_status(
        W::WitnessSet, @nospecialize(x::AbstractVector),
        @nospecialize(cache = nothing), comparison = nothing;
        assume_complete::Bool = false, tol::Real = 1.0e-8, seed::Integer = 0,
        threading::Bool = true, workers::Int = default_workers(threading),
        @nospecialize(checkpoints = nothing), checkpoint_revision::Int = 1
    )
    length(x) == ambient_dim(W) || throw(DimensionMismatch("invalid point dimension"))
    tol_f = Float64(tol)
    isfinite(tol_f) && tol_f > 0 && all(isfinite, x) ||
        throw(ArgumentError("expected finite point and positive finite tolerance"))
    x = HCCore.on_chart(W, x)
    isnothing(x) && return :inconclusive
    tolerance = something(comparison, tol_f)
    with_single_blas_thread() do
        _membership_impl(
            W, _Point(x), assume_complete, tolerance, UInt64(seed), workers, checkpoints,
            checkpoint_revision, cache
        )
    end
end

Base.@nospecializeinfer @noinline function _membership_impl(
        W::WitnessSet, y::Vector{ComplexF64},
        assume_complete::Bool, tolerance::Union{Float64, Tuple{Float64, Float64}}, seed::UInt64,
        workers::Int, @nospecialize(checkpoints), checkpoint_revision::Int, @nospecialize(cache = nothing)
    )
    # The status API applies a unit scale floor. The Boolean API uses the v2 radius.
    scale = LinearAlgebra.norm(y, Inf)
    if tolerance isa Float64
        tol = tolerance
        radius = tol * max(1.0, scale)
    else
        atol, rtol = tolerance
        radius = max(atol, rtol * scale)
        tol = radius / max(1.0, scale)
    end
    if !ModelKit.is_polynomial(W.system)
        # A pole of the original equations can belong to the polynomial closure; enclose a
        # tol-scaled ball around y so irrational poles cannot escape Float64 rounding.
        mag = Arblib.Mag(radius)
        Y_ball = AcbRefVector(length(y); prec = 192)
        for i in eachindex(y)
            Y_ball[i] = Acb(y[i]; prec = 192)
            Arblib.add_error!(Y_ball[i], mag)
        end
        all(isfinite, ModelKit.exact_system(W.system)(Y_ball)) || return :nonmember
    end
    terms = isnothing(cache) ? nothing : Certification.row_terms(W.support)
    _on_system(W.support, y; tol, terms) || return :nonmember
    near(p) = all(i -> abs(p[i] - y[i]) <= radius, eachindex(p, y))
    any(near, W.points) && return :member
    if isnothing(checkpoints)
        proof = isnothing(cache) ? _membership_proof(W, seed) : _membership_proof!(cache, W, seed)
        if !isnothing(proof)
            status = _certified_membership(proof, y, radius)
            status === :inconclusive || return status
        end
    end
    L = rand_subspace(y; codim = dim(W), real = false, rng = Random.Xoshiro(seed))
    pool = isnothing(cache) ? nothing : cache.pool
    # A single witness can select just one of two nearby lines. In local
    # coordinates a path can switch lines and still pass the reverse check.
    intrinsic = degree(W) == 1 && !W.projective && W.coverage !== :degree_bound ? false : :auto
    points, ok, matched = _transport_membership(
        W, L, near, tol, seed, workers, checkpoints,
        checkpoint_revision, intrinsic, pool
    )
    matched && return :member
    if !ok && intrinsic === :auto
        # A local coordinate chart can lose rank at the requested point.
        # Retry in ambient coordinates before reporting an incomplete move.
        points, ok, matched = _transport_membership(
            W, L, near, tol, seed, workers, checkpoints,
            checkpoint_revision, false
        )
        matched && return :member
    end
    if !ok && 0 < dim(W) < ambient_dim(W)
        # For regular query points, a 1-path reverse move back to W.slice can confirm membership
        # even when another forward path failed. Otherwise retry with a fresh slice L₂ through y.
        _returns_to_witness_impl(
            W, y, seed, false, workers, checkpoints,
            checkpoint_revision, tol, intrinsic
        ) && return :member
        seed2 = xor(seed, 0x6a09e667f3bcc909)
        L2 = rand_subspace(y; codim = dim(W), real = false, rng = Random.Xoshiro(seed2))
        points2, ok2, matched2 = _transport_membership(
            W, L2, near, tol, seed2, workers,
            checkpoints, checkpoint_revision, false
        )
        matched2 && return :member
        if ok2
            L, points, ok = L2, points2, true
        end
    end
    # Without a hit, the move only decides if no witness points are missing.
    if !ok || !(assume_complete || W.coverage === :degree_bound || _membership_trace(W, seed, workers, cache))
        return _isolated_query(W, y) ? :nonmember : :inconclusive
    end
    F, p = HCCore.slice_equations(W.support, L)
    C = certify(F, points, p; workers)
    ndistinct_certified(C) == degree(W) && distinctness_proven(C) ? :nonmember : :inconclusive
end

function _passes_trace_test(W::WitnessSet, seed, workers::Int)
    is_irreducible(W) === true && return true
    # A finite set has no moving slice. It is given by its points.
    dim(W) == 0 && return W.coverage !== :partial
    W.trace_status === :certified_incomplete && return false
    if W.coverage in (:supplied, :partial)
        # A symmetric subset can pass every parallel translation. The
        # missing points must not become false negatives in membership.
        err = _two_orientation_trace_error(W.support, W.points, W.slice; seed, workers)
        err < 1.0e-6 || return false
        if degree(W) == 1 && err > 1.0e-18
            F_slice = HCCore.build_slice_system(W.support, codim(W.slice), Random.Xoshiro(seed))
            return is_linear_component(
                HCCore.evaluator(W.support), F_slice,
                HCCore.subspace_to_params(W.slice), only(W.points), codim(W.slice); seed = UInt64(seed)
            )
        end
        return true
    end
    return trace_test(W; seed, workers, polish = true) < 1.0e-6
end

"""
    membership(point, W; atol=1e-14, rtol=sqrt(eps()))
    membership(points, W; atol=1e-14, rtol=sqrt(eps()))

Return a Boolean or `missing` if the test is inconclusive. Use `membership(W, point)`
for the explicit status. An incomplete slice cannot establish nonmembership.
`point in W` returns a Boolean and throws an error if the test is inconclusive.
By default, the comparison radius is `max(atol, rtol * norm(point, Inf))` on
the affine chart, as in v2. A zero radius requires exact equality of the computed
coordinates. To use the status API's tolerance instead, specify a positive finite
`tol` and omit `atol` and `rtol`.
"""
function membership(
        x::AbstractVector{<:Number}, W::WitnessSet;
        progress = nothing, show_progress = nothing, kwargs...
    )
    return _membership_one(W, progress, show_progress) do
        _membership_answer(x, W; kwargs...)
    end
end

function _membership_answer(
        x, W::WitnessSet, cache = nothing;
        workers = nothing, threading = nothing, atol = nothing, rtol = nothing, kwargs...
    )
    comparison = if haskey(kwargs, :tol)
        isnothing(atol) && isnothing(rtol) || throw(ArgumentError("use either tol or atol and rtol"))
        nothing
    else
        a, b = Float64(something(atol, 1.0e-14)), Float64(something(rtol, sqrt(eps())))
        isfinite(a) && a >= 0 && isfinite(b) && b >= 0 ||
            throw(ArgumentError("expected finite nonnegative tolerances"))
        (a, b)
    end
    status = _membership_status(W, x, cache, comparison; workers = worker_count(workers, threading), kwargs...)
    return status === :inconclusive ? missing : status === :member
end
function membership(
        xs::AbstractVector{<:AbstractVector}, W::Union{WitnessSet, NumericalIrreducibleDecomposition};
        progress = nothing, show_progress = nothing, kwargs...
    )
    option = Progress.option(progress, show_progress, false)
    return Progress.with(option, :membership, W.system, nothing, :membership) do
        n = length(xs)
        with_single_blas_thread() do
            cache = n > 1 && isnothing(get(kwargs, :checkpoints, nothing)) &&
                !(option isa Function) ? _membership_batch(W) : nothing
            map(enumerate(xs)) do (i, x)
                r = _membership_answer(x, W, cache; kwargs...)
                Progress.batch(:membership, i, n)
                r
            end
        end
    end
end

# Internal geometry operations need all three statuses. Preserve the same
# checks as scalar membership and keep nested solves off the caller's panel.
function _membership_statuses(
        W::WitnessSet, points, cache = _MembershipBatch(W);
        workers, seed = 0, tol = 1.0e-8, assume_complete = false
    )
    return Progress.with(false, :membership, W.system, nothing, :membership) do
        with_single_blas_thread() do
            Symbol[_membership_status(W, p, cache; workers, seed, tol, assume_complete) for p in points]
        end
    end
end

_membership_error() = throw(
    ArgumentError(
        "the membership test is inconclusive. " *
            "`membership(W, x)` returns the status without an error"
    )
)
function Base.in(x::AbstractVector{<:Number}, W::WitnessSet)
    status = membership(W, x)
    return status === :inconclusive ? _membership_error() : status === :member
end

"""
    membership(D::NumericalIrreducibleDecomposition, x; ...)

Return `:member` if a component of `D` contains the point `x`, `:nonmember` if no component
contains it, and `:inconclusive` if a test is not decided. The result is also
`:inconclusive` if `x` satisfies the equations and no component contains it. Then `D` does
not contain all components, for example because of `max_codim`.
"""
function membership(
        D::NumericalIrreducibleDecomposition, x::AbstractVector{<:Number};
        progress = nothing, show_progress = nothing, kwargs...
    )
    return _membership_one(D, progress, show_progress) do
        first(_locate(D, x; first_only = true, kwargs...))
    end
end

function _locate(
        D::NumericalIrreducibleDecomposition, x, caches = nothing;
        first_only = false, tol::Real = 1.0e-8, kwargs...
    )
    length(x) == nvariables(D.system) || throw(DimensionMismatch("invalid point dimension"))
    hits, undecided = WitnessSet[], 0
    for (i, W) in enumerate(D)
        cache = isnothing(caches) ? nothing : caches[i]
        status = _membership_status(W, x, cache; tol, kwargs...)
        status === :inconclusive && (undecided += 1)
        status === :member || continue
        push!(hits, W)
        first_only && return :member, hits, undecided
    end
    isempty(hits) || return :member, hits, undecided
    y = HCCore.on_chart(D.system, x)
    missed = ModelKit.is_polynomial(D.system) && (isnothing(y) || _on_system(D.system, y; tol))
    return undecided > 0 || missed ? :inconclusive : :nonmember, hits, undecided
end

"""
    membership(point, D::NumericalIrreducibleDecomposition; ...)
    membership(points, D::NumericalIrreducibleDecomposition; ...)

Return the components of `D` that contain the point as a vector of witness sets. For a
vector of points, return one such vector for each point. A warning tells you if a test was
inconclusive. `point in D` returns a Boolean and throws an error in this case.

```julia
@var x y
D = nid([x * y]; projective = false)
membership([0, 0], D) # both lines
membership([0, 3], D) # the line x = 0
[1, 1] in D           # false
```
"""
function membership(
        x::AbstractVector{<:Number}, D::NumericalIrreducibleDecomposition;
        progress = nothing, show_progress = nothing, kwargs...
    )
    return _membership_one(D, progress, show_progress) do
        _membership_answer(x, D; kwargs...)
    end
end
function _membership_answer(
        x, D::NumericalIrreducibleDecomposition, caches = nothing;
        workers = nothing, threading = nothing, kwargs...
    )
    status, hits, undecided = _locate(D, x, caches; workers = worker_count(workers, threading), kwargs...)
    if undecided > 0
        @warn "the membership test is inconclusive for $(Printing.count_string(undecided, "component"))"
    elseif status === :inconclusive
        @warn "the point satisfies the equations, but no component contains it. The decomposition can be incomplete"
    end
    return hits
end
function Base.in(x::AbstractVector{<:Number}, D::NumericalIrreducibleDecomposition)
    status = membership(D, x)
    return status === :inconclusive ? _membership_error() : status === :member
end

function _compatible_partition(first, second)
    return all(eachindex(first.components)) do i
        group = first.components[i]
        incomplete = haskey(first, :trace_statuses) && first.trace_statuses[i] === :certified_incomplete
        any(second.components) do candidate
            # A later numerical trace pass cannot undo a proved nonzero
            # trace defect for exactly the same orbit.
            if first.verified[i]
                group == candidate
            else
                issubset(group, candidate) && (!incomplete || length(candidate) > length(group))
            end
        end
    end
end

_can_square(W::WitnessSet, certified_tracking::Bool) =
    !certified_tracking && length(W.support) > dim(W.slice)
_can_square(_, ::Bool) = false

# Try a new family of loops, or square an overdetermined system for
# ordinary tracking. Never replace certified tracking by a numerical test.
Base.@nospecializeinfer @noinline function _retry_partition_impl(
        W::WitnessSet,
        @nospecialize(first), seed::UInt64, certified_tracking::Bool, max_loops_no_progress::Int,
        workers::Int, @nospecialize(checkpoints), checkpoint_revision::Int, trace_tol::Float64;
        max_loops::Int = default_loops(false), square::Bool = _can_square(W, certified_tracking)
    )
    system = W.support
    retry_seed = xor(seed, 0x7d826a2745d19b31)
    if square
        fixed = _square_rows(W.support, dim(W.slice), Random.Xoshiro(seed))
        system = System(fixed, variables(W.support))
        F, p = HCCore.slice_equations(system, W.slice)
        C = certify(F, W.points, p; workers)
        ndistinct_certified(C) == degree(W) && distinctness_proven(C) || return first
        retry_seed = seed
    end
    _retry_partition_with(
        first, max_loops_no_progress, max_loops, retry_seed; square,
        system
    ) do seed, limit
        _run_partition(
            W, nothing, false, trace_tol, limit, workers, checkpoints,
            checkpoint_revision, seed, certified_tracking, true; system, square = nothing,
            max_loops
        )
    end
end

# One monodromy partition of the points of `W`. A supplied or incomplete
# sample can itself be a strict subset of one component.
Base.@nospecializeinfer function _run_partition(
        W::WitnessSet, @nospecialize(discoveries),
        conjugation::Bool, trace_tol::Float64, limit::Int, workers::Int, @nospecialize(checkpoints),
        checkpoint_revision::Int, seed::UInt64, certified_tracking::Bool, combinatorial::Bool;
        system::System = W.support, @nospecialize(square = W.square),
        check_whole::Bool = W.coverage in (:supplied, :partial), stop::Symbol = :never,
        max_loops::Int = default_loops(false)
    )

    monodromy_decompose_dispatch!(
        HCCore.evaluator(system), copy.(W.points), W.slice,
        square, discoveries, conjugation, trace_tol, limit, workers, checkpoints,
        checkpoint_revision, seed, :auto, certified_tracking, :certified, combinatorial, check_whole;
        projective = W.projective, stop, max_loops
    )
end

# Run the partition again with new loops, `run(seed, limit)`, and keep the new result only
# if it verifies every group and refines the first one. Shared by witness sets and
# pseudo-witness sets.
function _retry_partition_with(
        run, first, max_loops_no_progress::Int, max_loops::Int,
        retry_seed::UInt64; square::Bool = false, system = nothing
    )
    limit = max_loops_no_progress >= 0 ? max_loops_no_progress : max_loops
    Progress.emit(:retry; action = square ? :square_system : :new_loops, limit)
    second = run(retry_seed, limit)
    accepted = all(second.verified) && _compatible_partition(first, second)
    history = haskey(first, :recovery) ? (; first.recovery) : (;)
    return merge(
        accepted ? second : first, history, (;
            retry = (; square, system, retry_seed, limit, first, second, accepted),
            loops = first.loops + second.loops, tracked_paths = first.tracked_paths + second.tracked_paths,
        )
    )
end

# Trace status of each group of a partition result.
function _partition_statuses(info)
    union_members = hasproperty(info, :trace_unions) && !isempty(info.trace_unions) ?
        Set{Int}(j for u in info.trace_unions for j in u.indices) : Set{Int}()
    return map(enumerate(info.components)) do (i, group)
        hasproperty(info, :trace_statuses) ? info.trace_statuses[i] :
            !info.verified[i] ? :inconclusive :
            any(j -> j in union_members, group) ? :trace_union : :heuristic_complete
    end
end

# Indices of the first `n` certified points and of all new points distinct from them.
# The new points must contain the first `n` again. Return nothing if that fails, if the first
# `n` are not certified and distinct, or if nothing is new.
function _new_certified_points(accept, C::CertificationResult, n::Int)
    old_classes = @view C.classes[1:n]
    all(!iszero, old_classes) || return nothing
    old = Set(old_classes)
    length(old) == n || return nothing
    found = Set(@view C.classes[(n + 1):end])
    issubset(old, found) || return nothing
    # Verify original boxes remain pairwise disjoint
    for i in 1:n, k in (i + 1):n
        disjoint(C.certificates[i].enclosure, C.certificates[k].enclosure) || return nothing
    end
    keep = collect(1:n)
    seen_cls = copy(old)
    for j in (n + 1):length(C.classes)
        cls = C.classes[j]
        (cls == 0 || cls in seen_cls) && continue
        cj = C.certificates[j]
        is_certified(cj) || continue
        accept(cj) || continue
        all(k -> disjoint(cj.enclosure, C.certificates[k].enclosure), keep) || continue
        push!(seen_cls, cls)
        push!(keep, j)
    end
    return length(keep) > n ? keep : nothing
end

# Prove containment and distinctness in a single comparison on the original
# slice. Keep the original labels first so that earlier orbits still apply.
function _recovered_witness(W, points; workers, equations = W.system)
    n = degree(W)
    isempty(points) && return nothing
    full = HCCore.sliced_system(W.support, W.slice)
    original = _numerator_system(equations)
    cands = _Point[x for x in points if _on_system(full, x) && _on_system(original, x)]
    isempty(cands) && return nothing
    combined = [W.points; cands]
    C = certify(_witness_equations(W), combined; workers)
    evaluator = original !== equations ? InterpretedSystem(ModelKit.exact_system(equations)) : nothing
    keep = _new_certified_points(C, n) do c
        isnothing(evaluator) || _in_rational_domain(evaluator, c)
    end
    isnothing(keep) && return nothing
    coverage = W.coverage === :partial ? :partial : :numerical
    square = isnothing(W.square) ? nothing : W.square.system
    return _witness_subset(W.system, W.support, W.slice, combined, C, keep, coverage; square)
end

Base.@nospecializeinfer @noinline function _search_witnesses_impl(
        W::WitnessSet, defect::Float64,
        workers::Int, max_loops_no_progress::Int, equations::System, @nospecialize(discoveries),
        seed::UInt64, trace_tol::Float64, @nospecialize(checkpoints), checkpoint_revision::Int
    )
    Progress.emit(:retry; action = :recover_witnesses, limit = max_loops_no_progress)
    # Return paths can already have reached new points. Keep them if
    # their certificates and original equations agree with this slice.
    extended = isnothing(discoveries) || isempty(discoveries) ? nothing :
        _recovered_witness(W, [W.points; discoveries]; workers, equations)
    starts = isnothing(extended) ? W.points : extended.points
    # Always track the original support. A projected witness needs only a
    # numerical search here. Recheck its square proof on return to the slice.
    M = monodromy_solve(
        W.support, starts, W.slice; workers, max_loops_no_progress,
        projective = false, certify = isnothing(W.square) ? :auto : :none, progress = false,
        seed, trace_tol, checkpoints, checkpoint_revision
    )
    V_m = !isnothing(extended) && nsolutions(M) <= degree(extended) ? extended :
        _recovered_witness(something(extended, W), solutions(M); workers, equations)
    V = isnothing(V_m) ? extended : V_m
    V, (;
            initial = degree(W), seeded = length(starts), found = isnothing(V) ? degree(W) : degree(V), status = M.status,
            trace_error = defect, paths = M.statistics.tracked_paths, cycles = M.statistics.completed_cycles,
        )
end

Base.@nospecializeinfer @noinline function _recover_partition_impl(
        @nospecialize(W),
        @nospecialize(first), @nospecialize(discoveries), seed::UInt64, workers::Int,
        @nospecialize(checkpoints), conjugation::Bool, checkpoint_revision::Int, trace_tol::Float64,
        max_loops_no_progress::Int, defect::Float64
    )
    max_loops = max(default_loops(false) - first.loops, 1)
    # This search has its own default. If it fails, the loops of the partition go on.
    rounds = max_loops_no_progress == default_loops(false) ? 15 : max_loops_no_progress
    V, search = _search_witnesses_impl(
        W, defect, workers, rounds, _equations(W),
        discoveries, seed, trace_tol, checkpoints, checkpoint_revision
    )
    # A larger sample on a special slice can still miss a point at infinity.
    # Check its new labels on a tilted slice before accepting the recovery.
    options = V isa WitnessSet ? (; check_whole = true) : (;)
    trial = isnothing(V) ? nothing :
        _run_partition(
            V, nothing, conjugation, trace_tol, max_loops_no_progress, workers,
            checkpoints, checkpoint_revision, seed, false, true; max_loops, options...
        )
    trace_ok = !isnothing(trial) && trial.whole_trace_error < trace_tol &&
        _compatible_partition(first, trial)
    accepted = trace_ok && all(trial.verified)
    recovery = (; search..., accepted, first, trial)
    paths = first.tracked_paths + recovery.paths + (isnothing(trial) ? 0 : trial.tracked_paths)
    loops = first.loops + (isnothing(trial) ? 0 : trial.loops)
    (trace_ok ? V : W), merge(trace_ok ? trial : first, (; recovery, tracked_paths = paths, loops))
end

# Search for missing points if loops have reached new points or the trace of all points fails.
Base.@nospecializeinfer @noinline function _recover_if_needed(
        @nospecialize(checked), @nospecialize(info), @nospecialize(discoveries), seed::UInt64,
        workers::Int, @nospecialize(checkpoints), conjugation::Bool, checkpoint_revision::Int,
        trace_tol::Float64, limit::Int
    )
    found_new = !isempty(discoveries)
    whole_err = Float64(get(info, :whole_trace_error, NaN))
    # A single failed trace translation yields NaN and must not blindly suppress recovery.
    if !found_new && !all(info.verified) && isnan(whole_err)
        whole_err = Float64(
            trace_test(
                checked; seed = xor(seed, 0xbb67ae8584caa73b),
                workers, polish = true
            )
        )
    end
    found_new || (!all(info.verified) && isfinite(whole_err) && whole_err >= trace_tol) ||
        return checked, info
    return _recover_partition_impl(
        checked, info, discoveries, seed, workers,
        checkpoints, conjugation, checkpoint_revision, trace_tol, limit, whole_err
    )
end

# Partition the points of a witness set, or the lifts of a pseudo-witness set. Search for
# missing points, then retry with new loops. The type of `checked` only enters through
# `_run_partition`, `_search_witnesses_impl`, `_retry_partition_impl` and `trace_test`.
Base.@nospecializeinfer @noinline function _partition_witness(
        @nospecialize(checked), seed::UInt64,
        workers::Int, @nospecialize(checkpoints), checkpoint_revision::Int, retry::Bool, recover::Bool,
        certified_tracking::Bool, trace_tol::Float64, max_loops_no_progress::Int, conjugation::Bool
    )
    limit = max_loops_no_progress < 0 ? default_loops(certified_tracking) : max_loops_no_progress
    # All attempts share the loops. An overdetermined system is soon replaced by a square one.
    left(info) = max(default_loops(false) - info.loops, 0)
    square = retry && _can_square(checked, certified_tracking)
    square && max_loops_no_progress < 0 && (limit = default_loops(true))
    search = recover && !certified_tracking && limit > 0 && checked.coverage !== :degree_bound
    discoveries = search ? _Point[] : nothing
    info = _run_partition(
        checked, discoveries, conjugation, trace_tol, limit, workers,
        checkpoints, checkpoint_revision, seed, certified_tracking, true; stop = search ? :incomplete : :never
    )
    search && (
        (checked, info) = _recover_if_needed(
            checked, info, discoveries, seed, workers,
            checkpoints, conjugation, checkpoint_revision, trace_tol, limit
        )
    )
    # The search found nothing. Split the known points. These loops can also reach new points.
    # If those cannot be added either, ignore them.
    for stop in (:new_points, :never)
        get(info, :incomplete, false) || break
        stopped = info
        empty!(discoveries)
        info = _run_partition(
            checked, discoveries, conjugation, trace_tol, limit, workers,
            checkpoints, checkpoint_revision, seed, certified_tracking, true; stop, max_loops = left(info)
        )
        info = merge(
            info, haskey(stopped, :recovery) ? (; stopped.recovery) : (;), (;
                loops = stopped.loops + info.loops,
                tracked_paths = stopped.tracked_paths + info.tracked_paths,
            )
        )
        stop === :new_points && !isempty(discoveries) || continue
        checked, info = _recover_if_needed(
            checked, info, discoveries, seed, workers,
            checkpoints, conjugation, checkpoint_revision, trace_tol, limit
        )
    end
    for squared in (square ? (true, false) : (false,))
        retry && !all(info.verified) && limit > 0 && left(info) > 0 || break
        # With a limit of the user there is one retry.
        squared || !square || max_loops_no_progress < 0 || break
        info = _retry_partition_impl(
            checked, info, seed, certified_tracking,
            certified_tracking ? limit : max_loops_no_progress, workers, checkpoints,
            checkpoint_revision, trace_tol; max_loops = left(info), square = squared
        )
    end
    checked, info
end

_equations(W::WitnessSet) = W.system

Base.@nospecializeinfer @noinline function _split_witness_impl(
        W::WitnessSet, seed::UInt64,
        workers::Int, @nospecialize(checkpoints), checkpoint_revision::Int, retry::Bool,
        recover::Bool, certified_tracking::Bool, trace_tol::Float64, max_loops_no_progress::Int,
        certify_overdetermined::Bool, conjugation::Bool
    )
    projected = !isnothing(W.square) && !certified_tracking && !certify_overdetermined
    # Public points can change. Recheck them against every row and establish
    # distinctness on the same equations that produced the witnesses.
    square = projected ? W.square.system : nothing
    checked = _checked_set(
        W.system, W.support, W.slice, W.points; workers, square,
        coverage = W.coverage, records = W.records
    )
    if dim(W) == 0 || dim(W) == ambient_dim(W)
        groups = [[j] for j in eachindex(W.points)]
        info = (;
            components = groups, trace_statuses = fill(:not_applicable, length(groups)),
            verified = trues(length(groups)), tracked_paths = 0, loops = 0,
        )
    else
        checked, info = _partition_witness(
            checked, seed, workers, checkpoints, checkpoint_revision,
            retry, recover, certified_tracking, trace_tol, max_loops_no_progress, conjugation
        )
    end
    # A later hypersurface cut must still account for the larger parent components.
    W.residual && (checked = _residual_witness(checked))
    out = WitnessSet[]
    statuses = _partition_statuses(info)
    for (i, group) in enumerate(info.components)
        status = statuses[i]
        coverage = dim(W) == 0 && !projected ? :degree_bound : W.coverage == :partial ? :partial : :numerical
        V = _witness_subset(
            W.system, W.support, W.slice, checked.points,
            _witness_certificates(checked), group, coverage, status; square, records = checked.records
        )
        push!(out, W.residual ? _residual_witness(V) : V)
    end
    checked, out, info
end

"""
    decompose(W; recover = true, conjugation = true, ...)

Split a witness set into irreducible components. Monodromy loops connect points of the same
component, and the trace test decides when a set of points is complete. If the trace of all
points does not vanish, the missing points are searched first.

Every connection is checked by certified path tracking if possible. Single points are decided
last, to give them time to merge: a point is accepted as a component of degree 1 if its tangent
space lies in the variety, or after 15 loops in which all remaining orbits are single points.
New points and new links to a point with vanishing trace restart this count. The search runs
for up to 1000 loops in total, or `max_loops_no_progress` loops without progress if this is
given. After 15 loops without progress it continues with new random slices.
Points that cannot be decided are returned with `is_irreducible(W) === :undecided`.

The returned decomposition
stores the accepted sample. The input stays unchanged. Set `recover = false`
to keep the original labels. Certified tracking never adds numerical points.
Set `conjugation = false` to use ordinary loops and two trace translations
for all numerical partitions. See [`monodromy_decompose!`](@ref HomotopyContinuation.Monodromy.monodromy_decompose!).
"""
Base.@nospecializeinfer function decompose(
        D::NumericalIrreducibleDecomposition;
        @nospecialize(progress = nothing), @nospecialize(show_progress = nothing),
        @nospecialize(workers = nothing), @nospecialize(threading = nothing),
        @nospecialize(checkpoints = nothing), checkpoint_revision::Int = 1,
        certified_tracking::Bool = false, retry::Bool = true, recover::Bool = retry,
        conjugation::Bool = true, trace_tol::Real = 1.0e-6,
        max_loops_no_progress::Union{Nothing, Int} = nothing,
        certify_overdetermined::Bool = false
    )
    progress = Progress.option(progress, show_progress)
    mlnp = isnothing(max_loops_no_progress) ? -1 : max_loops_no_progress
    _decompose_entry(
        D, progress, worker_count(workers, threading), checkpoints,
        checkpoint_revision, certified_tracking, retry, recover, conjugation,
        Float64(trace_tol), mlnp, certify_overdetermined
    )
end

Base.@nospecializeinfer @noinline function _decompose_entry(
        D::NumericalIrreducibleDecomposition,
        @nospecialize(progress), workers::Int, @nospecialize(checkpoints), checkpoint_revision::Int,
        certified_tracking::Bool, retry::Bool, recover::Bool, conjugation::Bool, trace_tol::Float64,
        max_loops_no_progress::Int, certify_overdetermined::Bool
    )::NumericalIrreducibleDecomposition
    return with_single_blas_thread() do
        Progress.with(progress, :decomposition, D.system, D.seed) do
            _decompose_impl(
                D, workers, checkpoints, checkpoint_revision, certified_tracking, retry,
                recover, conjugation, trace_tol, max_loops_no_progress, certify_overdetermined
            )
        end
    end::NumericalIrreducibleDecomposition
end

Base.@nospecializeinfer @noinline function _decompose_impl(
        D::NumericalIrreducibleDecomposition,
        workers::Int, @nospecialize(checkpoints), checkpoint_revision::Int, certified_tracking::Bool,
        retry::Bool, recover::Bool, conjugation::Bool, trace_tol::Float64, max_loops_no_progress::Int,
        certify_overdetermined::Bool
    )
    sets = WitnessSet[]
    out = WitnessSet[]
    reports = copy(D.reports)
    for (step, W) in enumerate(D.sets)
        Progress.emit(:partition; step, total = length(D.sets), dimension = dim(W), count = degree(W))
        checked, parts, info = _split_witness_impl(
            W, D.seed + UInt64(dim(W)), workers, checkpoints,
            checkpoint_revision, retry, recover, certified_tracking, trace_tol,
            max_loops_no_progress, certify_overdetermined, conjugation
        )
        push!(sets, checked)
        Progress.emit(
            :components; dimension = dim(W), degrees = degree.(parts),
            tested = 0 < dim(W) < ambient_dim(W), passed = all(info.verified)
        )
        append!(out, parts)
        push!(reports, (; stage = :partition, dimension = dim(W), result = info))
    end
    NumericalIrreducibleDecomposition(D.system, sets, out, reports, D.seed)
end

"""
Split one witness set and return a decomposition with the path reports.
For a vector of witness sets, return the component witnesses in input order.
"""
Base.@nospecializeinfer function decompose(
        sets::Union{WitnessSet, AbstractVector{WitnessSet}};
        seed::Union{Nothing, Integer} = nothing,
        @nospecialize(progress = nothing), @nospecialize(show_progress = nothing),
        @nospecialize(workers = nothing), @nospecialize(threading = nothing),
        @nospecialize(checkpoints = nothing), checkpoint_revision::Int = 1,
        certified_tracking::Bool = false, retry::Bool = true, recover::Bool = retry,
        conjugation::Bool = true, trace_tol::Real = 1.0e-6,
        max_loops_no_progress::Union{Nothing, Int} = nothing, certify_overdetermined::Bool = false
    )
    progress = Progress.option(progress, show_progress)
    nw = worker_count(workers, threading)
    mlnp = isnothing(max_loops_no_progress) ? -1 : max_loops_no_progress
    s = UInt64(solve_seed(seed, checkpoints))
    tol = Float64(trace_tol)
    function split_one(W)
        D = NumericalIrreducibleDecomposition(W.system, [W], WitnessSet[], NamedTuple[], s)
        _decompose_entry(
            D, progress, nw, checkpoints, checkpoint_revision,
            certified_tracking, retry, recover, conjugation, tol, mlnp, certify_overdetermined
        )
    end
    sets isa WitnessSet && return split_one(sets)
    out = WitnessSet[]
    for W in sets
        append!(out, components(split_one(W)))
    end
    out
end

# Clear denominators without adding an inverse variable. This preserves the
# ambient degree. Remove any witness whose certified box can meet a pole
# before partitioning. Keep the original equations for later domain checks.
function _numerator_system(original)
    ModelKit.is_polynomial(original) && return original
    rows = ModelKit.inline_defs(ModelKit.exact_system(original))
    fractions = ModelKit.get_num_den.(rows)
    all(pair -> all(ModelKit.is_polynomial, pair), fractions) ||
        throw(ArgumentError("expected polynomial or rational equations"))
    return System(first.(fractions), variables(original))
end

function _restrict_rational_domain(D, original)
    evaluator = InterpretedSystem(ModelKit.exact_system(original))
    sets = WitnessSet[]
    reports = copy(D.reports)
    for W in D.sets
        keep = [_in_rational_domain(evaluator, c) for c in certificates(W.certification)]
        coverage = all(keep) ? W.coverage : :partial
        push!(
            reports, (;
                stage = :domain, dimension = dim(W), coverage,
                unresolved = findall(!, keep),
            )
        )
        any(keep) || continue
        push!(
            sets, _witness_subset(
                original, W.support, W.slice, W.points,
                W.certification, findall(keep), coverage; records = W.records
            )
        )
    end
    return NumericalIrreducibleDecomposition(original, sets, WitnessSet[], reports, D.seed)
end

# Only `:slices` has these options.
_default_nid_method(; dimensions = nothing, start_system = :total_degree, endgame_options = :auto, _...) =
    isnothing(dimensions) && start_system === :total_degree && endgame_options === :auto ?
    :u_regeneration : :slices

"""
    numerical_irreducible_decomposition(F; method=:u_regeneration, seed=nothing, certify_overdetermined=false, ...)
    nid(F; ...)

Compute a numerical decomposition of the reduced zero set. Each call draws a new seed.
Use `seed = seed(D)` to repeat the computation of `D`. With checkpoints the default seed is zero.

If all equations are homogeneous, the variety lies in projective space, and all dimensions are
projective. Then the solutions are representatives on a random affine chart. Use
`projective = false` to decompose the affine cone.

```julia-repl
julia> @var x y z;

julia> degrees(nid([x^2 + y^2 - z^2]))
Dict{Int64, Vector{Int64}} with 1 entry:
  1 => [2]

julia> degrees(nid([x^2 + y^2 - z^2]; projective = false))
Dict{Int64, Vector{Int64}} with 1 entry:
  2 => [2]
```

Inspect
`reports` for unresolved paths and `trace_status` on each returned group.
The default `method=:u_regeneration` intersects with one equation after the other, see
[arXiv:2608.01966](https://arxiv.org/abs/2608.01966). `:regeneration` does the same with
products of linear forms. `:slices` solves each dimension independently. It is the default
if one of its options `dimensions`, `start_system` or `endgame_options` is used.

Regeneration does not find components with multiplicities. If it discards singular endpoints
that it cannot explain, the result is marked as partial. Then use `method=:slices`, or
`sorted=:randomized` if the components are reduced but an intermediate step is not.

`sorted=true` sorts the equations by increasing degree. `sorted=false` keeps their order and
`sorted=:randomized` replaces them by a random triangular system, see [`regenerate`](@ref).
`order` accepts a permutation of the equations instead.
Regeneration uses at most `max_trials_u_homotopy` (default 5) random slices for each
intersection. `warning=false` hides the warning if some paths fail in the last attempt.

The partition step can reuse complex conjugates for real systems.
Pass `conjugation = false` to disable reuse. See [`monodromy_decompose!`](@ref HomotopyContinuation.Monodromy.monodromy_decompose!).

HomotopyContinuation certifies the square subproblems and checks all residuals. Set
`certify_overdetermined = true` to require a common-zero proof when a slice
has more equations than variables. Without this proof, `certification(W)`
is `nothing` and `W.square` records the square system and its certificates.
Rational input and `certified_tracking = true` require the full proof.

For rational equations, HomotopyContinuation computes witnesses for the polynomial
numerators. It keeps a witness only if interval evaluation of the original
equations is finite on its root box. Inspect the `:domain` reports for
excluded or unresolved points. Degrees refer to the polynomial closure.

`progress=:auto` displays stages on an interactive stderr. Pass `false` for
silence, an IO for a log, `TerminalProgress` for a custom panel, or a
one-argument function for events. Set `max_loops_no_progress` to fix the
stagnation limit for both partition attempts (default 15, up to 30 on retry). It can also be
given as `monodromy_options = (; max_loops_no_progress = 10)`. There is only one progress display,
so `show_monodromy_progress` has no effect.
"""
Base.@nospecializeinfer function numerical_irreducible_decomposition(
        F;
        @nospecialize(method::Union{Nothing, Symbol} = nothing), seed::Union{Nothing, Integer} = nothing,
        @nospecialize(progress = :auto),
        @nospecialize(show_progress = nothing), @nospecialize(threading = nothing),
        @nospecialize(workers = nothing), @nospecialize(target_parameters = nothing),
        @nospecialize(checkpoints::Union{Nothing, Checkpoints.Destination} = nothing),
        checkpoint_revision::Int = 1, certified_tracking::Bool = false,
        certify_overdetermined::Bool = false, trace_tol::Real = 1.0e-6,
        max_loops_no_progress::Union{Nothing, Int} = nothing, retry::Bool = true,
        recover::Bool = retry, conjugation::Bool = true, fixed_rows::Int = 0,
        verify::Symbol = :none, start_system::Symbol = :total_degree,
        max_paths::Integer = typemax(Int), @nospecialize(dimensions = nothing),
        batch_size::Int = 64, max_codim::Union{Nothing, Integer} = nothing,
        @nospecialize(endgame_options = :auto), @nospecialize(order = nothing),
        @nospecialize(sorted::Union{Bool, Symbol} = true),
        max_trials_u_homotopy::Int = MAX_TRIALS_U_HOMOTOPY, warning::Bool = true,
        @nospecialize(projective::Union{Bool, Symbol} = :auto),
        @nospecialize(monodromy_options = (;)), @nospecialize(show_monodromy_progress = nothing), kwargs...
    )
    no_more_keywords(:nid, numerical_irreducible_decomposition, kwargs)
    seed = solve_seed(seed, checkpoints)
    progress_opt = Progress.option(progress, show_progress)
    nw = worker_count(workers, threading)
    method = something(method, _default_nid_method(; dimensions, start_system, endgame_options))
    if sorted !== true
        isnothing(order) || throw(ArgumentError("use either sorted or order"))
        sorted in (false, :randomized) || throw(ArgumentError("sorted must be true, false or :randomized"))
        # `:slices` always uses random combinations of all equations.
        method === :slices || (order = sorted === false ? :input : :randomized)
    end
    if hasproperty(monodromy_options, :max_loops_no_progress) && isnothing(max_loops_no_progress)
        max_loops_no_progress = monodromy_options.max_loops_no_progress
    end
    hasproperty(monodromy_options, :trace_tol) && (trace_tol = monodromy_options.trace_tol)
    F_sys = HCCore.projective_system(F, projective, seed, target_parameters)
    max_codim, fixed_rows = HCCore.chart_options(F_sys, max_codim, fixed_rows)
    mlnp = isnothing(max_loops_no_progress) ? -1 : max_loops_no_progress
    _nid_entry(
        F_sys, progress_opt, method, UInt64(seed), nw, checkpoints,
        checkpoint_revision, certified_tracking, certify_overdetermined, Float64(trace_tol),
        mlnp, retry, recover, conjugation, fixed_rows, verify, start_system, Int(max_paths),
        _normalize_dimensions(dimensions), batch_size, Int(max_codim), endgame_options, order,
        max_trials_u_homotopy, warning
    )
end

Base.@nospecializeinfer @noinline function _nid_entry(
        F::System, @nospecialize(progress),
        method::Symbol, seed::UInt64, workers::Int,
        @nospecialize(checkpoints), checkpoint_revision::Int, certified_tracking::Bool,
        certify_overdetermined::Bool, trace_tol::Float64, max_loops_no_progress::Int, retry::Bool,
        recover::Bool, conjugation::Bool, fixed_rows::Int, verify::Symbol, start_system::Symbol,
        max_paths::Int, @nospecialize(dimensions::Union{Nothing, Vector{Int}}), batch_size::Int,
        max_codim::Int, @nospecialize(endgame_options), @nospecialize(order), max_trials::Int,
        warning::Bool
    )
    with_single_blas_thread() do
        Progress.with(progress, method, F, seed) do
            _nid_impl(
                F, method, seed, workers, checkpoints, checkpoint_revision,
                certified_tracking, certify_overdetermined, trace_tol, max_loops_no_progress, retry,
                recover, conjugation, fixed_rows, verify, start_system, max_paths, dimensions,
                batch_size, max_codim, endgame_options, order, max_trials, warning
            )
        end
    end::NumericalIrreducibleDecomposition
end

@noinline _verify_decomposition_dispatch(
    D_dec::NumericalIrreducibleDecomposition, verify::Symbol, workers::Int,
    @nospecialize(checkpoints), checkpoint_revision::Int, trace_tol::Float64
)::NumericalIrreducibleDecomposition =
    verify_decomposition(
    D_dec; level = verify, workers, checkpoints,
    checkpoint_revision, trace_tol
).decomposition

Base.@nospecializeinfer @noinline function _nid_impl(
        original::System, method::Symbol,
        seed::UInt64, workers::Int, @nospecialize(checkpoints),
        checkpoint_revision::Int, certified_tracking::Bool, certify_overdetermined::Bool,
        trace_tol::Float64, max_loops_no_progress::Int, retry::Bool, recover::Bool,
        conjugation::Bool, fixed_rows::Int, verify::Symbol, start_system::Symbol, max_paths::Int,
        @nospecialize(dimensions::Union{Nothing, Vector{Int}}), batch_size::Int, max_codim::Int,
        @nospecialize(endgame_options), @nospecialize(order), max_trials::Int, warning::Bool
    )::NumericalIrreducibleDecomposition
    verify in (:none, :standard, :thorough, :paranoid) ||
        throw(ArgumentError("unknown verify level :$verify; expected :none, :standard, :thorough, or :paranoid"))
    F_num = _numerator_system(original)
    rational = F_num !== original
    # Certified paths and pole exclusion require full endpoint boxes.
    cert_od = certify_overdetermined || certified_tracking || rational
    D = if method === :slices
        isnothing(order) || throw(ArgumentError("order is only supported for regeneration methods"))
        Base.inferencebarrier(_witness_superset_impl)(
            F_num, nothing, seed, start_system, workers, checkpoints,
            checkpoint_revision, max_paths, dimensions, batch_size, retry, cert_od, max_codim,
            endgame_options, fixed_rows
        )::NumericalIrreducibleDecomposition
    elseif method in (:u_regeneration, :regeneration)
        isnothing(dimensions) || throw(ArgumentError("dimensions is only supported for method = :slices"))
        Base.inferencebarrier(_regenerate_impl)(
            F_num, method, seed, nothing, workers, checkpoints,
            checkpoint_revision, max_paths, certified_tracking, retry, batch_size, order,
            cert_od, max_codim, recover, trace_tol, max_loops_no_progress, fixed_rows,
            max_trials, warning
        )::NumericalIrreducibleDecomposition
    else
        throw(ArgumentError("unknown decomposition method $method"))
    end
    rational && (D = Base.inferencebarrier(_restrict_rational_domain)(D, original)::NumericalIrreducibleDecomposition)
    D_dec = _decompose_impl(
        D, workers, checkpoints, checkpoint_revision, certified_tracking,
        retry, recover, conjugation, trace_tol, max_loops_no_progress, cert_od
    )
    if verify !== :none
        return Base.inferencebarrier(_verify_decomposition_dispatch)(
            D_dec, verify, workers, checkpoints, checkpoint_revision, trace_tol
        )::NumericalIrreducibleDecomposition
    end
    return D_dec
end

"""Alias for `numerical_irreducible_decomposition`."""
const nid = numerical_irreducible_decomposition
