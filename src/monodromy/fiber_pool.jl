##########################################################################
## High-Throughput Incremental `FiberPool` + `SymmetryGroup` BFS Closure
##
## Features:
## - Unified box-aware `PackedKDTree` spatial index (`O(log N)` lookup and
##   insertion with zero-copy coordinate/radius access and `α = 3/4` rebalancing).
## - `O(n)` contraction-basin duplicate short-circuit (`x ∈ 0.5 * uniqueness[id]`
##   with accuracy guard) + rigorous Krawczyk uniqueness-box widening on new roots.
## - Allocation-free `CDisk`/`DDDisk` `:mild` Krawczyk + automatic `:full` Arb
##   escalation on lone uncertified endpoints and undecided overlapping pairs.
## - Scale-invariant Kantorovich `NewtonEstimate` mode when `certify = :none`.
## - True BFS `SymmetryGroup` orbit closure supporting both `g(x)` and `g(x, p)`
##   and seamless composition with Tier-1 tearing.
##########################################################################

struct _DistanceIndex{U}
    tree::U
    synced::Base.RefValue{Int}
end

const _PoolArrival = Tuple{Vector{ComplexF64}, Union{Nothing, TrackerResult}}

mutable struct FiberPool
    n::Int
    p::Vector{ComplexF64}
    mode::Symbol                         # :certified or :kantorovich
    cert_level::Symbol                   # :mild or :full
    auto_escalate_arb::Bool
    real_system::Bool
    scale::Vector{Float64}
    scale_init::Bool
    points::Vector{Vector{ComplexF64}}
    certs::Vector{SolutionCertificate}
    estimates::Vector{NewtonEstimate}
    point_to_orbit::Vector{Int}
    orbit_rep_point::Vector{Int}
    orbit_members::Vector{Vector{Int}}
    discovered_via::Vector{Int}
    # Point id => (start, last incoming segment), or (seed, nothing).
    arrivals::Dict{Int, _PoolArrival}
    index::PackedKDTree
    class_index::Union{Nothing, _BlockClassIndex, _DistanceIndex}
    lock::ReentrantLock
    # Points whose path to the base parameters has no regular endpoint (at infinity,
    # singular or excess). They are not sent there again.
    no_endpoint::BitSet
end

function FiberPool(
        n::Int,
        p::Vector{ComplexF64};
        mode::Symbol = :certified,
        cert_level::Symbol = :mild,
        auto_escalate_arb::Bool = true,
        real_system::Bool = false,
    )
    return FiberPool(
        n,
        copy(p),
        mode,
        cert_level,
        auto_escalate_arb,
        real_system,
        ones(Float64, n),
        false,
        Vector{ComplexF64}[],
        SolutionCertificate[],
        NewtonEstimate[],
        Int[],
        Int[],
        Vector{Int}[],
        Int[],
        Dict{Int, _PoolArrival}(),
        PackedKDTree(n; is_complex = true, has_radii = true),
        nothing,
        ReentrantLock(),
        BitSet(),
    )
end

Base.length(pool::FiberPool) = length(pool.points)
_pool_norbits(pool::FiberPool) = length(pool.orbit_rep_point)

function _ensure_scale!(pool::FiberPool, x::AbstractVector{ComplexF64})
    pool.scale_init && return nothing
    @inbounds for i in 1:pool.n
        ax = abs(x[i])
        pool.scale[i] = (isfinite(ax) && ax > 1.0e-12) ? ax : 1.0
    end
    pool.scale_init = true
    return nothing
end

struct _FiberPoolStore
    pool::FiberPool
end

@inline function kd_store_coord(s::_FiberPoolStore, pid::Int, ax::Int32)::Float64
    pool = s.pool
    if pool.mode === :certified
        c = @inbounds pool.certs[pid]
        return kd_enc_coord(c.enclosure, ax)
    end
    return kd_vec_coord(@inbounds(pool.points[pid]), ax)
end

@inline function kd_store_rad(s::_FiberPoolStore, pid::Int, ax::Int32)::Float64
    pool = s.pool
    j = (Int(ax) + 1) >> 1
    if pool.mode === :certified
        c = @inbounds pool.certs[pid]
        e = @inbounds c.enclosure[j]
        u = @inbounds c.uniqueness[j]
        # Covers both `enclosure[j].r` (sound for `certificate_relation`) and
        # `0.5 * uniqueness[j].r` (fast hits in `_fast_match_orbit`) while bounding
        # pathological linear-variable uniqueness radii.
        r_u = min(0.5 * u.r, 1.0e-2 * max(1.0, abs(e.m))) + abs(u.m - e.m)
        return max(e.r, r_u)
    end
    est = @inbounds pool.estimates[pid]
    return max(est.r₋, 1.0e-8) * @inbounds(pool.scale[j])
end

function _index_pool_point!(pool::FiberPool, pid::Int)
    if pool.mode === :certified
        c = @inbounds pool.certs[pid]
        ok = c.certified && !isempty(c.enclosure) && kd_is_finite_enc(c.enclosure) &&
            kd_is_finite_enc(c.uniqueness)
        if ok
            @inbounds for j in 1:pool.n
                e = c.enclosure[j]
                u = c.uniqueness[j]
                r_u = min(0.5 * u.r, 1.0e-2 * max(1.0, abs(e.m))) + abs(u.m - e.m)
                if !isfinite(r_u)
                    ok = false
                    break
                end
            end
        end
        if ok
            kd_insert_id!(pool.index, _FiberPoolStore(pool), pid)
        else
            pool.index.n_items += 1
            push!(pool.index.wide_ids, pid)
        end
    else
        est = @inbounds pool.estimates[pid]
        x = @inbounds pool.points[pid]
        ok = is_converged(est) && isfinite(est.r₋) && all(isfinite, x)
        if ok
            rm = max(est.r₋, 1.0e-8)
            @inbounds for j in 1:pool.n
                if !isfinite(rm * pool.scale[j])
                    ok = false
                    break
                end
            end
        end
        if ok
            kd_insert_id!(pool.index, _FiberPoolStore(pool), pid)
        else
            pool.index.n_items += 1
            push!(pool.index.wide_ids, pid)
        end
    end
    return nothing
end

function _rebuild_pool_index!(pool::FiberPool)
    empty!(pool.index)
    for pid in 1:length(pool.points)
        _index_pool_point!(pool, pid)
    end
    return pool
end

function _clear_pool!(pool::FiberPool)
    empty!(pool.points)
    empty!(pool.certs)
    empty!(pool.estimates)
    empty!(pool.point_to_orbit)
    empty!(pool.orbit_rep_point)
    empty!(pool.orbit_members)
    empty!(pool.discovered_via)
    empty!(pool.arrivals)
    empty!(pool.no_endpoint)
    empty!(pool.index)
    pool.class_index = nothing
    pool.scale_init = false
    return pool
end

# The next batch on this worker can overwrite both the start and the endpoint.
# Copy only a new representative, before releasing the pool lock.
function _copy_tracker_result(r::TrackerResult)::TrackerResult
    return TrackerResult(
        r.status, copy(r.x), r.t, r.accuracy, r.accepted_steps, r.rejected_steps,
        r.factorizations, r.solves,
        r.x_ext === nothing ? nothing : copy(r.x_ext),
        r.reason, r.cost_units, r.chk_t,
        r.chk_x === nothing ? nothing : copy(r.chk_x),
        r.r
    )
end

function _save_arrival!(pool::FiberPool, oid::Int, start, r::TrackerResult)
    pool.arrivals[pool.orbit_rep_point[oid]] = (copy(start), _copy_tracker_result(r))
    return nothing
end

@inline function _wnorm_diff(
        a::AbstractVector{ComplexF64}, b::AbstractVector{ComplexF64},
        w::Vector{Float64}
    )
    m = 0.0
    @inbounds for i in eachindex(a)
        d = abs(a[i] - b[i]) / w[i]
        d > m && (m = d)
    end
    return m
end

# O(n) contraction-basin duplicate test against existing point `pid`.
@inline function _in_half_uniqueness(
        pool::FiberPool, pid::Int,
        x::AbstractVector{ComplexF64}, accuracy::Float64
    )
    if pool.mode === :certified
        c = pool.certs[pid]
        c.certified || return false
        U = c.uniqueness
        n = pool.n
        acc_ok = isfinite(accuracy) && accuracy <= 1.0e-8
        acc_ok || return false
        @inbounds for i in 1:n
            u = U[i]
            r = u.r
            r > 0.0 || return false
            xi = x[i]
            hr = 0.5 * r
            dr = abs(real(xi) - real(u.m))
            di = abs(imag(xi) - imag(u.m))
            (dr + di < hr || abs(xi - u.m) < hr) || return false
            qr = 0.25 * r
            acc16 = 16.0 * accuracy
            (
                acc16 * max(1.0, abs(real(xi)) + abs(imag(xi))) < qr ||
                    acc16 * max(1.0, abs(xi)) < qr
            ) || return false
        end
        return true
    else
        est = pool.estimates[pid]
        is_converged(est) || return false
        isfinite(accuracy) && accuracy <= 1.0e-8 || return false
        d = _wnorm_diff(x, pool.points[pid], pool.scale)
        return d < 0.5 * est.r₊ && 16.0 * accuracy < 0.25 * est.r₊
    end
end

# O(log N) fast-path duplicate lookup in box-aware PackedKDTree (zero allocations).
# Returns matching `orbit_id > 0` on contraction-basin hit, or `0` on miss.
function _fast_match_orbit(pool::FiberPool, x::AbstractVector{ComplexF64}, accuracy::Float64)
    isempty(pool.points) && return 0
    (isfinite(accuracy) && accuracy <= 1.0e-8 && all(isfinite, x)) || return 0
    r_tol = max(1.0e-6, 16.0 * accuracy)
    return kd_find_first(pool.index, x, r_tol) do pid
        _in_half_uniqueness(pool, pid, x, accuracy) ? @inbounds(pool.point_to_orbit[pid]) : 0
    end
end

# Rigorously widen the uniqueness box of a newly certified prec=53 `SolutionCertificate`
# (reusing `cc.C` and `cc.Δb` already populated by `ball_krawczyk!`), keeping the
# tight `cert.enclosure` untouched so subsequent duplicate arrivals hit `0.5 * uniqueness`
# in `O(n)` time with ~99.9% hit rate.
function _widen_uniqueness!(cc::CertifyCache, p::Vector{ComplexF64}, cert::SolutionCertificate)
    (cert.certified && cert.precision == 53) || return cert
    od = cc.overdet
    od !== nothing && isempty(od.last_basis) && return cert
    # The fresh certificate owns its original box. Keep it unchanged
    # throughout both trials and reuse the worker's Krawczyk scratch.
    box = cert.uniqueness
    n = length(box)
    ε_try = cc.ε
    for α in (1.0e-5, 1.0e-8)
        need_try = false
        @inbounds for i in 1:n
            u = box[i]
            e = max(α * max(abs(u.m), 1.0), 64.0 * u.r)
            ε_try[i] = e
            cc.xb[i] = CDisk(u.m, e)
            e > u.r && (need_try = true)
        end
        need_try || return cert
        if od !== nothing
            ModelKit.evaluate_and_jacobian!(nothing, od.Jb_full, cc.tapes_ball, cc.xb, p)
            @inbounds for j in 1:n, k in 1:n
                cc.J[k, j] = od.Jb_full[od.last_basis[k], j]
            end
        else
            ModelKit.evaluate_and_jacobian!(nothing, cc.J, cc.tapes_ball, cc.xb, p)
        end
        # For a square system the preceding 53-bit proof used the same
        # preconditioner (either factorized Schur or dense `cc.C`). A row
        # selection can change that invariant.
        rows_ok = if od === nothing && cc.last_cert_schur
            ModelKit.@cold schur_widen_krawczyk_rows!(cc, ε_try)::Bool
        else
            od === nothing ? widen_krawczyk_matrix!(cc) : ball_krawczyk_matrix!(cc)
            weighted_krawczyk_rows!(cc, ε_try)
        end
        if rows_ok
            ok = true
            @inbounds for i in 1:n
                center = box[i].m
                a = CDisk(center) - cc.Δb[i]
                rad_k = up(a.r + cc.row[i])
                if !(up(disk_dist_up(a.m, center) + rad_k) < ε_try[i])
                    ok = false
                    break
                end
            end
            if ok
                copyto!(box, cc.xb)
                return cert
            end
        end
    end
    return cert
end

# Prepare (certify or Kantorovich-estimate) a single endpoint completely OUTSIDE any lock
# using task-private `CertifyCache` / `DuplicateCache`.
struct _PreparedCandidate
    ok::Bool
    x::Vector{ComplexF64}
    cert::Union{Nothing, SolutionCertificate}
    est::NewtonEstimate
    krawczyk_calls::Int
    arb_calls::Int
end

@noinline function _escalate_candidate_arb(
        cc::CertifyCache, @nospecialize(xin),
        p::Vector{ComplexF64}, real_system::Bool
    )::SolutionCertificate
    return certify_endpoint!(cc, xin, p, 0; level = :full, max_precision = 512, real_system)
end

@noinline function _certify_ext_candidate(
        cc::CertifyCache, @nospecialize(xin::AbstractVector), p::Vector{ComplexF64}, real_system::Bool
    )::SolutionCertificate
    return certify_endpoint!(cc, xin, p, 0; level = :full, real_system, pre_refined = false)
end

function _prepare_candidate(
        mode::Symbol,
        cert_level::Symbol,
        auto_escalate_arb::Bool,
        real_system::Bool,
        scale::Vector{Float64},
        scale_init::Bool,
        cc::Union{Nothing, CertifyCache},
        dc::DuplicateCache,
        x::Vector{ComplexF64},
        x_ext::ExtPoint,
        p::Vector{ComplexF64};
        pre_refined::Bool = true,
    )
    all(isfinite, x) || return _PreparedCandidate(false, x, nothing, NewtonEstimate(Inf, Inf, Inf, 0.0), 0, 0)
    if mode === :certified && cc !== nothing
        cert = if x_ext === nothing
            certify_endpoint!(cc, x, p, 0; level = cert_level, real_system, pre_refined)
        else
            Base.inferencebarrier(_certify_ext_candidate)(cc, x_ext, p, real_system)::SolutionCertificate
        end
        lvl = x_ext !== nothing ? :full : cert_level
        kc = 1
        ac = lvl === :full ? 1 : 0
        if !is_certified(cert) && lvl === :mild && auto_escalate_arb
            cert = Base.inferencebarrier(_escalate_candidate_arb)(cc, x, p, real_system)::SolutionCertificate
            ac += 1
        end
        if is_certified(cert)
            if cert.precision == 53
                cert = _widen_uniqueness!(cc, p, cert)
            end
            return _PreparedCandidate(
                true, cert.solution, cert,
                NewtonEstimate(0.0, 0.0, 0.0, Inf), kc, ac
            )
        end
        # If explicit `:mild` (no Arb escalation), fall back to Kantorovich verification so
        # ill-conditioned roots are still retained rather than silently dropped.
        if !auto_escalate_arb
            xc = copy(x)
            w = scale_init ? scale : Float64[max(abs(xi), 1.0e-12) for xi in xc]
            est = newton_estimate!(dc, xc, p, w)
            if is_converged(est)
                return _PreparedCandidate(true, xc, SolutionCertificate(0, xc), est, kc, ac)
            end
        end
        return _PreparedCandidate(false, x, cert, NewtonEstimate(Inf, Inf, Inf, 0.0), kc, ac)
    else
        xc = copy(x)
        w = scale_init ? scale : Float64[(abs(xi) > 1.0e-12 ? abs(xi) : 1.0) for xi in xc]
        est = newton_estimate!(dc, xc, p, w)
        is_converged(est) || return _PreparedCandidate(false, xc, nothing, est, 0, 0)
        return _PreparedCandidate(true, xc, nothing, est, 0, 0)
    end
end

# Insert a point into `pool` (either starting a new orbit if `orbit_id == 0`, or adding
# an orbit member to existing `orbit_id > 0`). Caller holds `pool.lock`.
function _insert_pool_point!(
        pool::FiberPool,
        x::Vector{ComplexF64},
        cert::Union{Nothing, SolutionCertificate},
        est::NewtonEstimate,
        orbit_id::Int,
        edge_id::Int,
    )
    _ensure_scale!(pool, x)
    pid = length(pool.points) + 1
    push!(pool.points, copy(x))
    if pool.mode === :certified
        c_ins = cert === nothing ? SolutionCertificate(pid, x) :
            SolutionCertificate(
                pid, cert.certified, cert.real, cert.precision,
                copy(cert.solution), cert.enclosure, cert.uniqueness,
                cert.arb_enclosure, cert.arb_uniqueness
            )
        push!(pool.certs, c_ins)
    end
    push!(pool.estimates, est)
    if orbit_id == 0
        oid = length(pool.orbit_rep_point) + 1
        push!(pool.orbit_rep_point, pid)
        push!(pool.orbit_members, Int[pid])
        push!(pool.discovered_via, edge_id)
        push!(pool.point_to_orbit, oid)
    else
        oid = orbit_id
        push!(pool.orbit_members[oid], pid)
        push!(pool.point_to_orbit, oid)
    end
    _index_pool_point!(pool, pid)
    return (pid, oid)
end

_cert_seed_point(c::SolutionCertificate) = c.arb_enclosure === nothing ? c.solution : acb_mid_to_qd(c.arb_enclosure)

# Increasing max_precision alone can return the same 53-bit certificate on
# every attempt. Start the square-system Arb check at the requested precision.
function _refine_monodromy_certificate(cc, c, p, index, prec, real_system)
    x = _cert_seed_point(c)
    if cc.overdet !== nothing
        return certify_endpoint!(cc, x, p, index; level = :full, max_precision = prec, real_system)
    end
    ok, real, bits, enc, uniq, arb_enc, arb_uniq = arb_certify!(
        cc, x, p, real_system, prec; has_f64_C = false, start_precision = prec
    )
    ok || return SolutionCertificate(index, c.solution)
    return SolutionCertificate(index, true, real, bits, [b.m for b in enc], enc, uniq, arb_enc, arb_uniq)
end

@noinline function _resolve_undecided_arb!(
        pool::FiberPool,
        pid::Int,
        cert::SolutionCertificate,
        existing::SolutionCertificate,
        cc::CertifyCache,
    )::Tuple{Symbol, SolutionCertificate, Int}
    prec = max(256, max(cert.precision, existing.precision) + 64)
    arb_calls = 0
    while prec <= 1024
        c_new = _refine_monodromy_certificate(cc, cert, pool.p, 0, prec, pool.real_system)
        c_old = _refine_monodromy_certificate(cc, existing, pool.p, pid, prec, pool.real_system)
        arb_calls += 2
        # Refinement from a midpoint can converge to a different
        # root. Only compare proofs that refer to the original pair.
        if is_certified(c_new) && is_certified(c_old) &&
                certificate_relation(c_new, cert) === :same &&
                certificate_relation(c_old, existing) === :same
            relation = certificate_relation(c_new, c_old)
            relation === :undecided || return (relation, cert, arb_calls)
        end
        prec += 128
    end
    return (:undecided, cert, arb_calls)
end

# Rigorous pairwise check between prepared candidate `cand` and existing point `pid`.
# Compare both proofs again at higher precision if their overlap is unresolved.
function _compare_certified!(
        pool::FiberPool,
        pid::Int,
        cert::SolutionCertificate,
        cc::Union{Nothing, CertifyCache},
    )
    existing = pool.certs[pid]
    if existing.certified && cert.certified
        relation = certificate_relation(cert, existing)
        relation === :undecided || return (relation, cert, 0)
        # Undecided overlap: escalate BOTH boxes in Arb to decide rigorously (never falsely merge!).
        if cc !== nothing
            return Base.inferencebarrier(_resolve_undecided_arb!)(pool, pid, cert, existing, cc)::Tuple{Symbol, SolutionCertificate, Int}
        end
        return (:undecided, cert, 0)
    end
    # Fallback when explicit `:mild` left one side uncertified: compare Kantorovich balls
    d = _wnorm_diff(cert.solution, pool.points[pid], pool.scale)
    e_old = pool.estimates[pid]
    if is_converged(e_old) && d <= e_old.r₊
        return (:same, cert, 0)
    end
    return d < 1.0e-10 ? (:same, cert, 0) : (:distinct, cert, 0)
end

# Compare a numerical equivalence class using a persistent `UniquePoints` index cached
# in `pool.class_index` (`PackedKDTree` for Euclidean, `VoronoiTree` for custom metrics
# with the triangle inequality, linear scan otherwise). Synchronizes newly admitted points.
function _distance_match(pool::FiberPool, x, comparison::_PointComparison)
    isempty(pool.points) && return nothing
    idx_obj = pool.class_index
    if !(idx_obj isa _DistanceIndex) || idx_obj.tree.distance !== comparison.distance ||
            idx_obj.tree.use_tree != something(comparison.triangle_inequality, idx_obj.tree.use_tree)
        P = UniquePoints(
            pool.points[1], pool.point_to_orbit[1];
            distance = comparison.distance,
            triangle_inequality = comparison.triangle_inequality
        )
        idx_obj = _DistanceIndex(P, Ref(0))
        pool.class_index = idx_obj
    end
    P = idx_obj.tree
    s = idx_obj.synced[]
    n_pool = length(pool.points)
    while s < n_pool
        s += 1
        add!(P, pool.points[s], pool.point_to_orbit[s], 0.0)
    end
    idx_obj.synced[] = n_pool
    radius = iszero(comparison.rtol) ? comparison.atol :
        max(comparison.atol, comparison.rtol * comparison.distance(x, P.origin))
    return search_in_radius(P, x, radius)
end

function _match_or_insert_certified!(
        pool::FiberPool, prep::_PreparedCandidate,
        orbit_id::Int, edge_id::Int, cc::Union{Nothing, CertifyCache}, cand_buf::Vector{Int}
    )
    _ensure_scale!(pool, prep.x)
    extra_arb = 0
    cert = prep.cert::SolutionCertificate
    if cert.certified && !isempty(cert.enclosure)
        kd_gather_cert!(cand_buf, pool.index, cert.enclosure)
    else
        kd_collect_all!(cand_buf, pool.index)
    end
    for pid in cand_buf
        verdict, cert, arb_n = _compare_certified!(pool, pid, cert, cc)
        extra_arb += arb_n
        verdict === :same && return (:duplicate, 0, pool.point_to_orbit[pid], extra_arb)
    end
    new_pid, oid = _insert_pool_point!(pool, cert.solution, cert, prep.est, orbit_id, edge_id)
    return (:new, new_pid, oid, extra_arb)
end

function _match_or_insert_numerical!(
        pool::FiberPool, prep::_PreparedCandidate,
        orbit_id::Int, edge_id::Int, cand_buf::Vector{Int}
    )
    x = prep.x
    _ensure_scale!(pool, x)
    est = prep.est
    r_est = (is_converged(est) && isfinite(est.r₋)) ? max(est.r₋, 1.0e-8) : Inf
    kd_gather_scaled!(cand_buf, pool.index, x, r_est, pool.scale)
    for pid in cand_buf
        e_old = pool.estimates[pid]
        d = _wnorm_diff(x, pool.points[pid], pool.scale)
        distinct = d > est.r₋ + e_old.r₋
        same = d + est.r₋ <= e_old.r₊ || d + e_old.r₋ <= est.r₊
        if (same && !distinct) || (!distinct && d < 1.0e-8)
            return (:duplicate, 0, pool.point_to_orbit[pid], 0)
        end
    end
    new_pid, oid = _insert_pool_point!(pool, x, nothing, est, orbit_id, edge_id)
    return (:new, new_pid, oid, 0)
end

@noinline function _check_candidate_comparison(
        pool::FiberPool, x::Vector{ComplexF64},
        @nospecialize(comparison), @nospecialize(lift_ctx)
    )::Int
    if comparison isa _ClassComparison
        same = comparison.same_class
        isnothing(pool.class_index) && (pool.class_index = _class_index(same))
        full = _class_candidate(lift_ctx, x, pool.p)
        pid = _class_match(pool.points, full, pool.p, same, lift_ctx, pool.class_index)
        return isnothing(pid) ? 0 : pool.point_to_orbit[pid]
    end
    match = _distance_match(pool, x, comparison)
    return isnothing(match) ? 0 : match::Int
end

# Commit a `_PreparedCandidate` into `pool`. Caller holds `pool.lock`.
# Returns `(status::Symbol, orbit_id::Int, extra_arb_calls::Int)` where
# `status ∈ (:new, :duplicate, :rejected)`.
function _commit_candidate!(
        pool::FiberPool,
        prep::_PreparedCandidate,
        edge_id::Int,
        cc::Union{Nothing, CertifyCache},
        cand_buf::Vector{Int},
        comparison::Union{Nothing, _PointComparison, _ClassComparison} = nothing,
        lift_ctx = nothing,
    )
    prep.ok || return (:rejected, 0, 0)
    if !isnothing(comparison)
        dup_oid = Base.inferencebarrier(_check_candidate_comparison)(pool, prep.x, comparison, lift_ctx)::Int
        dup_oid > 0 && return (:duplicate, dup_oid, 0)
    end
    pool.mode === :certified || return _commit_numerical_candidate!(pool, prep, edge_id, cand_buf)
    status, _, oid, extra_arb = _match_or_insert_certified!(pool, prep, 0, edge_id, cc, cand_buf)
    return (status, oid, extra_arb)
end

# The serial caller can use this path without compiling Arb comparisons.
# The caller owns the pool or holds its lock, as for _commit_candidate!.
function _commit_numerical_candidate!(
        pool::FiberPool, prep::_PreparedCandidate,
        edge_id::Int, cand_buf::Vector{Int}
    )
    pool.mode === :certified && throw(ArgumentError("certified pool requires certificate comparison"))
    prep.ok || return (:rejected, 0, 0)
    status, _, oid, _ = _match_or_insert_numerical!(pool, prep, 0, edge_id, cand_buf)
    return (status, oid, 0)
end

# Apply a single symmetry generator `g` to `x_full` (with optional `p`), normalizing
# single-point and multi-point return values into `out::Vector{Vector{ComplexF64}}`.
function _apply_symmetry_gen!(
        out::Vector{Vector{ComplexF64}},
        g,
        is_pdep::Bool,
        x_full::Vector{ComplexF64},
        p::Vector{ComplexF64},
        n_full::Int,
    )
    empty!(out)
    raw = is_pdep ? g(x_full, p) : g(x_full)
    if raw isa AbstractVector{<:Number}
        length(raw) == n_full || throw(
            DimensionMismatch(
                "SymmetryGroup generator returned length $(length(raw)), expected $n_full"
            )
        )
        push!(out, Vector{ComplexF64}(raw))
    else
        for item in raw
            item isa AbstractVector{<:Number} || throw(
                ArgumentError(
                    "SymmetryGroup generator iterable must yield vectors of numbers, got $(typeof(item))"
                )
            )
            length(item) == n_full || throw(
                DimensionMismatch(
                    "SymmetryGroup generator returned length $(length(item)), expected $n_full"
                )
            )
            push!(out, Vector{ComplexF64}(item))
        end
    end
    return out
end

# Lift context allowing `SymmetryGroup` (defined on full `n`-space) to compose seamlessly
# with Tier-1 tearing (`x_core -> x_full -> g(x_full, p) -> x_core'`).
struct _SymmetryLiftCtx
    F_lift::ModelKit.InterpretedSystem
    core_idx::Vector{Int}
    n_full::Int
    x_full_buf::Vector{ComplexF64}
end

function _make_lift_ctx(plan::Union{Nothing, TornPlan}, need_sym, comparison, k = 1)
    (plan === nothing || !(need_sym || comparison isa _ClassComparison)) && return nothing
    F = k == 1 ? plan.F_lift : worker_system(plan.F_lift)
    comparison isa _ClassComparison && return _ClassLift(F)
    n_full = length(plan.torn.original.variables)
    return _SymmetryLiftCtx(F, plan.torn.core_var_indices, n_full, zeros(ComplexF64, n_full))
end

# Verify `y` is genuinely near a zero of `F_core(·; p)` using double-double residual
# and coordinate-relative step norm (prevents degree-5+ Float64 cancellation drops on
# large-norm symmetry images while rejecting bogus non-symmetry points).
function _is_valid_symmetry_image(
        dc::DuplicateCache, y::Vector{ComplexF64},
        p::Vector{ComplexF64}, scale::Vector{Float64}
    )
    all(isfinite, y) || return false
    jacobian_lu!(dc, y, p) || return false
    dc.pd .= p
    dd_residual!(dc, y, p)
    LinearAlgebra.ldiv!(dc.Δ, dc.LU, dc.u)
    all(isfinite, dc.Δ) || return false
    rel = 0.0
    @inbounds for i in eachindex(y)
        den = max(scale[i], abs(y[i]), 1.0e-12)
        r = abs(dc.Δ[i]) / den
        r > rel && (rel = r)
    end
    return rel < 1.0e-3
end

# Expand and prepare (certify/estimate) an entire BFS symmetry orbit OUTSIDE any locks!
# Returns `Vector{_PreparedCandidate}` starting with `rep_prep` followed by all distinct
# BFS orbit images (already certified using worker-private `cc`/`dc`).
function _expand_and_prepare_orbit(
        rep_prep::_PreparedCandidate,
        G::SymmetryGroup,
        mode::Symbol,
        cert_level::Symbol,
        auto_escalate_arb::Bool,
        real_system::Bool,
        scale::Vector{Float64},
        scale_init::Bool,
        p::Vector{ComplexF64},
        cc::Union{Nothing, CertifyCache},
        dc::DuplicateCache,
        lift_ctx::Union{Nothing, _SymmetryLiftCtx},
    )
    out = _PreparedCandidate[rep_prep]
    (!rep_prep.ok || isempty(G.generators)) && return out
    n_core = length(rep_prep.x)
    n_full = lift_ctx === nothing ? n_core : lift_ctx.n_full
    # Local mini-pool solely for deduplicating within this single orbit (unlocked!)
    local_pool = FiberPool(n_core, p; mode, cert_level, auto_escalate_arb, real_system)
    if scale_init
        copyto!(local_pool.scale, scale)
        local_pool.scale_init = true
    else
        _ensure_scale!(local_pool, rep_prep.x)
    end
    cand_buf = Int[]
    _insert_pool_point!(local_pool, rep_prep.x, rep_prep.cert, rep_prep.est, 0, 0)
    queue = Int[1]
    imgs = Vector{ComplexF64}[]
    while !isempty(queue) && length(out) < G.max_orbit
        cur_pid = popfirst!(queue)
        cur_x = local_pool.points[cur_pid]
        x_for_g = if lift_ctx === nothing
            cur_x
        else
            ModelKit.evaluate!(lift_ctx.x_full_buf, lift_ctx.F_lift, cur_x, p)
            lift_ctx.x_full_buf
        end
        for gi in eachindex(G.generators)
            _apply_symmetry_gen!(
                imgs, G.generators[gi], G.is_param_dependent[gi],
                x_for_g, p, n_full
            )
            for y_full in imgs
                length(out) >= G.max_orbit && break
                y = lift_ctx === nothing ? y_full :
                    ComplexF64[y_full[j] for j in lift_ctx.core_idx]
                all(isfinite, y) || continue
                _fast_match_orbit(local_pool, y, 1.0e-12) != 0 && continue
                _is_valid_symmetry_image(dc, y, p, local_pool.scale) || continue
                prep = _prepare_candidate(
                    mode, cert_level, auto_escalate_arb, real_system,
                    local_pool.scale, true, cc, dc, y, nothing, p;
                    pre_refined = false,
                )
                prep.ok || continue
                verdict, _, _ = _commit_candidate!(local_pool, prep, 0, cc, cand_buf)
                if verdict === :new
                    push!(out, prep)
                    push!(queue, length(local_pool.points))
                end
            end
        end
    end
    return out
end

# Commit pre-prepared orbit members (`orbit_preps[2:end]`) into `pool` under orbit `oid`.
# Caller holds `pool.lock`. Zero `certify_endpoint!` calls inside lock (except rare undecided overlap).
function _commit_orbit_members!(
        pool::FiberPool,
        oid::Int,
        orbit_preps::Vector{_PreparedCandidate},
        cc::Union{Nothing, CertifyCache},
        cand_buf::Vector{Int},
    )
    extra_arb = 0
    for idx in 2:length(orbit_preps)
        prep = orbit_preps[idx]
        prep.ok || continue
        _fast_match_orbit(pool, prep.x, 1.0e-12) != 0 && continue
        _, _, _, arb_n = pool.mode === :certified ?
            _match_or_insert_certified!(pool, prep, oid, 0, cc, cand_buf) :
            _match_or_insert_numerical!(pool, prep, oid, 0, cand_buf)
        extra_arb += arb_n
    end
    return extra_arb
end

# Close the orbit of newly discovered representative `oid` via BFS over `G.generators`.
# Caller holds `pool.lock`. Returns `(added_points, krawczyk_calls, arb_calls)`.
function _close_orbit!(
        pool::FiberPool,
        oid::Int,
        G::SymmetryGroup,
        F_core,
        cc::Union{Nothing, CertifyCache},
        dc::DuplicateCache,
        cand_buf::Vector{Int},
        lift_ctx::Union{Nothing, _SymmetryLiftCtx} = nothing,
    )
    isempty(G.generators) && return (0, 0, 0)
    rep_pid = pool.orbit_rep_point[oid]
    queue = Int[rep_pid]
    imgs = Vector{ComplexF64}[]
    n_full = lift_ctx === nothing ? pool.n : lift_ctx.n_full
    added = 0
    k_calls = 0
    a_calls = 0
    while !isempty(queue) && length(pool.orbit_members[oid]) < G.max_orbit
        cur_pid = popfirst!(queue)
        cur_x = pool.points[cur_pid]
        x_for_g = if lift_ctx === nothing
            cur_x
        else
            ModelKit.evaluate!(lift_ctx.x_full_buf, lift_ctx.F_lift, cur_x, pool.p)
            lift_ctx.x_full_buf
        end
        for gi in eachindex(G.generators)
            _apply_symmetry_gen!(
                imgs, G.generators[gi], G.is_param_dependent[gi],
                x_for_g, pool.p, n_full
            )
            for y_full in imgs
                length(pool.orbit_members[oid]) >= G.max_orbit && break
                y = lift_ctx === nothing ? y_full :
                    ComplexF64[y_full[j] for j in lift_ctx.core_idx]
                all(isfinite, y) || continue
                _fast_match_orbit(pool, y, 1.0e-12) != 0 && continue
                _is_valid_symmetry_image(dc, y, pool.p, pool.scale) || continue
                prep = _prepare_candidate(
                    pool.mode, pool.cert_level, pool.auto_escalate_arb, pool.real_system,
                    pool.scale, pool.scale_init, cc, dc, y, nothing, pool.p;
                    pre_refined = false,
                )
                k_calls += prep.krawczyk_calls
                a_calls += prep.arb_calls
                prep.ok || continue
                status, new_pid, _, arb_n = pool.mode === :certified ?
                    _match_or_insert_certified!(pool, prep, oid, 0, cc, cand_buf) :
                    _match_or_insert_numerical!(pool, prep, oid, 0, cand_buf)
                a_calls += arb_n
                if status === :new
                    push!(queue, new_pid)
                    added += 1
                end
            end
        end
    end
    return (added, k_calls, a_calls)
end

# Build a `CertificationResult` directly from `pool`'s already-proven certificates
# (either for all expanded orbit points or for orbit representatives only).
function _pool_certification_result(pool::FiberPool, expand_orbits::Bool)
    pool.mode === :certified || return nothing
    pids = if expand_orbits
        collect(1:length(pool.points))
    else
        copy(pool.orbit_rep_point)
    end
    isempty(pids) && return CertificationResult(SolutionCertificate[], Int[], Tuple{Int, Int}[])
    certs = Vector{SolutionCertificate}(undef, length(pids))
    all_cert = true
    @inbounds for (k, pid) in enumerate(pids)
        c = pool.certs[pid]
        all_cert &= c.certified
        certs[k] = SolutionCertificate(
            k, c.certified, c.real, c.precision,
            copy(c.solution), c.enclosure, c.uniqueness,
            c.arb_enclosure, c.arb_uniqueness
        )
    end
    classes, undecided = distinct_classes(certs)
    return CertificationResult(certs, classes, undecided)
end
