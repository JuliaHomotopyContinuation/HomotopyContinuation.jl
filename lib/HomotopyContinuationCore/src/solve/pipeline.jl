# Ignore zero endpoints when comparing the start and target scales.
function _param_scale_ratio(p::AbstractVector, q::AbstractVector)
    ρ = 1.0
    @inbounds for i in eachindex(p, q)
        p[i] == q[i] && continue
        ap, aq = abs(p[i]), abs(q[i])
        (iszero(ap) || iszero(aq)) && continue
        ρ = max(ρ, max(ap, aq) / min(ap, aq))
    end
    return ρ
end

function _generic_intermediate_params(p::AbstractVector, q::AbstractVector)
    # deterministic generic factors γᵢ (Weyl sequences): angle uniform, |γᵢ| in [e^-0.5, e^0.5]
    γ(i) = cis(2π * mod(WEYL_A * i, 1)) * exp(mod(WEYL_B * i, 1) - 0.5)
    return ComplexF64[q[i] == 0 ? p[i] : q[i] * γ(i) for i in eachindex(q)]
end

# the generic intermediate parameters p̃ for `solve(...; normalize)`, or nothing if no
# parameter changes by more than `normalize` times its nonzero start or target size
function normalized_parameters(H::ParameterHomotopy, normalize::Real)
    p, q = H.p, H.q
    _param_scale_ratio(p, q) > normalize || return nothing
    return _generic_intermediate_params(p, q)
end

Base.@nospecializeinfer @noinline function solve_normalized(
        @nospecialize(H::ParameterHomotopy), @nospecialize(p̃), @nospecialize(starts);
        verify::VerifyMode.T, endgame, expected, certify::CertifyMode.T,
        targets::SolveTargets.T = SolveTargets.Isolated, profile::SolveProfile.T = SolveProfile.Default,
        deflation::Union{Nothing, DeflationOptions} = nothing,
        detours::Union{DetourMode.T, DetourOptions} = DetourMode.Default, kw...
    )::Result
    t0 = time()
    # Stage 1 (p → p̃): generic intermediate fiber only needs regular roots; use
    # `SolveTargets.Regular` so huge intermediate roots get chart rescue without Cauchy/LVZ.
    # This is a regular checkpoint. Keep the original recovery budget here,
    # even when the final endgame skips quad-double retries.
    eg1 = if endgame === nothing || endgame === EndgameMode.Disabled
        nothing
    elseif profile === SolveProfile.Thorough
        EndgameMode.Auto
    else
        EndgameOptions(SolveTargets.Regular, profile; max_qd_retries = 1, max_qd_detours = 1)
    end
    F_stage1 = H.F isa SquaredSystem ? H.F.squared : H.F
    R1 = _solve_homotopy(
        ParameterHomotopy(F_stage1, H.p, p̃), starts; targets = SolveTargets.Regular, profile,
        verify = VerifyMode.None, endgame = eg1, expected = nothing, certify = CertifyMode.None,
        normalize = Inf, tearing = TearingMode.None, detours, kw...
    )
    R1.stopped && return _stopped(_empty_solve_result(targets, certify, endgame; expected))
    t1 = time() - t0
    idx = [r.start for r in R1.records if is_nonsingular(r)]
    stage2_starts = any(i -> R1.records[i].x_ext !== nothing, idx) ?
        Any[R1.records[i].x_ext !== nothing ? R1.records[i].x_ext : R1.records[i].x for i in idx] :
        Vector{ComplexF64}[R1.records[i].x for i in idx]
    R2 = _solve_homotopy(
        ParameterHomotopy(H.F, p̃, H.q), stage2_starts;
        targets, profile, verify, endgame, expected, certify, deflation, detours,
        normalize = Inf, tearing = TearingMode.None, kw...
    )
    records = Vector{PathResult}(undef, length(starts))
    for r in R1.records
        is_nonsingular(r) && continue
        endgame === nothing || (r.kind = :failed)
        records[r.start] = r
    end
    for r in R2.records
        r.start = idx[r.start]
        records[r.start] = r
    end
    seconds = copy(R2.seconds)
    seconds[:normalize] = t1
    clusters = [
        SingularCluster(
            idx[c.members], c.point, c.multiplicity, c.windings,
            c.consistent, c.dim, c.isolated
        ) for c in R2.clusters
    ]
    retracked = [
        get(R1.retracked, k, 0) + get(R2.retracked, k, 0)
            for k in 1:max(length(R1.retracked), length(R2.retracked))
    ]
    with_fields(
        R2; records, conflicts = [idx[c] for c in R2.conflicts],
        unsure = idx[R2.unsure], expected, retracked, seconds, clusters,
        normalized = :two_stage
    )
end

# The path must be independent of start order, batch size and tracker performance.
Base.@nospecializeinfer @noinline function _run_normalize_large(
        @nospecialize(H::ParameterHomotopy),
        @nospecialize(starts::AbstractVector), targets::SolveTargets.T, profile::SolveProfile.T,
        @nospecialize(options), @nospecialize(retrack), verify::VerifyMode.T, certify::CertifyMode.T,
        @nospecialize(endgame), deflation::DeflationOptions, detours::DetourOptions,
        @nospecialize(expected), rtol::Float64, normalize_path::NormalizePath.T, workers::Int
    )::Result
    chosen = normalize_path === NormalizePath.Auto ? NormalizePath.TwoStage : normalize_path
    if chosen === NormalizePath.Geometric
        R = _solve_homotopy(
            ParameterHomotopy(H.F, H.p, H.q; path = :geometric), starts;
            targets, profile, options, retrack, verify, certify, endgame,
            deflation, detours, expected, rtol, workers, normalize = Inf, tearing = TearingMode.None
        )
        return with_fields(R; normalized = :geometric)
    end
    p̃ = _generic_intermediate_params(H.p, H.q)
    solve_normalized(
        H, p̃, starts; targets, profile, options, retrack, verify,
        certify, endgame, deflation, detours, expected, rtol, workers
    )
end


Base.@nospecializeinfer @noinline function _maybe_normalize_solve(
        @nospecialize(H::ParameterHomotopy),
        @nospecialize(starts::AbstractVector);
        targets::SolveTargets.T, profile::SolveProfile.T, @nospecialize(options), @nospecialize(retrack),
        verify::VerifyMode.T, certify::CertifyMode.T, @nospecialize(endgame),
        deflation::DeflationOptions, detours::DetourOptions,
        @nospecialize(expected), rtol::Float64, normalize::Float64,
        normalize_path::NormalizePath.T, workers::Int
    )::Union{Nothing, Result}
    H.path === :linear && normalize < Inf && !isempty(starts) || return nothing
    _param_scale_ratio(H.p, H.q) > normalize || return nothing
    return Base.inferencebarrier(_run_normalize_large)(
        H, starts, targets, profile, options,
        retrack, verify, certify, endgame, deflation, detours, expected, rtol,
        normalize_path, workers
    )::Result
end

# Choose the default before squaring or projecting to intrinsic coordinates.
# Explicit levels always refer to the user's target equations.
function _solve_certification(F, profile::SolveProfile.T, certify::CertifyMode.T)::CertifyMode.T
    certify === CertifyMode.Auto || return certify
    target = F isa ParameterHomotopy ? F.F : F
    target isa SquaredSystem && (target = target.original)
    applicable(size, target) || throw(ArgumentError("expected a system with equation and variable counts"))
    m, n = size(target)
    m > n && return CertifyMode.None
    return profile === SolveProfile.Thorough ? CertifyMode.Full : CertifyMode.Mild
end

Base.@nospecializeinfer @noinline function _resolve_solve_options(
        @nospecialize(F), targets::SolveTargets.T, profile::SolveProfile.T,
        @nospecialize(options::Union{Nothing, TrackerOptions}), @nospecialize(retrack),
        certify::CertifyMode.T,
        endgame_mode::EndgameMode.T, endgame::EndgameOptions,
        @nospecialize(deflation::Union{Nothing, DeflationOptions}),
        detour_mode::DetourMode.T, detours::DetourOptions
    )
    opts_eff = options === nothing ? first_pass_options(profile) : options
    retrack_eff = retrack === nothing ? default_retrack(profile) : retrack
    if F isa ParameterHomotopy || (F isa AbstractSubspaceHomotopy && endgame_mode === EndgameMode.Disabled)
        options === nothing && (opts_eff = _regular_tracking_options(opts_eff))
        retrack === nothing && (retrack_eff = map(_regular_tracking_options, retrack_eff))
    end
    if isnothing(retrack) && !isnothing(opts_eff.factorization)
        retrack_eff = map(o -> with_options(o; factorization = opts_eff.factorization), retrack_eff)
    end
    retrack_norm = isempty(retrack_eff) ? TrackerOptions{Nothing}[] : collect(retrack_eff)
    cert_eff = _solve_certification(F, profile, certify)
    eg_eff = if endgame_mode === EndgameMode.Auto
        EndgameOptions(targets, profile)
    elseif endgame_mode === EndgameMode.Disabled
        nothing
    else
        endgame
    end
    def_eff = deflation === nothing ? DeflationOptions(targets, profile) : deflation
    det_eff = if detour_mode === DetourMode.Default && eg_eff === nothing && F isa ParameterHomotopy
        # each start's own endpoint is the result here, and a detour can exchange endpoints
        DetourOptions(profile; mode = :none)
    else
        resolve_detour_options(detour_mode, detours, profile)
    end
    (opts_eff, retrack_norm, cert_eff, eg_eff, def_eff, det_eff)
end

function _resolve_solve_options(@nospecialize(F), opts::SolveOptions)
    return _resolve_solve_options(
        F,
        opts.targets,
        opts.profile,
        opts.use_custom_options ? opts.options : nothing,
        opts.use_custom_retrack ? opts.retrack : nothing,
        opts.certify,
        opts.endgame_mode,
        opts.endgame,
        opts.use_custom_deflation ? opts.deflation : nothing,
        opts.detour_mode,
        opts.detours,
    )
end

function _resolve_solve_options(
        @nospecialize(F), targets::SolveTargets.T, profile::SolveProfile.T,
        @nospecialize(options::Union{Nothing, TrackerOptions}), @nospecialize(retrack),
        certify::CertifyMode.T,
        @nospecialize(endgame::Union{Nothing, EndgameOptions, EndgameMode.T}),
        @nospecialize(deflation::Union{Nothing, DeflationOptions}),
        @nospecialize(detours::Union{DetourMode.T, DetourOptions})
    )
    eg_mode, eg_val = _normalize_endgame(endgame)
    det_mode, det_val = _normalize_detours(detours)
    return _resolve_solve_options(
        F, targets, profile, options, retrack, certify,
        eg_mode, eg_val, deflation, det_mode, det_val
    )
end

"""
    solve(H::ParameterHomotopy, starts; targets = :isolated, profile = :default,
          options = nothing, retrack = nothing, verify = :retracked, certify = nothing,
          endgame = :auto, deflation = nothing, detours = :default,
          expected = endgame === nothing ? length(starts) : nothing,
          rtol = 1e-6, normalize = 1e6, normalize_path = :auto, threading = true,
          tearing = :safe) -> Result

Track every start solution of `H(x, 0) = 0` to `t = 1` and resolve the set.

`targets` selects which target solutions are sought:
- `:isolated` (default): all isolated solutions — regular (certified) and isolated singular
  (`0D`, deflated with multiplicity) — dropping positive-dimensional components early.
- `:regular`: non-singular solutions only (fastest for monodromy and parameter sweeps).
- `:all`: all finite endpoints, retaining and polishing positive-dimensional witness clusters.

1. Track all paths with `options` (stage 0). The default first pass uses twice the
   tracker's default trust region (`β_τ = 0.8`): faster, and the stages below repair the
   rare path jumps it causes.
2. Find duplicate endpoints with the Newton–Kantorovich detector
   ([`duplicates!`](@ref)).
   Every member of a duplicate cluster and every endpoint the detector cannot decide is
   tracked again with the next settings in `retrack` (stages equal to the previous
   settings are skipped). A failed path is tracked again only at stage 1, and only if
   stage 1 differs from the first pass: that undoes an optimistic first pass. Smaller steps
   rescued no failed path on the harness; those failures are singular or near-infinite
   endpoints (an endgame's job). A path that lands on another path's endpoint
   has jumped, but the one that looks right may be the jumper, so all members go. The
   newest successful attempt becomes the record's endpoint. Repeat until no conflicts
   and no failures remain, or the stages are exhausted.
3. `verify`: `:retracked` tracks the endpoints of the paths that needed a retrack back to
   the start parameters with default settings and checks that they return to their start
   (a per-path check: it also detects swaps, which leave the set intact, except those of
   a detour, see below); `:all` does this for every path, `:none` skips it.
4. `certify = :mild` or `:full` requests endpoint certificates in `certification`.
   The default for square systems is `:mild` or `:full` with `profile = :thorough`.
   Overdetermined targets default to `:none`. Certification requires an
   `InterpretedSystem`. In a square system the detector
   can still check an uncertain endpoint with no close neighbour at `:full`
   up to 1024 bits. A proved regular zero leaves `unsure`.

`expected` is the number of distinct solutions a complete run gives (`nothing` if
unknown); see [`is_complete`](@ref).

`detours` decides what happens to a path that stops before the target or the endgame
boundary. It is first continued on its own segment, with a restarted clock and in projective
charts. `:local` then allows a short way around the obstacle through complex parameters,
`:none` reports the path as failed. A detour finds solutions, but it can exchange the
endpoints of two starts, and the reverse check does not notice because it follows the same
detour. The default is `:local`, and `:none` for a `ParameterHomotopy` with
`endgame = nothing`, where the endpoint of each single start is the result.

`rtol` is the relative distance within which a reverse-checked path is back at its start,
and within which an endpoint the detector cannot decide counts as next to another one.

`normalize` applies only to linear parameter paths. For each parameter with two
nonzero endpoints, divide the larger magnitude by the smaller one. If any ratio
exceeds `normalize` (default `1e6`), `solve` uses two stages by default. It first
tracks to a generic intermediate point p̃ᵢ = qᵢ γᵢ, with fixed generic γᵢ and
|γᵢ| between e^-0.5 and e^0.5. Parameters with target zero keep their start
value. The second stage tracks to the target. The records, attempts and reverse
check refer to the second stage. A path that fails in the first stage keeps its
failure. Above the same threshold, `normalize_path = :geometric` selects a single
geometric path instead (see [`ParameterHomotopy`](@ref)). Use `normalize = Inf`
to disable normalization. Explicit geometric and arc paths stay unchanged.

For regular parameter paths use `endgame = false` or `endgame = nothing` to
track to `t = 1`. Parameter tracking uses larger default step and work
limits up to the target or endgame boundary. An explicit `options` argument
sets the first-pass limits. The default endgame handles singular endpoints
and diverging paths. Use [`EndgameOptions`](@ref) to set its separate limits.

1. Steps 1–2 track every path only to the endgame boundary `r_e = endgame.boundary`
   (remaining time). The fiber there consists of distinct regular points, so the duplicate
   check and the retrack stages work as above, at the parameters of `r_e`.
2. `verify` tracks the boundary points back to `t = 0`.
3. Every path that reached the boundary runs the endgame ([`endgame`](@ref)); its record
   gets `kind`, `winding` and the endpoint. Paths that did not reach it are `:failed`.
   The default checks doubtful infinity estimates because large finite roots
   can look like poles. For isolated roots, `profile = :fast` skips this
   extra check. Use `profile = :thorough` to permit quad-double recovery.
4. The singular endpoints are grouped into [`SingularCluster`](@ref)s and checked for
   complete cycles; only the members of a cluster that is not complete (or a single path
   with winding number 1) are confirmed, then the clusters are regrouped; members of a
   cluster that is still not complete get Cauchy loops at smaller radii ([`rewind`](@ref)
   below the radius where a nearby zero separates). The regular
   endpoints go through the duplicate detector again: two paths ending at the same
   regular point jumped inside the endgame zone, and their endgames run again from the
   boundary with the `retrack` settings; what remains is reported in `conflicts`.
5. `certify` certifies the regular endpoints.

`workers > 1` uses up to that many Julia tasks in the default thread pool for the
first pass and initial endgames. Requires an interpreted system or a wrapper implementing
`HomotopyContinuation.worker_system` to fork all mutable evaluation buffers. Reconciliation is serial.

`tearing = :safe` (default, alias `:auto`) detects constant-pivot linear eliminations via
`ModelKit.tear(sys; allow_rational = false)` without expanding expressions, solves in the
reduced core variables, and rigorously lifts endpoints, singular clusters, and Krawczyk
certificates back to the full `n`-dimensional space. For parameter homotopies with supplied
starts, the default also permits disjoint products `z = ±x*y` of retained variables with
unit pivots when the maximum degree increases by at most 50% and at least two variables
and 20% of the variables are removed. Pass `tearing = :none` to disable elimination.
"""
function solve(
        @nospecialize(H::AbstractHomotopy),
        @nospecialize(starts::AbstractVector),
        opts::SolveOptions;
        @nospecialize(progress = :auto), @nospecialize(show_progress = nothing),
        catch_interrupt::Bool = false
    )::Result
    return _solve_homotopy_entry(
        H, starts, opts,
        Progress.option(progress, show_progress), catch_interrupt
    )
end

Base.@constprop :aggressive function solve(
        @nospecialize(H::ParameterHomotopy), @nospecialize(starts::AbstractVector);
        targets = SolveTargets.Isolated, profile = SolveProfile.Default,
        options = _UNSET, tracker_options = nothing, retrack = nothing,
        verify = VerifyMode.Retracked, certify = CertifyMode.Auto,
        endgame = _UNSET, endgame_options = nothing,
        deflation = nothing, detours = DetourMode.Default,
        expected = _UNSET, rtol::Real = 1.0e-6,
        normalize::Real = 1.0e6, normalize_path = NormalizePath.Auto,
        workers = nothing, threading = nothing, tearing = TearingMode.Safe,
        compile = nothing,
        progress = :auto, show_progress = nothing,
        catch_interrupt::Bool = false, iterator_only::Bool = false,
        bitmask = nothing, stop_early_cb = nothing,
        extra_kw...,
    )
    isempty(extra_kw) || _no_more_keywords(:solve, solve, extra_kw)
    prog = Progress.option(progress, show_progress)
    opts = SolveOptions(;
        targets, profile, options, tracker_options, retrack, verify, certify,
        endgame, endgame_options, deflation, detours, expected, rtol,
        normalize, normalize_path, workers, threading, tearing, compile
    )
    if iterator_only
        _stream_requested(true, bitmask, stop_early_cb, catch_interrupt)
        return result_iterator(H, starts, opts; bitmask)
    end
    if !isnothing(stop_early_cb)
        _stream_requested(false, bitmask, stop_early_cb, catch_interrupt)
        return _solve_homotopy_stop_early(
            H, starts, opts, stop_early_cb, prog, catch_interrupt
        )
    end
    isnothing(bitmask) || throw(ArgumentError("bitmask requires iterator_only"))
    return _solve_homotopy_entry(H, starts, opts, prog, catch_interrupt)
end

Base.@constprop :aggressive function solve(
        @nospecialize(H::AbstractHomotopy), @nospecialize(starts::AbstractVector);
        targets = _UNSET, profile = _UNSET,
        options = _UNSET, tracker_options = nothing, retrack = _UNSET,
        verify = _UNSET, certify = _UNSET,
        endgame = _UNSET, endgame_options = nothing,
        deflation = _UNSET, detours = _UNSET,
        expected = _UNSET, rtol = _UNSET,
        workers = nothing, threading = nothing,
        compile = nothing,
        progress = :auto, show_progress = nothing,
        catch_interrupt::Bool = false, iterator_only::Bool = false,
        bitmask = nothing, stop_early_cb = nothing,
        extra_kw...,
    )
    isempty(extra_kw) || _no_more_keywords(:solve, solve, extra_kw)
    prog = Progress.option(progress, show_progress)
    opts = _merge_solve_options(
        default_solve_options(H);
        targets, profile, options, tracker_options, retrack, verify, certify,
        endgame, endgame_options, deflation, detours, expected, rtol,
        workers, threading, compile
    )
    if iterator_only
        _stream_requested(true, bitmask, stop_early_cb, catch_interrupt)
        return result_iterator(H, starts, opts; bitmask)
    end
    if !isnothing(stop_early_cb)
        _stream_requested(false, bitmask, stop_early_cb, catch_interrupt)
        return _solve_homotopy_stop_early(
            H, starts, opts, stop_early_cb, prog, catch_interrupt
        )
    end
    isnothing(bitmask) || throw(ArgumentError("bitmask requires iterator_only"))
    return _solve_homotopy_entry(H, starts, opts, prog, catch_interrupt)
end

Base.@nospecializeinfer @noinline function _dispatch_solve_homotopy(
        H::ParameterHomotopy,
        @nospecialize(starts::AbstractVector), @nospecialize(opts::SolveOptions)
    )::Result
    exp_val = _resolve_expected(opts, opts.endgame_mode === EndgameMode.Disabled ? length(starts) : nothing)
    eg_in = opts.endgame_mode === EndgameMode.Custom ? opts.endgame : opts.endgame_mode
    det_in = opts.detour_mode === DetourMode.Custom ? opts.detours : opts.detour_mode
    return _solve_homotopy_param_impl(
        H, starts,
        opts.targets,
        opts.profile,
        opts.use_custom_options ? opts.options : nothing,
        opts.use_custom_retrack ? opts.retrack : nothing,
        opts.verify,
        opts.certify,
        eg_in,
        opts.use_custom_deflation ? opts.deflation : nothing,
        det_in,
        exp_val,
        opts.rtol,
        opts.normalize,
        opts.normalize_path,
        opts.workers,
        opts.tearing
    )
end

Base.@nospecializeinfer @noinline function _dispatch_solve_homotopy(
        @nospecialize(H::AbstractHomotopy),
        @nospecialize(starts::AbstractVector), @nospecialize(opts::SolveOptions)
    )::Result
    exp_val = _resolve_expected(opts, opts.endgame_mode === EndgameMode.Disabled ? length(starts) : nothing)
    eg_in = opts.endgame_mode === EndgameMode.Custom ? opts.endgame : opts.endgame_mode
    det_in = opts.detour_mode === DetourMode.Custom ? opts.detours : opts.detour_mode
    return _solve_homotopy_generic_impl(
        H, starts,
        opts.targets,
        opts.profile,
        opts.use_custom_options ? opts.options : nothing,
        opts.use_custom_retrack ? opts.retrack : nothing,
        opts.verify,
        opts.certify,
        eg_in,
        opts.use_custom_deflation ? opts.deflation : nothing,
        det_in,
        exp_val,
        opts.rtol,
        opts.workers
    )
end

Base.@nospecializeinfer @noinline function _solve_homotopy_entry(
        @nospecialize(H::AbstractHomotopy),
        @nospecialize(starts_in::AbstractVector), @nospecialize(opts::SolveOptions),
        @nospecialize(progress), catch_interrupt::Bool
    )::Result
    starts = _starts(starts_in)
    expected = _expected_or_nothing(opts)
    return Progress.with(progress, :solve, H, nothing; mode = :solve) do
        _with_interrupt_recovery(catch_interrupt, opts.targets, expected) do
            _with_checked_starts(H, starts) do valid
                _dispatch_solve_homotopy(H, valid, opts)
            end
        end
    end
end

Base.@nospecializeinfer @noinline function _solve_homotopy_stop_early(
        @nospecialize(H::AbstractHomotopy),
        @nospecialize(starts_in::AbstractVector), @nospecialize(opts::SolveOptions),
        @nospecialize(stop_early_cb), @nospecialize(progress), catch_interrupt::Bool
    )::Result
    expected = _expected_or_nothing(opts)
    return Progress.with(progress, :solve, H, nothing; mode = :solve) do
        _with_interrupt_recovery(catch_interrupt, opts.targets, expected) do
            _solve_until(result_iterator(H, starts_in, opts), stop_early_cb, expected)
        end
    end
end

Base.@nospecializeinfer @noinline function _solve_torn_dispatch(
        @nospecialize(H::ParameterHomotopy),
        @nospecialize(torn), @nospecialize(starts::AbstractVector), targets::SolveTargets.T, profile::SolveProfile.T,
        @nospecialize(options), @nospecialize(retrack), verify::VerifyMode.T, certify::CertifyMode.T,
        @nospecialize(endgame), deflation::DeflationOptions, detours::DetourOptions,
        @nospecialize(expected), rtol::Float64, normalize::Float64,
        normalize_path::NormalizePath.T, workers::Int
    )
    _solve_torn(
        H, torn, starts; targets, profile, options, retrack, verify, certify, endgame,
        deflation, detours, expected, rtol, normalize, normalize_path, workers
    )
end

Base.@nospecializeinfer function _solve_homotopy(
        @nospecialize(H::ParameterHomotopy), @nospecialize(starts::AbstractVector);
        targets::SolveTargets.T = SolveTargets.Isolated, profile::SolveProfile.T = SolveProfile.Default,
        @nospecialize(options::Union{Nothing, TrackerOptions} = nothing),
        @nospecialize(retrack = nothing),
        verify::VerifyMode.T = VerifyMode.Retracked, certify::CertifyMode.T = CertifyMode.Auto,
        @nospecialize(endgame::Union{Nothing, EndgameOptions, EndgameMode.T} = EndgameMode.Auto),
        @nospecialize(deflation::Union{Nothing, DeflationOptions} = nothing),
        @nospecialize(detours::Union{DetourMode.T, DetourOptions} = DetourMode.Default),
        @nospecialize(expected::Union{Nothing, Int} = (endgame === nothing || endgame === EndgameMode.Disabled) ? length(starts) : nothing),
        rtol::Float64 = 1.0e-6, @nospecialize(normalize::Real = 1.0e6),
        normalize_path::NormalizePath.T = NormalizePath.Auto, workers::Int = 1,
        tearing::TearingMode.T = TearingMode.Safe
    )
    _solve_homotopy_param_impl(
        H, starts, targets, profile, options, retrack, verify,
        certify, endgame, deflation, detours, expected, rtol, Float64(normalize),
        normalize_path, workers, tearing
    )
end

Base.@nospecializeinfer @noinline function _solve_homotopy_param_impl(
        @nospecialize(H::ParameterHomotopy),
        @nospecialize(starts::AbstractVector), targets::SolveTargets.T, profile::SolveProfile.T,
        @nospecialize(options), @nospecialize(retrack), verify::VerifyMode.T,
        certify::CertifyMode.T, @nospecialize(endgame), @nospecialize(deflation),
        @nospecialize(detours), @nospecialize(expected), rtol::Float64,
        normalize::Float64, normalize_path::NormalizePath.T, workers::Int, tearing::TearingMode.T
    )::Result
    workers > 0 || throw(ArgumentError("workers must be positive"))
    workers == 1 || has_worker_homotopy(H) || throw(
        ArgumentError(
            "no task-owned evaluator for $(typeof(H.F)); use workers = 1"
        )
    )
    tear_mode = tearing === TearingMode.Auto ? TearingMode.Safe : tearing
    opts_eff, retrack_eff, cert_eff, eg_eff, def_eff, det_eff =
        _resolve_solve_options(
        H, targets, profile, options, retrack, certify, endgame,
        deflation, detours
    )
    # Tearing selects coordinates, so check the length before.
    H.F isa ModelKit.InterpretedSystem && _check_starts(starts, size(H, 2))
    if tear_mode !== TearingMode.None && H.F isa ModelKit.InterpretedSystem
        torn = _maybe_tear_system(H.F.system; mode = tear_mode, parameter_homotopy = true)
        if torn !== nothing
            return Base.inferencebarrier(_solve_torn_dispatch)(
                H, torn, starts, targets, profile,
                opts_eff, retrack_eff, verify, cert_eff, eg_eff, def_eff, det_eff, expected, rtol,
                normalize, normalize_path, workers
            )::Result
        end
    end
    R_norm = _maybe_normalize_solve(
        H, starts; targets, profile, options = opts_eff,
        retrack = retrack_eff, verify, certify = cert_eff, endgame = eg_eff,
        deflation = def_eff, detours = det_eff, expected, rtol, normalize,
        normalize_path, workers
    )
    R_norm === nothing || return R_norm
    _solve_core(
        H, starts; targets, profile, options = opts_eff, retrack = retrack_eff, verify,
        certify = cert_eff, endgame = eg_eff, deflation = def_eff, detours = det_eff,
        expected, rtol, workers
    )
end

Base.@nospecializeinfer function _solve_homotopy(
        @nospecialize(H::AbstractHomotopy),
        @nospecialize(starts::AbstractVector);
        targets::SolveTargets.T = SolveTargets.Isolated, profile::SolveProfile.T = SolveProfile.Default,
        @nospecialize(options::Union{Nothing, TrackerOptions} = nothing),
        @nospecialize(retrack = nothing),
        verify::VerifyMode.T = VerifyMode.Retracked, certify::CertifyMode.T = CertifyMode.Auto,
        @nospecialize(endgame::Union{Nothing, EndgameOptions, EndgameMode.T} = EndgameMode.Auto),
        @nospecialize(deflation::Union{Nothing, DeflationOptions} = nothing),
        @nospecialize(detours::Union{DetourMode.T, DetourOptions} = DetourMode.Default),
        @nospecialize(expected::Union{Nothing, Int} = (endgame === nothing || endgame === EndgameMode.Disabled) ? length(starts) : nothing),
        rtol::Float64 = 1.0e-6, workers::Int = 1
    )
    _solve_homotopy_generic_impl(
        H, starts, targets, profile, options, retrack, verify,
        certify, endgame, deflation, detours, expected, rtol, workers
    )
end

Base.@nospecializeinfer @noinline function _solve_homotopy_generic_impl(
        @nospecialize(H::AbstractHomotopy),
        @nospecialize(starts::AbstractVector), targets::SolveTargets.T, profile::SolveProfile.T,
        @nospecialize(options), @nospecialize(retrack), verify::VerifyMode.T,
        certify::CertifyMode.T, @nospecialize(endgame), @nospecialize(deflation),
        @nospecialize(detours), @nospecialize(expected), rtol::Float64, workers::Int
    )::Result
    opts_eff, retrack_eff, cert_eff, eg_eff, def_eff, det_eff =
        _resolve_solve_options(
        H, targets, profile, options, retrack, certify, endgame,
        deflation, detours
    )
    _solve_core_impl(
        solver_homotopy(H), starts, targets, profile, opts_eff, retrack_eff,
        verify, cert_eff, eg_eff, def_eff, det_eff, expected, rtol, workers, nothing, nothing
    )
end

"""
    solve(F, starts; start_subspace, target_subspace, parameters = nothing,
          intrinsic = :auto, projective = :auto, complex_twist = :auto,
          rng = Random.Xoshiro(), kwargs...) -> Result

Track ambient solutions `starts ⊂ V(F) ∩ start_subspace` to `V(F) ∩ target_subspace` via
[`linear_subspace_homotopy`](@ref), automatically mapping between ambient coordinates `ℂⁿ`
and intrinsic subspace coordinates when intrinsic tracking is selected.
"""
Base.@nospecializeinfer function solve(
        @nospecialize(F::Union{ModelKit.System, ModelKit.InterpretedSystem}),
        @nospecialize(starts::AbstractVector); @nospecialize(progress = :auto),
        @nospecialize(show_progress = nothing), catch_interrupt::Bool = false, kw...
    )
    # As in v2, without a starting parameter vector there is no parameter
    # homotopy. Generate a start system for the target instead.
    if !isnothing(get(kw, :target_parameters, nothing)) && !haskey(kw, :start_parameters) &&
            !haskey(kw, :p₁) && !haskey(kw, :start_subspace) && nparameters(F) > 0
        return solve(F, AutoStartSystem(); progress, show_progress, catch_interrupt, kw...)
    end
    _solve_from_starts_entry(
        F, starts, _solve_options(; kw...),
        Progress.option(progress, show_progress), catch_interrupt
    )
end

Base.@nospecializeinfer @noinline function _solve_from_starts_entry(
        @nospecialize(F::Union{ModelKit.System, ModelKit.InterpretedSystem}),
        @nospecialize(starts_in::AbstractVector), @nospecialize(opts::NamedTuple),
        @nospecialize(progress), catch_interrupt::Bool
    )
    iterator = Bool(get(opts, :iterator_only, false))
    _stream_requested(iterator, get(opts, :bitmask, nothing), get(opts, :stop_early_cb, nothing), catch_interrupt)
    targets = _as_solve_targets(get(opts, :targets, SolveTargets.Isolated))
    expected = get(opts, :expected, nothing)
    starts = _starts(starts_in)
    Progress.with(iterator ? false : progress, :solve, F, nothing; mode = :solve) do
        _with_interrupt_recovery(catch_interrupt, targets, expected) do
            _solve_from_starts(F, starts; opts...)
        end
    end
end

function _solve_subspace(
        F::Union{ModelKit.System, ModelKit.InterpretedSystem},
        starts::AbstractVector;
        start_subspace::LinearSubspace,
        target_subspace::LinearSubspace,
        parameters = nothing,
        intrinsic::Union{Bool, Symbol} = :auto,
        projective::Union{Bool, Symbol} = :auto,
        complex_twist::Symbol = :auto,
        rng::Random.AbstractRNG = Random.Xoshiro(),
        certify::Union{Nothing, Symbol, CertifyMode.T} = CertifyMode.Auto,
        profile::Union{Symbol, SolveProfile.T} = SolveProfile.Default,
        kwargs...,
    )
    cert_m = _as_certify_mode(certify)
    prof_m = _as_solve_profile(profile)
    H = linear_subspace_homotopy(
        F, start_subspace, target_subspace;
        intrinsic, projective, p = parameters, complex_twist, rng
    )
    if H isa ExtrinsicSubspaceHomotopy
        return solve(H, starts; certify = cert_m, profile = prof_m, kwargs...)
    end
    if get(kwargs, :iterator_only, false) || !isnothing(get(kwargs, :stop_early_cb, nothing))
        return _stream_slice(H, starts, target_subspace; certify = cert_m, profile = prof_m, kwargs...)
    end
    starts_H = Vector{ComplexF64}[start_coordinates(H, s) for s in starts]
    R_in = solve(H, starts_H; certify = cert_m, profile = prof_m, kwargs...)
    return _ambient_result(R_in, H, target_subspace, cert_m, prof_m; starts, rtol = get(kwargs, :rtol, 1.0e-6))
end

function _ambient_result(
        R_in, H, target_subspace, certify, profile;
        starts = nothing, rtol = 1.0e-6, F_ext_target = nothing, cert_cache = nothing
    )
    # Map endpoints, attempt endpoints, and singular clusters back to ambient ℂⁿ
    records_amb, clusters_amb = _map_records_and_clusters(
        R_in,
        r -> begin
            rx = r.x_ext
            x_ext = rx === nothing ? nothing : target_extrinsic(H, rx)
            (x_ext === nothing ? target_extrinsic(H, r.x) : ComplexF64.(x_ext), x_ext)
        end,
        a -> TrackerResult(
            a.status, target_extrinsic(H, a.x), a.t, a.accuracy,
            a.accepted_steps, a.rejected_steps, a.factorizations, a.solves,
            a.x_ext === nothing ? nothing : target_extrinsic(H, a.x_ext),
            a.reason, a.cost_units, a.chk_t, nothing
        ),
        (eg, x_amb, x_amb_ext) -> EndgameResult(
            eg.kind, copy(x_amb), eg.winding, eg.accuracy,
            eg.cond, eg.radius, eg.steps, eg.confirmation,
            eg.x_ext === nothing ? x_amb_ext : target_extrinsic(H, eg.x_ext)
        ),
        pt -> target_extrinsic(H, pt)
    )
    # Keep the supplied ambient start, without a round trip through the intrinsic basis.
    if !isnothing(starts)
        for r in records_amb
            r.start_solution = Vector{ComplexF64}(starts[r.start])
        end
    end
    # Re-certify surviving ambient endpoints on the exact extrinsic target `[F(x); W.A x - W.b]`
    # so `R.certification` encloses the ambient n-dimensional coordinates directly.
    cert_eff = _solve_certification(H, _as_solve_profile(profile), _as_certify_mode(certify))
    cert_eff === CertifyMode.None && return with_fields(
        R_in; records = records_amb,
        certification = nothing, clusters = clusters_amb
    )
    ok = findall(is_nonsingular, records_amb)
    cert_amb = if isempty(ok)
        CertificationResult(SolutionCertificate[], Int[], Tuple{Int, Int}[])
    else
        ok_pts = AbstractVector[r.x_ext === nothing ? r.x : r.x_ext for r in view(records_amb, ok)]
        F_ext = F_ext_target === nothing ?
            _build_extrinsic_target_system(H.F, codim(target_subspace), H.p_fixed) :
            F_ext_target
        p_ext = vcat(vec(ComplexF64.(target_subspace.A)), ComplexF64.(target_subspace.b))
        HomotopyContinuationCore.certify(F_ext, ok_pts, p_ext; level = _to_symbol(cert_eff), cache = cert_cache, workers = 1)
    end
    # The exact slice can resolve uncertain intrinsic endpoints or expose new undecided pairs.
    conflicts, unsure = copy(R_in.conflicts), copy(R_in.unsure)
    _reconcile_cert_conflicts!(
        conflicts, unsure, cert_amb, ok, records_amb,
        R_in.endgame, cert_eff, Float64(rtol)
    )
    return with_fields(R_in; records = records_amb, conflicts, unsure, certification = cert_amb, clusters = clusters_amb)
end

Base.@nospecializeinfer function _solve_core(
        @nospecialize(H::AbstractHomotopy), @nospecialize(starts::AbstractVector);
        targets::SolveTargets.T = SolveTargets.Isolated, profile::SolveProfile.T = SolveProfile.Default,
        @nospecialize(options::TrackerOptions), @nospecialize(retrack),
        verify::VerifyMode.T, certify::CertifyMode.T,
        @nospecialize(endgame::Union{Nothing, EndgameOptions}),
        deflation::DeflationOptions = DeflationOptions(targets, profile),
        detours::DetourOptions = DetourOptions(profile),
        @nospecialize(expected::Union{Nothing, Int}),
        rtol::Float64, workers::Int,
        @nospecialize(pool = nothing), @nospecialize(batches = nothing)
    )
    with_single_blas_thread() do
        _solve_core_impl(
            solver_homotopy(H), starts, targets, profile, options, retrack,
            verify, certify, endgame, deflation, detours, expected, rtol, workers, pool, batches
        )
    end
end

Base.@nospecializeinfer @noinline function _make_worker_homotopies(@nospecialize(H::AbstractHomotopy), n::Int)
    [k == 1 ? H : worker_homotopy(H) for k in 1:n]
end

Base.@nospecializeinfer @noinline function _solve_core_impl(
        H::AbstractHomotopy,
        @nospecialize(starts::AbstractVector), targets::SolveTargets.T, profile::SolveProfile.T,
        @nospecialize(options::TrackerOptions), @nospecialize(retrack),
        verify::VerifyMode.T, certify::CertifyMode.T,
        @nospecialize(endgame::Union{Nothing, EndgameOptions}),
        deflation::DeflationOptions, detours::DetourOptions,
        @nospecialize(expected::Union{Nothing, Int}),
        rtol::Float64, workers::Int,
        @nospecialize(pool), @nospecialize(batches)
    )::Result
    workers > 0 || throw(ArgumentError("workers must be positive"))
    workers == 1 || has_worker_homotopy(H) || throw(
        ArgumentError(
            "no task-owned worker_homotopy for $(typeof(H)); use workers = 1"
        )
    )
    certify === CertifyMode.Auto &&
        throw(ArgumentError("certify must be resolved to :none, :mild or :full"))
    F_t, q_t = target_system_and_params(H)
    csys = certifiable(F_t)
    certify === CertifyMode.None || csys !== nothing || throw(
        ArgumentError(
            "certify = :$(_to_symbol(certify)) needs an InterpretedSystem; pass certify = :none"
        )
    )
    seconds = Dict(
        :first => 0.0, :retrack => 0.0, :verify => 0.0, :certify => 0.0,
        :endgame => 0.0
    )
    # nothing to track (also the second stage of `normalize` when every path failed the
    # first): an empty result instead of a scale taken over no start
    if isempty(starts)
        cert = certify === CertifyMode.None ? nothing :
            CertificationResult(SolutionCertificate[], Int[], Tuple{Int, Int}[])
        return Result(
            PathResult[], Vector{Int}[], Int[], expected, Int[], seconds, cert,
            endgame, SingularCluster[], :none, _to_symbol(targets)
        )
    end
    _check_starts(starts, size(H, 2))
    # end of the tracking stages: the target, or the endgame boundary and its parameters
    r_e = endgame === nothing ? 0.0 : endgame.boundary
    _, params = endgame === nothing ? target_system_and_params(H) : slice_system_and_params(H, r_e)
    n = min(workers, Threads.nthreads(:default), length(starts))
    m_sys, n_sys = size(H)
    if pool === nothing
        # Warm cached symbolic analysis / structural LU plan and start-set scale once serially
        # before spawning worker tasks so worker construction is lock-free and O(1).
        m_sys >= n_sys && homotopy_lu(H, m_sys, n_sys)
        scale = _start_scale!(zeros(Float64, n_sys), H, starts)
        Hs = n == 1 ? [H] : Base.inferencebarrier(_make_worker_homotopies)(H, n)::Vector{typeof(H)}
        Ws_ref = Ref{Any}(nothing)
        dcs = nothing
    else
        scale = _start_scale!(pool.scale_buf, H, starts)
        Hs = n == length(pool.Hs) ? pool.Hs : view(pool.Hs, 1:n)
        Ws_ref = pool.Ws_ref
        dcs = pool.dcs
    end
    forcing = endgame !== nothing && endgame.boundary_forcing
    opts_first = endgame === nothing ? options : _first_pass_boundary_options(options, forcing)
    records = Vector{PathResult}(undef, length(starts))
    try
        first_pass(
            Hs, starts, opts_first, r_e, seconds, forcing; records, scale, Ws_ref, batches,
            Ts_pool = pool === nothing ? nothing : pool.Ts_first
        )
        # With forcing, even a retrack at identical TrackerOptions is a stricter pass.
        conflicts, unsure, paired, retracked, detour_waypoints =
            retrack_stages!(
            records, Hs, starts, forcing ? nothing : opts_first, retrack, r_e, params,
            rtol, seconds; scale, Ws_ref, detours,
            Ts_retrack = pool === nothing ? nothing : pool.Ts_retrack, dup_caches = dcs
        )
        verify === VerifyMode.None ||
            reverse_check!(
            records, Hs, starts, verify, endgame !== nothing, r_e, rtol, seconds;
            scale, Ws_ref, detour_waypoints, pool, factorization = options.factorization
        )
        # Across a branch point, a straight restart can reach a regular
        # root on the wrong sheet. Reuse the pinch checkpoint only after
        # the straight retries leave a collision or a failed reverse check.
        if detours.mode !== :none && (
                !isempty(conflicts) ||
                    any(r -> r.reverse in (:failed, :mismatch), records)
            )
            retry = BitSet(Iterators.flatten(conflicts))
            for r in records
                r.reverse in (:failed, :mismatch) && push!(retry, r.start)
            end
            if Base.inferencebarrier(_recover_midpath_detours_impl!)(
                    records, Hs, starts,
                    retrack, r_e, params, rtol, seconds, scale, detour_waypoints, detours,
                    retry
                )::Bool
                conflicts, unsure, paired = endpoint_conflicts(Hs, records, rtol, params, r_e)
                if verify !== VerifyMode.None
                    changed = [records[i] for i in retry if haskey(detour_waypoints, i)]
                    reverse_check!(
                        changed, Hs, starts, VerifyMode.All, endgame !== nothing, r_e, rtol,
                        seconds; scale, Ws_ref, detour_waypoints, pool,
                        factorization = options.factorization
                    )
                end
            end
        end
        sclusters = SingularCluster[]
        certs = certify === CertifyMode.None || csys === nothing ? nothing :
            Vector{Union{Nothing, SolutionCertificate}}(nothing, length(starts))
        if endgame !== nothing
            t0 = time()
            sclusters, conflicts, unsure, paired =
                endgame_stage!(
                records, Hs, starts, options, retrack, endgame, r_e, rtol,
                certify, certs; scale, Ws_ref, deflation, batches,
                Es_pool = pool === nothing ? nothing : pool.Es,
                chart_templates_pool = pool === nothing ? nothing : pool.chart_templates,
                dup_caches = dcs
            )
            seconds[:endgame] += time() - t0
        end
        if !isempty(unsure) && (
                certify !== CertifyMode.None || (
                    csys !== nothing && let (mc, nc) = size(csys)
                        mc == nc
                    end
                )
            )
            Base.inferencebarrier(certify_lone!)(unsure, paired, records, csys, q_t, seconds, certs)
        end
        cert = _certify_records!(
            records, conflicts, unsure, csys, q_t, endgame, certify, rtol,
            seconds; Hs, ccs_pool = pool === nothing ? nothing : pool.ccs,
            pre_certs = certs, reuse_square_only = true, progress = true
        )
        if F_t isa SquaredSystem && size(F_t.original, 1) > size(F_t.original, 2)
            conflicts, unsure, cert, sclusters = Base.inferencebarrier(_filter_excess_solutions!)(
                records, conflicts, unsure, cert, sclusters, F_t.original, q_t, workers
            )::Tuple{Vector{Vector{Int}}, Vector{Int}, Union{Nothing, CertificationResult}, Vector{SingularCluster}}
        end
        for i in eachindex(records)
            records[i].start_solution = Vector{ComplexF64}(starts[i])
            records[i].boundary = r_e
        end
        _fill_residuals!(records, csys, q_t)
        Result(
            records, conflicts, unsure, expected, retracked, seconds, cert, endgame,
            sclusters, :none, _to_symbol(targets)
        )
    catch err
        _catch_interrupt(err) || rethrow()
        Base.inferencebarrier(_partial_solve)(
            records, n_sys, F_t, q_t, csys, targets, expected, endgame,
            certify, rtol, seconds
        )::Result
    end
end

# Post-filter excess solutions of a `SquaredSystem` inside `_solve_core`.
@inline function _check_one_excess_record(
        cache::CertifyCache,
        F_orig::ModelKit.InterpretedSystem,
        r::PathResult,
        c_i::Union{Nothing, SolutionCertificate},
        @nospecialize(q),
        need_cert::Bool,
    )
    if is_nonsingular(r)
        st = Certification.excess_solution_check_with_cache(cache, F_orig, r.x, q; cert = c_i, prove = false)
        st === :excess && return (:excess, nothing)
        if need_cert
            # A certificate for the square combination cannot certify F_orig.
            x = isnothing(r.x_ext) ? r.x : r.x_ext
            original = certify_endpoint!(cache, x, q, r.start)
            return is_certified(original) ? (:keep, original) : (:unverified, nothing)
        end
        return (:keep, nothing)
    else
        tol_s = (r.endgame !== nothing && isfinite(r.endgame.accuracy)) ?
            max(1.0e-4, 100.0 * r.endgame.accuracy) : 1.0e-4
        st = Certification.excess_solution_check_with_cache(cache, F_orig, r.x, q; tol = tol_s, prove = false)
        return (st === :excess ? :excess : :keep, nothing)
    end
end

Base.@nospecializeinfer @noinline function _filter_excess_solutions!(
        records::Vector{PathResult},
        conflicts::Vector{Vector{Int}},
        unsure::Vector{Int},
        cert::Union{Nothing, CertificationResult},
        sclusters::Vector{SingularCluster},
        F_orig::ModelKit.InterpretedSystem,
        @nospecialize(q),
        workers::Int = 1,
    )
    size(F_orig, 1) > size(F_orig, 2) || return (conflicts, unsure, cert, sclusters)
    ok_before = Int[r.start for r in records if is_nonsingular(r)]
    cert_map = Dict{Int, SolutionCertificate}()
    if cert !== nothing
        for (k, idx) in enumerate(ok_before)
            k ≤ length(cert.certificates) && (cert_map[idx] = cert.certificates[k])
        end
    end
    cand_idx = Int[i for i in eachindex(records) if is_nonsingular(records[i]) || records[i].kind === :singular]
    removed = Set{Int}()
    unverified = Int[]
    need_cert = cert !== nothing
    nw = max(1, min(workers, Threads.nthreads(:default), length(cand_idx)))
    min_par = need_cert ? 128 : 1024
    if nw > 1 && length(cand_idx) >= min_par
        ccs = _make_certify_caches([k == 1 ? F_orig : worker_system(F_orig) for k in 1:nw], nw)
        verdicts = Vector{Symbol}(undef, length(cand_idx))
        new_certs = Vector{Union{Nothing, SolutionCertificate}}(nothing, length(cand_idx))
        orig_certs = Union{Nothing, SolutionCertificate}[
            is_nonsingular(records[i]) ? get(cert_map, records[i].start, nothing) : nothing
                for i in cand_idx
        ]
        each_path(ccs, length(cand_idx)) do ccw, j
            r = records[cand_idx[j]]
            v, nc = _check_one_excess_record(ccw, ccw.F, r, orig_certs[j], q, need_cert)
            verdicts[j] = v
            new_certs[j] = nc
        end
        for j in eachindex(cand_idx)
            r = records[cand_idx[j]]
            v = verdicts[j]
            if v === :excess
                r.status = :excess_solution
                r.kind = :excess_solution
                r.cluster = 0
                push!(removed, r.start)
            elseif v === :unverified
                r.status = r.kind = :unverified
                r.cluster = 0
                push!(unverified, r.start)
                push!(removed, r.start)
            elseif new_certs[j] !== nothing
                cert_map[r.start] = new_certs[j]::SolutionCertificate
            end
        end
    else
        cache = certify_cache(F_orig)
        for i in cand_idx
            r = records[i]
            c_i = is_nonsingular(r) ? get(cert_map, r.start, nothing) : nothing
            v, nc = _check_one_excess_record(cache, F_orig, r, c_i, q, need_cert)
            if v === :excess
                r.status = :excess_solution
                r.kind = :excess_solution
                r.cluster = 0
                push!(removed, r.start)
            elseif v === :unverified
                r.status = r.kind = :unverified
                r.cluster = 0
                push!(unverified, r.start)
                push!(removed, r.start)
            elseif nc !== nothing
                cert_map[r.start] = nc
            end
        end
    end
    isempty(removed) && isnothing(cert) && return (conflicts, unsure, cert, sclusters)
    _prune_dropped_records!(
        records, conflicts, unsure, cert, sclusters, removed, cert_map;
        extra_unsure = unverified, merge_cert_conflicts = true
    )
end


Base.@nospecializeinfer @noinline function _checkpoint_first_pass_run!(
        @nospecialize(batches),
        @nospecialize(Hs), records::Vector{PathResult}, @nospecialize(starts),
        @nospecialize(starts_v), @nospecialize(Ts), @nospecialize(options::TrackerOptions),
        @nospecialize(scale), r_e::Float64, forcing::Bool,
        Ws_ref::Union{Nothing, Base.RefValue}
    )
    _checkpoint_first_pass!(batches, Hs[1], records, starts, options, scale, r_e, forcing) do ids
        _initial_tracks!(records, Ts, Hs, starts, starts_v, ids, options, r_e, Ws_ref)
    end
end

Base.@nospecializeinfer @noinline function _report_solve_plan(@nospecialize(Hs), nstarts::Int)
    homotopy = replace(string(nameof(typeof(unwrap_homotopy(first(Hs))))), r"(?<=[a-z])(?=[A-Z])" => " ")
    Progress.emit(:plan; homotopy, paths = nstarts, workers = length(Hs))
end

# Step 1 of `solve`: every start tracked to r_e with the first-pass options (stage 0)
Base.@nospecializeinfer function first_pass(
        @nospecialize(Hs), @nospecialize(starts), @nospecialize(options::TrackerOptions),
        r_e::Float64, seconds, forcing::Bool;
        scale::Union{Nothing, Vector{Float64}} = nothing,
        Ws_ref::Union{Nothing, Base.RefValue} = nothing,
        @nospecialize(Ts_pool = nothing), @nospecialize(batches = nothing),
        records::Vector{PathResult} = Vector{PathResult}(undef, length(starts))
    )
    Ts = _make_scaled_trackers(Hs, options, starts, scale; forcing, Ts_pool)
    nstarts = length(starts)
    t0 = time()
    # Keep global indices for the toric cell lookup and the output sink.
    # Convert mixed-precision starts once, only for the SIMD pass.
    starts_v = if !(starts isa AbstractVector{<:AbstractVector{ComplexF64}}) &&
            _batch_group(first(Hs), nstarts) && r_e < 1.0 && _can_batch_track(Ts)
        Vector{ComplexF64}[Vector{ComplexF64}(x) for x in starts]
    else
        starts
    end
    Progress.observing(:solve) && Base.inferencebarrier(_report_solve_plan)(Hs, nstarts)
    Progress.batch(:tracking, 0, nstarts)
    if isnothing(batches)
        counter = Progress.path_progress(:tracking, nstarts)
        _initial_tracks!(
            records, Ts, Hs, starts, starts_v, 1:nstarts, options, r_e, Ws_ref,
            counter
        )
        counter === nothing ? Progress.batch(:tracking, nstarts, nstarts) : Progress.finish_paths!(counter)
    else
        Base.inferencebarrier(_checkpoint_first_pass_run!)(
            batches, Hs, records, starts, starts_v,
            Ts, options, scale, r_e, forcing, Ws_ref
        )
    end
    seconds[:first] += time() - t0
    records
end

# Regeneration selects the starts before this pass and writes local path indices.
# A solve writes the original indices, including when some paths run separately.
Base.@nospecializeinfer function _track_first_batches!(
        @nospecialize(work), chunks, sink,
        @nospecialize(starts), @nospecialize(indices), r_e, max_steps, @nospecialize(counter = nothing)
    )
    each_chunk(work, chunks.count) do (T, W), c
        paths = _first_pass_range(chunks, c)
        ids = isnothing(indices) ? paths : view(indices, paths)
        batch_track_chunk!(W, T, sink, starts, ids, 1.0, r_e, max_steps, false)
        isnothing(counter) && return
        # Without an endgame a successful path ends at a regular solution.
        if r_e == 0
            Progress.advance_paths!(counter, length(paths); _outcome_counts(sink.records, ids)...)
        else
            Progress.advance_paths!(counter, length(paths))
        end
    end
end

Base.@nospecializeinfer function _initial_tracks!(
        records::Vector{PathResult}, @nospecialize(Ts), @nospecialize(Hs),
        @nospecialize(starts), @nospecialize(starts_v), @nospecialize(indices),
        @nospecialize(options::TrackerOptions), r_e::Float64, Ws_ref::Union{Nothing, Base.RefValue},
        @nospecialize(counter = nothing)
    )
    nstarts = length(indices)
    can_batch = r_e < 1.0 && _can_batch_track(Ts)
    has_ext = can_batch && !(starts isa AbstractVector{<:AbstractVector{ComplexF64}}) &&
        any(i -> starts[i] isa AbstractVector{ComplexDF64} || starts[i] isa AbstractVector{ComplexQD}, indices)
    batch_idx, scalar_idx = if !can_batch
        (Int[], indices)
    elseif !has_ext
        _batch_group(first(Hs), nstarts) ? (indices, Int[]) : (Int[], indices)
    else
        f64 = Int[
            i for i in indices if !(
                    starts[i] isa AbstractVector{ComplexDF64} ||
                    starts[i] isa AbstractVector{ComplexQD}
                )
        ]
        ext = Int[
            i for i in indices if starts[i] isa AbstractVector{ComplexDF64} ||
                starts[i] isa AbstractVector{ComplexQD}
        ]
        _batch_group(first(Hs), length(f64)) ? (f64, ext) : (Int[], indices)
    end
    if !isempty(batch_idx)
        nb = length(batch_idx)
        sink = FirstPassSink(records)
        Ws = _get_batch_workspaces(Hs, Ws_ref, nb)
        work = [(Ts[k], Ws[k]) for k in eachindex(Hs)]
        _track_first_batches!(
            work, _first_pass_chunks(nb), sink, starts_v, batch_idx,
            r_e, options.max_steps, counter
        )
    end
    if !isempty(scalar_idx)
        each_path(Ts, length(scalar_idx)) do T, j
            i = scalar_idx[j]
            r = _track_segment(T, starts[i]; to = r_e)
            records[i] = PathResult(
                i, r.status, copy(r.x), 0, [r], :none, :none, 0, 0,
                nothing, r.x_ext
            )
            if counter === nothing
            elseif r_e == 0
                Progress.advance_paths!(counter; _outcome_counts(records, i:i)...)
            else
                Progress.advance_paths!(counter)
            end
        end
    end
    nothing
end

_expanded_limits(o::TrackerOptions) = with_options(
    o;
    max_steps = max(o.max_steps, 6_000), max_dd_steps = max(o.max_dd_steps, 4_000),
    max_qd_steps = max(o.max_qd_steps, 1_500)
)

function _retry_with_extension(T::Tracker, x, r_e, limits)
    set_segment!(T.seg, T.homotopy, 1.0, r_e)
    ext = RetryExtension(limits, nothing)
    o = T.options
    r = track_line(T, x, o.max_steps, false, nothing, Inf, o.max_dd_steps, ext)
    return ext.stop === nothing ? (r, nothing) : (ext.stop, r)
end

# Step 2 of `solve`: the members of duplicate clusters, the endpoints the detector cannot
# decide that have a neighbour, and (at stage 1 only) the failed paths, tracked again with
# the `retrack` settings. Returns the conflicts, unsure and paired records after the last
# stage, and the number of records tracked at each stage.
Base.@nospecializeinfer function retrack_stages!(
        records::Vector{PathResult}, @nospecialize(Hs), @nospecialize(starts),
        @nospecialize(options), @nospecialize(retrack), r_e::Float64, @nospecialize(params),
        rtol::Float64, seconds::Dict{Symbol, Float64};
        @nospecialize(scale::Union{Nothing, Vector{Float64}} = nothing),
        @nospecialize(Ws_ref::Union{Nothing, Base.RefValue} = nothing),
        detours::DetourOptions = DetourOptions(),
        @nospecialize(Ts_retrack = nothing),
        @nospecialize(dup_caches = nothing)
    )
    _retrack_stages_impl!(
        records, Hs, starts, options, retrack, r_e, params, rtol, seconds,
        scale, Ws_ref, detours, Ts_retrack, dup_caches
    )
end

Base.@nospecializeinfer @noinline function _retrack_stages_impl!(
        records::Vector{PathResult}, @nospecialize(Hs),
        @nospecialize(starts), @nospecialize(options), @nospecialize(retrack),
        r_e::Float64, @nospecialize(params), rtol::Float64, seconds::Dict{Symbol, Float64},
        @nospecialize(scale), @nospecialize(Ws_ref), detours::DetourOptions,
        @nospecialize(Ts_retrack), @nospecialize(dup_caches)
    )
    conflicts, unsure, paired = endpoint_conflicts(Hs, records, rtol, params, r_e; dup_caches)
    if isempty(conflicts) && isempty(paired) && all(is_nonsingular, records)
        return (conflicts, unsure, paired, Int[], Dict{Int, Vector{ComplexF64}}())
    end
    Base.inferencebarrier(_retrack_stages_active!)(
        records, Hs, starts, options, retrack, r_e,
        params, rtol, seconds, scale, Ws_ref, detours, Ts_retrack, dup_caches,
        conflicts, unsure, paired
    )
end

Base.@nospecializeinfer @noinline function _retrack_stages_active!(
        records::Vector{PathResult}, @nospecialize(Hs),
        @nospecialize(starts), @nospecialize(options), @nospecialize(retrack),
        r_e::Float64, @nospecialize(params), rtol::Float64, seconds::Dict{Symbol, Float64},
        @nospecialize(scale), @nospecialize(Ws_ref), detours::DetourOptions,
        @nospecialize(Ts_retrack), @nospecialize(dup_caches),
        conflicts::Vector{Vector{Int}}, unsure::Vector{Int}, paired::Vector{Int}
    )
    H = Hs[1]
    retracked = Int[]
    prev = options
    starts_v = nothing
    defer_pinch = detours.mode !== :none && !isempty(retrack) &&
        supports_complex_detours(H) && r_e < 1.0 && retrack[1].max_steps ≥ 100
    pinched_deferred = Int[]
    continued = Dict{Int, TrackerResult}()
    detour_waypoints = Dict{Int, Vector{ComplexF64}}()
    for (k, o) in enumerate(retrack)
        failed = if k == 1
            f = Int[]
            for r in records
                is_success(r) && continue
                if defer_pinch && !isempty(r.attempts) &&
                        r.attempts[end].x_ext !== nothing &&
                        r.attempts[end].reason in (:divisor_blowup, :pinched_singularity)
                    push!(pinched_deferred, r.start)
                else
                    push!(f, r.start)
                end
            end
            f
        else
            Int[]
        end
        todo = sort!(union(reduce(vcat, conflicts; init = Int[]), paired, failed))
        isempty(todo) && break
        o == prev && (push!(retracked, 0); continue)
        # A larger budget cannot change a completed first pass. Only retry
        # failures until a stage changes the numerical settings as well.
        if k == 1 && prev !== nothing && with_options(
                prev; o.max_steps, o.max_dd_steps,
                o.max_qd_steps, o.max_cost_units
            ) == o
            todo = failed
            isempty(todo) && (push!(retracked, 0); continue)
        end
        prev = o
        Progress.solve_stage(:retracking, length(todo))
        nw = min(length(Hs), length(todo))
        Tks = _make_scaled_trackers(
            Hs, o, starts, scale, nw;
            Ts_pool = Ts_retrack !== nothing && k ≤ length(Ts_retrack) ? Ts_retrack[k] : nothing
        )
        t0 = time()
        todo_has_ext = !(starts isa AbstractVector{<:AbstractVector{ComplexF64}}) &&
            any(
            i -> starts[i] isa AbstractVector{ComplexDF64} ||
                starts[i] isa AbstractVector{ComplexQD}, todo
        )
        H_raw = unwrap_homotopy(H)
        geo_resume = k == 1 && o.max_steps ≥ 100 && H_raw isa ParameterHomotopy &&
            H_raw.path === :geometric && !isempty(failed)
        if !geo_resume && !todo_has_ext && _batch_group(first(Hs), length(todo)) && r_e < 1.0 && _can_batch_track(Tks)
            if starts_v === nothing
                starts_v = starts isa AbstractVector{<:AbstractVector{ComplexF64}} ? starts :
                    Vector{ComplexF64}[Vector{ComplexF64}(x) for x in starts]
            end
            sink = RetrackSink(records, k)
            Ws = _get_batch_workspaces(Hs, Ws_ref, length(todo))
            work = [(Tks[w], Ws[w]) for w in 1:nw]
            nchunks = cld(length(todo), BATCH_CHUNK)
            each_chunk(work, nchunks) do (T, W), c
                lo = (c - 1) * BATCH_CHUNK + 1
                hi = min(c * BATCH_CHUNK, length(todo))
                batch_track_chunk!(
                    W, T, sink, starts_v, view(todo, lo:hi),
                    1.0, Float64(r_e), o.max_steps, false
                )
            end
        else
            # Continue only the failed paths of an eligible geometric retry.
            limits = geo_resume ? _expanded_limits(o) : nothing
            pending = geo_resume ? Vector{Union{Nothing, TrackerResult}}(nothing, length(todo)) : nothing
            each_path(Tks, length(todo)) do Tk, j
                i = todo[j]
                rec = records[i]
                r = if geo_resume && !is_success(rec)
                    first_stop, pending[j] = Base.inferencebarrier(_retry_with_extension)(Tk, starts[i], r_e, limits)
                    first_stop
                else
                    _track_segment(Tk, starts[i]; to = r_e)
                end
                _apply_retrack_result!(rec, r, k)
            end
            if geo_resume
                for j in eachindex(todo)
                    pending[j] === nothing || (continued[todo[j]] = pending[j])
                end
            end
        end
        seconds[:retrack] += time() - t0
        push!(retracked, length(todo))
        conflicts, unsure, paired = endpoint_conflicts(Hs, records, rtol, params, r_e; dup_caches)
    end
    function _scalar_retrack_pass!(
            ids::Vector{Int}, opts_p::TrackerOptions, stage::Int;
            cached = nothing, clear_detours::Bool = false, overwrite_on_fail::Bool = true
        )
        Ts_p = _make_scaled_trackers(Hs, opts_p, starts, scale, min(length(Hs), length(ids)))
        t0 = time()
        each_path(Ts_p, length(ids)) do Tp, j
            i = ids[j]
            r = cached === nothing ? _track_segment(Tp, starts[i]; to = r_e) :
                get(cached, i) do;
                    _track_segment(Tp, starts[i]; to = r_e)
            end
            _apply_retrack_result!(records[i], r, stage; overwrite_on_fail)
            clear_detours && is_success(r) && delete!(detour_waypoints, i)
        end
        seconds[:retrack] += time() - t0
        endpoint_conflicts(Hs, records, rtol, params, r_e)
    end
    # Before trying local complex bypasses, give any path that was still actively making
    # straight-line progress (`reason === :budget_progressing`, `t ≥ 0.5`) one expanded
    # straight-line budget pass so healthy long DD/QD paths finish without detouring.
    post_recovered = false
    if !isempty(retrack) && retrack[1].max_steps ≥ 100
        prog_paths = Int[
            r.start for r in records if !is_success(r) && !isempty(r.attempts) &&
                _can_extend(r.attempts[end])
        ]
        if !isempty(prog_paths)
            conflicts, unsure, paired = _scalar_retrack_pass!(
                prog_paths, _expanded_limits(retrack[1]), 1; cached = continued
            )
            post_recovered = true
        end
    end
    # Stay on the prescribed path as long as possible: it alone defines which start belongs
    # to which endpoint. Restart the local clock if a step is too small to advance the
    # original Float64 clock, before any detour. Keep the original endpoints for all
    # parameter evaluations.
    if !isempty(retrack) && retrack[1].max_steps ≥ 100 && any(!is_success, records) &&
            Base.inferencebarrier(_recover_straight_reanchor!)(records, H, starts, retrack, r_e, seconds, scale)::Bool
        conflicts, unsure, paired = endpoint_conflicts(Hs, records, rtol, params, r_e)
        post_recovered = true
    end
    if detours.mode !== :none && any(!is_success, records) &&
            Base.inferencebarrier(_recover_midpath_detours_impl!)(
            records, Hs, starts, retrack, r_e,
            params, rtol, seconds, scale, detour_waypoints, detours
        )::Bool
        conflicts, unsure, paired = endpoint_conflicts(Hs, records, rtol, params, r_e)
        post_recovered = true
    end
    if any(!is_success, records) &&
            Base.inferencebarrier(recover_midpath_blowups!)(records, H, starts, r_e, retrack, options, seconds)::Bool
        conflicts, unsure, paired = endpoint_conflicts(Hs, records, rtol, params, r_e)
        post_recovered = true
    end
    # If any deferred pinched path was STILL not resolved by local checkpoint bypass or
    # mid-path chart recovery, give it one straight-line retrack[1] attempt.
    still_pinched = Int[i for i in pinched_deferred if !is_success(records[i])]
    if !isempty(still_pinched)
        conflicts, unsure, paired = _scalar_retrack_pass!(still_pinched, retrack[1], 1)
        post_recovered = true
    end
    # If a post-loop recovery (detour, deferred retrack, or mid-path blowup chart)
    # succeeded and revealed a conflict with an earlier stage-0/1 path (e.g. a stage-0 path
    # that had jumped onto the deferred path's root), run the retrack stages on the new
    # conflict/paired members so the jumper is retracked at tighter β_τ.
    if post_recovered && (!isempty(conflicts) || !isempty(paired))
        for (k, o) in enumerate(retrack)
            todo = sort!(union(reduce(vcat, conflicts; init = Int[]), paired))
            isempty(todo) && break
            # Skip members that already succeeded at stage ≥ k during this pass
            todo_k = Int[i for i in todo if records[i].stage < k]
            isempty(todo_k) && (todo_k = todo)
            conflicts, unsure, paired = _scalar_retrack_pass!(
                todo_k, o, k;
                clear_detours = true, overwrite_on_fail = false
            )
            while length(retracked) < k
                push!(retracked, 0)
            end
            retracked[k] += length(todo_k)
        end
    end
    conflicts, unsure, paired, retracked, detour_waypoints
end

# Retry straight paths that exhaust Float64 clock resolution mid-segment.
# The same recovery applies to each start, regardless of the number of paths.
@noinline function _recover_straight_reanchor!(
        records::Vector{PathResult}, @nospecialize(H),
        @nospecialize(starts), @nospecialize(retrack), r_e::Float64, seconds::Dict{Symbol, Float64},
        @nospecialize(scale)
    )::Bool
    H_raw = unwrap_homotopy(H)
    (H_raw isa ParameterHomotopy && H_raw.path === :linear && !isempty(retrack)) || return false
    cands = Int[]
    for r in records
        is_success(r) && continue
        isempty(r.attempts) && continue
        _is_straight_reanchor_candidate(r.attempts[end]) && push!(cands, r.start)
    end
    isempty(cands) && return false
    t0 = time()
    o0 = retrack[1]
    any_ok = false
    for idx in cands
        rec = records[idx]
        res = _track_straight_reanchor(H_raw, rec.attempts[end], o0, scale, _line_segment(1.0, r_e))
        if is_success(res)
            _apply_retrack_result!(rec, res, 1)
            any_ok = true
        end
    end
    seconds[:retrack] += time() - t0
    return any_ok
end


# Step 3 of `solve` (`verify`): the endpoints tracked back to the start parameters with
# default settings; with an endgame from the boundary back along the same line, without one
# along the reverse homotopy.
Base.@nospecializeinfer function reverse_check!(
        records::Vector{PathResult}, @nospecialize(Hs), @nospecialize(starts),
        verify::VerifyMode.T, from_boundary::Bool, r_e::Float64, rtol::Float64, seconds;
        scale::Union{Nothing, Vector{Float64}} = nothing,
        Ws_ref::Union{Nothing, Base.RefValue} = nothing,
        detour_waypoints::Union{Nothing, Dict{Int, Vector{ComplexF64}}} = nothing,
        @nospecialize(pool = nothing),
        @nospecialize(factorization = nothing)
    )
    check = [
        r for r in records if is_nonsingular(r) && (
                verify === VerifyMode.All || r.stage > 0 ||
                length(r.attempts) > 1
            )
    ]
    isempty(check) && return
    Base.inferencebarrier(_reverse_check_active!)(
        check, Hs, starts, from_boundary, r_e, rtol,
        seconds, scale, Ws_ref, detour_waypoints, pool, factorization
    )
end

Base.@nospecializeinfer @noinline function _reverse_check_active!(
        check::Vector{PathResult}, @nospecialize(Hs),
        @nospecialize(starts), from_boundary::Bool, r_e::Float64, rtol::Float64, seconds,
        scale::Union{Nothing, Vector{Float64}}, Ws_ref::Union{Nothing, Base.RefValue},
        detour_waypoints::Union{Nothing, Dict{Int, Vector{ComplexF64}}},
        @nospecialize(pool), @nospecialize(factorization)
    )
    Progress.solve_stage(:reverse_check, length(check))
    t0 = time()
    nw = min(length(Hs), length(check))
    use_reversed = !from_boundary && can_reverse(Hs[1])
    from, to = from_boundary ? (r_e, 1.0) : (use_reversed ? (1.0, 0.0) : (0.0, 1.0))
    use_pool_rev = pool !== nothing && pool.Ts_rev !== nothing && length(pool.Ts_rev) ≥ nw &&
        (!use_reversed || (pool.Hs_rev !== nothing && length(pool.Hs_rev) ≥ nw))
    if use_pool_rev
        if use_reversed
            H_rev = nw == length(pool.Hs_rev) ? pool.Hs_rev : view(pool.Hs_rev, 1:nw)
            W_rev = pool.Ws_rev_ref[]
            if W_rev !== nothing && nw > length(W_rev)
                W_rev = pool.Ws_rev_ref[] = nothing
            end
            for w in 1:nw
                hr = unwrap_homotopy(H_rev[w])
                hw = unwrap_homotopy(Hs[w])
                retarget_homotopy!(hr, hw.q, hw.p)
                if hr isa ParameterHomotopy && hw isa ParameterHomotopy
                    hr.bend[] = -hw.bend[]
                end
                W_rev !== nothing && init_batch_homotopy!(W_rev[w], H_rev[w])
            end
        else
            H_rev = Hs
        end
        Tbs = nw == length(pool.Ts_rev) ? pool.Ts_rev : view(pool.Ts_rev, 1:nw)
    else
        rev_opts = _reverse_options(factorization)
        H_rev = use_reversed ? [reverse(Hs[w]) for w in 1:nw] : Hs
        Tbs = [Tracker(H_rev[w]; options = rev_opts) for w in 1:nw]
    end
    check_xs = [r.x for r in check]
    if from_boundary && scale !== nothing
        copyto!(Tbs[1].s, scale)
    else
        set_scale!(Tbs[1], from_boundary ? starts : check_xs)
    end
    _refresh_tracker_log_ratios!(Tbs[1])
    for w in 2:nw
        copyto!(Tbs[w].s, Tbs[1].s)
        _refresh_tracker_log_ratios!(Tbs[w])
    end
    ncheck = length(check)
    s_max = isempty(Tbs[1].s) ? 0.0 : maximum(Tbs[1].s)
    # Compare with the size of the whole point. The start points are only accurate up to
    # errors of this size, also in a coordinate that is small.
    σ_rev = s_max > 0.0 ? max.(Tbs[1].s, 1.0e-4 * s_max) : ones(length(Tbs[1].s))
    check_has_ext = any(r -> r.x_ext !== nothing, check)
    has_detours = detour_waypoints !== nothing && !isempty(detour_waypoints)
    # A restart runs along the line from its start. The way back from the endgame boundary is
    # the second piece of the reversed line.
    H_back = unwrap_homotopy(H_rev[1])
    can_rev_reanchor = (from_boundary || use_reversed) &&
        H_back isa ParameterHomotopy && H_back.path === :linear
    can_rev_reanchor && from_boundary && (H_back = reverse(H_back))
    back = from_boundary ? _line_segment(1 - Float64x4(r_e), 0.0) : _line_segment(1.0, 0.0)
    if !check_has_ext && !has_detours && _batch_group(first(Hs), ncheck) &&
            _can_batch_track(Tbs)
        pinched = can_rev_reanchor ? Vector{Union{Nothing, TrackerResult}}(nothing, ncheck) : nothing
        sink = ReverseCheckSink(check, starts, rtol, σ_rev, pinched)
        Ws = use_reversed ?
            (
                use_pool_rev ? _get_batch_workspaces(H_rev, pool.Ws_rev_ref, ncheck) :
                _get_batch_workspaces(H_rev, nothing, ncheck)
            ) :
            _get_batch_workspaces(Hs, Ws_ref, ncheck)
        work = [(Tbs[w], Ws[w]) for w in 1:nw]
        nchunks = cld(ncheck, BATCH_CHUNK)
        each_chunk(work, nchunks) do (T, W), c
            lo = (c - 1) * BATCH_CHUNK + 1
            hi = min(c * BATCH_CHUNK, ncheck)
            batch_track_chunk!(
                W, T, sink, check_xs, lo:hi, Float64(from), Float64(to),
                T.options.max_steps, false
            )
        end
        if pinched !== nothing
            for j in 1:ncheck
                a_p = pinched[j]
                a_p === nothing && continue
                r2 = _track_straight_reanchor(H_back::ParameterHomotopy, a_p, Tbs[1].options, Tbs[1].s, back)
                if is_success(r2)
                    x_back = r2.x_ext !== nothing ? r2.x_ext : r2.x
                    rec = check[j]
                    rec.reverse = _reverse_status(x_back, starts[rec.start], σ_rev, rtol)
                end
            end
        end
    else
        each_path(Tbs, ncheck) do Tb, j
            rec = check[j]
            x_rev = rec.x_ext !== nothing ? rec.x_ext : rec.x
            wps = has_detours ? get(detour_waypoints, rec.start, nothing) : nothing
            r = if wps === nothing || isempty(wps)
                r0 = _track_segment(Tb, x_rev; from, to)
                if !is_success(r0) && can_rev_reanchor && _is_straight_reanchor_candidate(r0)
                    _track_straight_reanchor(
                        from_boundary ? reverse(unwrap_homotopy(Tb.homotopy)) :
                            unwrap_homotopy(Tb.homotopy)::ParameterHomotopy, r0, Tb.options, Tb.s, back
                    )
                else
                    r0
                end
            else
                # Reverse along the exact complex bypass waypoints that avoided the mid-path pole.
                x_cur = x_rev
                c_cur = ComplexF64(from)
                r_last = nothing
                for k in length(wps):-1:0
                    nxt = if k ≥ 1
                        use_reversed ? (ComplexF64(1.0) - wps[k]) : wps[k]
                    else
                        ComplexF64(to)
                    end
                    abs(nxt - c_cur) < 1.0e-12 && continue
                    r_leg = _track_segment(Tb, x_cur; from = c_cur, to = nxt)
                    r_last = r_leg
                    is_success(r_leg) || break
                    x_cur = r_leg.x_ext !== nothing ? r_leg.x_ext : r_leg.x
                    c_cur = nxt
                end
                r_last === nothing ? _track_segment(Tb, x_rev; from, to) : r_last
            end
            x_back = r.x_ext !== nothing ? r.x_ext : r.x
            rec.reverse = !is_success(r) ? :failed :
                _reverse_status(x_back, starts[rec.start], σ_rev, rtol)
        end
    end
    seconds[:verify] += time() - t0
end
