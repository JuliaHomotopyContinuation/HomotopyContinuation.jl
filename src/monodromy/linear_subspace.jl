##########################################################################
## `LinearSubspace` Slice Monodromy, In-Loop Affine Trace Test
## & `monodromy_decompose!` Witness-Set Orbit Breakup (WP-M4 / WP-OD5)
##########################################################################

# Pack / unpack `(A, b)` as a parameter vector `[vec(A); b]` of length `c * (n + 1)`
function _subspace_to_params(L::LinearSubspace)
    vcat(vec(ComplexF64.(L.A)), ComplexF64.(L.b))
end

function _params_to_subspace(p::Vector{ComplexF64}, c::Int, n::Int)
    A = reshape(copy(view(p, 1:(c * n))), c, n)
    b = copy(view(p, (c * n + 1):(c * (n + 1))))
    LinearSubspace(A, b)
end

# The evaluators of a system are built once. Each call returns a copy with its own buffers.
_evaluator(F::ModelKit.System) = _shared_evaluator(() -> _quick_evaluator(F), F, :evaluator)
function _shared_evaluator(build, F::ModelKit.System, key::Symbol)
    base = ModelKit.solver_cache!(F, key) do
        G = build()
        certification_system(G)
        G
    end
    worker_system(base::ModelKit.InterpretedSystem)
end

# Build the UN-SQUARED `(m + c) × n` parameterized slice system:
#   `F_slice(x; vec(A), b) = [F(x; fixed_p); A * x - b] = 0`
# Zero Bertini squaring (`R_sq` deleted in WP-OD5) — exact variety with zero excess roots.
function _build_slice_system(
    F_in::Union{ModelKit.System,ModelKit.InterpretedSystem},
    c::Int,
    ::Random.AbstractRNG = Random.Xoshiro();
    fixed_p::Union{Nothing,AbstractVector} = nothing,
)
    F_base = F_in isa ModelKit.System ? F_in : F_in.system
    m, n = size(F_base)
    (1 <= c <= n) || throw(ArgumentError("codimension $c out of range 1:$n"))
    m + c >= n || throw(ArgumentError(
        "system has $m equations in $n variables, fewer than n - codim = $(n - c)"))
    k_orig = ModelKit.nparameters(F_base)
    p_fixed = if k_orig > 0
        fixed_p === nothing && throw(ArgumentError(
            "system has $k_orig parameters; fix parameters before LinearSubspace slicing"))
        fp = Vector{ComplexF64}(fixed_p)
        length(fp) == k_orig || throw(DimensionMismatch(
            "expected $k_orig fixed parameters, got $(length(fp))"))
        fp
    else
        nothing
    end
    isnothing(p_fixed) || return _build_extrinsic_target_system(F_base, c, p_fixed)
    _shared_evaluator(() -> _build_extrinsic_target_system(F_base, c, nothing), F_base, Symbol(:slice_, c))
end

# Sample an orthonormal `LinearSubspace` of codimension `c` in `ℂⁿ` whose offset vector `b`
# has scale `b_scale` (so slices sweep through varieties far from the origin).
function _sample_scaled_subspace(
    n::Int,
    c::Int,
    b_scale::Float64,
    rng::Random.AbstractRNG,
)
    A_raw = randn(rng, ComplexF64, c, n)
    Fqr = _dense_qr(Matrix(A_raw'))
    Q_full = Fqr.Q * Matrix{ComplexF64}(LinearAlgebra.I, n, n)
    Q1 = Q_full[:, 1:c]
    Y = Q_full[:, (c + 1):n]
    A_orth = Matrix{ComplexF64}(Q1')
    b_orth = b_scale .* randn(rng, ComplexF64, c)
    u0 = Q1 * b_orth
    LinearSubspace{ComplexF64}(
        ExtrinsicDescription{ComplexF64}(A_orth, b_orth),
        IntrinsicDescription{ComplexF64}(Y, u0),
        _make_projective_frame(Y, u0),
    )
end

# Refine a batch of approximate zeros of `F_sys(x; p_dd) = 0` in `ComplexDF64` (~32 decimal
# digits) using `SplitDDLU` (m == n) or `SplitDDQR` (m > n), parallelized across `workers` threads.
function _refine_dd_batch(
    F_sys::ModelKit.InterpretedSystem,
    xs::Vector{Vector{ComplexF64}},
    p_dd::Vector{ComplexDF64},
    workers::Int,
)
    D = length(xs)
    m, n = size(F_sys)
    out = Vector{Vector{ComplexDF64}}(undef, D)
    D == 0 && return out
    nw = max(1, min(workers, Threads.nthreads(:default), D))

    function refine_range!(F_w, lo::Int, hi::Int)
        la = m > n ? SolverDDLA(SplitDDQR(m, n)) : SolverDDLA(SplitDDLU(n))
        u_dd = Vector{ComplexDF64}(undef, m)
        U_dd = Matrix{ComplexDF64}(undef, m, n)
        Δ_dd = Vector{ComplexDF64}(undef, n)
        for k = lo:hi
            x_dd = ComplexDF64.(xs[k])
            for _ = 1:4
                ModelKit.evaluate_and_jacobian!(u_dd, U_dd, F_w, x_dd, p_dd)
                factorize!(la, U_dd)
                LinearAlgebra.issuccess(la) || break
                LinearAlgebra.ldiv!(Δ_dd, la, u_dd)
                max_rel = 0.0
                ok = true
                @inbounds for i = 1:n
                    d = Δ_dd[i]
                    if !isfinite(d)
                        ok = false
                        break
                    end
                    x_dd[i] -= d
                    s = max(1.0, Float64(abs(x_dd[i])))
                    r = Float64(abs(d)) / s
                    r > max_rel && (max_rel = r)
                end
                ok || break
                max_rel <= 1e-30 && break
            end
            out[k] = x_dd
        end
        nothing
    end

    if nw == 1
        refine_range!(F_sys, 1, D)
    else
        # Pre-instantiate worker-private evaluators on main thread for zero contention
        F_ws = [worker_system(F_sys) for _ = 1:nw]
        chunk = cld(D, nw)
        with_single_blas_thread() do
            @sync for w = 1:nw
                lo = (w - 1) * chunk + 1
                hi = min(D, w * chunk)
                lo > hi && continue
                Fw = F_ws[w]
                Threads.@spawn :default refine_range!(Fw, lo, hi)
            end
        end
    end
    out
end

# Use one complex line of parallel slices b + t*d. Symmetric samples at
# t = ±1 cancel identically on any odd branch through the base point.
# Choose a common phase away from ±1 and compare slopes at t = 1 and t = ρ.
function _trace_parameters(p0, b_indices, rng, step_scale)
    step = step_scale * max(1.0, LinearAlgebra.norm(view(p0, b_indices)))
    ρ = cispi(0.35 + 0.3 * rand(rng))
    base = ComplexDF64.(p0)
    p1, p2 = copy(base), copy(base)
    for i in b_indices
        d = ComplexDF64(step * cis(2π * rand(rng)))
        p1[i] += d
        p2[i] += ComplexDF64(ρ) * d
    end
    base, p1, p2, ρ
end

# Multiply the slope difference by ρ to avoid division. |ρ| = 1.
@inline _trace_defect(x0, x1, x2, ρ) = (x2 - x0) - ρ * (x1 - x0)

function _trace_translate(F, xs, p0, p, workers, profile; options = nothing, retrack = nothing)
    H = ParameterHomotopy(F, p0, ComplexF64.(p))
    # A trace check can run on a graph worker. It must not open another panel.
    opts = (; targets = :regular, certify = :none, verify = :none, endgame = nothing,
        workers, tearing = :none, normalize = Inf, progress = nothing)
    R = solve(H, xs; profile, options, retrack, opts...)
    if profile === :fast && !all(is_success, R.records)
        R = solve(H, xs; profile = :default, opts...)
    end
    R.records
end

# Return the trace defect relative to the displacement, or Inf on tracking failure.
function _parallel_trace_error(
    F_slice::ModelKit.InterpretedSystem,
    xs::Vector{Vector{ComplexF64}},
    p0::Vector{ComplexF64},
    b_indices::AbstractVector{Int},
    rng::Random.AbstractRNG;
    workers::Int = 1,
    step_scale::Float64 = 0.2,
    polish::Bool = false,
    trace_point = identity,
)
    isempty(xs) && return Inf
    base, p1, p2, ρ = _trace_parameters(p0, b_indices, rng, step_scale)
    profile = polish ? :fast : :default
    r1 = _trace_translate(F_slice, xs, p0, p1, workers, profile)
    all(is_success, r1) || return Inf
    r2 = _trace_translate(F_slice, xs, p0, p2, workers, profile)
    all(is_success, r2) || return Inf
    xs1 = [r.x for r in r1]
    xs2 = [r.x for r in r2]
    if polish
        return _relative_trace_error(
            trace_point.(_refine_dd_batch(F_slice, xs, base, workers)),
            trace_point.(_refine_dd_batch(F_slice, xs1, p1, workers)),
            trace_point.(_refine_dd_batch(F_slice, xs2, p2, workers)),
            ComplexDF64(ρ), 1e-12)
    end
    _relative_trace_error(trace_point.(xs), trace_point.(xs1), trace_point.(xs2), ρ, 1e-3)
end

function _relative_trace_error(xs, xs1, xs2, ρ, scale_floor)
    defect = zeros(typeof(ρ), length(first(xs)))
    max_disp = 0.0
    max_x = 1.0
    for k in eachindex(xs)
        x0, x1, x2 = xs[k], xs1[k], xs2[k]
        for i in eachindex(x0)
            defect[i] += _trace_defect(x0[i], x1[i], x2[i], ρ)
            max_disp = max(max_disp, Float64(abs(x1[i] - x0[i])), Float64(abs(x2[i] - x0[i])))
            max_x = max(max_x, Float64(abs(x0[i])))
        end
    end
    maximum(z -> Float64(abs(z)), defect) / max(max_disp, scale_floor * max_x)
end

##########################################################################
## `monodromy_solve` Overloads on `LinearSubspace` Slices
##########################################################################

# The graph scheduler varies the offset scale when it stops finding points.
# Scale b only. Scaling the packed [A; b] would leave the slice unchanged.
struct _SliceSampler
    n::Int
    codim::Int
    scale::Float64
end
function _call_param_sampler(s::_SliceSampler, rng::Random.AbstractRNG, ::AbstractVector;
        scale_mult::Float64 = 1.0, wide::Bool = false)
    _subspace_to_params(_sample_scaled_subspace(s.n, s.codim, s.scale * scale_mult, rng))
end

@inline _monodromy_pool_config(opts::MonodromyOptions, has_csys::Bool) = (
    (opts.certify === :none || !has_csys) ? :kantorovich : :certified,
    opts.certify === :full ? :full : :mild,
    opts.certify in (:auto, :full),
)

# On the chart cᵀx = 1 the equations Ax = 0 and (A + bcᵀ)x = b are the same. The loops use the
# second form with a random b, because all their other slices also have constant terms.
Base.@nospecializeinfer function _monodromy_solve_projective_subspace(@nospecialize(sys::System),
        @nospecialize(starts), L0::LinearSubspace, @nospecialize(opts::MonodromyOptions),
        @nospecialize(intrinsic))
    rng = Random.Xoshiro(opts.seed ⊻ 0x5be0cd19137e2179)
    b = randn(rng, ComplexF64, codim(L0)) ./ LinearAlgebra.norm(_chart(sys).coefficients)
    L = LinearSubspace(L0.A + b * transpose(_chart(sys).coefficients), b)
    R = _monodromy_solve_subspace(sys, starts, L; opts, intrinsic, projective = false)
    with_fields(R; parameters = L0)
end
_is_projective_slice(F, L::LinearSubspace) = F isa System && _is_charted(F) && is_linear(L)

Base.@nospecializeinfer @noinline function _monodromy_solve_subspace(
    @nospecialize(F_in),
    @nospecialize(starts_in::AbstractVector{<:AbstractVector{<:Number}}),
    L0::LinearSubspace;
    @nospecialize(opts::MonodromyOptions),
    @nospecialize(intrinsic::Union{Bool,Symbol} = :auto),
    @nospecialize(projective::Union{Bool,Symbol} = :auto),
)
    _arc_mode(opts.graph) && throw(ArgumentError(
        "curved paths require parameter vectors"))
    t_total0 = time()
    F_orig = _to_monodromy_system(F_in)
    m, n = size(F_orig)
    opts.comparison isa _ClassComparison && _check_class_dimension(opts.comparison.same_class, n)
    c = codim(L0)
    ambient_dim(L0) == n || throw(DimensionMismatch(
        "LinearSubspace ambient dimension $(ambient_dim(L0)) != system variables $n"))
    rng = Random.Xoshiro(opts.seed)
    F_slice = _build_slice_system(F_orig, c, rng)
    p0_vec = _subspace_to_params(L0)
    b_indices = (c * n + 1):(c * (n + 1))

    eff_workers = min(opts.workers, Threads.nthreads(:default))
    # A numerical quotient need not have the affine trace of the full fiber.
    !isnothing(opts.comparison) && opts.trace_test === :always &&
        throw(ArgumentError("the slice trace test requires the full fiber"))
    use_trace = opts.trace_test !== :never && isnothing(opts.comparison)

    # Resolve certification mode
    pool_mode, cert_level, auto_escalate_arb = _monodromy_pool_config(opts, true)

    stats = MonodromyStatistics()
    t_seed0 = time()
    valid_starts = _validate_and_refine_starts(F_slice, starts_in, p0_vec, opts.check_starts, eff_workers)
    if isempty(valid_starts)
        stats.seconds[:seed] = time() - t_seed0
        stats.seconds[:total] = time() - t_total0
        return _empty_monodromy_result(F_slice, L0, :invalid_start, opts, stats, eff_workers; tearing = :none)
    end
    stats.seconds[:seed] = time() - t_seed0

    # Default parameter sampler for `LinearSubspace` slices: Haar-random orthonormal subspaces
    # whose offset scale matches both `‖b₀‖` and the start points so slices sweep through the variety!
    b_scale = max(1.0, LinearAlgebra.norm(L0.b), maximum(LinearAlgebra.norm, valid_starts))
    slice_sampler = isnothing(opts.parameter_sampler) ? _SliceSampler(n, c, b_scale) : opts.parameter_sampler
    opts_slice = MonodromyOptions(
        opts.expected, opts.expected_orbits, opts.stopping, opts.conjugation, opts.max_loops_no_progress,
        opts.min_solutions, opts.timeout, opts.trace_test, opts.trace_tol,
        opts.stop_callback, opts.certify, opts.profile, opts.options, :none,
        eff_workers, opts.symmetry, opts.expand_orbits, opts.graph,
        opts.max_active_nodes, opts.edges_per_pair, slice_sampler, opts.record_permutations,
        opts.check_starts, opts.seed, opts.checkpoints, opts.checkpoint_interval,
        opts.checkpoint_revision, opts.failure_log, opts.comparison, opts.catch_interrupt,
    )

    graph_kind = opts_slice.graph === :petal ? :petal : :K4
    G = _build_initial_graph(
        n, p0_vec, opts_slice, rng;
        pool_mode, cert_level, auto_escalate_arb,
        F_cert = F_slice, homogeneous_p = false,
        graph_kind, protected_node = 1,
    )
    n_seeded = _seed_initial_pool!(G, valid_starts, F_slice, opts_slice, stats, nothing)
    if n_seeded == 0
        stats.seconds[:total] = time() - t_total0
        return _empty_monodromy_result(F_slice, L0, :invalid_start, opts, stats, eff_workers; tearing = :none)
    end

    # In-loop affine trace hook: runs at graph saturation when `use_trace == true`
    trace_rng = Random.Xoshiro(opts.seed ⊻ 0x243f6a8885a308d3)
    trace_hook = if use_trace
        (graph, nid) -> begin
            pl = graph.nodes[nid].pool
            xs_cur = copy(pl.points)
            _parallel_trace_error(F_slice, xs_cur, pl.p, b_indices, trace_rng;
                workers = eff_workers, polish = true)
        end
    else
        nothing
    end

    # Immediate trace check for degree-1 linear components before even tracking a loop
    if trace_hook !== nothing && length(G.nodes[1].pool.points) >= opts.min_solutions
        t0_err = trace_hook(G, 1)
        if isfinite(t0_err) && t0_err < opts.trace_tol
            R = _finalize_monodromy_result(
                F_slice, nothing, G, 1, :complete, opts_slice, stats, eff_workers;
                seeded = true, p0_target = p0_vec, trace_err = t0_err,
            )
            stats.seconds[:total] = time() - t_total0
            return with_fields(R; parameters = L0, trace_error = t0_err)
        end
    end

    # Build Stiefel–Grassmannian geodesic homotopy template (retargeted per chunk across workers!)
    H_tmpl = linear_subspace_homotopy(F_orig, L0, L0;
        intrinsic, projective, complex_twist = :auto, rng)

    win_nid, status, trace_err = _run_monodromy_loop!(
        G, F_slice, opts_slice, rng, p0_vec, stats, t_total0;
        eff_workers, plan = nothing, trace_hook, trace_rng, H_template = H_tmpl,
        # The auxiliary parameters in F_slice have fresh names on each call.
        checkpoint_system = F_orig, checkpoint_context = (:slice, intrinsic, projective),
    )

    R_vec = _finalize_monodromy_result(
        F_slice, nothing, G, win_nid, status, opts_slice, stats, eff_workers;
        seeded = true, p0_target = p0_vec, trace_err,
    )
    stats.seconds[:total] = time() - t_total0
    with_fields(R_vec; parameters = L0)
end

Base.@nospecializeinfer @noinline function _monodromy_solve_subspace_unseeded(
    @nospecialize(F_in);
    @nospecialize(dim::Union{Nothing,Int} = nothing),
    @nospecialize(codim::Union{Nothing,Int} = nothing),
    @nospecialize(intrinsic::Union{Bool,Symbol} = :auto),
    @nospecialize(projective::Union{Bool,Symbol} = :auto),
    @nospecialize(opts::MonodromyOptions),
)
    (dim === nothing) ⊻ (codim === nothing) ||
        throw(ArgumentError("specify exactly one of `dim` or `codim` for unseeded slice monodromy"))
    F_orig = _to_monodromy_system(F_in)
    m, n = size(F_orig)
    ModelKit.nparameters(F_orig) == 0 || throw(ArgumentError(
        "unseeded dim/codim slice monodromy requires a parameterless system (nparameters(F) == 0)"))
    c_slice = dim !== nothing ? dim::Int : (n - codim::Int)
    (1 <= c_slice <= n - 1) || throw(ArgumentError(
        "component dimension $c_slice must satisfy 1 <= dim <= n - 1 = $(n - 1)"))
    expected_rank = n - c_slice
    m >= expected_rank || throw(ArgumentError(
        "system has $m equations in $n variables, fewer than codimension $expected_rank"))
    rng = Random.Xoshiro(opts.seed)
    x0 = _find_smooth_variety_point(F_orig, expected_rank, rng)
    if x0 === nothing
        F_slice = _build_slice_system(F_orig, c_slice, rng)
        L0 = rand_subspace(n; codim = c_slice, rng)
        return _empty_monodromy_result(F_slice, L0, :invalid_start, opts,
            MonodromyStatistics(), min(opts.workers, Threads.nthreads(:default)); tearing = :none)
    end
    L0 = rand_subspace(x0; codim = c_slice, affine = !(F_in isa System && _is_charted(F_in)), rng)
    _is_projective_slice(F_in, L0) &&
        return _monodromy_solve_projective_subspace(F_in, Vector{ComplexF64}[x0], L0, opts, intrinsic)
    _monodromy_solve_subspace(F_orig, Vector{ComplexF64}[x0], L0;
        opts, intrinsic, projective)
end

Base.@nospecializeinfer function monodromy_solve(@nospecialize(F), x₀::AbstractVector{<:Number},
        L₀::LinearSubspace; @nospecialize(intrinsic::Union{Bool,Symbol} = :auto),
        @nospecialize(projective::Union{Bool,Symbol} = :auto), kwargs...)
    monodromy_solve(F, Vector{ComplexF64}[Vector{ComplexF64}(x₀)], L₀;
        intrinsic, projective, kwargs...)
end

Base.@nospecializeinfer @noinline function _monodromy_solve_subspace_entry(@nospecialize(F),
        @nospecialize(starts), L₀::LinearSubspace, @nospecialize(opts::MonodromyOptions),
        @nospecialize(progress), @nospecialize(intrinsic), @nospecialize(projective))
    with_single_blas_thread() do
        _with_progress(progress, :monodromy, F, opts.seed; mode = :monodromy) do
            _is_projective_slice(F, L₀) &&
                return _monodromy_solve_projective_subspace(F, starts, L₀, opts, intrinsic)
            _monodromy_solve_subspace(F, starts, L₀; opts, intrinsic, projective)
        end
    end
end

Base.@nospecializeinfer function monodromy_solve(@nospecialize(F),
        @nospecialize(starts::AbstractVector{<:AbstractVector{<:Number}}),
        L₀::LinearSubspace;
        @nospecialize(intrinsic::Union{Bool,Symbol} = :auto),
        @nospecialize(projective::Union{Bool,Symbol} = :auto),
        @nospecialize(progress = :auto), @nospecialize(show_progress = nothing), kwargs...)
    progress_opt = _progress_option(progress, show_progress)
    F_in, opts = _monodromy_input(F, :slice; kwargs...)
    F_in = _projective_slice_system(F_in, L₀, projective, opts.seed, nothing)
    if _is_charted(F_in)
        starts = [_check_on_chart(F_in, x) for x in starts]
        projective = false
    end
    _monodromy_solve_subspace_entry(F_in, starts, L₀, opts, progress_opt, intrinsic, projective)
end

##########################################################################
## `monodromy_decompose!` — Witness-Set Irreducible Decomposition (`2608.01966`)
##########################################################################

"""
    monodromy_decompose!(F, witness_points, L::LinearSubspace;
                         trace_tol = 1e-6, max_loops_no_progress = 15,
                         workers = Threads.nthreads(:default), seed = ...,
                         certify = :auto, certified_tracking = false, conjugation = true,
                         verify_merges = :certified)
        -> (; components, verified, trace_errors, tracked_paths, loops)

Decompose a complete equidimensional witness set `witness_points ⊂ V_k ∩ L` into its
irreducible components using monodromy orbit breakup paired with the upfront parallel-
translation affine trace test. Cache each point's slope difference at two asymmetric
translations. Both tracking methods check each proper group on a second
slice orientation. They also check the full set of supplied points unless
its size reaches the total-degree bound. Numerical tracking also looks for
smaller passing subsets in groups of up to 64 points. A true
entry in `verified` indicates a numerical trace pass for that orbit. A union
of components can also pass. The test cannot detect a missing whole component.
Numerical partition loops and trace translations use the thorough profile
with a smaller trust region (`β_τ = 0.2`). This reduces the risk of a path
jump. A loop joins two points only after a check of the path. By default,
certified tracking must confirm it. If this is not possible, the path is tracked
back and must return to its start. For more equations than unknowns, the certified
paths use a square subsystem. This proves that the two points lie on one component if
the first point is a zero of all equations. With `verify_merges = :reverse` tracking back
comes first and certified tracking only decides if it fails. This is faster, but
it is not a proof. `verify_merges = :none` omits the check. With `certified_tracking = true`, a certified loop and endpoint match
establish a connection between witness labels. The separate trace test
bounds the trace defect using certified paths to translated slices.
The `trace_statuses` field reports the result of that test for each group.

For real equations with certified witness points, `conjugation = true`
allows two shortcuts. On a real slice, one trace translation suffices
when every point has a conjugate partner. On a complex slice, HomotopyContinuation starts
with ordinary triangle loops. If the first four loops make no progress,
HomotopyContinuation can track to the conjugate slice. It composes two complete maps
before joining points. Any remaining loops use ordinary triangles.
Set `conjugation = false` to disable both shortcuts. Certified path tracking
always uses independent translations and ordinary loops.
"""
Base.@nospecializeinfer function monodromy_decompose!(
    @nospecialize(F_in),
    @nospecialize(witness_points::AbstractVector{<:AbstractVector{<:Number}}),
    L0::LinearSubspace;
    @nospecialize(discoveries = nothing),
    conjugation::Bool = true,
    trace_tol::Real = 1e-6,
    max_loops_no_progress::Int = 15,
    threading::Bool = true, workers::Int = _default_workers(threading),
    @nospecialize(checkpoints::Union{Nothing,_CheckpointDestination} = nothing),
    checkpoint_revision::Int = 1,
    seed::Integer = isnothing(checkpoints) ? rand(Random.RandomDevice(), UInt64) : 0,
    certify::Symbol = :auto,
    certified_tracking::Bool = false,
    verify_merges::Symbol = :certified,
    combinatorial_trace::Bool = true,
)
    MonodromyDecomposition(_monodromy_decompose_dispatch!(_to_monodromy_system(F_in),
        witness_points, L0, nothing, discoveries, conjugation, Float64(trace_tol),
        max_loops_no_progress, workers, checkpoints, checkpoint_revision, UInt64(seed), certify,
        certified_tracking, verify_merges, combinatorial_trace))
end

"""
    MonodromyDecomposition

Result of [`monodromy_decompose!`](@ref). Fields: `components` (indices of the witness
points of each irreducible component), `verified` (trace test passed), `trace_errors`,
`tracked_paths` and `loops`. Numerical tracking adds `whole_trace_error`, `merge_loops`,
`trace_unions`, `merges_certified`, `certified_merge_paths` and `rejected_jumps`;
certified tracking adds `trace_statuses`.
"""
@named_result MonodromyDecomposition

Base.show(io::IO, M::MonodromyDecomposition) = print(io, "MonodromyDecomposition(",
    _count_string(length(M.components), "component"), ")")

function Base.show(io::IO, ::MIME"text/plain", M::MonodromyDecomposition)
    _print_block(io) do io
        n = length(M.components)
        _print_header(io, "Monodromy decomposition with $n $(_plural("component", n))")
        if n > 0
            rows = Any[]
            for (k, c) in enumerate(M.components)
                status = haskey(M, :trace_statuses) ? string(M.trace_statuses[k]) :
                    M.verified[k] ? "passed" : "not passed"
                push!(rows, [k, length(c), _short_list(c; max = 8), status,
                    _num(M.trace_errors[k])])
            end
            _box_table(io, ["component", "degree", "witness points", "trace test", "trace error"], rows;
                highlight = (i, j) -> j == 4 && rows[i][4] in ("not passed", "failed") ? :yellow : nothing)
            println(io)
        end
        println(io, "• loops: ", M.loops)
        haskey(M, :merges_certified) && println(io, "• certified merges: ", M.merges_certified)
        haskey(M, :rejected_jumps) && M.rejected_jumps > 0 &&
            _println_warning(io, "• rejected path jumps: $(M.rejected_jumps)")
        print(io, "• tracked paths: ", M.tracked_paths)
    end
end

# No two paths may have the same endpoint. `hits[i] == 0` if path i has failed.
function _is_valid_active_injection(hits::Vector{Int}, closed::BitVector; partial::Bool)
    n = length(closed)
    length(hits) == n || return false
    seen = falses(n)
    for i in 1:n
        closed[i] && continue
        j = hits[i]
        partial && j == 0 && continue
        1 <= j <= n && !closed[j] && !seen[j] || return false
        seen[j] = true
    end
    true
end

function _spanning_merge_edges(parent::Vector{Int}, hits::Vector{Int}, closed::BitVector)
    tmp = copy(parent)
    edges = Tuple{Int,Int}[]
    for i in eachindex(hits)
        closed[i] && continue
        j = hits[i]
        1 <= j <= length(parent) && !closed[j] || continue
        ri, rj = uf_find(tmp, i), uf_find(tmp, j)
        if ri != rj
            uf_union!(tmp, ri, rj)
            push!(edges, (i, j))
        end
    end
    edges
end

function _reverse_verify_edges(worker, W0::Vector{Vector{ComplexF64}}, pool_L,
        waypoints::Vector{Vector{ComplexF64}}, edges::Vector{Tuple{Int,Int}})
    isempty(edges) && return true
    rng_saved = copy(worker.rng)
    try
        cur_pts = Vector{ComplexF64}[copy(W0[v]) for (_, v) in edges]
        n_cur = length(cur_pts)
        for leg in length(waypoints):-1:2
            p_src, p_dst = waypoints[leg], waypoints[leg - 1]
            next_pts = Vector{Vector{ComplexF64}}(undef, 0)
            sizehint!(next_pts, n_cur)
            for ch in Iterators.partition(1:n_cur, BATCH_CHUNK)
                m_ch = _worker_track_chunk!(worker, cur_pts[ch], p_src, p_dst, false)
                for k in 1:m_ch
                    r = worker.sink.results[k]
                    is_success(r) || return false
                    push!(next_pts, copy(r.x))
                end
            end
            cur_pts = next_pts
        end
        for (k, (u, _)) in enumerate(edges)
            x_back = cur_pts[k]
            j_hit = _fast_match_orbit(pool_L, x_back, 1e-9)
            if j_hit != u
                s_u = max(1.0, LinearAlgebra.norm(W0[u], Inf))
                LinearAlgebra.norm(x_back - W0[u], Inf) <= 1e-7 * s_u || return false
            end
        end
        return true
    finally
        copy!(worker.rng, rng_saved)
    end
end

# `F_slice` must be square, see `_certifiable_slice_system`.
function _build_merge_certifier(F_slice, W0, p0, eff_workers; method::Symbol = :certified_paths)
    prob = try
        _prepare_certified_problem(F_slice; projective = false)
    catch
        return nothing
    end
    p0_ex = Any[_to_exact_complex_rat(z) for z in p0]
    ok_base, _, base_boxes = _certify_disjoint_base_fiber(prob, W0, p0_ex;
        workers = eff_workers, max_precision = 512)
    ok_base || return nothing
    (; prob, p0_ex, base_boxes, ws = CertifiedTrackerWorkspace(prob), method)
end

Base.@nospecializeinfer @noinline function _verify_and_apply_merges!(parent::Vector{Int},
        is_ver::BitVector, hits::Vector{Int}, waypoints::Vector{Vector{ComplexF64}},
        perm_record::Vector{Int}, W0::Vector{Vector{ComplexF64}}, @nospecialize(pool_L),
        @nospecialize(loop_workers), @nospecialize(get_certifier), merge_loops::Vector{NamedTuple},
        uncert_members::BitVector, stats_ref::Dict{Symbol,Int}, eff_workers::Int;
        verify_merges::Symbol = :certified, same_homotopy::Bool = true)
    # Every merge is checked by itself. A failed path then does not spoil the others.
    _is_valid_active_injection(hits, is_ver; partial = verify_merges !== :none) || return false
    edges = _spanning_merge_edges(parent, hits, is_ver)
    isempty(edges) && return false
    D = length(W0)
    if verify_merges === :none
        for (u, v) in edges
            uf_union!(parent, u, v)
            uncert_members[u] = true
            uncert_members[v] = true
        end
        stats_ref[:unverified_merges] += length(edges)
        push!(merge_loops, (; waypoints = copy.(waypoints), permutation = copy(perm_record),
            edges, certified = false, method = :numerical))
        return true
    end

    # Track back from the endpoints. The certified paths below are much more expensive. They
    # decide if a path does not return to its start.
    back = verify_merges === :reverse &&
        _reverse_verify_edges(loop_workers[1], W0, pool_L, waypoints, edges)
    cert = back ? nothing : get_certifier()
    certified_edges = Tuple{Int,Int}[]
    fallback_edges = Tuple{Int,Int}[]
    if !isnothing(cert)
        k_segs = length(waypoints) - 1
        segs = Vector{_ExactSegment}(undef, k_segs)
        for s in 1:k_segs
            pa_ex = s == 1 ? cert.p0_ex : Any[_to_exact_complex_rat(z) for z in waypoints[s]]
            pb_ex = s == k_segs ? cert.p0_ex : Any[_to_exact_complex_rat(z) for z in waypoints[s + 1]]
            segs[s] = _make_exact_segment(pa_ex, pb_ex)
        end
        starts_e = Vector{ComplexF64}[W0[u] for (u, _) in edges]
        boxes_e = CertifiedBox[cert.base_boxes[u] for (u, _) in edges]
        lres = _certify_paths_compiled(cert.prob, starts_e, segs;
            workers = eff_workers, start_boxes = boxes_e,
            max_steps = 10_000, max_precision = 512)
        stats_ref[:certified_merge_paths] += k_segs * length(edges)
        for (k, (u, v)) in enumerate(edges)
            if lres[k].certified
                actual = _match_end_box_to_base(cert.ws, lres[k].end_box, cert.base_boxes,
                    cert.p0_ex, 512)
                if actual == v
                    push!(certified_edges, (u, v))
                    continue
                elseif 1 <= actual <= D && actual != v
                    if same_homotopy
                        # Forward tracking and certified tracking followed the exact same linear
                        # homotopy: a different certified target proves a numerical path jump!
                        stats_ref[:rejected_jumps] += 1
                        return false
                    else
                        # Forward tracking used a Stiefel/Grassmannian geodesic while certify_paths
                        # used linear slice segments: a different certified endpoint is a distinct
                        # valid monodromy action on the same component, not a path jump.
                        # Use the certified one. Further loops find the remaining connections.
                        if actual != u && !is_ver[actual]
                            push!(certified_edges, (u, actual))
                        end
                        continue
                    end
                end
            end
            push!(fallback_edges, (u, v))
        end
    else
        append!(fallback_edges, edges)
    end

    merged = false
    if !isempty(certified_edges)
        applied_cert = Tuple{Int,Int}[]
        for (u, v) in certified_edges
            if uf_find(parent, u) != uf_find(parent, v)
                uf_union!(parent, u, v)
                push!(applied_cert, (u, v))
                merged = true
            end
        end
        if !isempty(applied_cert)
            push!(merge_loops, (; waypoints = copy.(waypoints), permutation = copy(perm_record),
                edges = applied_cert, certified = true, method = cert.method))
        end
    end

    # Only reverse-verify fallback edges that still connect distinct components.
    rem_fallback = Tuple{Int,Int}[(u, v) for (u, v) in fallback_edges if uf_find(parent, u) != uf_find(parent, v)]
    if !isempty(rem_fallback)
        rev_ok = back || _reverse_verify_edges(loop_workers[1], W0, pool_L, waypoints, rem_fallback)
        if !rev_ok
            stats_ref[:rejected_jumps] += 1
            return merged
        end
        applied_fb = Tuple{Int,Int}[]
        for (u, v) in rem_fallback
            if uf_find(parent, u) != uf_find(parent, v)
                uf_union!(parent, u, v)
                uncert_members[u] = true
                uncert_members[v] = true
                push!(applied_fb, (u, v))
                merged = true
            end
        end
        if !isempty(applied_fb)
            stats_ref[:unverified_merges] += length(applied_fb)
            push!(merge_loops, (; waypoints = copy.(waypoints), permutation = copy(perm_record),
                edges = applied_fb, certified = false, method = :reverse_verified))
        end
    end
    merged
end

Base.@nospecializeinfer function _monodromy_decompose!(
    @nospecialize(F_in), @nospecialize(witness_points), L0::LinearSubspace,
    @nospecialize(base_square);
    @nospecialize(discoveries = nothing),
    conjugation::Bool = true,
    trace_tol::Real = 1e-6,
    max_loops_no_progress::Int = 15,
    workers::Int = Threads.nthreads(:default),
    @nospecialize(checkpoints::Union{Nothing,_CheckpointDestination} = nothing),
    checkpoint_revision::Int = 1,
    seed::Integer = isnothing(checkpoints) ? rand(Random.RandomDevice(), UInt64) : 0,
    certify::Symbol = :auto,
    certified_tracking::Bool = false,
    verify_merges::Symbol = :certified,
    combinatorial_trace::Bool = true,
)
    _monodromy_decompose_dispatch!(_to_monodromy_system(F_in), witness_points, L0, base_square,
        discoveries, conjugation, Float64(trace_tol), max_loops_no_progress, workers,
        checkpoints, checkpoint_revision, UInt64(seed), certify, certified_tracking,
        verify_merges, combinatorial_trace)
end

Base.@nospecializeinfer @noinline function _monodromy_decompose_dispatch!(
    @nospecialize(F_orig), @nospecialize(witness_points), L0::LinearSubspace,
    @nospecialize(base_square), @nospecialize(discoveries), conjugation::Bool,
    trace_tol::Float64, max_loops_no_progress::Int, workers::Int, @nospecialize(checkpoints),
    checkpoint_revision::Int, seed::UInt64, certify::Symbol, certified_tracking::Bool,
    verify_merges::Symbol, combinatorial_trace::Bool, check_whole::Bool = true;
    projective::Bool = false,
)
    verify_merges in (:reverse, :certified, :none) ||
        throw(ArgumentError("verify_merges must be :reverse, :certified or :none"))
    D = length(witness_points)
    D == 0 && return (; components = Vector{Int}[], verified = Bool[],
        trace_errors = Float64[], tracked_paths = 0, loops = 0)
    # The slice contributes only linear equations. If these regular, distinct
    # witnesses reach the Bézout bound, there cannot be any missing labels.
    if check_whole && F_orig isa InterpretedSystem && size(F_orig, 1) == dim(L0) &&
            ModelKit.is_polynomial(F_orig.system)
        check_whole = D != _checked_bezout_product(degrees(F_orig.system))
    end
    if certified_tracking
        return _monodromy_decompose_certified_impl!(F_orig, witness_points, L0, trace_tol,
            max_loops_no_progress, workers, checkpoints, checkpoint_revision, seed, check_whole)
    end
    _monodromy_decompose_impl!(F_orig, witness_points, L0, base_square, discoveries, conjugation,
        trace_tol, max_loops_no_progress, workers, checkpoints, checkpoint_revision, seed,
        certify, verify_merges, combinatorial_trace, check_whole, projective)
end

Base.@nospecializeinfer @noinline function _monodromy_decompose_impl!(
    @nospecialize(F_orig), @nospecialize(witness_points), L0::LinearSubspace,
    @nospecialize(base_square), @nospecialize(discoveries), conjugation::Bool,
    trace_tol::Float64, max_loops_no_progress::Int, workers::Int, @nospecialize(checkpoints),
    checkpoint_revision::Int, seed::UInt64, certify::Symbol, verify_merges::Symbol,
    combinatorial_trace::Bool, check_whole::Bool, projective::Bool = false,
)
    _, n = size(F_orig)
    ambient_dim(L0) == n || throw(DimensionMismatch(
        "LinearSubspace ambient dimension $(ambient_dim(L0)) != system variables $n"))
    _family_decompose_impl!(_LinearSlices(n, codim(L0), L0), F_orig, witness_points,
        _subspace_to_params(L0), base_square, discoveries, conjugation, trace_tol,
        max_loops_no_progress, workers, checkpoints, checkpoint_revision, seed, certify,
        verify_merges, combinatorial_trace, check_whole, projective)
end

# Numerical monodromy decomposition of the points `witness_points` on the slice with
# parameters `p0` of the slice family `fam`. See `_SliceFamily`.
Base.@nospecializeinfer @noinline function _family_decompose_impl!(
    fam::_SliceFamily, @nospecialize(F_orig), @nospecialize(witness_points),
    p0::Vector{ComplexF64}, @nospecialize(base_square), @nospecialize(discoveries),
    conjugation::Bool, trace_tol::Float64, max_loops_no_progress::Int, workers::Int,
    @nospecialize(checkpoints), checkpoint_revision::Int, seed::UInt64, certify::Symbol,
    verify_merges::Symbol, combinatorial_trace::Bool, check_whole::Bool = false,
    projective::Bool = false,
)
    D = length(witness_points)
    D == 0 && return (; components = Vector{Int}[], verified = Bool[],
        trace_errors = Float64[], tracked_paths = 0, loops = 0)
    _, n = size(F_orig)
    rng = Random.Xoshiro(seed)
    F_slice = _slice_system(fam, F_orig, rng)
    b_indices = _slice_trace_indices(fam)
    trace_point = x -> _slice_trace_point(fam, x)
    eff_workers = min(workers, Threads.nthreads(:default))

    # Only the base fiber uses the square proof. Loop tracking and trace
    # translations must still use all equations on every moving slice.
    base_system = isnothing(base_square) ? F_slice : _evaluator(base_square.system)
    base_params = isnothing(base_square) ? p0 : ComplexF64[]
    cc = certify_cache(base_system)
    dc = DuplicateCache(base_system)
    pool_mode = certify === :none ? :kantorovich : :certified
    pool_L = FiberPool(n, base_params; mode = pool_mode, cert_level = :mild, auto_escalate_arb = true)
    W0 = Vector{Vector{ComplexF64}}(undef, D)
    cand_buf = Int[]
    for j = 1:D
        if !isnothing(base_square)
            # _checked_set already proved that these roots are distinct.
            c0 = base_square.certification.certificates[j]
            W0[j] = copy(c0.solution)
            _insert_pool_point!(pool_L, W0[j], c0, NewtonEstimate(0.0, 0.0, 0.0, Inf), 0, 0)
            continue
        end
        xj = Vector{ComplexF64}(witness_points[j])
        refine!(cc, xj, p0)
        W0[j] = xj
        if witness_points[j] isa Vector{ComplexF64}
            copyto!(witness_points[j], xj)
        end
        _ensure_scale!(pool_L, W0[j])
        prep = _prepare_candidate(pool_L.mode, pool_L.cert_level, pool_L.auto_escalate_arb,
            pool_L.real_system, pool_L.scale, pool_L.scale_init, cc, dc, W0[j], nothing, p0;
            pre_refined = true)
        verdict, _, _ = _commit_candidate!(pool_L, prep, 0, cc, cand_buf)
        verdict === :new || throw(ArgumentError(
            "witness_points must be distinct regular points on the base slice (duplicate or non-regular at index $j)"))
    end

    # Cache each point's affine trace defect for all subsequent orbit merges.
    b_norm = max(1.0, LinearAlgebra.norm(view(p0, b_indices)))
    # A square projection can have complex coefficients or extra roots.
    # Require the original sliced equations and certified witness labels.
    eligible = conjugation && isnothing(base_square) && pool_mode === :certified &&
        is_real_cert_system(F_slice, nothing) && all(is_certified, pool_L.certs)
    real_slice = all(isreal, p0)
    partners = eligible && real_slice ? _trace_partners(pool_L, cand_buf) : nothing
    # Two segments from a real slice to an intermediate slice and back
    # would retrace the same path. Use triangles there.
    anchor = eligible && !real_slice && D > 1 ? Int[] : nothing
    base, p1, p2, ρ = isnothing(partners) ? _trace_parameters(p0, b_indices, rng, 0.2) :
        _conjugate_trace_parameters(p0, b_indices, rng)
    strategy = !isnothing(anchor) ? :conjugate_loops :
        !isnothing(partners) ? :conjugate_trace : :independent_trace
    mode = (:numerical, :permutations, strategy, certify, _PARTITION_OPTIONS, _PARTITION_RETRACK,
        isnothing(base_square) || isnothing(checkpoints) ? nothing : _checkpoint_hash(base_square.system))
    family_key = _slice_key(fam)
    isnothing(family_key) || (mode = (mode..., family_key))
    projective && (mode = (mode..., :projective_slice_scale))
    (r1, r2), trace_id = _trace_samples(checkpoints, F_orig, W0, (p0, p1, p2),
        mode, seed, eff_workers, trace_tol, checkpoint_revision; mirror = !isnothing(partners)) do
        first = _partition_translate(F_slice, W0, p0, p1, eff_workers)
        second = !isnothing(partners) && all(is_success, first) ? nothing :
            _partition_translate(F_slice, W0, p0, p2, eff_workers)
        first, second
    end
    primary = _partition_traces(F_slice, W0, base, p1, p2, ρ, r1, r2, eff_workers; partners,
        trace_point)
    # A parallel family can have special symmetries. Check a proposed
    # proper component on a new orientation before freezing it.
    other = Ref{Union{Nothing,_PartitionTraces}}(nothing)
    function second_trace()
        if isnothing(other[])
            other[] = _geometry_stage(checkpoints, :partition_orientation, trace_id,
                t -> t isa _PartitionTraces && length(t.valid) == D;
                revision = checkpoint_revision) do
                _tilted_traces(F_slice, W0, p0, b_indices, seed, eff_workers; family = fam)
            end
        end
        other[]::_PartitionTraces
    end
    third = Ref{Union{Nothing,_PartitionTraces}}(nothing)
    function third_trace()
        if isnothing(third[])
            third[] = _geometry_stage(checkpoints, :partition_orientation_3, trace_id,
                t -> t isa _PartitionTraces && length(t.valid) == D;
                revision = checkpoint_revision) do
                _tilted_traces(F_slice, W0, p0, b_indices, seed, eff_workers;
                    salt = 0xc6a4a7935bd1e995, family = fam)
            end
        end
        third[]::_PartitionTraces
    end

    # 3. Union-Find orbit breakup with O(|C| * n) DD trace verification after each loop
    parent = collect(1:D)
    is_ver = falses(D)
    comp_err = Dict{Int,Float64}()
    linear_proved = Dict{Int,Bool}()

    function check_trace_groups!(current_loops::Int; allow_curved_singleton::Bool = false)
        groups = Dict{Int,Vector{Int}}()
        for j = 1:D
            push!(get!(groups, uf_find(parent, j), Int[]), j)
        end
        for (root, mem) in groups
            all(j -> is_ver[j], mem) && continue
            err = _partition_trace_error(primary, mem)
            if err < trace_tol && (length(mem) < D || check_whole)
                err = max(err, _partition_trace_error(second_trace(), mem))
                # A weakly-passing proper subset (far above DD accuracy ~1e-30) gets a 3rd orientation.
                if err < trace_tol && err > 1e-18 && 1 < length(mem) < D
                    err = max(err, _partition_trace_error(third_trace(), mem))
                end
            end
            comp_err[root] = err
            if err < trace_tol
                # With just one supplied point, a weak pass on a nearly flat
                # curve can persist for every loop. Require the tangent check.
                weak_singleton = check_whole && D == 1 && err > 1e-18
                if length(mem) == 1 && (weak_singleton || (!allow_curved_singleton &&
                        current_loops < min(3, max_loops_no_progress)))
                    idx1 = only(mem)
                    is_lin = get!(linear_proved, idx1) do
                        _slice_is_linear(fam, F_orig, F_slice, p0, W0[idx1], UInt64(seed))
                    end
                    is_lin || continue
                end
                for j in mem
                    is_ver[j] = true
                end
            end
        end
        nothing
    end

    # Use the same linear interpolation of slice coefficients as the trace
    # translations on square systems. Keep geodesics for excess equations.
    H_loop_tmpl = _slice_loop_template(fam, F_orig, F_slice, p0, rng)
    opts_loop = _regular_tracking_options(_PARTITION_OPTIONS)
    loop_workers = _make_monodromy_workers(F_slice, p0, opts_loop, opts_loop, false,
        eff_workers, nothing, false; H_template = H_loop_tmpl, seed = UInt64(seed))
    # A point near the edge of a projective chart can have arbitrarily
    # large coordinates. Use the base slice offset as in the trace test.
    b_scale = projective ? b_norm : max(b_norm, maximum(LinearAlgebra.norm, W0))

    # Lazily constructed certified verifier for spanning-tree merge edges ("certify the glue").
    cert_built = Ref(false)
    cert_cache = Ref{Any}(nothing)
    function get_certifier()
        if !cert_built[]
            cert_built[] = true
            cert_cache[] = _build_merge_certifier(_certifiable_slice_system(fam, F_orig, F_slice, W0),
                W0, p0, eff_workers;
                method = size(F_slice, 1) == n ? :certified_paths : :certified_subsystem)
        end
        cert_cache[]
    end
    merge_loops = NamedTuple[]
    uncert_members = falses(D)
    mutable_stats = Dict{Symbol,Int}(
        :certified_merge_paths => 0, :unverified_merges => 0, :rejected_jumps => 0)
    anchor_pa = Ref{Union{Nothing,Vector{ComplexF64}}}(nothing)
    extra_ref = Ref{Union{Nothing,NamedTuple}}(nothing)

    samples = primary.tracked_paths
    log, loops, stagnant, tracked_paths, previous = _resume_partition(
        checkpoints, trace_id, parent, rng, loop_workers, pool_L;
        anchor, samples, extra = extra_ref)
    if !isnothing(extra_ref[])
        ex = extra_ref[]
        append!(merge_loops, ex.merge_loops)
        copyto!(uncert_members, ex.uncert_members)
        mutable_stats[:certified_merge_paths] = ex.certified_merge_paths
        mutable_stats[:unverified_merges] = ex.unverified_merges
        mutable_stats[:rejected_jumps] = ex.rejected_jumps
        anchor_pa[] = ex.anchor_pa
    end
    orientation_paths() = (isnothing(other[]) ? previous : other[].tracked_paths) +
        (isnothing(third[]) ? 0 : third[].tracked_paths)
    check_trace_groups!(loops)
    loops > 0 && _progress_loop(parent, is_ver, loops, tracked_paths + orientation_paths(); resumed = true)
    while !all(is_ver) && stagnant < max_loops_no_progress
        active = Int[j for j = 1:D if !is_ver[j]]
        isempty(active) && break
        loops += 1
        sc = stagnant == 0 ? b_scale : b_scale * _STAGNANT_SCALES[mod1(stagnant, length(_STAGNANT_SCALES))]
        # Ordinary triangles usually mix faster. Try one pair of reflected
        # maps after four unproductive triangles. Reserve a triangle for
        # fallback and never compose maps on different sets of labels.
        reflect = !isnothing(anchor) && length(active) == D && max_loops_no_progress > 6 &&
            ((loops == 5 && stagnant == 4) || (loops == 6 && !isempty(anchor)))
        draw_rng = reflect ? Random.Xoshiro(UInt64(seed) ⊻ (UInt64(loops) * 0x9e3779b97f4a7c15)) : rng
        pa = _slice_sample(fam, sc, draw_rng)
        pb = reflect ? conj.(p0) : _slice_sample(fam, sc, rng)
        cur_idx = active
        cur_pts = Vector{ComplexF64}[W0[j] for j in active]
        for (p_src, p_dst) in (reflect ? ((p0, pa), (pa, pb)) : ((p0, pa), (pa, pb), (pb, p0)))
            isempty(cur_pts) && break
            n_cur = length(cur_pts)
            tracked_paths += n_cur
            nchunks = cld(n_cur, BATCH_CHUNK)
            res_leg = Vector{Union{Nothing,Vector{ComplexF64}}}(nothing, n_cur)
            nw_leg = min(length(loop_workers), nchunks)
            each_chunk(view(loop_workers, 1:nw_leg), nchunks) do wk, ch
                lo = (ch - 1) * BATCH_CHUNK + 1
                hi = min(n_cur, ch * BATCH_CHUNK)
                m_ch = _worker_track_chunk!(wk, cur_pts[lo:hi], p_src, p_dst, false)
                for k = 1:m_ch
                    r = wk.sink.results[k]
                    is_success(r) && (res_leg[lo + k - 1] = copy(r.x))
                end
            end
            next_idx = Int[]
            next_pts = Vector{ComplexF64}[]
            for k = 1:n_cur
                xk = res_leg[k]
                if xk !== nothing
                    push!(next_idx, cur_idx[k])
                    push!(next_pts, xk)
                end
            end
            cur_idx = next_idx
            cur_pts = next_pts
        end
        hits = zeros(Int, D)
        merged = false
        if reflect
            valid = _reflected_permutation!(hits, cur_pts, pool_L, cc, cand_buf)
            if valid
                sq_perm = hits[hits]
                sq_wp = Vector{ComplexF64}[p0, pa, conj.(p0), conj.(pa), p0]
                same_hom = isnothing(H_loop_tmpl)
                merged |= _verify_and_apply_merges!(parent, is_ver, sq_perm, sq_wp, sq_perm,
                    W0, pool_L, loop_workers, get_certifier, merge_loops, uncert_members,
                    mutable_stats, eff_workers; verify_merges, same_homotopy = same_hom)
                if isempty(anchor)
                    append!(anchor, hits)
                    anchor_pa[] = copy(pa)
                else
                    comp_perm = anchor[hits]
                    apa = anchor_pa[]
                    comp_wp = isnothing(apa) ? Vector{ComplexF64}[] :
                        Vector{ComplexF64}[p0, pa, conj.(p0), conj.(apa), p0]
                    merged |= _verify_and_apply_merges!(parent, is_ver, comp_perm, comp_wp, comp_perm,
                        W0, pool_L, loop_workers, get_certifier, merge_loops, uncert_members,
                        mutable_stats, eff_workers; verify_merges = isempty(comp_wp) ? :none : verify_merges,
                        same_homotopy = same_hom)
                end
            end
            if !valid || loops == 6
                empty!(anchor)
                anchor_pa[] = nothing
            end
        else
            isnothing(anchor) || (empty!(anchor); anchor_pa[] = nothing)
            for (k, j_src) in enumerate(cur_idx)
                x_end = cur_pts[k]
                j_hit = _fast_match_orbit(pool_L, x_end, 1e-10)
                if j_hit == 0
                    prep = _prepare_candidate(pool_L.mode, pool_L.cert_level,
                        pool_L.auto_escalate_arb, pool_L.real_system, pool_L.scale,
                        pool_L.scale_init, cc, dc, x_end, nothing, base_params; pre_refined = true)
                    if prep.ok
                        verdict, oid, _ = _commit_candidate!(pool_L, prep, 0, cc, cand_buf)
                        verdict === :duplicate && (j_hit = oid)
                    end
                end
                1 <= j_hit <= D && (hits[j_src] = j_hit)
            end
            full_perm = [is_ver[i] ? i : hits[i] for i in 1:D]
            tri_wp = Vector{ComplexF64}[p0, pa, pb, p0]
            merged = _verify_and_apply_merges!(parent, is_ver, hits, tri_wp, full_perm,
                W0, pool_L, loop_workers, get_certifier, merge_loops, uncert_members,
                mutable_stats, eff_workers; verify_merges, same_homotopy = isnothing(H_loop_tmpl))
        end
        if merged
            check_trace_groups!(loops)
            stagnant = 0
        else
            stagnant += 1
        end
        _progress_loop(parent, is_ver, loops, tracked_paths + orientation_paths())
        saved_extra = (; merge_loops = copy(merge_loops), uncert_members = copy(uncert_members),
            certified_merge_paths = mutable_stats[:certified_merge_paths],
            unverified_merges = mutable_stats[:unverified_merges],
            rejected_jumps = mutable_stats[:rejected_jumps],
            anchor_pa = isnothing(anchor_pa[]) ? nothing : copy(anchor_pa[]))
        _save_partition!(log, parent, rng, loops, stagnant, tracked_paths, loop_workers, pool_L;
            anchor, samples, orientation_paths = orientation_paths(), extra = saved_extra)
    end
    check_trace_groups!(loops; allow_curved_singleton = true)

    # Fallback on stalled monodromy: combine unmerged unverified sub-orbits via 2-3 orientation
    # DD trace minimality, explicitly recorded in `trace_unions` (never overclaimed as certified).
    trace_unions = NamedTuple[]
    if combinatorial_trace && loops > 0 && !all(is_ver)
        found_unions = _combine_trace_orbits!(parent, is_ver, comp_err, uncert_members,
            primary, second_trace, third_trace, trace_tol)
        for u in found_unions
            mutable_stats[:unverified_merges] += length(u.orbits) - 1
            push!(trace_unions, u)
        end
    end

    # Collect final sorted components
    final_groups = Dict{Int,Vector{Int}}()
    for j = 1:D
        push!(get!(final_groups, uf_find(parent, j), Int[]), j)
    end
    comps = Vector{Int}[]
    for mem in values(final_groups)
        # Skip heuristic subset splitting when every spanning-tree merge in this group
        # was mathematically proved by certified path tracking.
        group_all_cert = !any(j -> uncert_members[j], mem)
        if is_ver[first(mem)] && !group_all_cert
            _split_trace_group!(comps, mem, primary, second_trace, trace_tol)
        else
            push!(comps, sort(mem))
        end
    end
    sort!(comps; by = first)
    ver_flags = Bool[is_ver[g[1]] for g in comps]
    errs = Float64[is_ver[first(g)] && length(g) < D ?
        max(_partition_trace_error(primary, g), _partition_trace_error(second_trace(), g)) :
        comp_err[uf_find(parent, first(g))] for g in comps]
    # A missing path gives NaN. Only a measured defect on the whole
    # sample is evidence for searching beyond the supplied labels.
    whole_trace_error = _partition_trace_error(primary, eachindex(W0))
    if check_whole && whole_trace_error < trace_tol
        # A symmetric subset can pass every parallel translation. Report
        # the tilted defect as well so the caller can recover missing points.
        whole_trace_error = max(whole_trace_error, _partition_trace_error(second_trace(), eachindex(W0)))
    end
    tracked_paths += orientation_paths()
    # Keep the low-level partition on the supplied labels. The geometry
    # caller can validate newly reached points before assigning new labels.
    if !isnothing(discoveries) && length(pool_L.points) > D
        append!(discoveries, @view pool_L.points[D+1:end])
    end
    (; components = comps, verified = ver_flags, trace_errors = errs,
       whole_trace_error, tracked_paths, loops,
       merge_loops, trace_unions,
       merges_certified = (mutable_stats[:unverified_merges] == 0),
       certified_merge_paths = mutable_stats[:certified_merge_paths],
       rejected_jumps = mutable_stats[:rejected_jumps])
end

# Certified-tracking variant of `monodromy_decompose!`:
# - Uses asymmetric complex parallel-slice steps `{0, δ₁, δ₂}` tracked with `certify_paths`.
# - Uses certified polydisk loop tracking (`_certify_paths_compiled`) for orbit merging.
# - Reports honest per-component `trace_statuses` (`:certified_incomplete` when `0 ∉ □Δ_slope`,
#   `:heuristic_complete` when `0 ∈ □Δ_slope` with upper bound `< trace_tol`, `:inconclusive`
#   otherwise; never overclaims `:certified_complete` from trace test alone).
Base.@nospecializeinfer function _monodromy_decompose_certified!(
    @nospecialize(F_in),
    @nospecialize(witness_points::AbstractVector{<:AbstractVector{<:Number}}),
    L0::LinearSubspace;
    trace_tol::Real = 1e-6,
    max_loops_no_progress::Int = 15,
    workers::Int = Threads.nthreads(:default),
    @nospecialize(checkpoints::Union{Nothing,_CheckpointDestination} = nothing),
    checkpoint_revision::Int = 1,
    seed::Integer = rand(Random.RandomDevice(), UInt64),
)
    _monodromy_decompose_certified_impl!(_to_monodromy_system(F_in), witness_points, L0,
        Float64(trace_tol), max_loops_no_progress, workers, checkpoints, checkpoint_revision,
        UInt64(seed))
end

Base.@nospecializeinfer @noinline function _monodromy_decompose_certified_impl!(
    @nospecialize(F_orig),
    @nospecialize(witness_points),
    L0::LinearSubspace,
    trace_tol::Float64,
    max_loops_no_progress::Int,
    workers::Int,
    @nospecialize(checkpoints),
    checkpoint_revision::Int,
    seed::UInt64,
    check_whole::Bool = true,
)
    D = length(witness_points)
    _, n = size(F_orig)
    c = codim(L0)
    ambient_dim(L0) == n || throw(DimensionMismatch(
        "LinearSubspace ambient dimension $(ambient_dim(L0)) != system variables $n"))
    rng = Random.Xoshiro(seed)
    F_slice = _build_slice_system(F_orig, c, rng)
    p0 = _subspace_to_params(L0)
    b_indices = (c * n + 1):(c * (n + 1))
    eff_workers = max(1, min(workers, Threads.nthreads(:default)))

    prob = _prepare_certified_problem(F_slice; projective = false)
    W0 = Vector{Vector{ComplexF64}}(undef, D)
    for j = 1:D
        W0[j] = Vector{ComplexF64}(witness_points[j])
    end
    p0_ex = Any[_to_exact_complex_rat(z) for z in p0]
    ok_base, base_code, base_boxes = _certify_disjoint_base_fiber(
        prob, W0, p0_ex; workers = eff_workers)
    ok_base || throw(ArgumentError(
        "witness_points failed certified pairwise-disjoint base proof (:$base_code)"))
    for j = 1:D
        W0[j] = copy(base_boxes[j].center)
        if witness_points[j] isa Vector{ComplexF64}
            copyto!(witness_points[j], W0[j])
        end
    end

    b_norm = max(1.0, LinearAlgebra.norm(L0.b))
    δ1 = _to_exact_complex_rat(0.13 + 0.17im)
    δ2 = _to_exact_complex_rat(-0.19 + 0.11im)
    p1, p2 = _certified_trace_parameters(p0_ex, b_indices, b_norm, δ1, δ2, rng)
    (res1, res2), trace_id = _trace_samples(checkpoints, F_orig, W0, (p0_ex, p1, p2),
        (:certified, :two_orientations), seed, eff_workers, trace_tol, checkpoint_revision) do
        _certified_trace_moves(prob, W0, base_boxes, p0_ex, p1, p2, eff_workers)
    end
    primary = _certified_partition_traces(base_boxes, res1, res2)
    other = Ref{Union{Nothing,_CertifiedPartitionTraces}}(nothing)
    function second_trace()
        if isnothing(other[])
            other[] = _geometry_stage(checkpoints, :partition_orientation, trace_id,
                t -> t isa _CertifiedPartitionTraces && length(t.valid) == D &&
                    length(t.base) == length(t.first) == length(t.second) == D &&
                    D <= t.tracked_paths <= 3D; revision = checkpoint_revision) do
                _certified_tilted_traces(prob, W0, base_boxes, p0_ex, b_indices,
                    b_norm, δ1, δ2, seed, eff_workers)
            end
        end
        other[]::_CertifiedPartitionTraces
    end

    parent = collect(1:D)
    is_ver = falses(D)
    comp_err = Dict{Int,Float64}()
    comp_status = Dict{Int,Symbol}()

    function check_certified_groups!()
        groups = Dict{Int,Vector{Int}}()
        for j = 1:D
            push!(get!(groups, uf_find(parent, j), Int[]), j)
        end
        for (root, mem) in groups
            # A loop can join an active orbit to one that previously passed.
            # The old trace verdict does not apply to their union.
            all(j -> is_ver[j], mem) && continue
            status, err = _certified_trace_verdict(primary, mem, δ1, δ2, trace_tol)
            if status === :heuristic_complete && (length(mem) < D || check_whole)
                status, err2 = _certified_trace_verdict(second_trace(), mem, δ1, δ2, trace_tol)
                err = status === :heuristic_complete ? max(err, err2) : err2
            end
            comp_status[root] = status
            comp_err[root] = err
            is_ver[mem] .= (status === :heuristic_complete)
        end
        nothing
    end

    b_scale = max(1.0, b_norm, maximum(LinearAlgebra.norm, W0))
    ws_match = CertifiedTrackerWorkspace(prob)
    log, loops, stagnant, tracked_paths, previous = _resume_partition(checkpoints, trace_id, parent, rng)
    orientation_paths() = isnothing(other[]) ? previous : other[].tracked_paths
    check_certified_groups!()
    loops > 0 && _progress_loop(parent, is_ver, loops, tracked_paths + orientation_paths(); resumed = true)
    while !all(is_ver) && stagnant < max_loops_no_progress
        active = Int[j for j = 1:D if !is_ver[j]]
        isempty(active) && break
        loops += 1
        sc = stagnant == 0 ? b_scale : b_scale * _STAGNANT_SCALES[mod1(stagnant, length(_STAGNANT_SCALES))]
        pa = _subspace_to_params(_sample_scaled_subspace(n, c, sc, rng))
        pb = _subspace_to_params(_sample_scaled_subspace(n, c, sc, rng))
        loop_segs = _ExactSegment[
            _make_exact_segment(p0_ex, pa),
            _make_exact_segment(pa, pb),
            _make_exact_segment(pb, p0_ex),
        ]
        act_pts = Vector{ComplexF64}[W0[j] for j in active]
        act_boxes = CertifiedBox[base_boxes[j] for j in active]
        lres = _certify_paths_compiled(prob, act_pts, loop_segs;
            workers = eff_workers, start_boxes = act_boxes)
        tracked_paths += 3 * length(active)
        merged = false
        for (k_i, j_src) in enumerate(active)
            lres[k_i].certified || continue
            j_hit = _match_end_box_to_base(ws_match, lres[k_i].end_box, base_boxes, p0_ex, 1024)
            if 1 <= j_hit <= D && uf_find(parent, j_src) != uf_find(parent, j_hit)
                uf_union!(parent, j_src, j_hit)
                merged = true
            end
        end
        if merged
            check_certified_groups!()
            stagnant = 0
        else
            stagnant += 1
        end
        _progress_loop(parent, is_ver, loops, tracked_paths + orientation_paths())
        _save_partition!(log, parent, rng, loops, stagnant, tracked_paths;
            orientation_paths = orientation_paths())
    end

    final_groups = Dict{Int,Vector{Int}}()
    for j = 1:D
        push!(get!(final_groups, uf_find(parent, j), Int[]), j)
    end
    comps = sort!([sort!(v) for v in values(final_groups)]; by = first)
    ver_flags = Bool[is_ver[g[1]] for g in comps]
    errs = Float64[get(comp_err, uf_find(parent, g[1]), NaN) for g in comps]
    statuses = Symbol[get(comp_status, uf_find(parent, g[1]), :inconclusive) for g in comps]
    tracked_paths += orientation_paths()
    (; components = comps, verified = ver_flags, trace_errors = errs,
       trace_statuses = statuses, tracked_paths, loops)
end
