##########################################################################
## `LinearSubspace` Slice Monodromy, In-Loop Affine Trace Test
## & `monodromy_decompose!` Witness-Set Orbit Breakup (WP-M4 / WP-OD5)
##########################################################################

# Exact DD affine-plane check for degree-1 components:
# Test whether `x0 + T_{x0} V` is contained in `V(F_orig)` by refining `x0` and its tangent
# basis `T` in ComplexDF64 and evaluating `F_orig` at `deg_max + 1` roots of unity along
# generic directions in `T`. Returns `true` only when every evaluation vanishes to ~1e-22.
function _is_linear_component(
        F_orig::InterpretedSystem, F_slice::InterpretedSystem,
        p0::Vector{ComplexF64}, x0::Vector{ComplexF64}, d::Int; seed::UInt64 = UInt64(0)
    )
    m, n = size(F_orig)
    (1 <= d < n && m > 0) || return false
    ModelKit.is_polynomial(F_orig.system) || return false
    deg_max = maximum(degrees(F_orig.system); init = 0)
    (1 <= deg_max <= 64) || return false

    p0_dd = ComplexDF64.(p0)
    x0_dd = only(refine_dd_batch(F_slice, [x0], p0_dd, 1))
    all(z -> isfinite(Float64(real(z))) && isfinite(Float64(imag(z))), x0_dd) || return false

    u_dd = Vector{ComplexDF64}(undef, m)
    J_dd = Matrix{ComplexDF64}(undef, m, n)
    ModelKit.evaluate_and_jacobian!(u_dd, J_dd, F_orig, x0_dd, nothing)
    J_f64 = ComplexF64.(J_dd)
    all(isfinite, J_f64) || return false
    T_f64 = LA.nullspace(J_f64; rtol = 1.0e-10)
    size(T_f64, 2) == d || return false

    # Refine each tangent basis vector to DD precision via constrained DD QR least squares.
    T_dd = Matrix{ComplexDF64}(undef, n, d)
    A_aug = Matrix{ComplexDF64}(undef, m + d, n)
    A_aug[1:m, :] .= J_dd
    for q in 1:d, c in 1:n
        A_aug[m + q, c] = ComplexDF64(conj(T_f64[c, q]))
    end
    la = SolverDDLA(SplitDDQR(m + d, n))
    factorize!(la, A_aug)
    LinearAlgebra.issuccess(la) || return false
    rhs = Vector{ComplexDF64}(undef, m + d)
    Δ = Vector{ComplexDF64}(undef, n)
    j_norm = max(1.0, LinearAlgebra.norm(J_f64))
    for q in 1:d
        v = ComplexDF64.(T_f64[:, q])
        for _ in 1:3
            for r in 1:m
                s = zero(ComplexDF64)
                for c in 1:n
                    s += J_dd[r, c] * v[c]
                end
                rhs[r] = s
            end
            for k in 1:d
                s = zero(ComplexDF64)
                for c in 1:n
                    s += A_aug[m + k, c] * v[c]
                end
                rhs[m + k] = k == q ? s - one(ComplexDF64) : s
            end
            LinearAlgebra.ldiv!(Δ, la, rhs)
            v .-= Δ
            maximum(z -> Float64(abs(z)), Δ) <= 1.0e-29 && break
        end
        # Confirm refined tangent vector lies accurately in ker(J_dd).
        err_j = 0.0
        for r in 1:m
            s = zero(ComplexDF64)
            for c in 1:n
                s += J_dd[r, c] * v[c]
            end
            err_j = max(err_j, Float64(abs(s)))
        end
        err_j <= 1.0e-24 * j_norm || return false
        T_dd[:, q] .= v
    end

    spec = row_scale_spec(F_orig.system)
    rng = Random.Xoshiro(xor(seed, 0x3b7a19e42d85c601))
    n_lines = d == 1 ? 1 : min(d + 1, 3)
    n_pts = deg_max + 1
    x_scale = max(1.0, Float64(LinearAlgebra.norm(x0, Inf)))
    probe = Vector{ComplexDF64}(undef, n)
    dir = Vector{ComplexDF64}(undef, n)
    for _ in 1:n_lines
        coeffs = ComplexDF64[ComplexDF64(randn(rng, ComplexF64)) for _ in 1:d]
        fill!(dir, zero(ComplexDF64))
        for q in 1:d, i in 1:n
            dir[i] += T_dd[i, q] * coeffs[q]
        end
        dnorm = maximum(z -> Float64(abs(z)), dir)
        dnorm > 0.0 || return false
        scale_fac = ComplexDF64(x_scale / dnorm)
        dir .*= scale_fac
        for j in 0:(n_pts - 1)
            ω = ComplexDF64(cispi(2 * j / n_pts))
            @inbounds for i in 1:n
                probe[i] = x0_dd[i] + ω * dir[i]
            end
            dd_scaled_residual(spec, probe, u_dd) <= 1.0e-22 || return false
        end
    end
    return true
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
function _call_param_sampler(
        s::_SliceSampler, rng::Random.AbstractRNG, ::AbstractVector;
        scale_mult::Float64 = 1.0, wide::Bool = false
    )
    return HCCore.subspace_to_params(HCCore.sample_scaled_subspace(s.n, s.codim, s.scale * scale_mult, rng))
end

@inline _monodromy_pool_config(opts::MonodromyOptions, has_csys::Bool) = (
    (opts.certify === :none || !has_csys) ? :kantorovich : :certified,
    opts.certify === :full ? :full : :mild,
    opts.certify in (:auto, :full),
)

# On the chart cᵀx = 1 the equations Ax = 0 and (A + bcᵀ)x = b are the same. The loops use the
# second form with a random b, because all their other slices also have constant terms.
Base.@nospecializeinfer function _monodromy_solve_projective_subspace(
        @nospecialize(sys::System),
        @nospecialize(starts), L0::LinearSubspace, @nospecialize(opts::MonodromyOptions),
        @nospecialize(intrinsic)
    )
    rng = Random.Xoshiro(opts.seed ⊻ 0x5be0cd19137e2179)
    b = randn(rng, ComplexF64, codim(L0)) ./ LinearAlgebra.norm(HCCore.chart(sys).coefficients)
    L = LinearSubspace(L0.A + b * transpose(HCCore.chart(sys).coefficients), b)
    R = _monodromy_solve_subspace(sys, starts, L; opts, intrinsic, projective = false)
    with_fields(R; parameters = L0)
end
_is_projective_slice(F, L::LinearSubspace) = F isa System && HCCore.is_charted(F) && is_linear(L)

Base.@nospecializeinfer @noinline function _monodromy_solve_subspace(
        @nospecialize(F_in),
        @nospecialize(starts_in::AbstractVector{<:AbstractVector{<:Number}}),
        L0::LinearSubspace;
        @nospecialize(opts::MonodromyOptions),
        @nospecialize(intrinsic::Union{Bool, Symbol} = :auto),
        @nospecialize(projective::Union{Bool, Symbol} = :auto),
    )
    _arc_mode(opts.graph) && throw(
        ArgumentError(
            "curved paths require parameter vectors"
        )
    )
    t_total0 = time()
    F_orig = _to_monodromy_system(F_in)
    m, n = size(F_orig)
    opts.comparison isa _ClassComparison && _check_class_dimension(opts.comparison.same_class, n)
    c = codim(L0)
    ambient_dim(L0) == n || throw(
        DimensionMismatch(
            "LinearSubspace ambient dimension $(ambient_dim(L0)) != system variables $n"
        )
    )
    rng = Random.Xoshiro(opts.seed)
    F_slice = HCCore.build_slice_system(F_orig, c, rng)
    p0_vec = HCCore.subspace_to_params(L0)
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
            _parallel_trace_error(
                F_slice, xs_cur, pl.p, b_indices, trace_rng;
                workers = eff_workers, polish = true
            )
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
    H_tmpl = linear_subspace_homotopy(
        F_orig, L0, L0;
        intrinsic, projective, complex_twist = :auto, rng
    )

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
        @nospecialize(dim::Union{Nothing, Int} = nothing),
        @nospecialize(codim::Union{Nothing, Int} = nothing),
        @nospecialize(intrinsic::Union{Bool, Symbol} = :auto),
        @nospecialize(projective::Union{Bool, Symbol} = :auto),
        @nospecialize(opts::MonodromyOptions),
    )
    (dim === nothing) ⊻ (codim === nothing) ||
        throw(ArgumentError("specify exactly one of `dim` or `codim` for unseeded slice monodromy"))
    F_orig = _to_monodromy_system(F_in)
    m, n = size(F_orig)
    ModelKit.nparameters(F_orig) == 0 || throw(
        ArgumentError(
            "unseeded dim/codim slice monodromy requires a parameterless system (nparameters(F) == 0)"
        )
    )
    c_slice = dim !== nothing ? dim::Int : (n - codim::Int)
    (1 <= c_slice <= n - 1) || throw(
        ArgumentError(
            "component dimension $c_slice must satisfy 1 <= dim <= n - 1 = $(n - 1)"
        )
    )
    expected_rank = n - c_slice
    m >= expected_rank || throw(
        ArgumentError(
            "system has $m equations in $n variables, fewer than codimension $expected_rank"
        )
    )
    rng = Random.Xoshiro(opts.seed)
    x0 = _find_smooth_variety_point(F_orig, expected_rank, rng)
    if x0 === nothing
        F_slice = HCCore.build_slice_system(F_orig, c_slice, rng)
        L0 = rand_subspace(n; codim = c_slice, rng)
        return _empty_monodromy_result(
            F_slice, L0, :invalid_start, opts,
            MonodromyStatistics(), min(opts.workers, Threads.nthreads(:default)); tearing = :none
        )
    end
    L0 = rand_subspace(x0; codim = c_slice, affine = !(F_in isa System && HCCore.is_charted(F_in)), rng)
    _is_projective_slice(F_in, L0) &&
        return _monodromy_solve_projective_subspace(F_in, Vector{ComplexF64}[x0], L0, opts, intrinsic)
    _monodromy_solve_subspace(
        F_orig, Vector{ComplexF64}[x0], L0;
        opts, intrinsic, projective
    )
end

Base.@nospecializeinfer function monodromy_solve(
        @nospecialize(F), x₀::AbstractVector{<:Number},
        L₀::LinearSubspace; @nospecialize(intrinsic::Union{Bool, Symbol} = :auto),
        @nospecialize(projective::Union{Bool, Symbol} = :auto), kwargs...
    )
    monodromy_solve(
        F, Vector{ComplexF64}[Vector{ComplexF64}(x₀)], L₀;
        intrinsic, projective, kwargs...
    )
end

Base.@nospecializeinfer @noinline function _monodromy_solve_subspace_entry(
        @nospecialize(F),
        @nospecialize(starts), L₀::LinearSubspace, @nospecialize(opts::MonodromyOptions),
        @nospecialize(progress), @nospecialize(intrinsic), @nospecialize(projective)
    )
    with_single_blas_thread() do
        Progress.with(progress, :monodromy, F, opts.seed, :monodromy) do
            _is_projective_slice(F, L₀) &&
                return _monodromy_solve_projective_subspace(F, starts, L₀, opts, intrinsic)
            _monodromy_solve_subspace(F, starts, L₀; opts, intrinsic, projective)
        end
    end
end

Base.@nospecializeinfer function monodromy_solve(
        @nospecialize(F),
        @nospecialize(starts::AbstractVector{<:AbstractVector{<:Number}}),
        L₀::LinearSubspace;
        @nospecialize(intrinsic::Union{Bool, Symbol} = :auto),
        @nospecialize(projective::Union{Bool, Symbol} = :auto),
        @nospecialize(progress = :auto), @nospecialize(show_progress = nothing), kwargs...
    )
    progress_opt = Progress.option(progress, show_progress)
    F_in, opts = _monodromy_input(F, :slice; kwargs...)
    F_in = HCCore.projective_slice_system(F_in, L₀, projective, opts.seed, nothing)
    if HCCore.is_charted(F_in)
        starts = [HCCore.check_on_chart(F_in, x) for x in starts]
        projective = false
    end
    _monodromy_solve_subspace_entry(F_in, starts, L₀, opts, progress_opt, intrinsic, projective)
end

##########################################################################
## `monodromy_decompose!` — Witness-Set Irreducible Decomposition (`2608.01966`)
##########################################################################

"""
    monodromy_decompose!(F, witness_points, L::LinearSubspace;
                         trace_tol = 1e-6, max_loops_no_progress = 1000,
                         workers = Threads.nthreads(:default), seed = ...,
                         certify = :auto, certified_tracking = false, conjugation = true,
                         verify_merges = :certified)
        -> (; components, verified, trace_errors, tracked_paths, loops)

Decompose a complete equidimensional witness set `witness_points ⊂ V_k ∩ L` into its
irreducible components using monodromy orbit breakup paired with the upfront parallel-
translation affine trace test. Cache each point's slope difference at two asymmetric
translations. Both tracking methods check each proper group on a second
slice orientation. They also check the full set of supplied points unless
its size reaches the total-degree bound. An orbit with a link that is not proved is split
if it contains a smaller set of at least two points with vanishing trace. A true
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

The trace of a single point is only weak evidence, since a component of higher degree can be
almost flat there. A single point is accepted as a component of degree 1 if its tangent space
lies in the variety. Otherwise the decision is postponed to give the point time to merge: 15
loops in a row must find no orbit with more than one point,
no new point and no new link to a point whose own trace vanishes. An orbit whose trace is
small, but not zero in double-double accuracy, is postponed in the same way. A link to such a point that is not certified is used only
after two different loops have shown it. Points that do not pass stay unverified.

With `combinatorial_trace = true`, the smallest unions of orbits with vanishing trace are
accepted too and listed in `trace_unions`. With `verify_merges = :certified` this happens only
after 15 loops without progress, so that certified paths can connect the
orbits first. Otherwise it happens after every loop.

After 15 loops without progress all traces are computed again on new random slices, and
orbits keep only the connections that are certified. The search ends after 1000 loops, after `max_loops_no_progress` loops without progress, or
after 15 loops in a row in which every path fails. With `certified_tracking = true` the
default of `max_loops_no_progress` is 15, since every loop is expensive.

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
        trace_tol::Real = 1.0e-6,
        max_loops_no_progress::Union{Nothing, Int} = nothing,
        threading::Bool = true, workers::Int = default_workers(threading),
        @nospecialize(checkpoints::Union{Nothing, Checkpoints.Destination} = nothing),
        checkpoint_revision::Int = 1,
        seed::Integer = isnothing(checkpoints) ? rand(Random.RandomDevice(), UInt64) : 0,
        certify::Symbol = :auto,
        certified_tracking::Bool = false,
        verify_merges::Symbol = :certified,
        combinatorial_trace::Bool = true,
    )
    MonodromyDecomposition(
        _monodromy_decompose_dispatch!(
            _to_monodromy_system(F_in),
            witness_points, L0, nothing, discoveries, conjugation, Float64(trace_tol),
            something(max_loops_no_progress, _default_loops(certified_tracking)), workers, checkpoints, checkpoint_revision, UInt64(seed), certify,
            certified_tracking, verify_merges, combinatorial_trace
        )
    )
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
export MonodromyDecomposition

Base.show(io::IO, M::MonodromyDecomposition) = print(
    io, "MonodromyDecomposition(",
    Printing.count_string(length(M.components), "component"), ")"
)

function Base.show(io::IO, ::MIME"text/plain", M::MonodromyDecomposition)
    return Printing.block(io) do io
        n = length(M.components)
        Printing.header(io, "Monodromy decomposition with $n $(Printing.plural("component", n))")
        if n > 0
            rows = Any[]
            for (k, c) in enumerate(M.components)
                status = haskey(M, :trace_statuses) ? string(M.trace_statuses[k]) :
                    M.verified[k] ? "passed" : "not passed"
                push!(
                    rows, [
                        k, length(c), Printing.short_list(c; max = 8), status,
                        Printing.num(M.trace_errors[k]),
                    ]
                )
            end
            Printing.box_table(
                io, ["component", "degree", "witness points", "trace test", "trace error"], rows;
                highlight = (i, j) -> j == 4 && rows[i][4] in ("not passed", "failed") ? :yellow : nothing
            )
            println(io)
        end
        println(io, "• loops: ", M.loops)
        haskey(M, :merges_certified) && println(io, "• certified merges: ", M.merges_certified)
        haskey(M, :rejected_jumps) && M.rejected_jumps > 0 &&
            Printing.warnln(io, "• rejected path jumps: $(M.rejected_jumps)")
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
    return true
end

function _spanning_merge_edges(parent::Vector{Int}, hits::Vector{Int}, closed::BitVector)
    tmp = copy(parent)
    edges = Tuple{Int, Int}[]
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
    return edges
end

# A point whose own trace vanishes is a component of degree 1 or a point where a larger
# component is almost flat. A single path jump could join such a point to another component,
# and no trace test would notice. A path that is not certified therefore joins it only after
# this many different loops have shown the same link.
const _SMALL_TRACE_LINKS = 2

# A single point, or an orbit whose trace is small but not zero up to rounding, is not decided
# at once. This many loops come first, to give it time to merge. For single points, only loops
# after which all remaining orbits are single points count. The count starts again with every
# new point and every new link to a small-trace point. The wait is not needed for a point
# whose tangent space shows that its component is linear.
const _DEGREE1_LOOPS = 15

# Loops of a decomposition in total, including all retries. Undecided points are only given
# up after this many.
const _MAX_LOOPS = 1000

# Loops without progress before something else is tried: joining orbits by their trace in
# certified mode, and then new random slices for all traces.
const _STALLED_LOOPS = 15

_default_loops(certified_tracking::Bool) = certified_tracking ? _STALLED_LOOPS : _MAX_LOOPS

# Trace error of an exact trace in double-double arithmetic.
const _EXACT_TRACE = 1.0e-18

# Count the links of one loop that involve a small-trace point. Return the number of new ones.
function _count_small_links!(links, hits, small, closed)
    seen = Set{Tuple{Int, Int}}()
    for (i, j) in pairs(hits)
        1 <= j <= length(small) && i != j && !closed[i] && !closed[j] || continue
        small[i] || small[j] || continue
        push!(seen, minmax(i, j))
    end
    for key in seen
        links[key] = get(links, key, 0) + 1
    end
    return count(key -> links[key] == 1, seen)
end

_link_confirmed(::Nothing, small, u, v) = true
_link_confirmed(links, small, u, v) =
    !(small[u] || small[v]) || get(links, minmax(u, v), 0) >= _SMALL_TRACE_LINKS

# Replace the orbit `group` by `parts`. Roots are the smallest members.
function _split_orbit!(parent, parts)
    for part in parts
        root = minimum(part)
        for j in part
            parent[j] = root
        end
    end
    return nothing
end

# Whether a certified path connects different parts.
function _certified_across(merge_loops, parts)
    label = Dict(j => k for (k, part) in enumerate(parts) for j in part)
    return any(merge_loops) do loop
        loop.certified && any(loop.edges) do (u, v)
            haskey(label, u) && haskey(label, v) && label[u] != label[v]
        end
    end
end

# The orbits that certified paths prove.
function _certified_orbits!(parent, merge_loops, closed)
    for j in eachindex(parent)
        closed[j] || (parent[j] = j)
    end
    for loop in merge_loops
        loop.certified || continue
        for (u, v) in loop.edges
            closed[u] || closed[v] || uf_union!(parent, u, v)
        end
    end
    return parent
end

function _reverse_verify_edges(
        worker, W0::Vector{Vector{ComplexF64}}, pool_L,
        waypoints::Vector{Vector{ComplexF64}}, edges::Vector{Tuple{Int, Int}}
    )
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
            j_hit = _fast_match_orbit(pool_L, x_back, 1.0e-9)
            if j_hit != u
                s_u = max(1.0, LinearAlgebra.norm(W0[u], Inf))
                LinearAlgebra.norm(x_back - W0[u], Inf) <= 1.0e-7 * s_u || return false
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
        CertifiedPathTracking.prepare_certified_problem(F_slice; projective = false)
    catch
        return nothing
    end
    p0_ex = Any[CertifiedPathTracking.to_exact_complex_rat(z) for z in p0]
    ok_base, _, base_boxes = CertifiedPathTracking.certify_disjoint_base_fiber(
        prob, W0, p0_ex;
        workers = eff_workers, max_precision = 512
    )
    ok_base || return nothing
    return (; prob, p0_ex, base_boxes, ws = CertifiedTrackerWorkspace(prob), method)
end

Base.@nospecializeinfer @noinline function _verify_and_apply_merges!(
        parent::Vector{Int},
        is_ver::BitVector, hits::Vector{Int}, waypoints::Vector{Vector{ComplexF64}},
        perm_record::Vector{Int}, W0::Vector{Vector{ComplexF64}}, @nospecialize(pool_L),
        @nospecialize(loop_workers), @nospecialize(get_certifier), merge_loops::Vector{NamedTuple},
        uncert_members::BitVector, stats_ref::Dict{Symbol, Int}, eff_workers::Int;
        verify_merges::Symbol = :certified, same_homotopy::Bool = true,
        @nospecialize(links = nothing), small::BitVector = falses(length(parent))
    )
    # Every merge is checked by itself. A failed path then does not spoil the others.
    _is_valid_active_injection(hits, is_ver; partial = verify_merges !== :none) || return false
    edges = _spanning_merge_edges(parent, hits, is_ver)
    isempty(edges) && return false
    D = length(W0)
    if verify_merges === :none
        filter!(((u, v),) -> _link_confirmed(links, small, u, v), edges)
        isempty(edges) && return false
        for (u, v) in edges
            uf_union!(parent, u, v)
            uncert_members[u] = true
            uncert_members[v] = true
        end
        stats_ref[:unverified_merges] += length(edges)
        push!(
            merge_loops, (;
                waypoints = copy.(waypoints), permutation = copy(perm_record),
                edges, certified = false, method = :numerical,
            )
        )
        return true
    end

    # Track back from the endpoints. The certified paths below are much more expensive. They
    # decide if a path does not return to its start.
    back = verify_merges === :reverse &&
        _reverse_verify_edges(loop_workers[1], W0, pool_L, waypoints, edges)
    cert = back ? nothing : get_certifier()
    certified_edges = Tuple{Int, Int}[]
    fallback_edges = Tuple{Int, Int}[]
    if !isnothing(cert)
        k_segs = length(waypoints) - 1
        segs = Vector{CertifiedPathTracking.ExactSegment}(undef, k_segs)
        for s in 1:k_segs
            pa_ex = s == 1 ? cert.p0_ex : Any[CertifiedPathTracking.to_exact_complex_rat(z) for z in waypoints[s]]
            pb_ex = s == k_segs ? cert.p0_ex : Any[CertifiedPathTracking.to_exact_complex_rat(z) for z in waypoints[s + 1]]
            segs[s] = CertifiedPathTracking.make_exact_segment(pa_ex, pb_ex)
        end
        starts_e = Vector{ComplexF64}[W0[u] for (u, _) in edges]
        boxes_e = CertifiedBox[cert.base_boxes[u] for (u, _) in edges]
        lres = CertifiedPathTracking.certify_paths_compiled(
            cert.prob, starts_e, segs;
            workers = eff_workers, start_boxes = boxes_e,
            max_steps = 10_000, max_precision = 512
        )
        stats_ref[:certified_merge_paths] += k_segs * length(edges)
        for (k, (u, v)) in enumerate(edges)
            if lres[k].certified
                actual = CertifiedPathTracking.match_end_box_to_base(
                    cert.ws, lres[k].end_box, cert.base_boxes,
                    cert.p0_ex, 512
                )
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
        applied_cert = Tuple{Int, Int}[]
        for (u, v) in certified_edges
            if uf_find(parent, u) != uf_find(parent, v)
                uf_union!(parent, u, v)
                push!(applied_cert, (u, v))
                merged = true
            end
        end
        if !isempty(applied_cert)
            push!(
                merge_loops, (;
                    waypoints = copy.(waypoints), permutation = copy(perm_record),
                    edges = applied_cert, certified = true, method = cert.method,
                )
            )
        end
    end

    # Only reverse-verify fallback edges that still connect distinct components.
    rem_fallback = Tuple{Int, Int}[(u, v) for (u, v) in fallback_edges if uf_find(parent, u) != uf_find(parent, v) && _link_confirmed(links, small, u, v)]
    if !isempty(rem_fallback)
        rev_ok = back || _reverse_verify_edges(loop_workers[1], W0, pool_L, waypoints, rem_fallback)
        if !rev_ok
            stats_ref[:rejected_jumps] += 1
            return merged
        end
        applied_fb = Tuple{Int, Int}[]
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
            push!(
                merge_loops, (;
                    waypoints = copy.(waypoints), permutation = copy(perm_record),
                    edges = applied_fb, certified = false, method = :reverse_verified,
                )
            )
        end
    end
    merged
end

Base.@nospecializeinfer function _monodromy_decompose!(
        @nospecialize(F_in), @nospecialize(witness_points), L0::LinearSubspace,
        @nospecialize(base_square);
        @nospecialize(discoveries = nothing),
        conjugation::Bool = true,
        trace_tol::Real = 1.0e-6,
        max_loops_no_progress::Int = 15,
        workers::Int = Threads.nthreads(:default),
        @nospecialize(checkpoints::Union{Nothing, Checkpoints.Destination} = nothing),
        checkpoint_revision::Int = 1,
        seed::Integer = isnothing(checkpoints) ? rand(Random.RandomDevice(), UInt64) : 0,
        certify::Symbol = :auto,
        certified_tracking::Bool = false,
        verify_merges::Symbol = :certified,
        combinatorial_trace::Bool = true,
    )
    _monodromy_decompose_dispatch!(
        _to_monodromy_system(F_in), witness_points, L0, base_square,
        discoveries, conjugation, Float64(trace_tol), max_loops_no_progress, workers,
        checkpoints, checkpoint_revision, UInt64(seed), certify, certified_tracking,
        verify_merges, combinatorial_trace
    )
end

Base.@nospecializeinfer @noinline function _monodromy_decompose_dispatch!(
        @nospecialize(F_orig), @nospecialize(witness_points), L0::LinearSubspace,
        @nospecialize(base_square), @nospecialize(discoveries), conjugation::Bool,
        trace_tol::Float64, max_loops_no_progress::Int, workers::Int, @nospecialize(checkpoints),
        checkpoint_revision::Int, seed::UInt64, certify::Symbol, certified_tracking::Bool,
        verify_merges::Symbol, combinatorial_trace::Bool, check_whole::Bool = true;
        projective::Bool = false, stop::Symbol = :never,
        max_loops::Int = _MAX_LOOPS,
    )
    verify_merges in (:reverse, :certified, :none) ||
        throw(ArgumentError("verify_merges must be :reverse, :certified or :none"))
    D = length(witness_points)
    D == 0 && return (;
        components = Vector{Int}[], verified = Bool[],
        trace_errors = Float64[], tracked_paths = 0, loops = 0,
    )
    # The slice contributes only linear equations. If these regular, distinct
    # witnesses reach the Bézout bound, there cannot be any missing labels.
    if check_whole && F_orig isa InterpretedSystem && size(F_orig, 1) == dim(L0) &&
            ModelKit.is_polynomial(F_orig.system)
        check_whole = D != checked_bezout_product(degrees(F_orig.system))
    end
    if certified_tracking
        return _monodromy_decompose_certified_impl!(
            F_orig, witness_points, L0, trace_tol,
            max_loops_no_progress, workers, checkpoints, checkpoint_revision, seed, check_whole
        )
    end
    _monodromy_decompose_impl!(
        F_orig, witness_points, L0, base_square, discoveries, conjugation,
        trace_tol, max_loops_no_progress, workers, checkpoints, checkpoint_revision, seed,
        certify, verify_merges, combinatorial_trace, check_whole, projective, stop, max_loops
    )
end

Base.@nospecializeinfer @noinline function _monodromy_decompose_impl!(
        @nospecialize(F_orig), @nospecialize(witness_points), L0::LinearSubspace,
        @nospecialize(base_square), @nospecialize(discoveries), conjugation::Bool,
        trace_tol::Float64, max_loops_no_progress::Int, workers::Int, @nospecialize(checkpoints),
        checkpoint_revision::Int, seed::UInt64, certify::Symbol, verify_merges::Symbol,
        combinatorial_trace::Bool, check_whole::Bool, projective::Bool = false, stop::Symbol = :never,
        max_loops::Int = _MAX_LOOPS,
    )
    _, n = size(F_orig)
    ambient_dim(L0) == n || throw(
        DimensionMismatch(
            "LinearSubspace ambient dimension $(ambient_dim(L0)) != system variables $n"
        )
    )
    _family_decompose_impl!(
        _LinearSlices(n, codim(L0), L0), F_orig, witness_points,
        HCCore.subspace_to_params(L0), base_square, discoveries, conjugation, trace_tol,
        max_loops_no_progress, workers, checkpoints, checkpoint_revision, seed, certify,
        verify_merges, combinatorial_trace, check_whole, projective, stop, max_loops
    )
end

# Numerical monodromy decomposition of the points `witness_points` on the slice with
# parameters `p0` of the slice family `fam`. See `_SliceFamily`.
Base.@nospecializeinfer @noinline function _family_decompose_impl!(
        fam::_SliceFamily, @nospecialize(F_orig), @nospecialize(witness_points),
        p0::Vector{ComplexF64}, @nospecialize(base_square), @nospecialize(discoveries),
        conjugation::Bool, trace_tol::Float64, max_loops_no_progress::Int, workers::Int,
        @nospecialize(checkpoints), checkpoint_revision::Int, seed::UInt64, certify::Symbol,
        verify_merges::Symbol, combinatorial_trace::Bool, check_whole::Bool = false,
        projective::Bool = false, stop::Symbol = :never,
        max_loops::Int = _MAX_LOOPS,
    )
    D = length(witness_points)
    D == 0 && return (;
        components = Vector{Int}[], verified = Bool[],
        trace_errors = Float64[], tracked_paths = 0, loops = 0,
    )
    _, n = size(F_orig)
    rng = Random.Xoshiro(seed)
    F_slice = slice_system(fam, F_orig, rng)
    b_indices = _slice_trace_indices(fam)
    trace_point = x -> _slice_trace_point(fam, x)
    eff_workers = min(workers, Threads.nthreads(:default))

    # Only the base fiber uses the square proof. Loop tracking and trace
    # translations must still use all equations on every moving slice.
    base_system = isnothing(base_square) ? F_slice : HCCore.evaluator(base_square.system)
    base_params = isnothing(base_square) ? p0 : ComplexF64[]
    cc = certify_cache(base_system)
    dc = DuplicateCache(base_system)
    pool_mode = certify === :none ? :kantorovich : :certified
    pool_L = FiberPool(n, base_params; mode = pool_mode, cert_level = :mild, auto_escalate_arb = true)
    W0 = Vector{Vector{ComplexF64}}(undef, D)
    cand_buf = Int[]
    for j in 1:D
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
        prep = _prepare_candidate(
            pool_L.mode, pool_L.cert_level, pool_L.auto_escalate_arb,
            pool_L.real_system, pool_L.scale, pool_L.scale_init, cc, dc, W0[j], nothing, p0;
            pre_refined = true
        )
        verdict, _, _ = _commit_candidate!(pool_L, prep, 0, cc, cand_buf)
        verdict === :new || throw(
            ArgumentError(
                "witness_points must be distinct regular points on the base slice (duplicate or non-regular at index $j)"
            )
        )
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
    mode = (
        :numerical, :orbits, strategy, certify, _partition_options(), _partition_retrack(),
        isnothing(base_square) || isnothing(checkpoints) ? nothing : Checkpoints.content_hash(base_square.system),
    )
    family_key = _slice_key(fam)
    isnothing(family_key) || (mode = (mode..., family_key))
    projective && (mode = (mode..., :projective_slice_scale))
    (r1, r2), trace_id = _trace_samples(
        checkpoints, F_orig, W0, (p0, p1, p2),
        mode, seed, eff_workers, trace_tol, checkpoint_revision; mirror = !isnothing(partners)
    ) do
        first = _partition_translate(F_slice, W0, p0, p1, eff_workers)
        second = !isnothing(partners) && all(is_success, first) ? nothing :
            _partition_translate(F_slice, W0, p0, p2, eff_workers)
        first, second
    end
    primary = _partition_traces(
        F_slice, W0, base, p1, p2, ρ, r1, r2, eff_workers; partners,
        trace_point
    )
    # A parallel family can have special symmetries. Check a proposed
    # proper component on a new orientation before freezing it.
    other = Ref{Union{Nothing, _PartitionTraces}}(nothing)
    third = Ref{Union{Nothing, _PartitionTraces}}(nothing)
    # Number of times that all traces were computed again. Only the first ones are saved.
    redraws = 0
    redraw_seed() = UInt64(seed) ⊻ (UInt64(redraws) * 0x9e3779b97f4a7c15)
    function new_primary()
        q, q1, q2, σ = _trace_parameters(p0, b_indices, Random.Xoshiro(redraw_seed()), 0.2)
        s1 = _partition_translate(F_slice, W0, p0, q1, eff_workers)
        s2 = _partition_translate(F_slice, W0, p0, q2, eff_workers)
        return _partition_traces(F_slice, W0, q, q1, q2, σ, s1, s2, eff_workers; trace_point)
    end
    function second_trace()
        if isnothing(other[])
            other[] = Checkpoints.geometry_stage(
                redraws == 0 ? checkpoints : nothing, :partition_orientation, trace_id,
                t -> t isa _PartitionTraces && length(t.valid) == D;
                revision = checkpoint_revision
            ) do
                _tilted_traces(F_slice, W0, p0, b_indices, redraw_seed(), eff_workers; family = fam)
            end
        end
        other[]::_PartitionTraces
    end
    function third_trace()
        if isnothing(third[])
            third[] = Checkpoints.geometry_stage(
                redraws == 0 ? checkpoints : nothing, :partition_orientation_3, trace_id,
                t -> t isa _PartitionTraces && length(t.valid) == D;
                revision = checkpoint_revision
            ) do
                _tilted_traces(
                    F_slice, W0, p0, b_indices, redraw_seed(), eff_workers;
                    salt = 0xc6a4a7935bd1e995, family = fam
                )
            end
        end
        third[]::_PartitionTraces
    end

    # 3. Union-Find orbit breakup with O(|C| * n) DD trace verification after each loop
    parent = collect(1:D)
    is_ver = falses(D)
    comp_err = Dict{Int, Float64}()
    linear_proved = Dict{Int, Bool}()

    # Points whose own trace vanishes. See `_SMALL_TRACE_LINKS`.
    small = BitVector(_partition_trace_error(primary, (j,)) < trace_tol for j in 1:D)
    links = Dict{Tuple{Int, Int}, Int}()
    degree1_loops = stagnant = loops = 0
    idle = 0   # loops since the last progress. `stagnant` starts again with new traces.
    last_loop() = loops >= _MAX_LOOPS - 1
    merge_loops = NamedTuple[]
    uncert_members = falses(D)

    function open_groups()
        groups = Dict{Int, Vector{Int}}()
        for j in 1:D
            is_ver[j] || push!(get!(groups, uf_find(parent, j), Int[]), j)
        end
        return sort!(collect(values(groups)); by = first)
    end
    proved_linear(j) = get!(linear_proved, j) do
        _slice_is_linear(fam, F_orig, F_slice, p0, W0[j], UInt64(seed))
    end

    # The acceptance policy for one orbit. All orbits are checked here.
    # 1. The trace vanishes on two orientations, and on a third one if it is not exact.
    # 2. A single point or an orbit with an inexact trace is postponed, see `_DEGREE1_LOOPS`.
    # 3. An orbit with an unproven link must not contain a smaller set with vanishing trace.
    #    Otherwise it consists of several components and is split.
    function check_trace_groups!()
        queue = open_groups()
        while !isempty(queue)
            mem = popfirst!(queue)
            err = _partition_trace_error(primary, mem)
            if err < trace_tol && (length(mem) < D || check_whole)
                err = max(err, _partition_trace_error(second_trace(), mem))
                if err < trace_tol && err > _EXACT_TRACE && 1 < length(mem) < D
                    err = max(err, _partition_trace_error(third_trace(), mem))
                end
            end
            comp_err[uf_find(parent, first(mem))] = err
            err < trace_tol || continue
            if length(mem) == 1
                # The trace of one supplied point can be small in every loop. Then only the
                # tangent space counts.
                weak = check_whole && D == 1 && err > _EXACT_TRACE
                proved_linear(only(mem)) || (!weak && (degree1_loops >= _DEGREE1_LOOPS || last_loop())) || continue
            elseif err > _EXACT_TRACE && (stagnant < _DEGREE1_LOOPS || length(pool_L.points) > D)
                continue   # a loop that reached a new point shows that the trace is misleading
            elseif any(j -> uncert_members[j], mem)
                parts = _split_trace_group!(Vector{Int}[], mem, primary, second_trace, trace_tol)
                if length(parts) > 1 && !_certified_across(merge_loops, parts)
                    _split_orbit!(parent, parts)
                    append!(queue, parts)
                    continue
                end
            end
            for j in mem
                is_ver[j] = true
            end
        end
        return nothing
    end

    # Use the same linear interpolation of slice coefficients as the trace
    # translations and certified merge verifier so forward loops and certified
    # subsystem replay follow the exact same homotopy (`same_homotopy = true`).
    # Keep geodesics for uncertified overdetermined loop tracking.
    H_loop_tmpl = verify_merges === :certified ? nothing :
        _slice_loop_template(fam, F_orig, F_slice, p0, rng)
    opts_loop = regular_tracking_options(_partition_options())
    loop_workers = _make_monodromy_workers(
        F_slice, p0, opts_loop, opts_loop, false,
        eff_workers, nothing, false; H_template = H_loop_tmpl, seed = UInt64(seed)
    )
    # A point near the edge of a projective chart can have arbitrarily
    # large coordinates. Use the base slice offset as in the trace test.
    b_scale = projective ? b_norm : max(b_norm, maximum(LinearAlgebra.norm, W0))

    # Lazily constructed certified verifier for spanning-tree merge edges ("certify the glue").
    cert_built = Ref(false)
    cert_cache = Ref{Any}(nothing)
    function get_certifier()
        if !cert_built[]
            cert_built[] = true
            cert_cache[] = _build_merge_certifier(
                _certifiable_slice_system(fam, F_orig, F_slice, W0),
                W0, p0, eff_workers;
                method = size(F_slice, 1) == n ? :certified_paths : :certified_subsystem
            )
        end
        cert_cache[]
    end
    mutable_stats = Dict{Symbol, Int}(
        :certified_merge_paths => 0, :unverified_merges => 0, :rejected_jumps => 0
    )
    anchor_pa = Ref{Union{Nothing, Vector{ComplexF64}}}(nothing)
    extra_ref = Ref{Union{Nothing, NamedTuple}}(nothing)

    # A component can consist of several orbits that no loop has connected yet. Find the
    # smallest unions of orbits with vanishing trace. They are recorded in `trace_unions`.
    trace_unions = NamedTuple[]
    function join_orbits_by_trace!()
        before = length(trace_unions)
        for u in _combine_trace_orbits!(
                parent, is_ver, comp_err, uncert_members,
                primary, second_trace, third_trace, trace_tol
            )
            mutable_stats[:unverified_merges] += length(u.orbits) - 1
            push!(trace_unions, u)
        end
        return length(trace_unions) > before
    end

    samples = primary.tracked_paths
    log, loops, stagnant, tracked_paths, previous = _resume_partition(
        checkpoints, trace_id, parent, rng, loop_workers, pool_L;
        anchor, samples, extra = extra_ref
    )
    if !isnothing(extra_ref[])
        ex = extra_ref[]
        append!(merge_loops, ex.merge_loops)
        copyto!(uncert_members, ex.uncert_members)
        mutable_stats[:certified_merge_paths] = ex.certified_merge_paths
        mutable_stats[:unverified_merges] = ex.unverified_merges
        mutable_stats[:rejected_jumps] = ex.rejected_jumps
        anchor_pa[] = ex.anchor_pa
        merge!(links, ex.links)
        degree1_loops = ex.degree1_loops
        idle = ex.idle
        append!(trace_unions, ex.trace_unions)
        copyto!(is_ver, ex.is_ver)
        merge!(comp_err, ex.comp_err)
        redraws = ex.redraws
        if redraws > 0
            primary = new_primary()
            small .= [_partition_trace_error(primary, (j,)) < trace_tol for j in 1:D]
        end
    end
    orientation_paths() = (isnothing(other[]) ? previous : other[].tracked_paths) +
        (isnothing(third[]) ? 0 : third[].tracked_paths)
    check_trace_groups!()
    # Like v2, complete the witness set before looking for its components.
    whole = _partition_trace_error(primary, eachindex(W0))
    incomplete = stop === :incomplete && loops == 0 && !all(is_ver) && whole >= trace_tol
    failed_loops = 0
    loops > 0 && Progress.loop(parent, is_ver, loops, tracked_paths + orientation_paths(); resumed = true)
    while !incomplete && !all(is_ver) && idle < max_loops_no_progress &&
            loops < max_loops && failed_loops < _STALLED_LOOPS
        if stagnant >= _STALLED_LOOPS
            # A trace can be wrong, or a link that is not certified. Start from proved links.
            tracked_paths += orientation_paths()
            previous = 0
            other[] = third[] = nothing
            redraws += 1
            primary = new_primary()
            tracked_paths += primary.tracked_paths
            small .= [_partition_trace_error(primary, (j,)) < trace_tol for j in 1:D]
            _certified_orbits!(parent, merge_loops, is_ver)
            for j in 1:D
                is_ver[j] || (uncert_members[j] = false)
            end
            stagnant = 0
            Progress.emit(:retry; action = :new_slice, limit = max_loops - loops)
            check_trace_groups!()
            all(is_ver) && break
        end
        active = Int[j for j in 1:D if !is_ver[j]]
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
            res_leg = Vector{Union{Nothing, Vector{ComplexF64}}}(nothing, n_cur)
            nw_leg = min(length(loop_workers), nchunks)
            each_chunk(view(loop_workers, 1:nw_leg), nchunks) do wk, ch
                lo = (ch - 1) * BATCH_CHUNK + 1
                hi = min(n_cur, ch * BATCH_CHUNK)
                m_ch = _worker_track_chunk!(wk, cur_pts[lo:hi], p_src, p_dst, false)
                for k in 1:m_ch
                    r = wk.sink.results[k]
                    is_success(r) && (res_leg[lo + k - 1] = copy(r.x))
                end
            end
            next_idx = Int[]
            next_pts = Vector{ComplexF64}[]
            for k in 1:n_cur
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
        new_links = 0
        npoints = length(pool_L.points)
        if reflect
            valid = _reflected_permutation!(hits, cur_pts, pool_L, cc, cand_buf)
            if valid
                sq_perm = hits[hits]
                new_links += _count_small_links!(links, sq_perm, small, is_ver)
                sq_wp = Vector{ComplexF64}[p0, pa, conj.(p0), conj.(pa), p0]
                same_hom = isnothing(H_loop_tmpl)
                merged |= _verify_and_apply_merges!(
                    parent, is_ver, sq_perm, sq_wp, sq_perm,
                    W0, pool_L, loop_workers, get_certifier, merge_loops, uncert_members,
                    mutable_stats, eff_workers; links, small, verify_merges, same_homotopy = same_hom
                )
                if isempty(anchor)
                    append!(anchor, hits)
                    anchor_pa[] = copy(pa)
                else
                    comp_perm = anchor[hits]
                    new_links += _count_small_links!(links, comp_perm, small, is_ver)
                    apa = anchor_pa[]
                    comp_wp = isnothing(apa) ? Vector{ComplexF64}[] :
                        Vector{ComplexF64}[p0, pa, conj.(p0), conj.(apa), p0]
                    merged |= _verify_and_apply_merges!(
                        parent, is_ver, comp_perm, comp_wp, comp_perm,
                        W0, pool_L, loop_workers, get_certifier, merge_loops, uncert_members,
                        mutable_stats, eff_workers; links, small, verify_merges = isempty(comp_wp) ? :none : verify_merges,
                        same_homotopy = same_hom
                    )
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
                j_hit = _fast_match_orbit(pool_L, x_end, 1.0e-10)
                if j_hit == 0
                    prep = _prepare_candidate(
                        pool_L.mode, pool_L.cert_level,
                        pool_L.auto_escalate_arb, pool_L.real_system, pool_L.scale,
                        pool_L.scale_init, cc, dc, x_end, nothing, base_params; pre_refined = true
                    )
                    if prep.ok
                        verdict, oid, _ = _commit_candidate!(pool_L, prep, 0, cc, cand_buf)
                        verdict === :duplicate && (j_hit = oid)
                    end
                end
                1 <= j_hit <= D && (hits[j_src] = j_hit)
            end
            full_perm = [is_ver[i] ? i : hits[i] for i in 1:D]
            new_links += _count_small_links!(links, hits, small, is_ver)
            tri_wp = Vector{ComplexF64}[p0, pa, pb, p0]
            merged = _verify_and_apply_merges!(
                parent, is_ver, hits, tri_wp, full_perm,
                W0, pool_L, loop_workers, get_certifier, merge_loops, uncert_members,
                mutable_stats, eff_workers; links, small, verify_merges, same_homotopy = isnothing(H_loop_tmpl)
            )
        end
        found_points = length(pool_L.points) > npoints
        # Add the new points before the search goes on. Traces of symmetric points can cancel on
        # all parallel slices, so also check the second orientation.
        incomplete = stop !== :never && found_points && !(
            whole <= _EXACT_TRACE &&
                _partition_trace_error(second_trace(), eachindex(W0)) <= _EXACT_TRACE
        )
        failed_loops = isempty(cur_pts) ? failed_loops + 1 : 0
        stagnant = merged || new_links > 0 || found_points ? 0 : stagnant + 1
        (new_links > 0 || found_points) && (degree1_loops = 0)
        all(g -> length(g) == 1, open_groups()) && (degree1_loops += 1)
        ndecided = count(is_ver)
        check_trace_groups!()
        combinatorial_trace && !all(is_ver) &&
            (verify_merges !== :certified || stagnant >= min(_STALLED_LOOPS, max_loops_no_progress)) &&
            join_orbits_by_trace!()
        # The remaining points get the full number of loops again.
        count(is_ver) > ndecided && (stagnant = 0)
        idle = stagnant == 0 ? 0 : idle + 1
        Progress.loop(parent, is_ver, loops, tracked_paths + orientation_paths())
        saved_extra = (;
            merge_loops = copy(merge_loops), uncert_members = copy(uncert_members),
            certified_merge_paths = mutable_stats[:certified_merge_paths],
            unverified_merges = mutable_stats[:unverified_merges],
            rejected_jumps = mutable_stats[:rejected_jumps],
            anchor_pa = isnothing(anchor_pa[]) ? nothing : copy(anchor_pa[]),
            links = copy(links), degree1_loops, trace_unions = copy(trace_unions),
            is_ver = copy(is_ver), comp_err = copy(comp_err), redraws, idle,
        )
        _save_partition!(
            log, parent, rng, loops, stagnant, tracked_paths, loop_workers, pool_L;
            anchor, samples, orientation_paths = orientation_paths(), extra = saved_extra
        )
    end
    # Collect final sorted components
    final_groups = Dict{Int, Vector{Int}}()
    for j in 1:D
        push!(get!(final_groups, uf_find(parent, j), Int[]), j)
    end
    comps = Vector{Int}[sort(mem) for mem in values(final_groups)]
    sort!(comps; by = first)
    ver_flags = Bool[is_ver[g[1]] for g in comps]
    # The traces that decided a component can be older than the current ones.
    errs = Float64[comp_err[uf_find(parent, first(g))] for g in comps]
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
        append!(discoveries, @view pool_L.points[(D + 1):end])
    end
    (;
        components = comps, verified = ver_flags, trace_errors = errs, incomplete,
        whole_trace_error, tracked_paths, loops,
        merge_loops, trace_unions,
        merges_certified = (mutable_stats[:unverified_merges] == 0),
        certified_merge_paths = mutable_stats[:certified_merge_paths],
        rejected_jumps = mutable_stats[:rejected_jumps],
    )
end

# Certified-tracking variant of `monodromy_decompose!`:
# - Uses asymmetric complex parallel-slice steps `{0, δ₁, δ₂}` tracked with `certify_paths`.
# - Uses certified polydisk loop tracking (`CertifiedPathTracking.certify_paths_compiled`) for orbit merging.
# - Reports honest per-component `trace_statuses` (`:certified_incomplete` when `0 ∉ □Δ_slope`,
#   `:heuristic_complete` when `0 ∈ □Δ_slope` with upper bound `< trace_tol`, `:inconclusive`
#   otherwise; never overclaims `:certified_complete` from trace test alone).
Base.@nospecializeinfer function _monodromy_decompose_certified!(
        @nospecialize(F_in),
        @nospecialize(witness_points::AbstractVector{<:AbstractVector{<:Number}}),
        L0::LinearSubspace;
        trace_tol::Real = 1.0e-6,
        max_loops_no_progress::Int = 15,
        workers::Int = Threads.nthreads(:default),
        @nospecialize(checkpoints::Union{Nothing, Checkpoints.Destination} = nothing),
        checkpoint_revision::Int = 1,
        seed::Integer = rand(Random.RandomDevice(), UInt64),
    )
    _monodromy_decompose_certified_impl!(
        _to_monodromy_system(F_in), witness_points, L0,
        Float64(trace_tol), max_loops_no_progress, workers, checkpoints, checkpoint_revision,
        UInt64(seed)
    )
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
    ambient_dim(L0) == n || throw(
        DimensionMismatch(
            "LinearSubspace ambient dimension $(ambient_dim(L0)) != system variables $n"
        )
    )
    rng = Random.Xoshiro(seed)
    F_slice = HCCore.build_slice_system(F_orig, c, rng)
    p0 = HCCore.subspace_to_params(L0)
    b_indices = (c * n + 1):(c * (n + 1))
    eff_workers = max(1, min(workers, Threads.nthreads(:default)))

    prob = CertifiedPathTracking.prepare_certified_problem(F_slice; projective = false)
    W0 = Vector{Vector{ComplexF64}}(undef, D)
    for j in 1:D
        W0[j] = Vector{ComplexF64}(witness_points[j])
    end
    p0_ex = Any[CertifiedPathTracking.to_exact_complex_rat(z) for z in p0]
    ok_base, base_code, base_boxes = CertifiedPathTracking.certify_disjoint_base_fiber(
        prob, W0, p0_ex; workers = eff_workers
    )
    ok_base || throw(
        ArgumentError(
            "witness_points failed certified pairwise-disjoint base proof (:$base_code)"
        )
    )
    for j in 1:D
        W0[j] = copy(base_boxes[j].center)
        if witness_points[j] isa Vector{ComplexF64}
            copyto!(witness_points[j], W0[j])
        end
    end

    b_norm = max(1.0, LinearAlgebra.norm(L0.b))
    δ1 = CertifiedPathTracking.to_exact_complex_rat(0.13 + 0.17im)
    δ2 = CertifiedPathTracking.to_exact_complex_rat(-0.19 + 0.11im)
    p1, p2 = CertifiedPathTracking.certified_trace_parameters(p0_ex, b_indices, b_norm, δ1, δ2, rng)
    (res1, res2), trace_id = _trace_samples(
        checkpoints, F_orig, W0, (p0_ex, p1, p2),
        (:certified, :two_orientations), seed, eff_workers, trace_tol, checkpoint_revision
    ) do
        CertifiedPathTracking.certified_trace_moves(prob, W0, base_boxes, p0_ex, p1, p2, eff_workers)
    end
    primary = CertifiedPathTracking.certified_partition_traces(base_boxes, res1, res2)
    other = Ref{Union{Nothing, CertifiedPathTracking.CertifiedPartitionTraces}}(nothing)
    function second_trace()
        if isnothing(other[])
            other[] = Checkpoints.geometry_stage(
                checkpoints, :partition_orientation, trace_id,
                t -> t isa CertifiedPathTracking.CertifiedPartitionTraces && length(t.valid) == D &&
                    length(t.base) == length(t.first) == length(t.second) == D &&
                    D <= t.tracked_paths <= 3D; revision = checkpoint_revision
            ) do
                CertifiedPathTracking.certified_tilted_traces(
                    prob, W0, base_boxes, p0_ex, b_indices,
                    b_norm, δ1, δ2, seed, eff_workers
                )
            end
        end
        other[]::CertifiedPathTracking.CertifiedPartitionTraces
    end

    parent = collect(1:D)
    is_ver = falses(D)
    comp_err = Dict{Int, Float64}()
    comp_status = Dict{Int, Symbol}()
    linear_proved = Dict{Int, Bool}()
    degree1_loops = 0

    function check_certified_groups!()
        groups = Dict{Int, Vector{Int}}()
        for j in 1:D
            push!(get!(groups, uf_find(parent, j), Int[]), j)
        end
        for (root, mem) in groups
            # A loop can join an active orbit to one that previously passed.
            # The old trace verdict does not apply to their union.
            all(j -> is_ver[j], mem) && continue
            status, err = CertifiedPathTracking.certified_trace_verdict(primary, mem, δ1, δ2, trace_tol)
            if status === :heuristic_complete && (length(mem) < D || check_whole)
                status, err2 = CertifiedPathTracking.certified_trace_verdict(second_trace(), mem, δ1, δ2, trace_tol)
                err = status === :heuristic_complete ? max(err, err2) : err2
            end
            # See `check_trace_groups!` in `_family_decompose_impl!`.
            if length(mem) == 1 && status === :heuristic_complete &&
                    degree1_loops < _DEGREE1_LOOPS
                proved = get!(linear_proved, root) do
                    _is_linear_component(F_orig, F_slice, p0, W0[root], c; seed)
                end
                proved || (status = :inconclusive)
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
    loops > 0 && Progress.loop(parent, is_ver, loops, tracked_paths + orientation_paths(); resumed = true)
    while !all(is_ver) && stagnant < max_loops_no_progress
        active = Int[j for j in 1:D if !is_ver[j]]
        isempty(active) && break
        loops += 1
        sc = stagnant == 0 ? b_scale : b_scale * _STAGNANT_SCALES[mod1(stagnant, length(_STAGNANT_SCALES))]
        pa = HCCore.subspace_to_params(HCCore.sample_scaled_subspace(n, c, sc, rng))
        pb = HCCore.subspace_to_params(HCCore.sample_scaled_subspace(n, c, sc, rng))
        loop_segs = CertifiedPathTracking.ExactSegment[
            CertifiedPathTracking.make_exact_segment(p0_ex, pa),
            CertifiedPathTracking.make_exact_segment(pa, pb),
            CertifiedPathTracking.make_exact_segment(pb, p0_ex),
        ]
        act_pts = Vector{ComplexF64}[W0[j] for j in active]
        act_boxes = CertifiedBox[base_boxes[j] for j in active]
        lres = CertifiedPathTracking.certify_paths_compiled(
            prob, act_pts, loop_segs;
            workers = eff_workers, start_boxes = act_boxes
        )
        tracked_paths += 3 * length(active)
        merged = false
        for (k_i, j_src) in enumerate(active)
            lres[k_i].certified || continue
            j_hit = CertifiedPathTracking.match_end_box_to_base(ws_match, lres[k_i].end_box, base_boxes, p0_ex, 1024)
            if 1 <= j_hit <= D && uf_find(parent, j_src) != uf_find(parent, j_hit)
                uf_union!(parent, j_src, j_hit)
                merged = true
            end
        end
        stagnant = merged ? 0 : stagnant + 1
        merged && (degree1_loops = 0)
        allunique(uf_find(parent, j) for j in 1:D if !is_ver[j]) && (degree1_loops += 1)
        check_certified_groups!()
        Progress.loop(parent, is_ver, loops, tracked_paths + orientation_paths())
        _save_partition!(
            log, parent, rng, loops, stagnant, tracked_paths;
            orientation_paths = orientation_paths()
        )
    end

    final_groups = Dict{Int, Vector{Int}}()
    for j in 1:D
        push!(get!(final_groups, uf_find(parent, j), Int[]), j)
    end
    comps = sort!([sort!(v) for v in values(final_groups)]; by = first)
    ver_flags = Bool[is_ver[g[1]] for g in comps]
    errs = Float64[get(comp_err, uf_find(parent, g[1]), NaN) for g in comps]
    statuses = Symbol[get(comp_status, uf_find(parent, g[1]), :inconclusive) for g in comps]
    tracked_paths += orientation_paths()
    (;
        components = comps, verified = ver_flags, trace_errors = errs,
        trace_statuses = statuses, tracked_paths, loops,
    )
end
