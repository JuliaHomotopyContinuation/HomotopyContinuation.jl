export deflate_lvz

"""
    deflate_lvz(F, L, point; options...)

Deflates the singular solution `point` of `F` on the linear subspace `L` with the method of Leykin, Verschelde and Zhao. For this, new variables for a vector in the kernel of the Jacobian matrix
are added. Returns an [`LVZDeflation`](@ref).

Here, only kernel vectors that are parallel to `L` are considered. Therefore, the deflated system can also be used for linear subspaces parallel to `L`, for instance in a trace test.

### Options

* `max_depth = 4`: the maximal number of deflation steps.
* `rtol = 1e-9`: the relative tolerance for the numerical rank.
* `seed = 0`: the random seed.
* `threading = true`: enable multi-threading.
"""
function deflate_lvz(
        F, L::LinearSubspace, point::AbstractVector;
        max_depth::Int = 4, rtol::Real = 1.0e-9, seed::Integer = 0,
        threading::Bool = true, workers::Int = default_workers(threading)
    )
    sys = _geometry_system(F)
    orig_vars = variables(sys)
    n_orig = length(orig_vars)
    length(point) == n_orig || throw(DimensionMismatch("invalid point dimension"))
    ambient_dim(L) == n_orig || throw(DimensionMismatch("incompatible slice ambient dimension"))
    d = codim(L)
    cur_sys = System(ModelKit.inline_defs(sys), orig_vars)
    cur_L = L
    cur_x = _Point(point)
    _on_system(HCCore.sliced_system(cur_sys, cur_L), cur_x; tol = max(Float64(rtol), 1.0e-8)) ||
        throw(ArgumentError("point is off the sliced equations"))

    rng = Random.Xoshiro(UInt64(seed))
    ranks = Int[]
    for depth in 0:max_depth
        cur_vars = variables(cur_sys)
        m_cur, n_cur = size(cur_sys)
        S_sliced = HCCore.sliced_system(cur_sys, cur_L)
        F_cur_int = InterpretedSystem(cur_sys)
        J_cur_val = Matrix{ComplexF64}(undef, m_cur, n_cur)
        ModelKit.jacobian!(J_cur_val, F_cur_int, cur_x)
        J_sliced = d == 0 ? J_cur_val : vcat(J_cur_val, Matrix{ComplexF64}(cur_L.A))
        jscale = max(1.0, LinearAlgebra.norm(J_sliced))
        rk_full = LA.numerical_rank(J_sliced; atol = Float64(rtol) * jscale)
        push!(ranks, rk_full)
        if rk_full == n_cur
            # Polish in DD on the full lifted sliced system, then certify!
            spec = Certification.row_scale_spec(S_sliced)
            ref = _refine_dd_system(spec.interp, [cur_x]; workers)
            x_pol = ref.converged[1] ? ComplexF64.(ref.points[1]) : cur_x
            cert = nothing
            square_sys = nothing
            if size(S_sliced, 1) == n_cur
                C = certify(S_sliced, [x_pol]; workers)
                c = only(certificates(C))
                is_certified(c) && (cert = c; x_pol = copy(c.solution))
            else
                # Overdetermined lifted system: try direct certify first, else square + DD QR confirmation.
                C = try
                    certify(S_sliced, [x_pol]; workers)
                catch
                    nothing
                end
                if !isnothing(C) && is_certified(only(certificates(C)))
                    cert = only(certificates(C))
                    x_pol = copy(cert.solution)
                else
                    sq_rows = _square_rows(cur_sys, n_cur - d, Random.Xoshiro(xor(UInt64(seed), UInt64(depth) + 0x9e3779b9)))
                    square_sys = HCCore.sliced_system(System(sq_rows, cur_vars), cur_L)
                    C_sq = certify(square_sys, [x_pol]; workers)
                    c_sq = only(certificates(C_sq))
                    od = _confirm_overdetermined_roots(
                        cur_sys, cur_L, [x_pol];
                        seed = xor(UInt64(seed), UInt64(depth)), workers
                    )
                    if is_certified(c_sq) && only(od.verdicts) !== :excess_dd
                        cert = c_sq
                        x_pol = copy(c_sq.solution)
                    end
                end
            end
            if !isnothing(cert)
                return LVZDeflation(
                    (;
                        system = cur_sys, slice = cur_L, point = x_pol,
                        ambient_point = x_pol[1:n_orig], cert, square = square_sys,
                        depth, ambient_dim = n_orig, lifted_dim = n_cur, ranks,
                        regular = true, parallel_invariant = true,
                    )
                )
            end
        end
        depth == max_depth && break

        # Restrict Jacobian strictly to ker(cur_L.A) so deflation stays invariant under parallel shifts.
        k_cur = n_cur - d
        k_cur > 0 || break
        K = d == 0 ? Matrix{ComplexF64}(LinearAlgebra.I, n_cur, n_cur) :
            LA.nullspace(Matrix{ComplexF64}(cur_L.A); rtol = 1.0e-12)
        size(K, 2) == k_cur || break
        J_cur_expr = ModelKit.jacobian(cur_sys)
        J_K = J_cur_val * K
        r_K = LA.numerical_rank(J_K; atol = Float64(rtol) * max(1.0, LinearAlgebra.norm(J_K)))
        r_K < k_cur || break
        q_dim = r_K + 1 # generic B of size k_cur × (r_K + 1) yields a 1D kernel!

        # Structured sparse B = P * [I_{q_dim}; R] chosen via column-pivoted QR of J_K:
        # preserves generic transversality while drastically reducing symbolic fill-in in `K * B`.
        B = zeros(ComplexF64, k_cur, q_dim)
        perm = LinearAlgebra.qr(J_K, LinearAlgebra.ColumnNorm()).p
        @inbounds for j in 1:q_dim
            B[perm[j], j] = one(ComplexF64)
        end
        if q_dim < k_cur
            @inbounds for j in 1:q_dim, i in (q_dim + 1):k_cur
                B[perm[i], j] = randn(rng, ComplexF64)
            end
        end
        M_B = J_K * B
        if r_K > 0
            rk_B = LA.numerical_rank(M_B; atol = Float64(rtol) * max(1.0, LinearAlgebra.norm(M_B)))
            if rk_B != r_K
                B = randn(rng, ComplexF64, k_cur, q_dim)
                M_B = J_K * B
            end
        end
        F_svd = LA.svd(M_B; full = size(M_B, 1) < size(M_B, 2))
        ξ0 = Vector{ComplexF64}(F_svd.V[:, end])
        h_vec = randn(rng, ComplexF64, q_dim)
        h_vec ./= LinearAlgebra.norm(h_vec)
        denom = sum(h_vec[j] * ξ0[j] for j in 1:q_dim)
        if abs(denom) < 1.0e-8
            h_vec = conj.(ξ0) ./ LinearAlgebra.norm(ξ0)
            denom = sum(h_vec[j] * ξ0[j] for j in 1:q_dim)
        end
        ξ0 ./= denom

        ξ_vars = [_aux(Symbol(:_lvz_, depth + 1, :_, j), cur_vars) for j in 1:q_dim]
        KB = d == 0 ? B : K * B # n_cur × q_dim
        v_expr = Vector{Expression}(undef, n_cur)
        for i in 1:n_cur
            acc = Expression(0)
            has_term = false
            for j in 1:q_dim
                c = KB[i, j]
                iszero(c) && continue
                term = isone(c) ? Expression(ξ_vars[j]) : c * ξ_vars[j]
                acc = has_term ? acc + term : term
                has_term = true
            end
            v_expr[i] = acc
        end
        # Compress derivative block linearly when m_cur > k_cur to prevent exponential row blowup
        # while preserving the exact kernel at cur_x (since rank(R * J_K) == rank(J_K) == r_K).
        Jv_all = Vector{Expression}(undef, m_cur)
        for i in 1:m_cur
            acc = Expression(0)
            has_term = false
            for j in 1:n_cur
                jij = J_cur_expr[i, j]
                (iszero(jij) || iszero(v_expr[j])) && continue
                term = jij * v_expr[j]
                acc = has_term ? acc + term : term
                has_term = true
            end
            Jv_all[i] = acc
        end
        Jv_rows = if m_cur <= k_cur
            Jv_all
        else
            R_mix = randn(rng, ComplexF64, k_cur, m_cur)
            Expression[sum(R_mix[i, l] * Jv_all[l] for l in 1:m_cur) for i in 1:k_cur]
        end
        norm_row = sum(h_vec[j] * ξ_vars[j] for j in 1:q_dim) - 1
        next_vars = [cur_vars; ξ_vars]
        cur_sys = System([ModelKit.inline_defs(cur_sys); Jv_rows; norm_row], next_vars)
        cur_L = d == 0 ? LinearSubspace(zeros(ComplexF64, 0, length(next_vars)), ComplexF64[]) :
            LinearSubspace([cur_L.A zeros(ComplexF64, d, q_dim)], cur_L.b)
        cur_x = [cur_x; ξ0]
    end
    return LVZDeflation(
        (;
            system = cur_sys, slice = cur_L, point = cur_x,
            ambient_point = cur_x[1:n_orig], cert = nothing, square = nothing, depth = max_depth,
            ambient_dim = n_orig, lifted_dim = length(cur_x), ranks, regular = false,
            parallel_invariant = true,
        )
    )
end

"""
    LVZDeflation

The result of [`deflate_lvz`](@ref). The fields are `system` and `slice` (the deflated system and the
linear subspace), `point` (the solution of the deflated system), `ambient_point` (its original coordinates), `cert` (the certificate of the
point, or `nothing`), `square`, `depth`, `ambient_dim`, `lifted_dim`, `ranks`,
`regular` and `parallel_invariant`.
"""
@named_result LVZDeflation
export LVZDeflation

Base.show(io::IO, D::LVZDeflation) = print(
    io, "LVZDeflation(depth ", D.depth, ", ",
    D.regular ? "regular" : "not regular", ")"
)

function Base.show(io::IO, ::MIME"text/plain", D::LVZDeflation)
    return Printing.block(io) do io
        println(io, "LVZ deflation of ", Printing.point_string(D.ambient_point), ":")
        println(io, " • depth → ", D.depth)
        println(io, " • Jacobian ranks → ", join(D.ranks, ", "))
        println(io, " • variables → ", D.ambient_dim, " → ", D.lifted_dim)
        line = " • regular → " * string(D.regular)
        D.regular ? println(io, line) : Printing.warnln(io, line)
        print(io, " • certified → ", !isnothing(D.cert) && is_certified(D.cert))
    end
end

# Endgame clusters belong to the randomized square slice. Establish isolation
# on the unrandomized slice BEFORE adding equations. Deflation alone can turn
# a point on a higher-dimensional component into a spurious isolated root.
function _local_multiplicity_info(full, x, multiplicity; precision::Symbol = :dd)
    multiplicity >= 2 || return (; multiplicity = nothing, isolated = nothing)
    _on_system(full, x; tol = 1.0e-10) || return (; multiplicity = nothing, isolated = nothing)
    max_entries = 500_000
    max_order = 0
    for d in 1:min(5, multiplicity)
        rows, cols = _jet_shape(size(full)..., d)
        max(rows, cols) * cols <= max_entries || break
        max_order = d
    end
    max_order >= 2 || return (; multiplicity = nothing, isolated = nothing)
    # Use Bertini-style early cutout with `mult_bound = multiplicity`:
    # immediately proves non-isolation if cumulative Hilbert sum exceeds `multiplicity`.
    res = local_algebra(full, x; max_order, max_entries, mult_bound = multiplicity, precision)
    return (; multiplicity = res.multiplicity, isolated = res.isolated)
end

_local_multiplicity(full, x, multiplicity; precision::Symbol = :dd) =
    _local_multiplicity_info(full, x, multiplicity; precision).multiplicity

# Test a coordinate stratum first. A shared zero coordinate is common in
# lattice systems. It often avoids thousands of high-order Jacobian minors.
# The proposed support must have the requested rank BEFORE the affine cuts.
function _regularize_cluster(sys, support, L, x)
    vars = variables(sys)
    zeros_at_x = findall(z -> abs(z) <= 1.0e-12, x)
    if 0 < length(zeros_at_x) <= dim(L)
        rows = [expressions(support); vars[zeros_at_x]]
        restricted = reduced_support(System(rows, vars))
        if _on_system(restricted, x; tol = 1.0e-10) &&
                size(tangent_space(restricted, x), 2) == codim(L)
            return restricted, :coordinate_stratum
        end
    end
    # Keep automatic deflation bounded. The explicit deflate_witness API
    # allows the caller to choose a larger cost limit.
    # A small number of large determinants can still be expensive to expand.
    dim(L) <= 6 || return nothing, :inconclusive
    try
        result = deflate_witness(support, L, [x]; max_minors = 128)
        return result.witnesses.support, :jacobian_minors
    catch err
        err isa ArgumentError || rethrow()
        return nothing, :inconclusive
    end
end

# At some multiple roots the reduced component fixes coordinates or
# disjoint products of coordinates. Use the approximate point to suggest
# integer values only. Accept the restriction only when exact substitution
# annihilates every original polynomial. Each nonzero product ensures that
# the divisor used for substitution cannot vanish on this stratum.
function _product_stratum(sys, L, x)
    n = length(x)
    n <= 16 && dim(L) <= 6 || return nothing
    vars = variables(sys)
    rows = Expression[]
    substitutions = Dict{Variable, Expression}()
    used = falses(n)
    for i in 1:n, j in i:n
        (used[i] || used[j]) && continue
        z = i == j ? x[i] : x[i] * x[j]
        isfinite(z) && abs(z) < 2.0^30 || continue
        a = round(Int, real(z))
        abs(z - a) <= 1.0e-10 && (i == j || a != 0) || continue
        if i == j
            push!(rows, vars[i] - a)
            substitutions[vars[i]] = Expression(a)
        else
            push!(rows, vars[i] * vars[j] - a)
            substitutions[vars[i]] = Expression(a) / vars[j]
        end
        used[i] = used[j] = true
    end
    length(rows) == dim(L) || return nothing
    ModelKit.estimate_expanded_terms(sys, 10_000) <= 10_000 || return nothing
    for f in ModelKit.inline_defs(ModelKit.exact_system(sys))
        g, _ = ModelKit.get_num_den(ModelKit.subs(f, substitutions))
        all(iszero, last(exponents_coefficients(g, vars))) || return nothing
    end
    return System(rows, vars)
end

function _recover_cluster(sys, support, L, full, c)
    c.consistent && c.isolated !== false || return nothing
    mult = _local_multiplicity(full, c.point, c.multiplicity)
    mult == c.multiplicity == length(c.members) || return nothing
    tracking, action = _regularize_cluster(sys, support, L, c.point)
    if !isnothing(tracking)
        sliced = HCCore.sliced_system(tracking, L)
        cert = only(certificates(certify(sliced, [c.point])))
    end
    if isnothing(tracking) || !is_certified(cert)
        tracking = _product_stratum(sys, L, c.point)
        isnothing(tracking) && return nothing
        action = :product_stratum
        sliced = HCCore.sliced_system(tracking, L)
        cert = only(certificates(certify(sliced, [c.point])))
        is_certified(cert) || return nothing
    end
    point = cert.solution
    LinearAlgebra.norm(point - c.point, Inf) <= 1.0e-8 * max(1, LinearAlgebra.norm(point, Inf)) ||
        return nothing
    _on_system(sliced, point) || return nothing
    _on_system(full, point; tol = 1.0e-10) && _on_system(sys, point; tol = 1.0e-10) || return nothing
    return (; point, cert, mult, tracking, action)
end

# A retry must preserve isolated multiple witnesses too. Compare certified
# classes on the same regularization, even when the path indices change.
function _retains_clusters(W, first, second)
    isempty(first.result.clusters) && return true
    full = HCCore.sliced_system(W.support, W.slice)
    for c in first.result.clusters
        witness = _recover_cluster(W.system, W.support, W.slice, full, c)
        isnothing(witness) && continue
        retained = any(second.result.clusters) do other
            other.multiplicity == witness.mult || return false
            LinearAlgebra.norm(other.point - witness.point, Inf) <=
                1.0e-8 * max(1, LinearAlgebra.norm(witness.point, Inf)) || return false
            new = _recover_cluster(W.system, W.support, W.slice, full, other)
            isnothing(new) && return false
            C = certify(HCCore.sliced_system(witness.tracking, W.slice), [witness.point, new.point])
            C.classes[1] != 0 && C.classes[1] == C.classes[2]
        end
        retained || return false
    end
    return true
end

# At an intersection a move through x can be singular. Test the restriction
# to a line through a known regular witness. At degree m, m+1 equally spaced
# samples determine every coefficient of that restriction (a numerical test).
function _line_member(W, x)
    n = maximum(degrees(W.support)) + 1
    n <= 32 || return false
    return any(W.points) do p
        v = x - p
        s = max(1.0, LinearAlgebra.norm(p, Inf))
        distance = LinearAlgebra.norm(v, Inf)
        isfinite(distance) && distance > 1.0e-6 * s || return false
        # A tiny chord near a tangent can make every residual small.
        # Sample at the scale of the known witness, independently of x.
        v .*= s / distance
        all(j -> _on_system(W.support, p + cispi(2 * j / n) * v; tol = 1.0e-11), 0:(n - 1))
    end
end

# Only a positive membership test can remove an endpoint as belonging to
# an earlier dimension. An unsuccessful slice move is not a negative test.
# Start at the candidate and move ONE path to the known slice. The
# reverse move costs degree(W) paths and also works for some special points
# that cannot be certified as starts.
Base.@nospecializeinfer function _returns_to_witness(
        W::WitnessSet, x::Vector{ComplexF64};
        seed::Integer, alternate::Bool = false, workers::Int = 1,
        @nospecialize(checkpoints = nothing), checkpoint_revision::Int = 1
    )
    _returns_to_witness_impl(W, x, UInt64(seed), alternate, workers, checkpoints, checkpoint_revision)
end

Base.@nospecializeinfer @noinline function _returns_to_witness_impl(
        W::WitnessSet,
        x::Vector{ComplexF64}, seed::UInt64, alternate::Bool, workers::Int,
        @nospecialize(checkpoints), checkpoint_revision::Int, tol::Float64 = 1.0e-8,
        @nospecialize(intrinsic = :auto)
    )
    L = rand_subspace(x; codim = dim(W), real = false, rng = Random.Xoshiro(seed))
    square = _witness_square(W.support, L, isnothing(W.square))
    C = certify(isnothing(square) ? HCCore.sliced_system(W.support, L) : square, [x])
    cert = only(certificates(C))
    is_certified(cert) || return false
    LinearAlgebra.norm(cert.solution - x, Inf) <= tol * max(1, LinearAlgebra.norm(x, Inf)) ||
        return false
    tracking = W.support
    alternate && (intrinsic = true)
    if alternate && length(tracking) > dim(W.slice)
        rows = _square_rows(tracking, dim(W.slice), Random.Xoshiro(seed))
        tracking = System(rows, variables(tracking))
        C = certify(HCCore.sliced_system(tracking, L), [cert.solution])
        ncertified(C) == 1 || return false
    end
    start = _witness_with_proof(
        W.system, tracking, L, [cert.solution], C, :supplied, :untested,
        tracking === W.support ? square : nothing
    )
    r = only(
        _transport_records_impl(
            start, W.slice, seed, workers, checkpoints,
            checkpoint_revision, intrinsic
        )
    )
    is_nonsingular(r) && r.reverse === :ok || return false
    p = r.x
    q = argmin(y -> LinearAlgebra.norm(p - y, Inf), W.points)
    LinearAlgebra.norm(p - q, Inf) <= 1.0e-8 * max(1, LinearAlgebra.norm(q, Inf)) || return false
    pair = certify(_witness_equations(W), [p, q])
    pair.classes[1] != 0 && pair.classes[1] == pair.classes[2]
end

# A component intersection or an embedded point can be singular on the
# target slice. Accept it only as membership evidence, never as a new start.
Base.@nospecializeinfer function _forward_member(
        W::WitnessSet, x::Vector{ComplexF64};
        seed::Integer, workers::Int = 1, @nospecialize(checkpoints = nothing),
        checkpoint_revision::Int = 1
    )
    _forward_member_impl(W, x, UInt64(seed), workers, checkpoints, checkpoint_revision)
end

Base.@nospecializeinfer @noinline function _forward_member_impl(
        W::WitnessSet,
        x::Vector{ComplexF64}, seed::UInt64, workers::Int,
        @nospecialize(checkpoints), checkpoint_revision::Int
    )
    L = rand_subspace(x; codim = dim(W), real = false, rng = Random.Xoshiro(seed))
    full = HCCore.sliced_system(W.support, L)
    for square in (false, true)
        V = W
        if square
            length(W.support) > dim(W.slice) || break
            rows = _square_rows(W.support, dim(W.slice), Random.Xoshiro(seed))
            F = System(rows, variables(W.support))
            C = certify(HCCore.sliced_system(F, W.slice), W.points; workers = 1)
            ndistinct_certified(C) == degree(W) && distinctness_proven(C) || break
            V = WitnessSet(W.system, F, W.slice, W.points, C, :supplied, :untested)
        end
        for r in _transport_records_impl(V, L, seed, workers, checkpoints, checkpoint_revision, :auto)
            r.reverse === :ok || continue
            verified = r.kind === :singular && !isnothing(r.endgame) &&
                (
                r.endgame.confirmation in (:singular_verified, :success) ||
                    (
                    r.status === :singular && r.endgame.confirmation === :none &&
                        isfinite(r.endgame.accuracy) && r.endgame.accuracy <= 1.0e-8
                )
            )
            (is_nonsingular(r) || verified) && _on_system(full, r.x; tol = 1.0e-10) || continue
            LinearAlgebra.norm(r.x - x, Inf) <= 1.0e-9 * max(1, LinearAlgebra.norm(x, Inf)) &&
                return true
        end
    end
    false
end

Base.@nospecializeinfer function _higher_witness(
        sets::Vector{WitnessSet}, x::Vector{ComplexF64},
        d::Int, @nospecialize(estimate); seed::Integer, max_forward_degree::Int = 8,
        workers::Int = 1, @nospecialize(checkpoints = nothing), checkpoint_revision::Int = 1
    )
    _higher_witness_impl(
        sets, x, d, estimate, UInt64(seed), max_forward_degree, workers,
        checkpoints, checkpoint_revision
    )
end

Base.@nospecializeinfer @noinline function _higher_witness_impl(
        sets::Vector{WitnessSet},
        x::Vector{ComplexF64}, d::Int, @nospecialize(estimate), seed::UInt64,
        max_forward_degree::Int, workers::Int, @nospecialize(checkpoints), checkpoint_revision::Int
    )
    candidates = [i for (i, W) in enumerate(sets) if dim(W) > d && _on_system(W.support, x)]
    # The local dimension on a randomized slice is only a hint.
    sort!(candidates; by = i -> dim(sets[i]) - d != estimate)
    for i in candidates
        W = sets[i]
        _returns_to_witness_impl(W, x, seed, false, workers, checkpoints, checkpoint_revision) && return (i, :membership)
        _line_member(W, x) && return (i, :line_membership)
        # Intrinsic coordinates avoid relative error in coordinates
        # that vanish on a whole component.
        other = xor(seed, 0x84e7bf51f8c40539)
        _returns_to_witness_impl(W, x, other, true, workers, checkpoints, checkpoint_revision) && return (i, :membership)
        # Bound the cost of the forward fallback per unresolved endpoint.
        if degree(W) <= max_forward_degree &&
                _forward_member_impl(W, x, seed, workers, checkpoints, checkpoint_revision)
            return (i, :membership)
        end
    end
    nothing
end

Base.@nospecializeinfer function _resolve_slice(
        W::WitnessSet, @nospecialize(report),
        higher::Vector{WitnessSet}; seed::Integer, workers::Int,
        @nospecialize(checkpoints), checkpoint_revision::Int
    )
    _resolve_slice_impl(W, report, higher, UInt64(seed), workers, checkpoints, checkpoint_revision)
end

Base.@nospecializeinfer @noinline function _resolve_slice_impl(
        W::WitnessSet,
        @nospecialize(report), higher::Vector{WitnessSet}, seed::UInt64, workers::Int,
        @nospecialize(checkpoints), checkpoint_revision::Int
    )
    sys, support, L = W.system, W.support, W.slice
    full = HCCore.sliced_system(support, L)
    statuses = copy(report.statuses)
    decisions = NamedTuple[]
    groups = NamedTuple[]
    boxes = copy(certificates(_witness_certificates(W)))
    function check_membership(indices, x, estimate)
        hit = _higher_witness_impl(
            higher, x, dim(W), estimate, seed, 8, workers,
            checkpoints, checkpoint_revision
        )
        isnothing(hit) && return
        j, action = hit
        statuses[indices] .= :higher_dimensional
        push!(decisions, (; indices, action, higher = j))
    end
    # Some non-isolated endpoints arrive as uncertified regular records.
    # A positive test can account for them, never promote them to witnesses.
    for i in report.result.unsure
        statuses[i] === :unresolved || continue
        r = report.result.records[i]
        r.reverse in (:failed, :mismatch) && continue
        _on_system(full, r.x; tol = 1.0e-10) || continue
        check_membership([i], r.x, nothing)
    end
    clusters = report.result.clusters
    for (index, c) in enumerate(clusters)
        index % 16 == 0 && Progress.batch(:singular, index - 1, length(clusters))
        c.consistent && all(i -> statuses[i] === :singular, c.members) || continue
        _on_system(full, c.point) || continue
        recovered = _recover_cluster(sys, support, L, full, c)
        if isnothing(recovered)
            check_membership(c.members, c.point, c.dim)
            continue
        end
        (; tracking, point, cert, mult, action) = recovered
        # The certification problems can differ between strata. Equality
        # classes from different problems cannot be compared directly.
        all(other -> disjoint(cert.enclosure, other.enclosure), boxes) || continue
        push!(boxes, cert)
        key = Checkpoints.content_hash(tracking)
        j = findfirst(g -> g.key == key, groups)
        if isnothing(j)
            push!(groups, (; key, tracking, points = _Point[]))
            j = length(groups)
        end
        push!(groups[j].points, point)
        statuses[c.members] .= :deflated
        set_index = j + !isempty(W.points)
        push!(
            decisions, (;
                indices = c.members, action, multiplicity = mult,
                witness_set = length(higher) + set_index, point = length(groups[j].points),
            )
        )
    end
    Progress.emit(
        :resolution; dimension = dim(W), recovered = sum(g -> length(g.points), groups; init = 0),
        higher = count(==(:higher_dimensional), statuses), unresolved = count(!_resolved_path, statuses)
    )
    coverage = all(_resolved_path, statuses) ? :numerical : :partial
    result = WitnessSet[]
    isempty(W.points) || push!(
        result, WitnessSet(
            sys, support, L, W.points, W.certification,
            coverage, W.trace_status, W.square, W.records
        )
    )
    for group in groups
        push!(result, _checked_set(sys, group.tracking, L, group.points; coverage, workers))
    end
    result, merge(report, (; statuses, raw_statuses = report.statuses, decisions, coverage))
end

_resolved_path(s) = s in (:regular, :excess, :at_infinity, :rechecked, :higher_dimensional, :deflated)
