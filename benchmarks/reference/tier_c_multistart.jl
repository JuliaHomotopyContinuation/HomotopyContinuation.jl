# Canonical generator, strict verifier, and reference runner for the Class C
# 3-start benchmark suite (`benchmarks/systems/tier_c/*.toml`, versions v0, v1, v2).
#
# Usage:
#   OPENBLAS_NUM_THREADS=1 julia --startup-file=no -t8 --project=benchmarks/reference \
#       benchmarks/reference/tier_c_multistart.jl [--force] [--verify-only] [name_or_relpath ...]
#
# Produces:
#   benchmarks/cache/tier_c_multistart/<name>.jls   (one 3-start cache file per Tier C system)
#   benchmarks/cache/tier_c_multistart/manifest.tsv (all 3 * N_tier_c versions + invariants)
#   benchmarks/cache/tier_c_multistart/hc_reference.tsv (comparison for the different start solutions)
#
# Every saved system strictly satisfies:
#   1. length(S0_v0) == length(S0_v1) == length(S0_v2) == verified generic_count
#   2. Every s in S0_vk is finite, nonsingular, and satisfies relative residual < 1e-13 at p0_vk
#   3. All length(S0_vk) start solutions are pairwise distinct (min rel dist > 1e-7)
#   4. Approach vectors d_k = p0_vk - p1 satisfy pairwise complex cosine < 0.85 for np >= 2
#      (weighted by coefficient_scales for badly-scaled coefficient families whose 1/sigma
#      spans >1e10, plus 120°-separated phase on the dominant coordinate; distinct circular
#      phase angles in [0, 2pi) with separation >= 1.0 rad when np == 1).

using HomotopyContinuation, LinearAlgebra, Random, Serialization, Statistics, Printf, TOML

include(joinpath(@__DIR__, "..", "harness", "tier_c_multistart.jl"))

const CACHE_DIR = TIER_C_MULTISTART_DIR
const CORE_CACHE_DIR = normpath(joinpath(@__DIR__, "..", "cache"))
const HC_VERSION = string(pkgversion(HomotopyContinuation))

# Optional upstream v0 seed caches (checked if present; otherwise solved fresh)
const V0_SCRATCH_BASE = get(ENV, "HC_V0_SCRATCH_BASE", "")
const V0_SCRATCH_BATCH_DIR = get(ENV, "HC_V0_SCRATCH_BATCH_DIR", "")
const V0_COMPLETED_DIR = get(ENV, "HC_V0_COMPLETED_DIR", "")

# Coefficient families normalized by `coefficient_scales(sys)` (matching benchmarks/reference/reference.jl)
const NORMALIZED_COEFF_FAMILIES = Set(["rc_circuit_badly_scaled_issue414"])

# Rational systems homogeneous of degree 1 in their linear parameters (`F(x; c*p) = c*F(x; p)`):
# build independent start fibers via fast O(1)-norm monodromy from a linear-parameter seed
# and then homogeneously scale `p0_vk = c_k * u_k` to match `||p1||` with cosine < 0.55.
const HOMOGENEOUS_LINEAR_PARAM_SYSTEMS = Set(["dpp_n4_likelihood_ml"])

# Explicit multiscale systems whose target parameters have distinct physical/weighted units
# so isotropic displacement at ||p1|| would overflow nonlinear/concentration terms.
const CUSTOM_PARAM_SCALES = Dict{String, Vector{Float64}}(
    # k1,m,l1,n (2nd-order binding rates) ~ 3e8; 1st-order rates ~ 1; concentrations c1..c3 ~ 5
    "erk_reduced_hopf_10var" => [3.0e8, 1.0, 1.0, 1.0, 3.0e8, 3.0e8, 1.0, 1.0, 1.0, 3.0e8, 5.0, 5.0, 5.0],
    # k1..k6 (homogeneous rate constants) ~ 1e12; conserved totals T1, T2 ~ 15
    "hhk_tropical_multiscale_1e26" => [1.0e12, 1.0e12, 1.0e12, 1.0e12, 1.0e12, 1.0e12, 15.0, 15.0],
    # G, csig, ssig, cdel, sdel ~ O(1); r2 and Pload ~ 3000 (keeps w ~ O(55), cs,ss ~ O(1))
    "db_src_decoupling_w4_mult4" => [1.0, 1.0, 1.0, 1.0, 1.0, 3000.0, 3000.0],
    # al, be, ga, de ~ O(1); s and T ~ 400
    "regular_tetrahedron_mult6" => [1.0, 1.0, 1.0, 1.0, 400.0, 400.0],
    # h ~ O(2), c0..c3 ~ O(10) (avoiding 1e8 weighted blow-up while orthogonal to v0)
    "odo_centralizer_n5_m6_dispersionless" => [2.0, 10.0, 10.0, 10.0, 10.0],
)

function fnv1a64(s::AbstractString)::UInt64
    h = UInt64(0xcbf29ce484222325)
    for b in codeunits(String(s))
        h = xor(h, UInt64(b))
        h *= UInt64(0x00000100000001b3)
    end
    return h
end

function coefficient_scales(sys)
    env = Dict{Symbol, Any}(v => 1.0 for v in sys.vars)
    return [abs(_ev(term.args[3], env)) for e in sys.eqs for term in e.args[2:end]]
end

# Fast, mathematically exact minimum pairwise relative distance.
function min_pairwise_reldist(S::Vector{Vector{ComplexF64}})
    n = length(S)
    n <= 1 && return Inf
    order = sortperm(S; by = s -> real(s[1]))
    norms = [max(1.0, norm(S[k])) for k in order]
    re1 = [real(S[k][1]) for k in order]
    dmin = Inf
    for i in 1:n
        si = S[order[i]]
        ni = norms[i]
        r1i = re1[i]
        # Exact upper bound on |re(si[1]) - re(sj[1])| whenever rel_dist(si, sj) < dmin < 0.5
        bound = dmin < 0.5 ? (dmin / (1.0 - dmin)) * ni : Inf
        for j in (i + 1):n
            if re1[j] - r1i > bound
                break
            end
            sj = S[order[j]]
            d = norm(si - sj) / max(ni, norms[j])
            if d < dmin
                dmin = d
                bound = dmin < 0.5 ? (dmin / (1.0 - dmin)) * ni : Inf
            end
        end
    end
    return dmin
end

# O(N) bucketed deduplication preserving first occurrence (after polishing).
function dedup_bucketed(S::Vector{Vector{ComplexF64}}; tol = 1.0e-6)
    isempty(S) && return Vector{ComplexF64}[]
    key(x) = (
        round(Int, 1.0e3 * real(x[1]) / max(1.0, norm(x))),
        round(Int, 1.0e3 * imag(x[1]) / max(1.0, norm(x))),
    )
    B = Dict{Tuple{Int, Int}, Vector{Int}}()
    out = Vector{ComplexF64}[]
    for x in S
        all(isfinite, x) || continue
        k = key(x)
        dup = false
        for da in -1:1, db in -1:1
            for j in get(B, (k[1] + da, k[2] + db), Int[])
                if norm(x - out[j]) / max(1.0, norm(x), norm(out[j])) < tol
                    dup = true; break
                end
            end
            dup && break
        end
        if !dup
            push!(out, copy(x))
            push!(get!(B, k, Int[]), length(out))
        end
    end
    return out
end

function eval_rel_res_and_sv(
        CF, u::Vector{ComplexF64}, U::Matrix{ComplexF64},
        x::Vector{ComplexF64}, p::Vector{ComplexF64}
    )
    all(isfinite, x) || return (Inf, 0.0)
    evaluate_and_jacobian!(u, U, CF, x, p)
    (all(isfinite, u) && all(isfinite, U)) || return (Inf, 0.0)
    sv = try
        svdvals(U)
    catch
        return (Inf, 0.0)
    end
    (isempty(sv) || !all(isfinite, sv)) && return (Inf, 0.0)
    rr = norm(u) / max(1.0, sv[1] * max(1.0, norm(x)))
    return (rr, sv[end])
end

# Thread-safe monotonic Newton polish + strict verification using CompiledSystem(F)
# (avoids its InterpretedSystem evaluation bug on systems with variable `e`,
# such as hankel_rank2_nonradical and khovanskii_rolle_fewnomial_5v).
function polish_and_verify_fiber(
        F::System, S::Vector{Vector{ComplexF64}}, p::Vector{ComplexF64};
        do_polish::Bool = true
    )
    n = length(S)
    nv = length(variables(F))
    n == 0 && return (S, Inf, 0.0, 0.0, false)

    CS = HomotopyContinuation.ModelKit.CompiledSystem(F)
    S_out = [copy(x) for x in S]
    rr_vec = fill(Inf, n)
    sv_vec = zeros(Float64, n)
    ok_vec = fill(false, n)

    nworkers = min(n, max(1, Threads.nthreads()))
    chunks = [collect(i:nworkers:n) for i in 1:nworkers]

    tasks = map(chunks) do idxs
        Threads.@spawn begin
            u = Vector{ComplexF64}(undef, nv)
            U = Matrix{ComplexF64}(undef, nv, nv)
            CF_ext = nothing
            for i in idxs
                x = S_out[i]
                rr, smin = eval_rel_res_and_sv(CS, u, U, x, p)
                if do_polish && isfinite(rr) && rr > 1.0e-15
                    # 1. Up to 6 manual Float64 Newton steps (monotonic acceptance against CS)
                    for _ in 1:6
                        rr <= 1.0e-15 && break
                        try
                            dx = lu!(copy(U)) \ u
                            all(isfinite, dx) || break
                            x_try = x .- dx
                            rr_try, smin_try = eval_rel_res_and_sv(CS, u, U, x_try, p)
                            if rr_try < rr
                                x = x_try; rr = rr_try; smin = smin_try
                                evaluate_and_jacobian!(u, U, CS, x, p)
                            else
                                break
                            end
                        catch
                            break
                        end
                    end
                    # 2. If still > 1e-14, try extended-precision Newton (monotonically verified against CS)
                    if rr > 1.0e-14
                        try
                            CF_ext === nothing && (CF_ext = HomotopyContinuation.ModelKit.InterpretedSystem(F))
                            nr = HomotopyContinuation.newton(
                                CF_ext, x, p;
                                extended_precision = true, max_iters = 10
                            )
                            x_try = ComplexF64.(solution(nr))
                            rr_try, smin_try = eval_rel_res_and_sv(CS, u, U, x_try, p)
                            if rr_try < rr
                                x = x_try; rr = rr_try; smin = smin_try
                            end
                        catch
                        end
                    end
                end
                S_out[i] = x
                rr_vec[i] = rr
                sv_vec[i] = smin
                ok_vec[i] = all(isfinite, x) && isfinite(rr) && rr < 1.0e-13 && isfinite(smin) && smin > 0.0
            end
        end
    end
    foreach(wait, tasks)

    max_rr = maximum(rr_vec)
    min_sv = minimum(sv_vec)
    dmin = min_pairwise_reldist(S_out)
    all_ok = all(ok_vec) && dmin > 1.0e-7
    return (S_out, max_rr, min_sv, dmin, all_ok)
end

# Load existing v0 catalog (completed overrides > core *_instance.jls > base202 > batch1..15)
function load_v0_catalog()
    cat = Dict{String, NamedTuple}()

    # 1. batch1..15
    if isdir(V0_SCRATCH_BATCH_DIR)
        for b in 1:15
            f = joinpath(V0_SCRATCH_BATCH_DIR, "batch$(b)_starts.jls")
            isfile(f) || continue
            d = deserialize(f)
            for (k, v) in d
                rp = hasproperty(v, :relpath) ? String(v.relpath) :
                    occursin("/", string(k)) ? string(k) : "tier_c/$(replace(string(k), ".toml" => "")).toml"
                startswith(rp, "tier_c/") || continue
                nm = replace(basename(rp), ".toml" => "")
                p0 = ComplexF64.(v isa Tuple ? v[1] : v.p0)
                p1 = ComplexF64.(v isa Tuple ? v[2] : v.p1)
                S0 = [ComplexF64.(x) for x in (v isa Tuple ? v[3] : v.S0)]
                cat[nm] = (; p0, p1, S0, source = "batch$b")
            end
        end
    end

    # 2. base202 (overrides batch1..9 for canonical consistency with full_regression_sweep)
    if isfile(V0_SCRATCH_BASE)
        d = deserialize(V0_SCRATCH_BASE)
        for (rp, v) in d
            startswith(String(rp), "tier_c/") || continue
            nm = replace(basename(String(rp)), ".toml" => "")
            cat[nm] = (;
                p0 = ComplexF64.(v.p0),
                p1 = ComplexF64.(v.p1),
                S0 = [ComplexF64.(x) for x in v.S0],
                source = "base202",
            )
        end
    end

    # 3. core *_instance.jls (exact canonical v0 for harness Tier C systems)
    if isdir(CORE_CACHE_DIR)
        for f in sort(readdir(CORE_CACHE_DIR; join = true))
            endswith(f, "_instance.jls") || continue
            sc = deserialize(f)
            startswith(sc.system, "tier_c/") || continue
            nm = replace(basename(sc.system), ".toml" => "")
            cat[nm] = (;
                p0 = ComplexF64.(sc.p₀),
                p1 = ComplexF64.(sc.p₁),
                S0 = [ComplexF64.(x) for x in sc.start],
                source = "core_cache",
            )
        end
    end

    # 4. Completed v0 overrides (e.g. acsv_noncomb_extended_12var 3274->3276, dpp 3523->3526, plane_quartic)
    if isdir(V0_COMPLETED_DIR)
        for f in sort(readdir(V0_COMPLETED_DIR; join = true))
            bn = basename(f)
            (startswith(bn, "completed_v0_") && endswith(bn, ".jls")) || continue
            v = deserialize(f)
            nm = replace(bn, "completed_v0_" => "", ".jls" => "")
            if !haskey(cat, nm) || length(v.S0) > length(cat[nm].S0)
                cat[nm] = (;
                    p0 = ComplexF64.(v.p0),
                    p1 = ComplexF64.(v.p1),
                    S0 = [ComplexF64.(x) for x in v.S0],
                    source = "completed_monodromy",
                )
            end
        end
    end

    return cat
end

# Deterministic generator for p0_v1, p0_v2 respecting natural scale and strict approach geometry.
function generate_candidate_p0(
        name::String, sys, kind::String,
        p0_existing::Vector{Vector{ComplexF64}},
        p1::Vector{ComplexF64},
        ver::Symbol, attempt::Int
    )
    np = length(p1)
    ver_idx = ver === :v1 ? 1 : 2
    seed = fnv1a64("tier_c_multistart:$(name):$(ver):attempt=$(attempt)")
    rng = MersenneTwister(seed)
    p0_v0 = p0_existing[1]
    d0 = p0_v0 - p1
    ccos(a, b) = abs(dot(a, b)) / (norm(a) * norm(b))

    # Case 1: 1-parameter systems (separate circular phase angles by ~120 deg + distinct radii)
    if np == 1
        r0 = abs(d0[1]) > 0 ? abs(d0[1]) : max(1.0, abs(p1[1]))
        θ0 = abs(d0[1]) > 0 ? angle(d0[1]) : 0.0
        for _ in 1:200
            θ = θ0 + ver_idx * (2π / 3) + (rand(rng) - 0.5) * 0.3
            r = r0 * (0.78 + 0.48 * rand(rng))
            cand = ComplexF64[p1[1] + r * cis(θ)]
            # Keep away from 0 if p0_v0 is nonzero
            if abs(cand[1]) < 0.15 * min(r0, max(1.0e-12, abs(p0_v0[1])))
                continue
            end
            ok_ph = all(q -> abs(angle((cand[1] - p1[1]) / (q[1] - p1[1]))) >= 1.2, p0_existing)
            ok_ph && return (cand, seed, nothing)
        end
        error("Failed to generate 1-param p0 for $name ($ver)")
    end

    # Case 2: Badly-scaled normalized coefficient families (e.g. rc_circuit_badly_scaled_issue414)
    # Respects `p0_vk = q_k ./ sigma` (O(1) monomial coefficients). Each coordinate's natural
    # displacement scale is max(1/sigma_j, |p1_j|) = 1 / min(1, sigma_j), so we verify both
    # normalized-displacement cosine `w = min.(1.0, sigma)` < 0.65 AND start-fiber cosine in
    # monomial space `q_k = p0_vk .* sigma` < 0.35 AND 120°-separated phase on the dominant term.
    if kind == "coefficients" && name in NORMALIZED_COEFF_FAMILIES
        σ = coefficient_scales(sys)
        w_disp = min.(1.0, σ)
        kdom = argmin(σ)
        θ0_dom = angle(d0[kdom])
        for _ in 1:500
            q = randn(rng, ComplexF64, np)
            # Rotate dominant 1/sigma coordinate to ~120 deg separated phase
            rdom = 0.75 + 0.55 * rand(rng)
            θdom = θ0_dom + ver_idx * (2π / 3) + (rand(rng) - 0.5) * 0.3
            q[kdom] = p1[kdom] * σ[kdom] + rdom * cis(θdom)
            cand = q ./ σ
            dc_w = (cand - p1) .* w_disp
            ok_cos = all(p_prev -> ccos((p_prev - p1) .* w_disp, dc_w) < 0.65, p0_existing)
            ok_q = all(p_prev -> ccos(p_prev .* σ, q) < 0.35, p0_existing)
            ok_dom = all(p_prev -> abs(angle((cand[kdom] - p1[kdom]) / (p_prev[kdom] - p1[kdom]))) >= 1.2, p0_existing)
            (ok_cos && ok_q && ok_dom) && return (cand, seed, w_disp)
        end
        error("Failed to generate normalized coeff p0 for $name ($ver)")
    end

    # Case 3: Custom multiscale explicit systems (preserve physical parameter group units)
    cos_cap = np == 2 ? 0.75 : 0.65
    if haskey(CUSTOM_PARAM_SCALES, name)
        sc = CUSTOM_PARAM_SCALES[name]
        for _ in 1:1000
            cand = p1 .+ sc .* randn(rng, ComplexF64, np)
            dc = cand - p1
            norm(dc) > 0 || continue
            ok = all(p_prev -> ccos(p_prev - p1, dc) < cos_cap, p0_existing)
            ok && return (cand, seed, nothing)
        end
        error("Failed to generate custom-scaled p0 for $name ($ver)")
    end

    # Case 4: Standard explicit & unnormalized coefficient systems (np >= 2)
    # If ||p1|| > 1.2 * ||p0_v0|| (or if uncentered fails to satisfy cos_cap), center
    # isotropic Gaussian around p1 at scale ||p0_v0 - p1|| so approach vectors d_k = p0_vk - p1
    # don't collapse onto -p1.
    prefer_centered = norm(p1) > 1.2 * max(norm(p0_v0), 1.0e-12)
    modes = prefer_centered ? (true,) : (false, true)
    for use_centered in modes
        s_iso = use_centered ? (norm(d0) / sqrt(np)) : max(norm(p0_v0) / sqrt(np), 1.0)
        s_iso = max(s_iso, 1.0e-3)
        for _ in 1:800
            cand = use_centered ? (p1 .+ s_iso .* randn(rng, ComplexF64, np)) :
                (s_iso .* randn(rng, ComplexF64, np))
            dc = cand - p1
            norm(dc) > 0.1 * s_iso || continue
            ok = all(p_prev -> ccos(p_prev - p1, dc) < cos_cap, p0_existing)
            ok && return (cand, seed, nothing)
        end
    end
    error("Failed to generate isotropic p0 for $name ($ver)")
end

# Fast, near-lossless generic-to-generic fiber transport p0_src -> p0_dst with targeted
# S_miss 2-leg bridges + polyhedral/monodromy fallback.
function transport_fiber(
        F::System, S_src::Vector{Vector{ComplexF64}},
        p_src::Vector{ComplexF64}, p_dst::Vector{ComplexF64},
        N::Int, seed::UInt64; compile_mode::Symbol = :mixed,
        allow_polyhedral::Bool = true
    )
    rng = MersenneTwister(xor(seed, UInt64(0x9e3779b97f4a7c15)))
    np = length(p_src)
    topts_fast = TrackerOptions(max_steps = 10_000)
    topts_hard = TrackerOptions(max_steps = 25_000)

    # Helper to bucket-merge new verified nonsingular endpoints into S_found
    function merge_solutions!(
            S_found::Vector{Vector{ComplexF64}},
            cands::Vector{Vector{ComplexF64}}; tol = 1.0e-6
        )
        isempty(cands) && return 0
        key(x) = (
            round(Int, 1.0e3 * real(x[1]) / max(1.0, norm(x))),
            round(Int, 1.0e3 * imag(x[1]) / max(1.0, norm(x))),
        )
        B = Dict{Tuple{Int, Int}, Vector{Int}}()
        for (i, s) in enumerate(S_found)
            push!(get!(B, key(s), Int[]), i)
        end
        added = 0
        for c in cands
            all(isfinite, c) || continue
            k = key(c)
            dup = false
            for da in -1:1, db in -1:1
                for j in get(B, (k[1] + da, k[2] + db), Int[])
                    if norm(c - S_found[j]) / max(1.0, norm(c), norm(S_found[j])) < tol
                        dup = true; break
                    end
                end
                dup && break
            end
            if !dup
                push!(S_found, copy(c))
                push!(get!(B, k, Int[]), length(S_found))
                added += 1
            end
        end
        return added
    end

    # Leg 0: direct generic-to-generic track
    R0 = solve(
        F, S_src; start_parameters = p_src, target_parameters = p_dst,
        tracker_options = topts_fast, compile = compile_mode,
        threading = true, show_progress = false
    )
    prs = path_results(R0)
    S_found = Vector{ComplexF64}[]
    miss_idx = Int[]
    # Track collisions & failures so we only re-track problematic start paths
    key_ep(x) = (
        round(Int, 1.0e3 * real(x[1]) / max(1.0, norm(x))),
        round(Int, 1.0e3 * imag(x[1]) / max(1.0, norm(x))),
    )
    ep_buckets = Dict{Tuple{Int, Int}, Vector{Int}}()
    for (idx, pr) in enumerate(prs)
        if is_success(pr) && !is_at_infinity(pr)
            x = ComplexF64.(solution(pr))
            if all(isfinite, x)
                k = key_ep(x)
                dup = false
                for da in -1:1, db in -1:1
                    for j in get(ep_buckets, (k[1] + da, k[2] + db), Int[])
                        if norm(x - S_found[j]) / max(1.0, norm(x), norm(S_found[j])) < 1.0e-6
                            dup = true; break
                        end
                    end
                    dup && break
                end
                if !dup
                    push!(S_found, x)
                    push!(get!(ep_buckets, k, Int[]), length(S_found))
                else
                    push!(miss_idx, idx)
                end
            else
                push!(miss_idx, idx)
            end
        else
            push!(miss_idx, idx)
        end
    end

    all_finite_endpoints(R) = [
        ComplexF64.(solution(pr)) for pr in path_results(R)
            if is_success(pr) && !is_at_infinity(pr) && all(isfinite, solution(pr))
    ]

    # Targeted 2-leg complex bridges ONLY for missing/collided paths (up to 6 bridges)
    bridge = 0
    while length(S_found) < N && bridge < 6
        bridge += 1
        retry_set = isempty(miss_idx) ? S_src : S_src[miss_idx]
        # Scale midpoint coordinate-wise to respect multiscale parameters
        scale_mid = max.(abs.(p_src), abs.(p_dst), 1.0e-12)
        p_mid = 0.5 .* (p_src .+ p_dst) .+ 0.5 .* scale_mid .* randn(rng, ComplexF64, np)
        R1 = solve(
            F, retry_set; start_parameters = p_src, target_parameters = p_mid,
            tracker_options = topts_hard, compile = compile_mode,
            threading = true, show_progress = false
        )
        S_mid = all_finite_endpoints(R1)
        isempty(S_mid) && continue
        R2 = solve(
            F, S_mid; start_parameters = p_mid, target_parameters = p_dst,
            tracker_options = topts_hard, compile = compile_mode,
            threading = true, show_progress = false
        )
        S_leg2 = all_finite_endpoints(R2)
        merge_solutions!(S_found, S_leg2)
        # Keep retrying missing paths across 6 independent random bridges
        if bridge == 6 && length(S_found) < N
            break
        end
    end

    # Fallback 1: fresh polyhedral solve at p_dst (polynomial systems only — never on rational
    # systems like dpp_n4_likelihood_ml whose cleared/total-degree start is astronomically huge).
    if allow_polyhedral && length(S_found) < N && N <= 30_000
        try
            R_poly = solve(
                F; target_parameters = p_dst, tracker_options = topts_hard,
                compile = compile_mode, threading = true, show_progress = false
            )
            S_poly = all_finite_endpoints(R_poly)
            merge_solutions!(S_found, S_poly)
        catch
        end
    end

    # Fallback 2: monodromy_solve from S_found at p_dst (use fast default TrackerOptions
    # so stuck loops abort quickly rather than burning 25k steps)
    if length(S_found) < N && !isempty(S_found)
        try
            M = monodromy_solve(
                F, S_found, p_dst;
                target_solutions_count = N,
                max_loops_no_progress = 8,
                timeout = 120.0,
                compile = compile_mode,
                threading = true,
                show_progress = false,
                seed = UInt32(seed & 0xffffffff)
            )
            S_mon = [ComplexF64.(x) for x in solutions(M)]
            merge_solutions!(S_found, S_mon)
        catch
        end
    end

    return S_found
end

# Run reference solve p0 -> p1 and summarize endpoints.
function run_hc_reference(
        F::System, S0::Vector{Vector{ComplexF64}},
        p0::Vector{ComplexF64}, p1::Vector{ComplexF64};
        compile_mode::Symbol = :mixed
    )
    t = @elapsed R = solve(
        F, S0; start_parameters = p0, target_parameters = p1,
        compile = compile_mode, threading = true, show_progress = false
    )
    n_reg = nnonsingular(R)
    n_sing = nsingular(R)
    n_inf = nat_infinity(R)
    n_fail = nfailed(R)
    n_real_reg = length(real_solutions(R; only_nonsingular = true))
    return (;
        reg = n_reg, sing = n_sing, inf = n_inf, fail = n_fail,
        real_reg = n_real_reg, seconds = round(t, digits = 4),
    )
end

function verify_record_strict(rec, F::System, expected_toml_count::Int, weights)
    errs = String[]
    N = rec.generic_count
    if expected_toml_count > 0 && N != expected_toml_count
        push!(errs, "generic_count=$N != TOML generic_nonsingular=$expected_toml_count")
    end
    for ver in TIER_C_VERSIONS
        v = getproperty(rec.versions, ver)
        length(v.S0) == N || push!(errs, "$ver: |S0|=$(length(v.S0)) != $N")
        _, max_rr, min_sv, dmin, ok = polish_and_verify_fiber(F, v.S0, v.p0; do_polish = false)
        ok || push!(errs, @sprintf("%s: fiber check failed (max_rr=%.2e, min_sv=%.2e, dmin=%.2e)", ver, max_rr, min_sv, dmin))
    end
    g = tier_c_approach_metrics(rec.versions.v0.p0, rec.versions.v1.p0, rec.versions.v2.p0, rec.p1; weights = weights)
    if g.is_1param
        min_ph = min(g.phase_diff_v0_v1, g.phase_diff_v0_v2, g.phase_diff_v1_v2)
        min_ph >= 1.0 || push!(errs, @sprintf("1-param min phase sep %.3f < 1.0 rad", min_ph))
    elseif g.scale_normalized
        max_scos = max(g.scaled_cos_v0_v1, g.scaled_cos_v0_v2, g.scaled_cos_v1_v2)
        max_scos < 0.85 || push!(errs, @sprintf("scaled max cos %.3f >= 0.85", max_scos))
        min_ph = min(g.phase_diff_v0_v1, g.phase_diff_v0_v2, g.phase_diff_v1_v2)
        min_ph >= 1.0 || push!(errs, @sprintf("dominant coord phase sep %.3f < 1.0 rad", min_ph))
    else
        max_cos = max(g.cos_v0_v1, g.cos_v0_v2, g.cos_v1_v2)
        max_cos < 0.85 || push!(errs, @sprintf("raw max cos %.3f >= 0.85", max_cos))
    end
    return errs
end

function build_one_system(rp::String, v0_cat::Dict{String, NamedTuple}; force::Bool = false)
    d = TOML.parsefile(joinpath(SYSROOT, rp))
    sys = load_system(rp)
    nm = sys.name
    kind = d["parametrization"]["kind"]
    exp_n = get(d["solutions"], "generic_nonsingular", -1)
    p1 = ComplexF64.(instance_parameters(rp))
    out_path = joinpath(CACHE_DIR, nm * ".jls")
    weights = (kind == "coefficients" && nm in NORMALIZED_COEFF_FAMILIES) ? min.(1.0, coefficient_scales(sys)) : nothing

    # Skip if already cached and valid (unless --force)
    if !force && isfile(out_path)
        rec = deserialize(out_path)
        if hasproperty(rec, :schema_version) && rec.schema_version == 1 &&
                rec.system == rp && length(rec.p1) == length(p1) &&
                norm(rec.p1 - p1) <= 1.0e-10 * max(1.0, norm(p1)) &&
                (exp_n <= 0 || rec.generic_count == exp_n)
            return (:cached, rec)
        end
    end

    F = build_system(sys, Variable, System)
    eq_chars = sum(length, d["equations"])
    compile_mode = eq_chars > 100_000 ? :none : :mixed
    allow_polyhedral = !any(e -> occursin('/', e), d["equations"])

    # Step 1: Acquire & polish v0
    if haskey(v0_cat, nm)
        v0_raw = v0_cat[nm]
        p0_v0 = v0_raw.p0
        S0_v0_raw = v0_raw.S0
        v0_src = v0_raw.source
    else
        # Fresh solve for brand-new Tier C TOML
        seed0 = fnv1a64("tier_c_multistart:$(nm):v0")
        rng0 = MersenneTwister(seed0)
        p0_v0 = randn(rng0, ComplexF64, length(sys.params))
        if weights !== nothing
            p0_v0 ./= weights
        end
        R0 = solve(F; target_parameters = p0_v0, compile = compile_mode, threading = true, show_progress = false)
        S0_v0_raw = dedup_bucketed([ComplexF64.(x) for x in solutions(R0; only_nonsingular = true)])
        v0_src = "fresh_polyhedral"
    end

    # If v0 is short of TOML generic_nonsingular, complete it via monodromy
    if exp_n > 0 && length(S0_v0_raw) < exp_n
        M0 = monodromy_solve(
            F, S0_v0_raw, p0_v0;
            target_solutions_count = exp_n,
            max_loops_no_progress = 10,
            timeout = 120.0,
            compile = compile_mode,
            threading = true,
            show_progress = false,
            seed = UInt32(fnv1a64("complete:$(nm)") & 0xffffffff)
        )
        S0_v0_raw = dedup_bucketed([ComplexF64.(x) for x in solutions(M0)])
        p0_v0 = ComplexF64.(parameters(M0))
        v0_src = v0_src * "+monodromy"
    end

    S0_v0, rr0, sv0, dmin0, ok0 = polish_and_verify_fiber(F, S0_v0_raw, p0_v0; do_polish = true)
    N = length(S0_v0)
    ok0 || error("$nm v0 failed verification: max_rr=$rr0, min_sv=$sv0, dmin=$dmin0, N=$N")
    if exp_n > 0 && N != exp_n
        error("$nm v0 count mismatch: N=$N != generic_nonsingular=$exp_n")
    end

    # Step 2: Generate v1 and v2 deterministically with automatic retry on transport/polish issues
    p0_list = [p0_v0]
    vers_data = Dict{Symbol, NamedTuple}()
    hc0 = run_hc_reference(F, S0_v0, p0_v0, p1; compile_mode = compile_mode)
    vers_data[:v0] = (;
        version = :v0, p0 = p0_v0, S0 = S0_v0, source = v0_src,
        seed = UInt64(0), max_rel_res = rr0, min_sigma = sv0, min_pair_dist = dmin0,
        hc_ref = hc0,
    )

    for ver in (:v1, :v2)
        built = false
        for attempt in 1:6
            if nm in HOMOGENEOUS_LINEAR_PARAM_SYSTEMS
                seed_k = fnv1a64("tier_c_multistart:$(nm):$(ver):homog_attempt=$(attempt)")
                rng_h = MersenneTwister(seed_k)
                nv_h = length(sys.vars); np_h = length(sys.params)
                ccos_h(a, b) = abs(dot(a, b)) / (norm(a) * norm(b))
                local x0_h, u0_unit, p0_vk
                found_seed = false
                for _ in 1:200
                    x_try = randn(rng_h, ComplexF64, nv_h)
                    A = zeros(ComplexF64, nv_h, np_h)
                    for col in 1:np_h
                        pe = zeros(ComplexF64, np_h); pe[col] = 1.0
                        A[:, col] = evaluate(F, x_try, pe)
                    end
                    Nsp = nullspace(A)
                    size(Nsp, 2) >= 1 || continue
                    u_try = Nsp * randn(rng_h, ComplexF64, size(Nsp, 2))
                    c_sc = (norm(p1) / norm(u_try)) * (0.9 + 0.6 * rand(rng_h)) * cis(2π * rand(rng_h))
                    p_cand = c_sc .* u_try
                    if all(q -> ccos_h(q - p1, p_cand - p1) < 0.55, p0_list)
                        x0_h = x_try; u0_unit = u_try; p0_vk = p_cand; found_seed = true; break
                    end
                end
                found_seed || continue
                rm = monodromy_solve(
                    F, [x0_h], u0_unit;
                    target_solutions_count = N,
                    max_loops_no_progress = 15,
                    timeout = 240.0,
                    compile = compile_mode,
                    threading = true,
                    show_progress = false,
                    seed = UInt32(seed_k & 0xffffffff)
                )
                S_raw = [ComplexF64.(x) for x in solutions(rm)]
                p_rm = ComplexF64.(parameters(rm))
                c_exact = dot(u0_unit, p0_vk) / dot(u0_unit, u0_unit)
                p0_vk = c_exact .* p_rm
                src_label = "homog_monodromy_attempt$(attempt)"
            else
                p0_vk, seed_k, _ = generate_candidate_p0(nm, sys, kind, p0_list, p1, ver, attempt)
                S_raw = transport_fiber(
                    F, S0_v0, p0_v0, p0_vk, N, seed_k;
                    compile_mode = compile_mode, allow_polyhedral = allow_polyhedral
                )
                src_label = "transport_v0_attempt$(attempt)"
            end
            if length(S_raw) != N
                @printf("  [RETRY] %s %s attempt %d: transported %d/%d\n", nm, ver, attempt, length(S_raw), N)
                flush(stdout)
                continue
            end
            S_pol, rr_k, sv_k, dmin_k, ok_k = polish_and_verify_fiber(F, S_raw, p0_vk; do_polish = true)
            if !ok_k
                @printf(
                    "  [RETRY] %s %s attempt %d: verify failed (rr=%.2e sv=%.2e dmin=%.2e)\n",
                    nm, ver, attempt, rr_k, sv_k, dmin_k
                )
                flush(stdout)
                continue
            end
            hc_k = run_hc_reference(F, S_pol, p0_vk, p1; compile_mode = compile_mode)
            push!(p0_list, p0_vk)
            vers_data[ver] = (;
                version = ver, p0 = p0_vk, S0 = S_pol,
                source = src_label,
                seed = seed_k, max_rel_res = rr_k, min_sigma = sv_k, min_pair_dist = dmin_k,
                hc_ref = hc_k,
            )
            built = true
            break
        end
        built || error("Failed to build verified $ver fiber for $nm after 6 attempts!")
    end

    geom = tier_c_approach_metrics(p0_list[1], p0_list[2], p0_list[3], p1; weights = weights)
    rec = (;
        name = nm,
        system = rp,
        kind = kind,
        vars = sys.vars,
        params = sys.params,
        p1 = p1,
        generic_count = N,
        versions = (v0 = vers_data[:v0], v1 = vers_data[:v1], v2 = vers_data[:v2]),
        geometry = geom,
        hc_version = HC_VERSION,
        schema_version = 1,
    )

    errs = verify_record_strict(rec, F, exp_n, weights)
    isempty(errs) || error("Strict post-check failed for $nm: $(join(errs, "; "))")

    tmp_path = out_path * ".tmp"
    serialize(tmp_path, rec)
    mv(tmp_path, out_path; force = true)
    return (:built, rec)
end

function write_manifests(rps::Vector{String})
    manifest_path = joinpath(CACHE_DIR, "manifest.tsv")
    hcref_path = joinpath(CACHE_DIR, "hc_reference.tsv")

    n_reg_var = 0
    n_fail_var = 0
    n_any_hc_fail = 0
    reg_var_list = String[]

    open(manifest_path, "w") do mio
        println(
            mio, join(
                [
                    "relpath", "name", "version", "kind", "n_vars", "n_params", "n_starts",
                    "max_rel_res", "min_sigma", "min_pair_dist",
                    "cos_v0_v1", "cos_v0_v2", "cos_v1_v2",
                    "scaled_cos_v0_v1", "scaled_cos_v0_v2", "scaled_cos_v1_v2",
                    "phase_v0_v1", "phase_v0_v2", "phase_v1_v2",
                    "hc_reg", "hc_sing", "hc_inf", "hc_fail", "hc_real_reg", "hc_seconds",
                    "source", "seed",
                ], '\t'
            )
        )

        open(hcref_path, "w") do hio
            println(
                hio, join(
                    [
                        "name", "kind", "n_params", "n_starts",
                        "reg_v0", "reg_v1", "reg_v2",
                        "sing_v0", "sing_v1", "sing_v2",
                        "inf_v0", "inf_v1", "inf_v2",
                        "fail_v0", "fail_v1", "fail_v2",
                        "reg_varies", "fail_varies",
                        "sec_v0", "sec_v1", "sec_v2",
                    ], '\t'
                )
            )

            for rp in rps
                p = _tier_c_cache_path(rp)
                isfile(p) || continue
                rec = deserialize(p)
                g = rec.geometry
                for ver in TIER_C_VERSIONS
                    v = getproperty(rec.versions, ver)
                    hr = v.hc_ref
                    println(
                        mio, join(
                            Any[
                                rec.system, rec.name, ver, rec.kind, length(rec.vars), length(rec.params),
                                rec.generic_count,
                                @sprintf("%.3e", v.max_rel_res),
                                @sprintf("%.3e", v.min_sigma),
                                @sprintf("%.3e", v.min_pair_dist),
                                @sprintf("%.4f", g.cos_v0_v1), @sprintf("%.4f", g.cos_v0_v2), @sprintf("%.4f", g.cos_v1_v2),
                                @sprintf("%.4f", g.scaled_cos_v0_v1), @sprintf("%.4f", g.scaled_cos_v0_v2), @sprintf("%.4f", g.scaled_cos_v1_v2),
                                isnan(g.phase_diff_v0_v1) ? "NaN" : @sprintf("%.4f", g.phase_diff_v0_v1),
                                isnan(g.phase_diff_v0_v2) ? "NaN" : @sprintf("%.4f", g.phase_diff_v0_v2),
                                isnan(g.phase_diff_v1_v2) ? "NaN" : @sprintf("%.4f", g.phase_diff_v1_v2),
                                hr.reg, hr.sing, hr.inf, hr.fail, hr.real_reg, hr.seconds,
                                v.source, "0x" * string(v.seed; base = 16),
                            ], '\t'
                        )
                    )
                end

                h0, h1, h2 = rec.versions.v0.hc_ref, rec.versions.v1.hc_ref, rec.versions.v2.hc_ref
                rv = !(h0.reg == h1.reg == h2.reg)
                fv = !(h0.fail == h1.fail == h2.fail)
                rv && (
                    n_reg_var += 1; push!(
                        reg_var_list,
                        @sprintf(
                            "%-42s N=%5d reg=(%d,%d,%d) fail=(%d,%d,%d)",
                            rec.name, rec.generic_count, h0.reg, h1.reg, h2.reg, h0.fail, h1.fail, h2.fail
                        )
                    )
                )
                fv && (n_fail_var += 1)
                (h0.fail > 0 || h1.fail > 0 || h2.fail > 0) && (n_any_hc_fail += 1)

                println(
                    hio, join(
                        Any[
                            rec.name, rec.kind, length(rec.params), rec.generic_count,
                            h0.reg, h1.reg, h2.reg,
                            h0.sing, h1.sing, h2.sing,
                            h0.inf, h1.inf, h2.inf,
                            h0.fail, h1.fail, h2.fail,
                            rv, fv,
                            h0.seconds, h1.seconds, h2.seconds,
                        ], '\t'
                    )
                )
            end
        end
    end

    println("\n=== MANIFESTS WRITTEN ===")
    println("  $manifest_path")
    println("  $hcref_path")
    @printf(
        "  Reference start-dependent reg counts: %d systems | fail varies: %d | any fail>0: %d\n",
        n_reg_var, n_fail_var, n_any_hc_fail
    )
    return if !isempty(reg_var_list)
        println("  Systems where the reference regular count varies across (v0, v1, v2):")
        for s in reg_var_list
            println("    ", s)
        end
    end
end

function main(args)
    mkpath(CACHE_DIR)
    force = "--force" in args
    verify_only = "--verify-only" in args
    filters = filter(a -> !startswith(a, "--"), args)

    all_rps = tier_c_multistart_systems()
    rps = isempty(filters) ? all_rps : filter(rp -> any(f -> occursin(f, rp), filters), all_rps)

    println("Class C Multi-Start Generator ($HC_VERSION, threads=$(Threads.nthreads()))")
    println("Target systems: $(length(rps)) / $(length(all_rps)) (force=$force, verify_only=$verify_only)")
    flush(stdout)

    if verify_only
        nbad = 0
        for (i, rp) in enumerate(rps)
            d = TOML.parsefile(joinpath(SYSROOT, rp))
            sys = load_system(rp)
            nm = sys.name
            exp_n = get(d["solutions"], "generic_nonsingular", -1)
            kind = d["parametrization"]["kind"]
            weights = (kind == "coefficients" && nm in NORMALIZED_COEFF_FAMILIES) ? min.(1.0, coefficient_scales(sys)) : nothing
            rec = load_tier_c_multistart(rp)
            F = build_system(sys, Variable, System)
            errs = verify_record_strict(rec, F, exp_n, weights)
            if !isempty(errs)
                nbad += 1
                println("FAIL $nm: ", join(errs, "; "))
            elseif i % 50 == 0 || i == length(rps)
                println("  verified $i / $(length(rps))...")
            end
            flush(stdout)
        end
        println("Verification complete: $(length(rps) - nbad)/$(length(rps)) passed strict invariants.")
        nbad == 0 || exit(1)
        write_manifests(all_rps)
        return
    end

    v0_cat = load_v0_catalog()
    println("Loaded $(length(v0_cat)) upstream v0 start sets.")
    flush(stdout)

    # Process smallest systems first so fast progress & early bug detection happen immediately!
    sort_key(rp) = haskey(v0_cat, replace(basename(rp), ".toml" => "")) ?
        length(v0_cat[replace(basename(rp), ".toml" => "")].S0) : 10^9
    ordered_rps = sort(rps; by = sort_key)

    n_built = 0
    n_cached = 0
    n_err = 0
    errors_list = String[]
    t_all = time()

    for (idx, rp) in enumerate(ordered_rps)
        t0 = time()
        try
            status, rec = build_one_system(rp, v0_cat; force = force)
            if status === :built
                n_built += 1
            else
                n_cached += 1
            end
            h0, h1, h2 = rec.versions.v0.hc_ref, rec.versions.v1.hc_ref, rec.versions.v2.hc_ref
            g = rec.geometry
            gmetric = g.is_1param ?
                @sprintf("ph>=%.2f", min(g.phase_diff_v0_v1, g.phase_diff_v0_v2, g.phase_diff_v1_v2)) :
                g.scale_normalized ?
                @sprintf("scos<=%.2f", max(g.scaled_cos_v0_v1, g.scaled_cos_v0_v2, g.scaled_cos_v1_v2)) :
                @sprintf("cos<=%.2f", max(g.cos_v0_v1, g.cos_v0_v2, g.cos_v1_v2))
            max_rr = max(rec.versions.v0.max_rel_res, rec.versions.v1.max_rel_res, rec.versions.v2.max_rel_res)
            @printf(
                "[%3d/%d] %-6s %-42s N=%5d | %s rr<=%.1e | reference reg=(%d,%d,%d) fail=(%d,%d,%d) | %.2fs\n",
                idx, length(ordered_rps), status, rec.name, rec.generic_count,
                gmetric, max_rr, h0.reg, h1.reg, h2.reg, h0.fail, h1.fail, h2.fail, time() - t0
            )
            flush(stdout)
        catch err
            n_err += 1
            msg = "ERROR on $rp: $(sprint(showerror, err))"
            push!(errors_list, msg)
            println("[$idx/$(length(ordered_rps))] ", msg)
            flush(stdout)
        end
    end

    @printf(
        "\n=== DONE in %.1fs: built=%d, cached=%d, errors=%d ===\n",
        time() - t_all, n_built, n_cached, n_err
    )
    if !isempty(errors_list)
        println("ERRORS:")
        foreach(e -> println("  ", e), errors_list)
    end
    write_manifests(all_rps)
    return n_err == 0 || exit(1)
end

main(ARGS)
