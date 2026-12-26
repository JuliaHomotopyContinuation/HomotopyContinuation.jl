# Landmark General Pseudo-Witness Set Benchmarks (Phases 1, 2 & 4)
#
# Covers 6 foundational published benchmarks from:
#   1. ah70      — Chen & Kileel (2019) Ex. 2:  σ₁₄(ν₄(ℙ⁴)) ⊂ ℂ⁷⁰ defective border rank (dim 69 vs 70)
#   2. genus4    — Chen & Kileel (2019) Ex. 4:  Canonical genus-4 curve in ℙ³ -> ℙ² (deg 18 Hilbert fn)
#   3. multiproj — Leykin-Rodriguez-Sottile (2017) Ex. 14 & Ex. 11: Conormal cubic threefold & Cremona graphs
#   4. vision    — Brysiewicz (2018) §5.2:      Algebraic vision 3×2×2 tensor (17D fiber, 12,376 -> 66 monomials)
#   5. luroth    — Hauenstein-Sommese (2013) §4.3 & Brysiewicz (2018) §5.1: Lüroth quartics (deg 54, Table 3 & box)
#   6. secant    — Chen & Kileel (2019) Ex. 5:  σ₂((ℙ¹)⁵) ⊂ ℙ³¹ (deg 3,256 single-seed monodromy + DD trace)
#
# Usage:
#   julia --project=. -t 8 benchmarks/nag/pseudo_witness.jl [ah70|genus4|multiproj|vision|luroth|secant|all] \
#       [--workers=N] [--warmup=1] [--runs=3] [--no-progress]

module BenchmarkPseudoWitness

using LinearAlgebra, Random, Printf, HomotopyContinuation

function heading(title::String, subtitle::String)
    if stdout isa Base.TTY && !haskey(ENV, "NO_COLOR")
        printstyled("\n  ══  $title\n"; color = :light_blue, bold = true)
    else
        println("\n  ══  $title")
    end
    println("      ", subtitle, "\n")
    return flush(stdout)
end

status_tag(ok::Bool) = ok ? "PASS" : "FAIL"

function median_val(v::Vector{Float64})
    s = sort(v)
    n = length(s)
    return isodd(n) ? s[(n + 1) ÷ 2] : 0.5 * (s[n ÷ 2] + s[n ÷ 2 + 1])
end

function fmt_sec(t::Float64)
    return t < 0.01 ? @sprintf("%.4f s", t) : t < 1.0 ? @sprintf("%.3f s", t) : @sprintf("%.2f s", t)
end

# Run `warmup` unmeasured warmup pass(es) followed by `runs` timed runs of `f(show_progress::Bool)`.
# Returns `(; value, times, median, min, max, warmup, runs)` using the last run's result.
function measure_runs(f; warmup::Int = 1, runs::Int = 3)
    runs >= 1 || throw(ArgumentError("runs must be >= 1"))
    warmup >= 0 || throw(ArgumentError("warmup must be >= 0"))
    for _ in 1:warmup
        f(false)
    end
    times = Vector{Float64}(undef, runs)
    local last_val
    for r in 1:runs
        t = @elapsed last_val = f(r == 1)
        times[r] = t
    end
    return (;
        value = last_val, times, median = median_val(times), min = minimum(times),
        max = maximum(times), warmup, runs,
    )
end

function print_timing_line(m, ok::Bool)
    println("  Timings ($(m.runs) runs, $(m.warmup) warmup): median $(fmt_sec(m.median))  (min $(fmt_sec(m.min)), max $(fmt_sec(m.max)))  [$(status_tag(ok))]")
    return flush(stdout)
end

##########################################################################
## 1. Chen & Kileel (2019) Ex. 2: Alexander–Hirschowitz σ₁₄(ν₄(ℙ⁴)) ⊂ ℂ⁷⁰
##########################################################################

function run_ah70(; workers::Int = Threads.nthreads(), warmup::Int = 1, runs::Int = 3)
    heading(
        "1. Chen & Kileel (2019) Ex. 2 — Alexander–Hirschowitz σ₁₄(ν₄(ℙ⁴)) ⊂ ℂ⁷⁰",
        "70 vars -> 70 deg-4 polys   ·   expected dim 70, true defective dim 69   ·   M2 ref: 0.077 s"
    )

    t_build = @elapsed begin
        @var s[1:14, 1:5]
        s_vec = vec(s)
        exps = NTuple{5, Int}[]
        for a in 0:4, b in 0:(4 - a), c in 0:(4 - a - b), d in 0:(4 - a - b - c)
            push!(exps, (a, b, c, d, 4 - a - b - c - d))
        end
        @assert length(exps) == 70
        polys = Expression[]
        for e in exps
            expr = zero(Expression)
            for i in 1:14
                term = one(Expression)
                for j in 1:5
                    e[j] > 0 && (term *= s[i, j]^e[j])
                end
                expr += term
            end
            push!(polys, expr)
        end
        π_ah = PolynomialMap(System(polys, s_vec))
        empty_sys = System(Expression[], s_vec)
    end

    rng = Random.Xoshiro(101)
    pts = [randn(rng, ComplexF64, 70) for _ in 1:2]

    m = measure_runs(; warmup, runs) do _
        image_dimension(empty_sys, π_ah, pts; expected_source_dim = 70)
    end
    info = m.value
    ok = (info.image_dim == 69 && info.fiber_dim == 1)
    println("  Build time       : $(fmt_sec(t_build))")
    println("  image_dimension  : dim(Y) = $(info.image_dim), fiber_dim = $(info.fiber_dim)")
    print_timing_line(m, ok)
    return (;
        name = "ah70", ok, median = m.median, min = m.min, max = m.max,
        runs = m.runs, detail = "dim=$(info.image_dim) (expected 69)",
    )
end

##########################################################################
## 2. Chen & Kileel (2019) Ex. 4: Canonical Genus-4 Curve -> Plane Deg 18
##########################################################################

function run_genus4(; workers::Int = Threads.nthreads(), warmup::Int = 1, runs::Int = 3)
    heading(
        "2. Chen & Kileel (2019) Ex. 4 — Canonical Genus-4 Curve Projected by 3 Cubics",
        "X = V(q₂, c₃) ⊂ ℙ³ -> ℙ² (deg 18, 190 monomials)   ·   M2 ref: 6.01 s"
    )

    rng = Random.Xoshiro(202)
    @var w1 w2 w3
    w_vars = [w1, w2, w3]
    aff = Expression[one(Expression), w1, w2, w3]

    function rand_form(deg::Int)
        expr = zero(Expression)
        for a in 0:deg, b in 0:(deg - a), c in 0:(deg - a - b)
            d = deg - a - b - c
            coeff = randn(rng, ComplexF64)
            expr += coeff * (aff[1]^a) * (aff[2]^b) * (aff[3]^c) * (aff[4]^d)
        end
        return expr
    end

    q2 = rand_form(2)
    c3 = rand_form(3)
    F_src = System([q2, c3], w_vars)
    F_map = System([rand_form(3), rand_form(3), rand_form(3)], w_vars)
    π_cub = PolynomialMap(F_map)

    m = measure_runs(; warmup, runs) do _
        t_ws = @elapsed W_X = witness_set(F_src; dim = 1, seed = 203, workers)
        t_pw = @elapsed PW = pseudo_witness_set(W_X, π_cub; method = :monodromy, seed = 204, workers)
        t_h17 = @elapsed T17 = numerical_hilbert_function(
            PW, 17; homogeneous = true,
            oversample = 1.4, n_verify = 12, seed = 205, workers
        )
        t_h18 = @elapsed T18 = numerical_hilbert_function(
            PW, 18; homogeneous = true,
            oversample = 1.4, n_verify = 12, seed = 206, workers
        )
        t_ext = @elapsed eq18 = extract_image_equations(T18; exact = :none)
        (; W_X, PW, T17, T18, eq18, t_ws, t_pw, t_h17, t_h18, t_ext)
    end
    v = m.value

    ok = (
        degree(v.W_X) == 6 && degree(v.PW) == 18 && v.T17.hilbert_ideal_dim == 0 &&
            v.T18.hilbert_ideal_dim == 1 && v.eq18.verified
    )
    println("  Source witness   : deg(X) = $(degree(v.W_X))  ($(fmt_sec(v.t_ws)))")
    println("  Pseudo-witness   : $(v.PW)  (trace_err = $(@sprintf("%.1e", v.PW.trace_error)), $(fmt_sec(v.t_pw)))")
    println("  Hilbert fn d=17  : dim I₁₇ = $(v.T17.hilbert_ideal_dim) / $(size(v.T17.exponents, 2)) monomials  ($(fmt_sec(v.t_h17)))")
    println("  Hilbert fn d=18  : dim I₁₈ = $(v.T18.hilbert_ideal_dim) / $(size(v.T18.exponents, 2)) monomials  (SVD gap = $(round(v.T18.gap_ratio; sigdigits = 2)), $(fmt_sec(v.t_h18)))")
    println("  Extract deg-18   : verified=$(v.eq18.verified), max_res=$(round(v.eq18.max_verification_residual; sigdigits = 2)) on $(v.eq18.n_verification_points) held-out pts  ($(fmt_sec(v.t_ext)))")
    print_timing_line(m, ok)
    return (;
        name = "genus4", ok, median = m.median, min = m.min, max = m.max,
        runs = m.runs, detail = "deg=$(degree(v.PW)), dim(I₁₇)=$(v.T17.hilbert_ideal_dim), dim(I₁₈)=$(v.T18.hilbert_ideal_dim)",
    )
end

##########################################################################
## 3. Leykin-Rodriguez-Sottile (2017) Ex. 14 & Ex. 11: Multiprojective Trace
##########################################################################

function run_multiproj(; workers::Int = Threads.nthreads(), warmup::Int = 1, runs::Int = 3)
    heading(
        "3. Leykin-Rodriguez-Sottile (2017) Ex. 14 & Ex. 11 — Multiprojective Witness Collections",
        "Conormal cubic 3-fold in ℙ⁴×ℙ⁴: (3,6,12,0) (sum 21 vs Segre 57)  ·  Cremona ℙ³×ℙ³, ℙ⁴×ℙ⁴"
    )

    # 3A: LRS Ex. 14 — Conormal variety of f = ∑_{i=1}^4 (x0 + xi)^3 in ℙ⁴ × ℙ⁴
    @var x[0:4] y[0:4]
    x_vars = collect(x)
    y_vars = collect(y)
    f_lrs = sum((x_vars[1] + x_vars[i + 1])^3 for i in 1:4)
    df = [differentiate(f_lrs, v) for v in x_vars]
    minors = Expression[]
    for i in 1:5, j in (i + 1):5
        push!(minors, y_vars[i] * df[j] - y_vars[j] * df[i])
    end
    F_ex14 = System(vcat([f_lrs], minors), vcat(x_vars, y_vars))

    # 3B: LRS Ex. 11 — Standard Cremona graphs in ℙ³ × ℙ³ and ℙ⁴ × ℙ⁴
    crem_cases = map((3, 4)) do m_dim
        @var u[1:(m_dim + 1)] v[1:(m_dim + 1)]
        uv = collect(u); vv = collect(v)
        eqs_c = Expression[uv[i] * vv[i] - uv[1] * vv[1] for i in 2:(m_dim + 1)]
        (; m_dim, F_c = System(eqs_c, vcat(uv, vv)), groups = [uv, vv])
    end

    exp14 = Dict((3, 0) => 3, (2, 1) => 6, (1, 2) => 12, (0, 3) => 0)

    m = measure_runs(; warmup, runs) do _
        t14_mc = @elapsed MC14 = multiprojective_witness_collection(
            F_ex14, 3;
            groups = [x_vars, y_vars], seed = 301, workers
        )
        t14_tr = @elapsed tr14 = multiprojective_trace_test(MC14; seed = 302, workers)
        degs14 = degrees(MC14)
        ok14 = (degs14 == exp14 && tr14.passed && tr14.max_error < 1.0e-10)

        crem_res = map(crem_cases) do c
            tc_mc = @elapsed MCc = multiprojective_witness_collection(
                c.F_c, c.m_dim;
                groups = c.groups, seed = 310 + c.m_dim, workers
            )
            tc_tr = @elapsed trc = multiprojective_trace_test(MCc; seed = 320 + c.m_dim, workers)
            dc = degrees(MCc)
            expc = Dict((i, c.m_dim - i) => binomial(c.m_dim, i) for i in 0:c.m_dim)
            ok_m = (dc == expc && trc.passed && trc.max_error < 1.0e-10)
            (; m_dim = c.m_dim, dc, trc, tc_mc, tc_tr, ok_m)
        end
        (; degs14, tr14, t14_mc, t14_tr, ok14, crem_res)
    end
    v = m.value

    segre14 = sum(binomial(3, k[1]) * val for (k, val) in v.degs14)
    ordered14 = Tuple(v.degs14[(3 - i, i)] for i in 0:3)
    println("  LRS Ex. 14 (ℙ⁴×ℙ⁴ conormal, dim 3):")
    println("    Multidegrees   : $ordered14  (sum=$(sum(values(v.degs14))) vs Segre=$segre14)  ($(fmt_sec(v.t14_mc)))")
    println("    LRS Alg. 18    : passed=$(v.tr14.passed), max_err=$(@sprintf("%.1e", v.tr14.max_error)), paths=$(v.tr14.tracked_paths)  ($(fmt_sec(v.t14_tr)))  [$(status_tag(v.ok14))]")

    ok_crem = true
    for cr in v.crem_res
        ok_crem &= cr.ok_m
        seg_c = binomial(2 * cr.m_dim, cr.m_dim)
        ordered_c = Tuple(cr.dc[(i, cr.m_dim - i)] for i in 0:cr.m_dim)
        println("  LRS Ex. 11 (Cremona ℙ^$(cr.m_dim)×ℙ^$(cr.m_dim), dim $(cr.m_dim)):")
        println("    Multidegrees   : $ordered_c  (sum=$(sum(values(cr.dc))) vs Segre=$seg_c)  ($(fmt_sec(cr.tc_mc)))")
        println("    LRS Alg. 18    : passed=$(cr.trc.passed), max_err=$(@sprintf("%.1e", cr.trc.max_error)), paths=$(cr.trc.tracked_paths)  ($(fmt_sec(cr.tc_tr)))  [$(status_tag(cr.ok_m))]")
    end

    ok = v.ok14 && ok_crem
    print_timing_line(m, ok)
    return (;
        name = "multiproj", ok, median = m.median, min = m.min, max = m.max,
        runs = m.runs, detail = "Ex14=$ordered14, Cremona m=3,4 passed=$ok_crem",
    )
end

##########################################################################
## 4. Brysiewicz (2018) §5.2: Algebraic Vision 3×2×2 Multiview Tensor
##########################################################################

function run_vision(; workers::Int = Threads.nthreads(), warmup::Int = 1, runs::Int = 3)
    heading(
        "4. Brysiewicz (2018) §5.2 — Algebraic Vision 3×2×2 Multiview Tensor",
        "F: ℂ²⁸ -> ℂ¹² (17D fibers, deg 6)   ·   12,376 dense monomials -> 66 via G=S₃×S₂×S₂ New(X)"
    )

    @var a[1:4, 1:3] b[1:4, 1:2] c[1:4, 1:2]
    src_vars = vcat(vec(a), vec(b), vec(c))
    idx_tuples = [(i, j, k) for i in 1:3 for j in 1:2 for k in 1:2]
    tuple_to_pos = Dict(t => p for (p, t) in enumerate(idx_tuples))

    minors12 = Expression[]
    for (i, j, k) in idx_tuples
        mat = Matrix{Expression}(undef, 4, 4)
        col_idx = 0
        for ii in 1:3
            ii == i && continue
            col_idx += 1
            for r in 1:4
                mat[r, col_idx] = a[r, ii]
            end
        end
        for jj in 1:2
            jj == j && continue
            col_idx += 1
            for r in 1:4
                mat[r, col_idx] = b[r, jj]
            end
        end
        for kk in 1:2
            kk == k && continue
            col_idx += 1
            for r in 1:4
                mat[r, col_idx] = c[r, kk]
            end
        end
        @assert col_idx == 4
        push!(minors12, det(mat))
    end
    π_vis = PolynomialMap(System(minors12, src_vars))

    # Symmetry generators of G = S₃ × S₂ × S₂ acting on the 12 coordinates (i, j, k)
    perm_a12 = [tuple_to_pos[(i == 1 ? 2 : i == 2 ? 1 : 3, j, k)] for (i, j, k) in idx_tuples]
    perm_a123 = [tuple_to_pos[(mod1(i + 1, 3), j, k)] for (i, j, k) in idx_tuples]
    perm_b12 = [tuple_to_pos[(i, 3 - j, k)] for (i, j, k) in idx_tuples]
    perm_c12 = [tuple_to_pos[(i, j, 3 - k)] for (i, j, k) in idx_tuples]
    sym_G = [perm_a12, perm_a123, perm_b12, perm_c12]
    @var z[1:12]
    z_vars = collect(z)

    m = measure_runs(; warmup, runs) do _
        t_pw = @elapsed PW = pseudo_witness_set(π_vis; seed = 401, workers)
        t_np = @elapsed NP = newton_polytope(PW; symmetries = sym_G, seed = 402, max_queries = 400, workers)
        t_lat = @elapsed E_lat = polytope_lattice_points(NP)
        t_imp = @elapsed begin
            T_vis = numerical_hilbert_function(
                PW, 6; homogeneous = true, polytope = NP,
                oversample = 2.0, n_verify = 20, seed = 403, workers
            )
            eq_vis = extract_image_equations(T_vis, z_vars; exact = :lll, seed = 404)
        end
        (; PW, NP, n_lat = size(E_lat, 2), T_vis, eq_vis, t_pw, t_np, t_lat, t_imp)
    end
    v = m.value

    n_nonzero = isnothing(v.eq_vis.exact_coefficients) ? 0 : count(!=(0), v.eq_vis.exact_coefficients[:, 1])
    ok = (
        image_dim(v.PW) == 11 && fiber_dim(v.PW) == 17 && degree(v.PW) == 6 &&
            v.PW.trace_status === :heuristic_complete &&
            v.NP.affine_dim == 7 && length(v.NP.vertices) == 60 && v.n_lat == 66 &&
            v.T_vis.hilbert_ideal_dim == 1 && v.eq_vis.verified
    )
    println("  Pseudo-witness   : $(v.PW)  (trace_err = $(@sprintf("%.1e", v.PW.trace_error)), $(fmt_sec(v.t_pw)))")
    println("  Newton polytope  : $(v.NP)  ($(fmt_sec(v.t_np)))")
    println("  Lattice points   : $(v.n_lat) monomials (vs 12,376 dense deg-6!)  ($(fmt_sec(v.t_lat)))")
    println("  Hilbert fn pruned: dim I₆ = $(v.T_vis.hilbert_ideal_dim) / $(v.n_lat) monomials  (SVD gap = $(round(v.T_vis.gap_ratio; sigdigits = 2)))")
    println("  Exact LLL eq     : verified=$(v.eq_vis.verified), nonzero_terms=$n_nonzero, max_res=$(@sprintf("%.1e", v.eq_vis.max_verification_residual)) on $(v.eq_vis.n_verification_points) pts  ($(fmt_sec(v.t_imp)))")
    print_timing_line(m, ok)
    return (;
        name = "vision", ok, median = m.median, min = m.min, max = m.max,
        runs = m.runs, detail = "deg=$(degree(v.PW)), fib=$(fiber_dim(v.PW)), New=$(v.NP.affine_dim)D/$(length(v.NP.vertices))v/$(v.n_lat)lat/$(v.NP.queries)q, LLL=$(v.eq_vis.verified)",
    )
end

##########################################################################
## 5. Hauenstein-Sommese §4.3 & Brysiewicz §5.1: Lüroth Quartics (deg 54)
##########################################################################

function build_luroth_map()
    # 5 linear forms ℓ_k(x,y,z) = c[k,1]*x + c[k,2]*y + c[k,3]*z
    # Q(x,y,z) = ∑_{j=1}^5 ∏_{k != j} ℓ_k(x,y,z) -> 15 coefficients of degree-4 ternary quartic!
    @var c[1:5, 1:3]
    c_vars = vec(c)
    monoms = NTuple{3, Int}[]
    for i in 4:-1:0, j in (4 - i):-1:0
        push!(monoms, (i, j, 4 - i - j))
    end
    @assert length(monoms) == 15
    mon_idx = Dict(m => idx for (idx, m) in enumerate(monoms))

    function multiply_linear(poly_dict::Dict{NTuple{3, Int}, Expression}, k::Int)
        out = Dict{NTuple{3, Int}, Expression}()
        lin = ((1, 0, 0) => Expression(c[k, 1]), (0, 1, 0) => Expression(c[k, 2]), (0, 0, 1) => Expression(c[k, 3]))
        for (m, val) in poly_dict
            for (dm, lv) in lin
                nm = (m[1] + dm[1], m[2] + dm[2], m[3] + dm[3])
                out[nm] = haskey(out, nm) ? (out[nm] + val * lv) : (val * lv)
            end
        end
        return out
    end

    total = Dict{NTuple{3, Int}, Expression}(m => zero(Expression) for m in monoms)
    for j in 1:5
        prod_d = Dict{NTuple{3, Int}, Expression}((0, 0, 0) => one(Expression))
        for k in 1:5
            k == j && continue
            prod_d = multiply_linear(prod_d, k)
        end
        for (m, val) in prod_d
            total[m] = total[m] + val
        end
    end
    out_exprs = Expression[total[m] for m in monoms]
    π_lur = PolynomialMap(System(out_exprs, c_vars))
    return (; π_lur, monoms, mon_idx, c_vars)
end

function quartic_vec(mon_idx::Dict{NTuple{3, Int}, Int}, pairs::Vector{Pair{NTuple{3, Int}, Float64}})
    v = zeros(ComplexF64, 15)
    for (m, val) in pairs
        v[mon_idx[m]] += val
    end
    return v
end

function run_luroth(;
        workers::Int = Threads.nthreads(), warmup::Int = 1, runs::Int = 3,
        progress = TerminalProgress(interval = 0.05)
    )
    heading(
        "5. Hauenstein-Sommese (2013) §4.3 & Brysiewicz (2018) §5.1 — Lüroth Quartics (deg 54)",
        "F: ℂ¹⁵ -> ℂ¹⁵ (1D fiber, deg 54, unknown poly)   ·   Table 3 membership (incl. mult-16 q₆) & polytope bounds"
    )

    t_build = @elapsed lur = build_luroth_map()
    println("  Build map        : $(fmt_sec(t_build))")
    flush(stdout)

    # Hauenstein-Sommese §4.3 Table 3: 6 test plane quartics
    mi = lur.mon_idx
    q1 = quartic_vec(mi, [(4, 0, 0) => 1.0, (0, 4, 0) => 1.0, (0, 0, 4) => 1.0, (2, 2, 0) => 2.0, (2, 0, 2) => 2.0, (0, 2, 2) => 2.0])
    q2 = quartic_vec(mi, [(4, 0, 0) => 25.0, (0, 4, 0) => 25.0, (0, 0, 4) => 25.0, (2, 2, 0) => -34.0, (2, 0, 2) => -34.0, (0, 2, 2) => -34.0])
    q3 = quartic_vec(mi, [(3, 1, 0) => 1.0, (0, 3, 1) => 1.0, (1, 0, 3) => 1.0])
    q4 = quartic_vec(mi, [(4, 0, 0) => 2.0, (0, 4, 0) => 1.0, (0, 0, 4) => 1.0, (2, 2, 0) => -3.0, (2, 0, 2) => -3.0, (0, 2, 2) => 1.0])
    q5 = quartic_vec(
        mi, [
            (3, 1, 0) => 1.0, (3, 0, 1) => 1.0, (2, 2, 0) => 3.0, (2, 1, 1) => 10.0, (2, 0, 2) => 4.0,
            (1, 3, 0) => 2.0, (1, 2, 1) => 13.0, (1, 1, 2) => 16.0, (1, 0, 3) => 3.0,
            (0, 3, 1) => 2.0, (0, 2, 2) => 5.0, (0, 1, 3) => 3.0,
        ]
    )
    q6 = quartic_vec(mi, [(3, 1, 0) => 1.0, (2, 0, 2) => 1.0, (1, 0, 3) => 1.0])

    tests = [
        ("q1 = (x²+y²+z²)²", q1, false),
        ("q2 = Edge quartic", q2, false),
        ("q3 = Klein quartic", q3, false),
        ("q4 = Vinnikov curve", q4, false),
        ("q5 = Ottaviani Lüroth", q5, true),
        ("q6 = x³y+x²z²+xz³ (mult-16 closure!)", q6, true),
    ]
    bound_checks = [((4, 0, 0), 18), ((3, 1, 0), 24), ((2, 2, 0), 28), ((2, 1, 1), 32)]

    m = measure_runs(; warmup, runs) do show_prog
        t_pw = @elapsed PW = pseudo_witness_set(
            lur.π_lur; seed = 501, workers,
            max_loops_no_progress = 6, max_loops = 120,
            progress = show_prog ? progress : false
        )

        mem_rows = NamedTuple[]
        mem_ok = true
        t_mem = @elapsed for (lbl, qv, expected_in) in tests
            t_q = @elapsed res = pseudo_membership(PW, qv; mode = :closure, seed = 510, workers)
            got_in = res.in_closure === true
            pass_q = (got_in == expected_in)
            mem_ok &= pass_q
            push!(mem_rows, (; lbl, status = res.status, in_closure = res.in_closure, t_q, pass_q))
        end

        np_rows = NamedTuple[]
        np_ok = true
        t_np = @elapsed begin
            O_np = newton_polytope_oracle(PW; seed = 520, workers)
            rng_np = Random.Xoshiro(521)
            for (mon, exp_max) in bound_checks
                idx_m = mi[mon]
                ω = zeros(Float64, 15); ω[idx_m] = 1.0
                ω .+= 1.0e-3 .* randn(rng_np, 15)
                r_np = query_newton_polytope(O_np, ω; workers)
                got_max = isnothing(r_np.vertex) ? -1 : r_np.vertex[idx_m]
                pass_b = (got_max == exp_max)
                np_ok &= pass_b
                push!(np_rows, (; mon, got_max, exp_max, status = r_np.status, pass_b))
            end
        end
        (; PW, t_pw, t_mem, t_np, mem_rows, mem_ok, np_rows, np_ok)
    end
    v = m.value

    println("  Pseudo-witness   : $(v.PW)  (trace_err = $(@sprintf("%.1e", v.PW.trace_error)), $(fmt_sec(v.t_pw)))")
    println("  HS §4.3 Table 3 membership tests (54 paths each, total $(fmt_sec(v.t_mem))):")
    for r in v.mem_rows
        println("    $(rpad(r.lbl, 40)) -> $(rpad(string(r.status), 18)) in_closure=$(rpad(string(r.in_closure), 6)) ($(fmt_sec(r.t_q))) [$(status_tag(r.pass_q))]")
    end
    println("  Brysiewicz §5.1 coordinate bounds via polytope oracle (total $(fmt_sec(v.t_np))):")
    for r in v.np_rows
        println("    max exponent of q_$(r.mon) : got $(r.got_max) (expected $(r.exp_max), status=$(r.status))  [$(status_tag(r.pass_b))]")
    end
    ok = (
        image_dim(v.PW) == 14 && fiber_dim(v.PW) == 1 && degree(v.PW) == 54 &&
            v.PW.trace_status === :heuristic_complete && v.mem_ok && v.np_ok
    )
    print_timing_line(m, ok)
    return (;
        name = "luroth", ok, median = m.median, min = m.min, max = m.max,
        runs = m.runs, detail = "deg=$(degree(v.PW)), PW=$(fmt_sec(v.t_pw)), Table3=$(v.mem_ok), NPbounds=$(v.np_ok)",
    )
end

##########################################################################
## 6. Chen & Kileel (2019) Ex. 5: Secant Variety σ₂((ℙ¹)⁵) ⊂ ℙ³¹ (deg 3,256)
##########################################################################

function run_secant(;
        workers::Int = Threads.nthreads(), warmup::Int = 1, runs::Int = 3,
        progress = TerminalProgress(interval = 0.05)
    )
    heading(
        "6. Chen & Kileel (2019) Ex. 5 — Secant Variety σ₂((ℙ¹)⁵) ⊂ ℙ³¹ (deg 3,256)",
        "F: ℂ¹² -> ℂ³² (dim 12 cone, deg 3,256)   ·   M2 ref: 336.7 s (2 threads); symbolic impossible"
    )

    @var a[1:5] b[1:5] t0 t1
    src_vars = vcat(collect(a), collect(b), [t0, t1])
    out_exprs = Expression[]
    for mask in 0:31
        p1 = one(Expression)
        p2 = one(Expression)
        for bit in 0:4
            if (mask >> bit) & 1 == 1
                p1 *= a[bit + 1]
                p2 *= b[bit + 1]
            end
        end
        push!(out_exprs, t0 * p1 + t1 * p2)
    end
    π_sec = PolynomialMap(System(out_exprs, src_vars))

    m = measure_runs(; warmup, runs) do show_prog
        pseudo_witness_set(
            π_sec; seed = 601, workers,
            max_loops_no_progress = 4, max_loops = 80, max_points = 10_000,
            progress = show_prog ? progress : false
        )
    end
    PW = m.value

    ok = (
        image_dim(PW) == 12 && fiber_dim(PW) == 0 && degree(PW) == 3256 &&
            PW.trace_status === :heuristic_complete && PW.trace_error < 1.0e-8
    )
    println("  Pseudo-witness   : $PW")
    println("  Degree           : $(degree(PW))  (expected 3256)")
    println("  DD trace error   : $(@sprintf("%.1e", PW.trace_error))  (status = $(PW.trace_status))")
    print_timing_line(m, ok)
    return (;
        name = "secant", ok, median = m.median, min = m.min, max = m.max,
        runs = m.runs, detail = "deg=$(degree(PW))/3256, trace=$(@sprintf("%.1e", PW.trace_error))",
    )
end

function parse_args(args)
    modes = String[]
    workers = Threads.nthreads()
    warmup = 1
    runs = 3
    use_progress = true
    for a in args
        if a in ("ah70", "genus4", "multiproj", "vision", "luroth", "secant", "all")
            push!(modes, a)
        elseif startswith(a, "--workers=")
            workers = parse(Int, split(a, "="; limit = 2)[2])
        elseif startswith(a, "--warmup=")
            warmup = parse(Int, split(a, "="; limit = 2)[2])
        elseif startswith(a, "--runs=")
            runs = parse(Int, split(a, "="; limit = 2)[2])
        elseif a == "--no-warmup"
            warmup = 0
        elseif a == "--no-progress"
            use_progress = false
        elseif a == "--progress"
            use_progress = true
        else
            error("Unknown argument: $a\nUsage: julia --project=. -t 8 benchmarks/nag/pseudo_witness.jl [ah70|genus4|multiproj|vision|luroth|secant|all] [--workers=N] [--warmup=1] [--runs=3] [--no-progress]")
        end
    end
    isempty(modes) && push!(modes, "all")
    if "all" in modes
        modes = ["ah70", "genus4", "multiproj", "vision", "luroth", "secant"]
    end
    return (; modes, workers, warmup, runs, use_progress)
end

function main(args = ARGS)
    BLAS.set_num_threads(1)
    cfg = parse_args(args)
    prog = cfg.use_progress ? TerminalProgress(interval = 0.05) : false
    println("Running general pseudo-witness benchmarks: workers=$(cfg.workers) (nthreads=$(Threads.nthreads())), warmup=$(cfg.warmup), runs=$(cfg.runs)")
    flush(stdout)

    results = NamedTuple[]
    for m in cfg.modes
        if m == "ah70"
            push!(results, run_ah70(; workers = cfg.workers, warmup = cfg.warmup, runs = cfg.runs))
        elseif m == "genus4"
            push!(results, run_genus4(; workers = cfg.workers, warmup = cfg.warmup, runs = cfg.runs))
        elseif m == "multiproj"
            push!(results, run_multiproj(; workers = cfg.workers, warmup = cfg.warmup, runs = cfg.runs))
        elseif m == "vision"
            push!(results, run_vision(; workers = cfg.workers, warmup = cfg.warmup, runs = cfg.runs))
        elseif m == "luroth"
            push!(results, run_luroth(; workers = cfg.workers, warmup = cfg.warmup, runs = cfg.runs, progress = prog))
        elseif m == "secant"
            push!(results, run_secant(; workers = cfg.workers, warmup = cfg.warmup, runs = cfg.runs, progress = prog))
        end
    end

    println("\n  ══════════════════════════════════════════════════════════════════════════════════════════")
    println("  General Pseudo-Witness Benchmark Summary (workers=$(cfg.workers), warmup=$(cfg.warmup), runs=$(cfg.runs))")
    println("  ══════════════════════════════════════════════════════════════════════════════════════════")
    @printf("    %-11s  %-6s  %9s  %9s  %9s   %s\n", "Benchmark", "Status", "Median", "Min", "Max", "Detail")
    println("    " * "─"^86)
    for r in results
        @printf(
            "    %-11s  %-6s  %9s  %9s  %9s   %s\n",
            r.name, status_tag(r.ok), fmt_sec(r.median), fmt_sec(r.min), fmt_sec(r.max), r.detail
        )
    end
    println("  ══════════════════════════════════════════════════════════════════════════════════════════\n")
    return flush(stdout)
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end

end # module
