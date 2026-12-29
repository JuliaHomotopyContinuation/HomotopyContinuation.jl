using Test
using HomotopyContinuation
using Arblib
using MultiFloats
using LinearAlgebra
using Random

using HomotopyContinuation.ModelKit: CDisk, DDDisk, TaylorModel3, NODISK, NODDDISK, ComplexDF64,
    abs_up, abs_down, dd_abs_up, dd_abs_down, disk_mag, dddisk_mag,
    mul_0_alpha, mul_01, mul_pm1, eval_tm_range, eval_tm_range_centered, eval_tm_at,
    arb_tm_interpreter, instruction_sequence, interpreter, execute!

@testset "Certified path, enclosure and loop displays" begin
    hc = HomotopyContinuation
    plain(x) = sprint(show, MIME"text/plain"(), x)
    a = CertifiedBox(ComplexF64[1], [1.0e-14], [1.0e-11])
    center = Acb(1; prec = 128)
    outer = hc.CertifiedPathTracking._make_inner_uniq_acb(center, 1.0e-23)
    b = hc.CertifiedPathTracking._disk_box_from_arb_vec([center], [outer], 0)
    @test only(b.uniqueness_radius) == 0
    @test occursin("Arb (128 bits)", sprint(show, b))
    @test occursin("Float64 uniqueness bound rounded down to zero", plain(b))
    @test occursin("uniqueness_arb", plain(b))
    c = CertifiedPathResult(true, :certified, a, b, 599, 1, :mixed_dd, 106, 0, nothing)
    f = CertifiedPathResult(false, :start_uncertified, a, a, 0, 0, :arb, 1024, 0, nothing)
    @test occursin("599 accepted, 1 rejected", sprint(show, c))
    details = plain(c)
    @test occursin("peak tracking arithmetic → Mixed double-double (106 bits)", details)
    @test occursin("start enclosure → Float64 (53 bits)", details)
    @test occursin("endpoint enclosure → Arb (128 bits)", details)
    @test !occursin("enclosure", plain(f)) && !occursin("1024 bits", plain(f))
    paths = plain([c, f])
    @test occursin("Path", paths) && occursin(r"2 │ +Start uncertified", paths)
    ctx = IOContext(IOBuffer(), :limit => true, :displaysize => (10, 80))
    @test occursin("16 more", sprint(show, MIME"text/plain"(), fill(c, 20); context = ctx))
    @test plain(CertifiedPathResult[]) == "CertifiedPathResult[]"

    skipped = CertifiedPathResult(false, :cancelled, a, a, 0, 0, :cdisk, 53, 0, nothing)
    loop = CertifiedMonodromyLoop(true, :certified, [2, 1], [a, b], [c, skipped], 599, 1, 2)
    @test occursin("inferred destination → path 2 → 1", plain(loop))
    @test occursin("certified paths → 1", plain(loop))
    loops = plain([loop])
    @test all(col -> occursin(col, loops), ("Loop", "Degree", "Status", "Paths certified", "Endpoints matched"))
    @test occursin(r"1 │ +2 │ +Certified\* │ +1 │ +1", loops)
    @test !occursin("599", loops) && !occursin("599", repr(loop))
    @test occursin("599 / 1", plain(loop))
    unmatched = CertifiedMonodromyLoop(false, :matching_failed, [2, 0], [a, b], [c, c], 1198, 2, 0)
    @test occursin(r"Matching failed │ +2 │ +1", plain([unmatched]))
    @test occursin("* One destination was inferred.", loops)
    sep = hc.StrandSeparation(true, 1, 0.0, 1.0, 1, 2, :real, :gt)
    @test occursin("real parts → strand 1 > strand 2", plain(sep))
end

###############################################################################
## Zero-Dependency Exact JSON & Arbitrary-Precision Expression Parser
## (Preserves 300-digit decimals & huge Rational{BigInt} without Float64 loss)
###############################################################################

function _parse_json_ws(s::AbstractString, i::Int)
    n = ncodeunits(s)
    while i <= n && (codeunit(s, i) in (UInt8(' '), UInt8('\t'), UInt8('\r'), UInt8('\n')))
        i += 1
    end
    return i
end

function _parse_json_str(s::AbstractString, i::Int)
    @assert codeunit(s, i) == UInt8('"')
    i += 1
    buf = IOBuffer()
    n = ncodeunits(s)
    while i <= n
        c = codeunit(s, i)
        if c == UInt8('"')
            return (String(take!(buf)), i + 1)
        elseif c == UInt8('\\')
            i += 1
            e = codeunit(s, i)
            if e == UInt8('n')
                write(buf, '\n')
            elseif e == UInt8('t')
                write(buf, '\t')
            elseif e == UInt8('r')
                write(buf, '\r')
            else
                write(buf, Char(e))
            end
            i += 1
        else
            write(buf, c)
            i += 1
        end
    end
    error("unterminated JSON string")
end

function _parse_json_val(s::AbstractString, i::Int)
    i = _parse_json_ws(s, i)
    c = codeunit(s, i)
    if c == UInt8('"')
        return _parse_json_str(s, i)
    elseif c == UInt8('[')
        arr = Any[]
        i = _parse_json_ws(s, i + 1)
        if codeunit(s, i) == UInt8(']')
            return (arr, i + 1)
        end
        while true
            v, i = _parse_json_val(s, i)
            push!(arr, v)
            i = _parse_json_ws(s, i)
            if codeunit(s, i) == UInt8(']')
                return (arr, i + 1)
            end
            @assert codeunit(s, i) == UInt8(',')
            i += 1
        end
    elseif c == UInt8('{')
        obj = Dict{String, Any}()
        i = _parse_json_ws(s, i + 1)
        if codeunit(s, i) == UInt8('}')
            return (obj, i + 1)
        end
        while true
            i = _parse_json_ws(s, i)
            k, i = _parse_json_str(s, i)
            i = _parse_json_ws(s, i)
            @assert codeunit(s, i) == UInt8(':')
            v, i = _parse_json_val(s, i + 1)
            obj[k] = v
            i = _parse_json_ws(s, i)
            if codeunit(s, i) == UInt8('}')
                return (obj, i + 1)
            end
            @assert codeunit(s, i) == UInt8(',')
            i += 1
        end
    else
        # number / bool / null token
        j = i
        n = ncodeunits(s)
        while j <= n && !(codeunit(s, j) in (UInt8(','), UInt8(']'), UInt8('}'), UInt8(' '), UInt8('\t'), UInt8('\r'), UInt8('\n')))
            j += 1
        end
        return (String(SubString(s, i, j - 1)), j)
    end
end

_parse_json(s::AbstractString) = first(_parse_json_val(s, 1))

# Parse decimal / scientific / integer string to exact Rational{BigInt}
function _parse_exact_decimal(tok::AbstractString)::Rational{BigInt}
    # Split optional exponent e/E
    e_pos = findfirst(c -> c == 'e' || c == 'E', tok)
    mant, exp10 = if e_pos === nothing
        (tok, 0)
    else
        (tok[1:(e_pos - 1)], parse(Int, tok[(e_pos + 1):end]))
    end
    dot_pos = findfirst('.', mant)
    num_big, frac_digits = if dot_pos === nothing
        (parse(BigInt, mant), 0)
    else
        int_part = mant[1:(dot_pos - 1)]
        frac_part = mant[(dot_pos + 1):end]
        (parse(BigInt, int_part * frac_part), length(frac_part))
    end
    net_exp = exp10 - frac_digits
    if net_exp >= 0
        return (num_big * big(10)^net_exp) // big(1)
    else
        return num_big // (big(10)^(-net_exp))
    end
end

# Exact recursive-descent parser for algpath expressions & complex rationals
mutable struct _ExprParser
    s::String
    i::Int
    n::Int
    sym_map::Dict{String, Any}
end

function _skip_ws!(p::_ExprParser)
    while p.i <= p.n && (codeunit(p.s, p.i) in (UInt8(' '), UInt8('\t'), UInt8('\r'), UInt8('\n')))
        p.i += 1
    end
    return
end

_peek(p::_ExprParser) = p.i <= p.n ? Char(codeunit(p.s, p.i)) : '\0'

function _parse_add!(p::_ExprParser)
    v = _parse_mul!(p)
    while true
        _skip_ws!(p)
        c = _peek(p)
        if c == '+'
            p.i += 1
            v = v + _parse_mul!(p)
        elseif c == '-'
            p.i += 1
            v = v - _parse_mul!(p)
        else
            return v
        end
    end
    return
end

function _parse_mul!(p::_ExprParser)
    v = _parse_unary!(p)
    while true
        _skip_ws!(p)
        c = _peek(p)
        if c == '*'
            p.i += 1
            v = v * _parse_unary!(p)
        elseif c == '/'
            p.i += 1
            rhs = _parse_unary!(p)
            if v isa Union{Integer, Rational, Complex{<:Union{Integer, Rational}}} &&
                    rhs isa Union{Integer, Rational, Complex{<:Union{Integer, Rational}}}
                v = v // rhs
            else
                v = v / rhs
            end
        else
            return v
        end
    end
    return
end

function _parse_unary!(p::_ExprParser)
    _skip_ws!(p)
    c = _peek(p)
    if c == '+'
        p.i += 1
        return _parse_unary!(p)
    elseif c == '-'
        p.i += 1
        return -_parse_unary!(p)
    end
    return _parse_pow!(p)
end

function _parse_pow!(p::_ExprParser)
    v = _parse_atom!(p)
    _skip_ws!(p)
    if _peek(p) == '^'
        p.i += 1
        e = _parse_unary!(p)
        return v^Int(e)
    end
    return v
end

function _parse_atom!(p::_ExprParser)
    _skip_ws!(p)
    c = _peek(p)
    if c == '('
        p.i += 1
        v = _parse_add!(p)
        _skip_ws!(p)
        @assert _peek(p) == ')' "expected ')' at pos $(p.i) in $(p.s)"
        p.i += 1
        return v
    elseif isdigit(c) || c == '.'
        start = p.i
        while p.i <= p.n && (isdigit(Char(codeunit(p.s, p.i))) || codeunit(p.s, p.i) == UInt8('.'))
            p.i += 1
        end
        if p.i <= p.n && (codeunit(p.s, p.i) in (UInt8('e'), UInt8('E')))
            p.i += 1
            if p.i <= p.n && (codeunit(p.s, p.i) in (UInt8('+'), UInt8('-')))
                p.i += 1
            end
            while p.i <= p.n && isdigit(Char(codeunit(p.s, p.i)))
                p.i += 1
            end
        end
        return _parse_exact_decimal(SubString(p.s, start, p.i - 1))
    elseif isletter(c) || c == '_'
        start = p.i
        while p.i <= p.n && (isletter(Char(codeunit(p.s, p.i))) || isdigit(Char(codeunit(p.s, p.i))) || codeunit(p.s, p.i) == UInt8('_'))
            p.i += 1
        end
        name = String(SubString(p.s, start, p.i - 1))
        if name == "I"
            return Complex{Rational{BigInt}}(0 // big(1), 1 // big(1))
        end
        return p.sym_map[name]
    else
        error("unexpected char '$c' at pos $(p.i) in $(p.s)")
    end
end

function parse_exact_expr(s::AbstractString, sym_map::Dict{String, Any})
    p = _ExprParser(String(s), 1, ncodeunits(s), sym_map)
    v = _parse_add!(p)
    _skip_ws!(p)
    @assert p.i > p.n "trailing chars at pos $(p.i) in $s"
    return v
end

function load_algpath_json(path::AbstractString)
    data = _parse_json(read(path, String))
    var_names = String[String(v) for v in data["variables"]]
    par_names = String[String(p) for p in data["parameters"]]
    vars = ModelKit.Variable[ModelKit.Variable(Symbol(v)) for v in var_names]
    pars = ModelKit.Variable[ModelKit.Variable(Symbol(p)) for p in par_names]
    sym_map = Dict{String, Any}()
    for (nm, v) in zip(var_names, vars)
        sym_map[nm] = ModelKit.Expression(v)
    end
    for (nm, p) in zip(par_names, pars)
        sym_map[nm] = ModelKit.Expression(p)
    end
    exprs = ModelKit.Expression[ModelKit.Expression(parse_exact_expr(s, sym_map)) for s in data["system"]]
    F = ModelKit.System(exprs, vars, pars)

    num_map = Dict{String, Any}()
    path_pts = [Any[parse_exact_expr(entry, num_map) for entry in wp] for wp in data["path"]]
    fiber = [Any[parse_exact_expr(entry, num_map) for entry in pt] for pt in data["fiber"]]
    return (; F, path = path_pts, fiber, vars, pars)
end

const ALGPATH_DATA_DIR = joinpath(@__DIR__, "data", "algpath")

@testset "Certified Polydisk Path Tracking (WP-CERT1 .. WP-CERT5)" begin

    @testset "WP-CERT1: CDisk, DDDisk, and TaylorModel3 Soundness & Zero-Alloc" begin
        # 1. CDisk / DDDisk containment against dense boundary sampling
        z1 = 1.3 - 0.7im
        z2 = -0.4 + 2.1im
        d1 = CDisk(z1, 1.0e-4)
        d2 = CDisk(z2, 2.0e-4)
        dd1 = DDDisk(d1)
        dd2 = DDDisk(d2)
        for θ1 in range(0, 2π, length = 17), θ2 in range(0, 2π, length = 17)
            w1 = z1 + 1.0e-4 * cis(θ1)
            w2 = z2 + 2.0e-4 * cis(θ2)
            @test abs((w1 + w2) - (d1 + d2).m) <= (d1 + d2).r
            @test abs((w1 - w2) - (d1 - d2).m) <= (d1 - d2).r
            @test abs((w1 * w2) - (d1 * d2).m) <= (d1 * d2).r
            @test abs((w1 / w2) - (d1 / d2).m) <= (d1 / d2).r
            @test abs(exp(w1) - exp(d1).m) <= exp(d1).r
            @test abs(sin(w1) - sin(d1).m) <= sin(d1).r
            @test abs(cos(w1) - cos(d1).m) <= cos(d1).r
            @test abs(expm1(0.1 * w1) - expm1(CDisk(0.1) * d1).m) <= expm1(CDisk(0.1) * d1).r
            # DDDisk containment
            p_dd = dd1 * dd2
            @test abs((w1 * w2) - ComplexF64(p_dd.rh + p_dd.rl, p_dd.ih + p_dd.il)) <= p_dd.r
            q_dd = dd1 / dd2
            @test abs((w1 / w2) - ComplexF64(q_dd.rh + q_dd.rl, q_dd.ih + q_dd.il)) <= q_dd.r
        end

        # 2. Exact Rational{BigInt} and ComplexDF64 preservation
        q_tiny = 1 - 1 // big(10)^87
        dd_q = DDDisk(q_tiny)
        @test isfinite(dd_q) && dd_q.r < 1.0e-30
        x_df = ComplexDF64(Float64x2(1.0) + Float64x2(1.0e-22), Float64x2(-2.0) + Float64x2(3.0e-25))
        @test DDDisk(x_df).r == 0.0
        @test isfinite(CDisk(1 // big(10)^324))
        @test !isfinite(inv(CDisk(0.0, 0.1)))
        @test !isfinite(sqrt(CDisk(1.0, 0.0)))

        # 3. TaylorModel3 zero-allocation Interpreter execution (CDisk & DDDisk) + range soundness
        @var x y t
        F = System([x^3 - y * t + exp(x * t) - 1, y^2 + x / (2 + t) - q_tiny * t], [x, y], [t])
        seq = instruction_sequence(F)
        I_cd = interpreter(TaylorModel3{CDisk}, seq; variables = [:x, :y], parameters = [:t])
        I_dd = interpreter(TaylorModel3{DDDisk}, seq; variables = [:x, :y], parameters = [:t])

        xtm = [
            TaylorModel3(CDisk(0.5 + 0.2im), CDisk(0.1), CDisk(-0.02im), CDisk(0.005), CDisk(0.0, 1.0e-6)),
            TaylorModel3(CDisk(-0.3 + 0.4im), CDisk(-0.05im), CDisk(0.03), CDisk(-0.004), CDisk(0.0, 1.0e-6)),
        ]
        ptm = [TaylorModel3(CDisk(0.2), CDisk(0.3), zero(CDisk), zero(CDisk), zero(CDisk))]
        out = Vector{TaylorModel3{CDisk}}(undef, 2)
        execute!(out, I_cd, xtm, ptm)
        @test (@allocated execute!(out, I_cd, xtm, ptm)) == 0
        @test all(isfinite, out)

        xtm_dd = [
            TaylorModel3(DDDisk(0.5 + 0.2im), DDDisk(0.1), DDDisk(-0.02im), DDDisk(0.005), DDDisk(0.0, 0.0, 0.0, 0.0, 1.0e-6)),
            TaylorModel3(DDDisk(-0.3 + 0.4im), DDDisk(-0.05im), DDDisk(0.03), DDDisk(-0.004), DDDisk(0.0, 0.0, 0.0, 0.0, 1.0e-6)),
        ]
        ptm_dd = [TaylorModel3(DDDisk(0.2), DDDisk(0.3), zero(DDDisk), zero(DDDisk), zero(DDDisk))]
        out_dd = Vector{TaylorModel3{DDDisk}}(undef, 2)
        execute!(out_dd, I_dd, xtm_dd, ptm_dd)
        @test (@allocated execute!(out_dd, I_dd, xtm_dd, ptm_dd)) == 0
        @test all(isfinite, out_dd)

        for τ in range(0.0, 0.7, length = 15)
            xv = [eval_tm_at(xtm[1], CDisk(τ)).m, eval_tm_at(xtm[2], CDisk(τ)).m]
            tv = 0.2 + 0.3 * τ
            fv1 = xv[1]^3 - xv[2] * tv + exp(xv[1] * tv) - 1
            fv2 = xv[2]^2 + xv[1] / (2 + tv) - Float64(q_tiny) * tv
            r1 = eval_tm_range_centered(out[1], 0.7)
            r2 = eval_tm_range_centered(out[2], 0.7)
            @test abs(fv1 - r1.m) <= r1.r
            @test abs(fv2 - r2.m) <= r2.r
        end

        # 4. Arb 512-bit exact preservation of 1 - 10^-87
        @var z p
        F_tiny = System([z^2 + p * (1 - 1 // big(10)^87) - 1], [z], [p])
        I_arb = arb_tm_interpreter(instruction_sequence(F_tiny), [:z], [:p], 512)
        out_a = [TaylorModel3{Acb}(Acb(prec = 512))]
        execute!(out_a, I_arb, [TaylorModel3{Acb}(Acb(0, prec = 512))], [TaylorModel3{Acb}(Acb(1, prec = 512))])
        @test Bool(Arblib.isfinite(out_a[1].c0))
        @test abs(Float64(real(out_a[1].c0)) + 1.0e-87) < 1.0e-100
    end

    @testset "Certified products on both sides of the BLAS threshold" begin
        # The positive branch has x[i] = sqrt(p) for every coordinate.
        @var p
        for n in (27, 28)
            @var x[1:n]
            F = System([x[i]^2 - p + x[i] - x[mod1(i + 1, n)] for i in 1:n], x, [p])
            r = certify_path(F, ones(n), [1.0], [4.0])
            @test r.certified
            @test all(i -> abs(r.end_box.center[i] - 2) <= r.end_box.radius[i], 1:n)
        end
    end

    @testset "WP-CERT5: Curated algpath Fixtures (Precision, Projective, Loops, Singular, Braids)" begin
        # 1. prec_test.json (1 - 10^-87: certified cleanly via non-overlapping DDDisk expansion or Arb!)
        d_p1 = load_algpath_json(joinpath(ALGPATH_DATA_DIR, "prec_test.json"))
        res_p1 = certify_paths(d_p1.F, d_p1.fiber, d_p1.path; workers = 1, max_precision = 1024)
        @test length(res_p1) == 4
        @test all(r -> r.certified, res_p1)
        @test all(r -> r.max_tier !== :cdisk, res_p1)
        # Rigorously check every certified end_box encloses ±sqrt(10^-87) = ±3.1622776601683795e-44!
        true_mag = sqrt(1.0e-87)
        for (idx, r) in enumerate(res_p1)
            for j in 1:2
                sgn = real(d_p1.fiber[idx][j]) >= 0 ? 1.0 : -1.0
                @test abs(r.end_box.center[j] - sgn * true_mag) <= r.end_box.radius[j]
            end
        end
        # Also test a dense repeating-binary 87-digit rational (1/3 - 10^-87 vs 1/3, impossible in
        # 2-float DD) to verify genuine Arb escalation to >= 256 bits!
        @var px_d pt_d
        c_third_pinch = (1 // big(3)) - (1 // big(10)^87)
        F_arb256 = System([px_d^2 + pt_d * c_third_pinch - (1 // big(3))], [px_d], [pt_d])
        r_arb256 = certify_path(F_arb256, [sqrt(1 / 3)], [[0], [1]]; max_precision = 1024)
        @test r_arb256.certified
        @test r_arb256.max_tier === :arb && r_arb256.max_precision_bits >= 256

        # 2. prec_test_2.json (x0 -> 10^63, tests projective = true + Arb)
        d_p2 = load_algpath_json(joinpath(ALGPATH_DATA_DIR, "prec_test_2.json"))
        res_p2 = certify_paths(d_p2.F, d_p2.fiber, d_p2.path; projective = true, workers = 1, max_precision = 1024)
        @test length(res_p2) == 1
        @test res_p2[1].certified
        @test res_p2[1].chart_switches >= 1

        # 3. prec_test_3.json (huge 155-digit integer coefficient, x0 -> ~10^77.5)
        d_p3 = load_algpath_json(joinpath(ALGPATH_DATA_DIR, "prec_test_3.json"))
        res_p3 = certify_paths(d_p3.F, d_p3.fiber, d_p3.path; projective = true, workers = 1, max_precision = 1024)
        @test length(res_p3) == 1
        @test res_p3[1].certified

        # 4. 8T49-6.2_3.2.2.1_3.2.2.1-a-loop_0.json (300-digit fiber, 10^-324 coeffs, 11-segment loop!)
        # algpath 0-based convention res[j] = i is [5, 2, 1, 4, 3, 6, 0, 7]
        # Our 1-based convention perm[i] = j is the inverse:
        # 0->6, 1->2, 2->1, 3->4, 4->3, 5->0, 6->5, 7->7 => 1-based [7, 3, 2, 5, 4, 1, 6, 8]
        d_8t = load_algpath_json(joinpath(ALGPATH_DATA_DIR, "8T49-6.2_3.2.2.1_3.2.2.1-a-loop_0.json"))
        loop_8t = certify_monodromy_loop(d_8t.F, d_8t.fiber, d_8t.path; max_precision = 1024)
        @test loop_8t.certified
        @test loop_8t.permutation == [7, 3, 2, 5, 4, 1, 6, 8]

        # 5. multicross_2.json + certified braid strand separation (save_tubes = true)
        d_mc = load_algpath_json(joinpath(ALGPATH_DATA_DIR, "multicross_2.json"))
        loop_mc = certify_monodromy_loop(d_mc.F, d_mc.fiber, d_mc.path; save_tubes = true, workers = 1)
        @test loop_mc.certified
        # Around t = 0 once: -2 <-> 2 (1 <-> 4), -1 <-> 1 (2 <-> 3)
        @test loop_mc.permutation == [4, 3, 2, 1]
        seps = separate_strands(loop_mc; coordinate = 1)
        @test !isempty(seps)
        @test all(s -> s.certified, seps)
        # Verify complete coverage of [0, 1] for each piece and each strand pair
        for piece in 1:3, i in 1:3, j in (i + 1):4
            sub = filter(s -> s.piece == piece && s.strand_a == i && s.strand_b == j, seps)
            @test !isempty(sub)
            @test sub[1].t_start == 0.0
            @test sub[end].t_end == 1.0
            for k in 1:(length(sub) - 1)
                @test sub[k].t_end == sub[k + 1].t_start
            end
        end

        # 6. Loop fixtures: loop_2_2, loop_10_1, loop_100_1, example
        for fname in ("loop_2_2.json", "loop_10_1.json", "loop_100_1.json", "example.json")
            df = load_algpath_json(joinpath(ALGPATH_DATA_DIR, fname))
            lr = certify_monodromy_loop(df.F, df.fiber, df.path)
            @test lr.certified
            @test sort(lr.permutation) == collect(1:length(df.fiber))
        end

        # 7. Straight-line homotopy fixtures: 2-2_1, 3-3-3-3_1, 2-2-2-2-2-2_1, deg3-n4-l3
        for (fname, expected_n) in (
                ("2-2_1.json", 4),
                ("2-2-2-2-2-2_1.json", 64),
                ("3-3-3-3_1.json", 81),
                ("deg3-n4-l3.json", 81),
            )
            df = load_algpath_json(joinpath(ALGPATH_DATA_DIR, fname))
            @test length(df.fiber) == expected_n
            res = certify_paths(df.F, df.fiber, df.path)
            @test length(res) == expected_n
            @test all(r -> r.certified, res)
        end

        # 8. NEGATIVE TEST: deg3-n4-l3-SINGULAR.json MUST fail cleanly (ZERO false positives!)
        d_sing = load_algpath_json(joinpath(ALGPATH_DATA_DIR, "deg3-n4-l3-SINGULAR.json"))
        # Test a subset + full check with bounded max_steps & max_precision so test runs quickly
        res_sing = certify_paths(
            d_sing.F, d_sing.fiber[1:8], d_sing.path;
            max_steps = 400, max_precision = 256
        )
        @test any(r -> !r.certified, res_sing)
        @test all(r -> r.certified || r.return_code in (:singular, :precision_exhausted, :step_limit), res_sing)
    end

    @testset "WP-CERT2: Adversarial Path Tests (Pinch Trap, Multi-Scale 12-Decade, Wilkinson-14)" begin
        # 1. Near-singular pinch trap: x^2 - (t - 0.5)^2 - 1e-10 = 0
        @var x t
        F_pinch = System([x^2 - (t - 1 // 2)^2 - 1 // big(10)^10], [x], [t])
        x0_p = [sqrt(0.25 + 1.0e-10)]
        r_pinch = certify_path(F_pinch, x0_p, [0.0], [1.0])
        @test r_pinch.certified
        @test abs(r_pinch.end_box.center[1] - sqrt(0.25 + 1.0e-10)) < 1.0e-12

        # 2. Extreme pinch traps: 10^-24 (tracks cleanly) & 10^-36 (forces DD/Arb escalation!)
        F_pinch24 = System([x^2 - (t - 1 // 2)^2 - 1 // big(10)^24], [x], [t])
        r_pinch24 = certify_path(F_pinch24, [0.5], [0.0], [1.0]; max_precision = 512)
        @test r_pinch24.certified
        F_pinch36 = System([x^2 - (t - 1 // 2)^2 - 1 // big(10)^36], [x], [t])
        r_pinch36 = certify_path(F_pinch36, [0.5], [0.0], [1.0]; max_precision = 512)
        @test r_pinch36.certified
        @test r_pinch36.max_tier in (:mixed_dd, :dddisk, :arb)

        # 3. 12-decade multi-scale anisotropic system: x1^2 - (1 + t), (1e12*x2)^2 - (1 + 2t)
        @var x1 x2
        F_ms = System([x1^2 - (1 + t), (big(10)^12 * x2)^2 - (1 + 2 * t)], [x1, x2], [t])
        r_ms = certify_path(F_ms, [1.0, 1.0e-12], [0.0], [1.0])
        @test r_ms.certified
        @test r_ms.max_tier === :cdisk # Anisotropic polydisk handles 12 decades in Float64!
        @test abs(r_ms.end_box.center[1] - sqrt(2.0)) < 1.0e-12
        @test abs(r_ms.end_box.center[2] - sqrt(3.0) * 1.0e-12) < 1.0e-24

        # 4. Wilkinson-14 homotopy: prod_{k=1}^14 (x - k) - t * 1e-8 * x^13 = 0
        @var w
        wilk = prod(w - k for k in 1:14) - t * (1 // big(10)^8) * w^13
        F_wilk = System([wilk], [w], [t])
        # Track root near w = 10 (cond ~ 10^10)
        r_wilk = certify_path(F_wilk, [10.0], [0.0], [1.0]; max_precision = 512)
        @test r_wilk.certified

        # 5. Transcendental holomorphic homotopy: exp(x) - (1 + t) = 0
        F_exp = System([exp(x) - (1 + t)], [x], [t])
        r_exp = certify_path(F_exp, [0.0], [0.0], [1.0])
        @test r_exp.certified
        @test abs(r_exp.end_box.center[1] - log(2.0)) < 1.0e-12

        # 6. Preconditioner :secant1 option
        r_sec = certify_path(F_pinch, x0_p, [0.0], [1.0]; preconditioner = :secant1)
        @test r_sec.certified

        # 7. Multi-threaded regression test (workers = 4 on both certify_paths and certify_monodromy_loop)
        d_mt = load_algpath_json(joinpath(ALGPATH_DATA_DIR, "deg3-n4-l3.json"))
        res_mt = certify_paths(d_mt.F, d_mt.fiber[1:16], d_mt.path; workers = 4)
        @test length(res_mt) == 16 && all(r -> r.certified, res_mt)
        d_lmt = load_algpath_json(joinpath(ALGPATH_DATA_DIR, "loop_10_1.json"))
        lp_mt = certify_monodromy_loop(d_lmt.F, d_lmt.fiber, d_lmt.path; workers = 4)
        @test lp_mt.certified && sort(lp_mt.permutation) == collect(1:length(d_lmt.fiber))
    end

    @testset "WP-CERT3: Monodromy Groups, Schreier-Sims, Atkinson Blocks & (d-1)-of-d" begin
        # 1. Quartic biquadratic: x^4 + a*x^2 + b = 0 -> imprimitive Galois group D_4 (order 8, blocks of size 2)
        @var x a b
        F_d4 = System([x^4 + a * x^2 + b], [x], [a, b])
        # At (a, b) = (-5, 4), roots are -2, -1, 1, 2
        p0_d4 = ComplexF64[-5.0, 4.0]
        fiber_d4 = [ComplexF64[-2.0], ComplexF64[-1.0], ComplexF64[1.0], ComplexF64[2.0]]
        # Loop 1: b circles 0 (swaps -1<->1 and -2<->2? Wait: x^2 = (5 ± 3)/2 = 4, 1; b -> 0 makes root 1 circle 0!)
        # Generic loops around discriminant locus b*(a^2 - 4b) = 0:
        loops_d4 = [
            [p0_d4, ComplexF64[-5.0, 4.0im], ComplexF64[-5.0, -4.0], ComplexF64[-5.0, -4.0im], p0_d4],
            [p0_d4, ComplexF64[-4.0 + 3.0im, 4.0], ComplexF64[0.0 + 2.0im, 4.0], ComplexF64[-4.0 - 3.0im, 4.0], p0_d4],
            [p0_d4, ComplexF64[-2.0 + 5.0im, 2.0 + 3.0im], ComplexF64[3.0 - 2.0im, -5.0 + 1.0im], p0_d4],
            [p0_d4, ComplexF64[1.0 + 4.0im, -3.0 - 2.0im], ComplexF64[-6.0 - 1.0im, 1.0 + 5.0im], p0_d4],
        ]
        G_d4 = certify_monodromy_group(F_d4, fiber_d4, loops_d4; complete_proper_fiber = true)
        @test G_d4.certified
        @test group_order(G_d4) == BigInt(8)
        @test is_transitive(G_d4)
        @test !is_primitive(G_d4)
        blks = minimal_block_systems(G_d4)
        @test length(blks) >= 1
        @test [[1, 4], [2, 3]] in blks # {-2, 2} and {-1, 1} are exact opposite-sign blocks!
        # Check membership in G_d4
        @test [1, 2, 3, 4] in G_d4
        @test [4, 3, 2, 1] in G_d4 # x -> -x is always in D_4
        @test !([2, 1, 3, 4] in G_d4) # transposition (-2 <-> -1) breaks {-2,2} block!

        # 2. Sound (d-1)-of-d straggler cancellation check
        loop_dm1 = certify_monodromy_loop(
            F_d4, fiber_d4, loops_d4[1];
            complete_proper_fiber = true, workers = 1
        )
        @test loop_dm1.certified
        @test loop_dm1.inferred_last_root == 4 # 1 worker tracks 1, 2, 3 then cancels 4!
        loop_full = certify_monodromy_loop(
            F_d4, fiber_d4, loops_d4[1];
            complete_proper_fiber = false, workers = 1
        )
        @test loop_full.certified
        @test loop_full.inferred_last_root == 0
        @test loop_dm1.permutation == loop_full.permutation

        # 3. Proper imprimitive subgroup S_4 ⊊ S_2 ≀ S_3 (order 24 < 48) via Schreier-Sims + Atkinson!
        # Action of S_4 on the 6 unordered pairs of {1,2,3,4}:
        # 1={1,2}, 2={3,4}, 3={1,3}, 4={2,4}, 5={1,4}, 6={2,3}
        # Generators: (1 2 3 4) -> [6, 5, 4, 3, 1, 2], (1 2) -> [1, 2, 5, 6, 3, 4]
        # Wait: verify! Under σ=(1,2,3,4): {1,2}->{2,3}=6, {3,4}->{4,1}=5, {1,3}->{2,4}=4, {2,4}->{3,1}=3, {1,4}->{2,1}=1, {2,3}->{3,4}=2
        # Under τ=(1,2): {1,2}->{1,2}=1, {3,4}->{3,4}=2, {1,3}->{2,3}=6, {2,4}->{1,4}=5, {1,4}->{2,4}=4, {2,3}->{1,3}=3
        g1 = [6, 5, 4, 3, 1, 2]
        g2 = [1, 2, 6, 5, 4, 3]
        G_s4 = HomotopyContinuation.CertifiedPathTracking._build_certified_group(6, [g1, g2], CertifiedMonodromyLoop[], true)
        @test group_order(G_s4) == BigInt(24) # strictly < |S_2 ≀ S_3| = 48!
        @test is_transitive(G_s4)
        @test !is_primitive(G_s4)
        @test minimal_block_systems(G_s4) == [[[1, 2], [3, 4], [5, 6]]]
        @test g1 in G_s4 && g2 in G_s4
        @test !([2, 1, 3, 4, 5, 6] in G_s4) # swaps {1,2}<->{3,4} fixing others: in S_2 ≀ S_3 but NOT in S_4!

        # 4. MonodromyResult overload `certify_monodromy_group(R)`
        R_m = monodromy_solve(F_d4; seed = 42, workers = 1)
        @test nsolutions(R_m) == 4
        G_from_R = certify_monodromy_group(R_m; nloops = 5, seed = 42, workers = 1)
        @test G_from_R.certified
        @test group_order(G_from_R) in (BigInt(4), BigInt(8))
        @test group_order(G_from_R) <= BigInt(8)
    end

    @testset "WP-CERT4: Honest Parallel-Slice Trace Test & Overdetermined Certified Loops" begin
        # 1. Odd symmetric cubic curve y - x^3 = 0 cut by slice y = b (3 roots):
        #    Incomplete 1-root subset {real root} at b = 0 has symmetric (±δ) FALSE cancellation,
        #    but our ASYMMETRIC complex {0, δ1, δ2} trace test MUST return `:certified_incomplete`!
        @var x y b
        F_cub = System([y - x^3, y - b], [x, y], [b])
        p0_c = ComplexF64[1.0]
        ω = cis(2π / 3)
        all3 = [ComplexF64[1.0, 1.0], ComplexF64[ω, 1.0], ComplexF64[ω^2, 1.0]]
        tr_inc = certify_parallel_trace(F_cub, all3[1:1], p0_c, ComplexF64[1.0])
        @test tr_inc.status === :certified_incomplete
        @test tr_inc.defect_lower_bound > 0.0

        # Complete 3-root set saturates Bézout bound 3 * 1 = 3 => :certified_complete!
        tr_bez = certify_parallel_trace(F_cub, all3, p0_c, ComplexF64[1.0])
        @test tr_bez.status === :certified_complete
        @test tr_bez.bezout_bound == BigInt(3)

        # 2. Reducible curve (x^2 + y^2 - 1) * (y - x^2) = 0 (deg 4 = circle deg 2 + parabola deg 2)
        #    Complete 4-root witness set -> monodromy_decompose!(...; certified_tracking = true)
        #    MUST find 2 components of size 2, each with honest status `:heuristic_complete` (NEVER `:certified_complete`!)
        @var u v
        F_red = System([(u^2 + v^2 - 1) * (v - u^2)], [u, v])
        a_l = 0.37 + 0.11im; b_l = 0.81 - 0.23im; c_l = 0.45 + 0.19im
        L0 = LinearSubspace(ComplexF64[a_l  b_l], ComplexF64[c_l])
        # Exact 4 witness points on L0:
        # 1) Circle u^2 + v^2 = 1 with v = (c_l - a_l*u)/b_l:
        #    (b_l^2 + a_l^2)*u^2 - 2*a_l*c_l*u + (c_l^2 - b_l^2) = 0
        qa = b_l^2 + a_l^2; qb = -2 * a_l * c_l; qc = c_l^2 - b_l^2
        sd1 = sqrt(qb^2 - 4 * qa * qc)
        u1 = (-qb + sd1) / (2 * qa); v1 = (c_l - a_l * u1) / b_l
        u2 = (-qb - sd1) / (2 * qa); v2 = (c_l - a_l * u2) / b_l
        # 2) Parabola v = u^2 with b_l*u^2 + a_l*u - c_l = 0:
        sd2 = sqrt(a_l^2 + 4 * b_l * c_l)
        u3 = (-a_l + sd2) / (2 * b_l); v3 = u3^2
        u4 = (-a_l - sd2) / (2 * b_l); v4 = u4^2
        W0 = [ComplexF64[u1, v1], ComplexF64[u2, v2], ComplexF64[u3, v3], ComplexF64[u4, v4]]
        @test length(W0) == 4
        # Sub-test: 1 point from circle alone -> :certified_incomplete!
        tr_sub1 = certify_parallel_trace(F_red, W0[1:1], L0)
        @test tr_sub1.status === :certified_incomplete
        # Full certified decomposition
        dec = monodromy_decompose!(
            F_red, copy.(W0), L0;
            certified_tracking = true, workers = 1, seed = 123
        )
        @test length(dec.components) == 2
        @test sort(length.(dec.components)) == [2, 2]
        @test all(dec.verified)
        @test all(s -> s === :heuristic_complete, dec.trace_statuses)

        # 3. verify_completeness(R; certified_tracking = true) honest verdicts
        @var z c1
        F_par = System([z^2 - c1], [z], [c1])
        R_par = monodromy_solve(F_par; seed = 7, workers = 1)
        vc = verify_completeness(R_par; certified_tracking = true, workers = 1)
        @test vc isa CertifiedTraceResult
        @test vc.status === :certified_complete # saturates Bézout bound 2!

        # Non-Bézout-saturating parameterized system (degree 2 < Bézout 4):
        @var x1 x2 p1 p2
        F_subbez = System([x1 * x2 - p1, x1^2 + x1 * x2 - 2 * p1 - p2], [x1, x2], [p1, p2])
        R_sb = monodromy_solve(F_subbez; seed = 9, workers = 1)
        @test nsolutions(R_sb) == 2
        vc_sb = verify_completeness(R_sb; certified_tracking = true, workers = 1)
        @test vc_sb.status === :heuristic_complete # NEVER overclaims :certified_complete!

        # 4. Overdetermined (m > n) certified monodromy loop & excess root rejection
        # 3 equations in 2 variables: circle x^2 + y^2 = t, line x - y = 1, redundant (x^2 + y^2 - t) + (x - y - 1)^2 = 0
        @var ox oy ot
        F_od = System(
            [
                ox^2 + oy^2 - ot,
                ox - oy - 1,
                (ox^2 + oy^2 - ot) * (ox + 2) + (ox - oy - 1) * (oy - 3),
            ], [ox, oy], [ot]
        )
        # At t = 2: x - y = 1, x^2 + (x-1)^2 = 2 => 2x^2 - 2x - 1 = 0 => x = (1 ± √3)/2
        r1 = (1 + sqrt(3)) / 2
        r2 = (1 - sqrt(3)) / 2
        fib_od = [ComplexF64[r1, r1 - 1], ComplexF64[r2, r2 - 1]]
        # Loop circling branch point t = 1/2 (where 2x^2 - 2x + 1 - t = 0 has discriminant 4 - 8(1-t) = 8t - 4 = 0)
        lp_od = [ComplexF64[2.0], ComplexF64[0.5 + 1.5im], ComplexF64[-1.0], ComplexF64[0.5 - 1.5im], ComplexF64[2.0]]
        loop_od = certify_monodromy_loop(F_od, fib_od, lp_od; workers = 1)
        @test loop_od.certified
        @test loop_od.permutation == [2, 1]

        # Inconsistent overdetermined system: excess root of squared system must be rejected!
        F_od_incons = System([ox^2 - ot, ox - 5], [ox], [ot])
        r_exc = certify_path(F_od_incons, [1.0], [1.0], [2.0])
        @test !r_exc.certified
        @test r_exc.return_code in (:excess_solution, :start_uncertified)
    end

    @testset "WP-CERT Review Regressions (Items 1-6)" begin
        # Item 1: Downward 30-bit Arblib.Mag rounding on inner uniqueness boxes (never protrudes outside Disk!)
        b1 = CertifiedBox([1.0 + 0.0im], [1.0e-14], [1.0], 0)
        _, ua1 = HomotopyContinuation.CertifiedPathTracking._box_as_arb(b1, 128)
        rad_re = Float64(Arblib.Arf(Arblib.radref(Arblib.realref(ua1[1]))), RoundUp)
        rad_im = Float64(Arblib.Arf(Arblib.radref(Arblib.imagref(ua1[1]))), RoundUp)
        @test sqrt(big(2)) * big(rad_re) <= big(1)
        @test sqrt(big(2)) * big(rad_im) <= big(1)

        # Also test non-dyadic r_uniq and _dd_disk_box_to_arb / _make_inner_uniq_acb
        for ru_val in (1.0, 0.3, 1.0e-7, 1.0e-15)
            b_u = CertifiedBox([0.5 - 0.25im], [1.0e-16 * ru_val], [ru_val], 0)
            _, uu = HomotopyContinuation.CertifiedPathTracking._box_as_arb(b_u, 128)
            rr_hi = Float64(Arblib.Arf(Arblib.radref(Arblib.realref(uu[1]))), RoundUp)
            @test sqrt(big(2)) * big(rr_hi) <= big(ru_val)
            b_dd = HomotopyContinuation.CertifiedPathTracking._dd_disk_box_to_arb(
                HomotopyContinuation.ModelKit.ComplexDF64[HomotopyContinuation.ModelKit.ComplexDF64(0.5, -0.25)],
                [1.0e-16 * ru_val], [ru_val], 0, 128
            )
            rr_dd = Float64(Arblib.Arf(Arblib.radref(Arblib.realref(b_dd.uniqueness_arb[1]))), RoundUp)
            @test sqrt(big(2)) * big(rr_dd) <= big(ru_val)
        end

        # Item 2A: Exact rational collinear endpoints in certify_parallel_trace & monodromy_decompose!
        # Two parallel lines separated by 10^-16 -> tracker escalates to 128+ bit Arb;
        # {x1} alone IS a complete degree-1 line component, so Δ_slope == 0 identically!
        @var u v
        F_1e16 = System([(u - v) * (u - v - 1 // big(10)^16)], [u, v])
        b0_16 = 100.7 + 37.3im
        L0_16 = LinearSubspace(ComplexF64[1.0 1.0], ComplexF64[b0_16])
        x1_16 = ComplexF64[b0_16 / 2, b0_16 / 2]
        tr_16 = certify_parallel_trace(F_1e16, [x1_16], L0_16; workers = 1)
        @test tr_16.status === :heuristic_complete
        @test tr_16.defect_lower_bound == 0.0
        dec_16 = monodromy_decompose!(
            F_1e16, [copy(x1_16)], L0_16;
            certified_tracking = true, workers = 1, seed = 11
        )
        @test length(dec_16.components) == 1
        @test dec_16.trace_statuses == [:heuristic_complete]

        # A defect interval that includes zero can still exceed the tolerance.
        tight = monodromy_decompose!(
            F_1e16, [copy(x1_16)], L0_16;
            certified_tracking = true, workers = 1, seed = 11,
            max_loops_no_progress = 0, trace_tol = 1.0e-100
        )
        @test only(tight.trace_errors) >= 1.0e-100
        @test !only(tight.verified)
        @test tight.trace_statuses == [:inconclusive]

        # Item 2B: Bilinear verify_completeness never claims false :certified_incomplete from incomplete Y_aux,
        # and DOES return :certified_incomplete when exhibiting a genuine certified missing root of F!
        @var x1 x2 p1 p2
        F_red_sub = System([x1 * x2 - p1, (x1 - p2) * (x1 - 2 * p2)], [x1, x2], [p1, p2])
        p0_rs = ComplexF64[2.3 + 0.7im, 1.1 - 0.4im]
        starts_rs = [
            ComplexF64[p0_rs[2], p0_rs[1] / p0_rs[2]],
            ComplexF64[2 * p0_rs[2], p0_rs[1] / (2 * p0_rs[2])],
        ]
        R_rs = monodromy_solve(
            F_red_sub, starts_rs, p0_rs;
            max_loops_no_progress = 2, workers = 1, seed = 17
        )
        @test nsolutions(R_rs) == 2
        vc_rs = verify_completeness(R_rs; certified_tracking = true, workers = 1)
        @test vc_rs.status !== :certified_incomplete
        @test vc_rs.status in (:heuristic_complete, :inconclusive)

        # Genuine missing root on irreducible non-Bézout system -> exhibits & certifies missing root!
        F_subbez_2 = System([x1 * x2 - p1, x1^2 + x1 * x2 - 2 * p1 - p2], [x1, x2], [p1, p2])
        R_sb_full = monodromy_solve(F_subbez_2; seed = 9, workers = 1)
        @test nsolutions(R_sb_full) == 2
        R_sb_inc = monodromy_solve(
            F_subbez_2, [R_sb_full.solutions[1]], R_sb_full.parameters;
            expected = 1, workers = 1, seed = 9
        )
        @test nsolutions(R_sb_inc) == 1
        vc_sb_inc = verify_completeness(R_sb_inc; certified_tracking = true, workers = 1)
        @test vc_sb_inc.status === :certified_incomplete

        # Item 3: Exact Arb sub-ULP separate_strands walking (zero skipped sub-ULP segments!) + coalescing
        @var px pt
        F_arb256 = System([px^2 + pt * (1 // 3 - 1 // big(10)^87) - 1 // 3], [px], [pt])
        s3 = sqrt(1.0 / 3.0)
        res_a256 = certify_paths(
            F_arb256, [ComplexF64[s3], ComplexF64[-s3]], [0.0], [1.0];
            save_tubes = true, max_precision = 512, workers = 1
        )
        @test all(r -> r.certified, res_a256)
        @test count(s -> s.t0_arb !== nothing && Float64(s.t0_arb) == 1.0, res_a256[1].tubes[1]) > 0
        evs_a256 = separate_strands(res_a256; coordinate = 1)
        @test !isempty(evs_a256)
        @test all(e -> e.certified, evs_a256)
        @test evs_a256[1].t_start == 0.0
        @test evs_a256[end].t_end == 1.0
        @test length(evs_a256) == 1 # Coalesced cleanly into 1 continuous certified (:real, :gt) interval!
        # Negative proof: inject collision ONLY on the final sub-ULP Arb segment (Float64(t0_arb) == 1.0)
        # Old Float64 loop skipped this segment and falsely returned certified=true; exact Arb MUST catch it!
        bad_segs = copy(res_a256[2].tubes[1])
        bad_segs[end] = res_a256[1].tubes[1][end]
        r2_colliding = CertifiedPathResult(
            res_a256[2].certified, res_a256[2].return_code,
            res_a256[2].start_box, res_a256[2].end_box,
            res_a256[2].steps, res_a256[2].rejections,
            res_a256[2].max_tier, res_a256[2].max_precision_bits,
            res_a256[2].chart_switches, [bad_segs],
        )
        evs_bad = separate_strands([res_a256[1], r2_colliding]; coordinate = 1)
        @test any(e -> !e.certified, evs_bad)

        # Exact 1024-bit BigFloat step-time invariant: 0 < (t1 - t0) / h <= alpha <= 1
        # on EVERY recorded tube segment (Arb sub-ULP path + multi-step Disk path)!
        setprecision(BigFloat, 1024) do
            z_bf = BigFloat(0)
            for s in res_a256[1].tubes[1]
                bf_t0 = s.t0_arb !== nothing ? (z_bf + BigFloat(Arblib.midref(s.t0_arb))) :
                    (BigFloat(s.t0._limbs[1]) + BigFloat(s.t0._limbs[2]))
                bf_t1 = s.t1_arb !== nothing ? (z_bf + BigFloat(Arblib.midref(s.t1_arb))) :
                    (BigFloat(s.t1._limbs[1]) + BigFloat(s.t1._limbs[2]))
                bf_h = s.h_arb !== nothing ? (z_bf + BigFloat(Arblib.midref(s.h_arb))) : BigFloat(s.h)
                ratio = (bf_t1 - bf_t0) / bf_h
                @test ratio > 0
                @test ratio <= BigFloat(s.alpha)
                @test BigFloat(s.alpha) <= 1
            end
            @var x_st t_st
            F_st = System([x_st^2 - (t_st - 1 // 2)^2 - 1 // big(10)^18], [x_st], [t_st])
            r_st = certify_path(F_st, [sqrt(0.25 + 1.0e-18)], [0.0], [1.0]; save_tubes = true)
            @test r_st.certified && length(r_st.tubes[1]) > 5
            for s in r_st.tubes[1]
                bf_t0 = s.t0_arb !== nothing ? (z_bf + BigFloat(Arblib.midref(s.t0_arb))) :
                    (BigFloat(s.t0._limbs[1]) + BigFloat(s.t0._limbs[2]))
                bf_t1 = s.t1_arb !== nothing ? (z_bf + BigFloat(Arblib.midref(s.t1_arb))) :
                    (BigFloat(s.t1._limbs[1]) + BigFloat(s.t1._limbs[2]))
                bf_h = s.h_arb !== nothing ? (z_bf + BigFloat(Arblib.midref(s.h_arb))) : BigFloat(s.h)
                ratio = (bf_t1 - bf_t0) / bf_h
                @test ratio > 0
                @test ratio <= BigFloat(s.alpha)
                @test BigFloat(s.alpha) <= 1
            end
        end

        # Item 4: :mixed_dd endpoint handoff centered on x0_dd & !handoff_ok escalation (no hang!)
        F_close2 = System([(u - v) * (u - v - 1 // big(10)^12)], [u, v])
        L0_c2 = LinearSubspace(ComplexF64[1.0 1.0], ComplexF64[b0_16])
        F_c2_slice = HomotopyContinuation.HCCore.build_slice_system(F_close2, 1)
        p0_c2 = HomotopyContinuation.HCCore.subspace_to_params(L0_c2)
        p1_c2 = copy(p0_c2); p1_c2[3] += 15.0 + 18.0im
        r_c2 = certify_path(F_c2_slice, ComplexF64[b0_16 / 2, b0_16 / 2], p0_c2, p1_c2; max_steps = 40)
        @test r_c2.certified
        @test r_c2.steps <= 40
        @test r_c2.rejections <= 20

        # Item 5: Higham complex FMA γ_k constants in _point_mat_disk_vec_mul! & _apply_precond_vec_cd!
        n_h = 4
        A_h = ComplexF64[1.0 + 0.5im for _ in 1:n_h, _ in 1:n_h]
        v_h = HomotopyContinuation.ModelKit.CDisk[HomotopyContinuation.ModelKit.CDisk(ComplexF64(1.0, -1.0), 0.0) for _ in 1:n_h]
        out_h = Vector{HomotopyContinuation.ModelKit.CDisk}(undef, n_h)
        HomotopyContinuation.CertifiedPathTracking._point_mat_disk_vec_mul!(out_h, A_h, v_h, n_h)
        u_2n4 = (2 * n_h + 4) * HomotopyContinuation.ModelKit.BALL_U
        γ_min = (2.0 * u_2n4) / (1.0 - u_2n4)
        expected_min_r = sum(abs(A_h[1, j]) * abs(v_h[j].m) for j in 1:n_h) * γ_min
        @test all(isfinite, out_h)
        @test out_h[1].r >= 0.99 * expected_min_r

        # Item 6: Zero heap allocations in _try_step_cd_fast! hot path
        d_alloc = load_algpath_json(joinpath(ALGPATH_DATA_DIR, "deg3-n4-l3.json"))
        prob_a = HomotopyContinuation.CertifiedPathTracking.prepare_certified_problem(d_alloc.F; projective = false)
        ws_a = HomotopyContinuation.CertifiedPathTracking.CertifiedTrackerWorkspace(prob_a)
        seg_a = HomotopyContinuation.CertifiedPathTracking.make_exact_segment(d_alloc.path[1], d_alloc.path[2])
        ok_a0, box_a0, _, _ = HomotopyContinuation.CertifiedPathTracking.certify_point_box!(ws_a, 0, d_alloc.fiber[1], seg_a.p0_exact)
        @test ok_a0
        copyto!(ws_a.r_core, box_a0.radius)
        copyto!(ws_a.r_uniq, box_a0.uniqueness_radius)
        for i in 1:ws_a.n
            ws_a.r_vec[i] = max(4.0 * ws_a.r_core[i], 1.0e-12 * max(1.0, abs(box_a0.center[i])))
        end
        function _measure_cd_fast_alloc(ws, cw, seg, x0, t_dd)
            HomotopyContinuation.CertifiedPathTracking._try_step_cd_fast!(ws, cw, seg, x0, t_dd, 0.25, 1.0, Inf, :taylor1, false)
            @allocated HomotopyContinuation.CertifiedPathTracking._try_step_cd_fast!(ws, cw, seg, x0, t_dd, 0.25, 1.0, Inf, :taylor1, false)
        end
        alloc_bytes = _measure_cd_fast_alloc(
            ws_a, ws_a.chart_ws[1], seg_a, copy(box_a0.center), HomotopyContinuation.ModelKit.Float64x2(0.0)
        )
        @test alloc_bytes == 0
    end

    @testset "WP-CERT5: Zero Internal Method Ambiguities & Submodule Isolation" begin
        HC = HomotopyContinuation
        CPT = HC.CertifiedPathTracking
        @test CPT isa Module && nameof(CPT) === :CertifiedPathTracking
        for T in (
                CertifiedBox, CertifiedTubeSegment, CertifiedPathResult,
                CertifiedMonodromyLoop, CertifiedMonodromyGroup,
                StrandSeparation, CertifiedTraceResult,
            )
            @test parentmodule(T) === CPT
        end
        for priv in (
                :_make_inner_uniq_acb, :_disk_box_from_arb_vec, :_build_certified_group,
                :_box_as_arb, :_dd_disk_box_to_arb, :_point_mat_disk_vec_mul!,
                :_try_step_cd_fast!,
            )
            @test isdefined(CPT, priv)
            @test !isdefined(HC, priv)
        end
        internal_mods = (HC, HC.ModelKit, HC.LA, HC.PolyhedralHomotopy, CPT)
        ambs = Test.detect_ambiguities(HC; recursive = true)
        internal = filter(a -> a[1].module in internal_mods && a[2].module in internal_mods, ambs)
        @test isempty(internal)
    end
end
