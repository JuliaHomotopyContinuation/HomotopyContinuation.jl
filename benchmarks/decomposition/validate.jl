# Validate the positive-dimensional decomposition benchmark collection.
#
#     julia benchmarks/decomposition/validate.jl
#
# Needs only the Julia standard library (TOML, Random). Checks schema validity,
# equation parsing & evaluation, homogeneity (when declared), and strict
# arithmetic consistency between `[structure]` and `[[components]]`.

using TOML
using Random

const ROOT = @__DIR__
const CATEGORIES = ("surfaces_curves", "mixed_dim", "high_dim_varieties", "nonreduced_embedded")
const AMBIENTS = ("affine", "projective", "multiprojective", "torus")
const STATUSES = ("verified", "partial", "literature_only")
const OPS = (:+, :-, :*, :/, :^, :sqrt)

symbols!(acc, x::Symbol) = push!(acc, x)
symbols!(acc, ::Number) = acc
function symbols!(acc, ex::Expr)
    ex.head == :call || error("unsupported expression head `$(ex.head)` in `$ex`")
    ex.args[1] in OPS || error("unsupported operation `$(ex.args[1])` in `$ex`")
    foreach(a -> symbols!(acc, a), ex.args[2:end])
    return acc
end

evaluate(x::Number, env) = complex(Float64(x))
evaluate(x::Symbol, env) = x === :im ? ComplexF64(0.0, 1.0) : env[x]
function evaluate(ex::Expr, env)
    op = ex.args[1]
    args = [evaluate(a, env) for a in ex.args[2:end]]
    op === :^ && return args[1]^Int(real(args[2]))
    op === :sqrt && return sqrt(args[1])
    return getfield(Base, op)(args...)
end

function parse_equation(s::AbstractString)
    ex = Meta.parse(s; raise = true)
    ex isa Expr && ex.head in (:incomplete, :error) && error("cannot parse `$s`")
    return ex
end

function check_exponents(ex)
    ex isa Expr || return
    if ex.args[1] === :^
        e = ex.args[3]
        e isa Integer && e >= 0 || error("exponent must be a nonnegative integer literal in `$ex`")
    end
    return foreach(check_exponents, ex.args[2:end])
end

isname(s) = s isa String && Base.isidentifier(s) && s != "im"

function check_equations(eqs, vars, params, label, errs; require_all_vars = true)
    names = Set(Symbol.([vars; params]))
    env = Dict{Symbol, ComplexF64}(n => (0.6 + 0.35 * rand()) * cis(2π * rand()) for n in names)
    used = Set{Symbol}()
    parsed = Any[]
    nerrs = length(errs)
    for (i, s) in enumerate(eqs)
        try
            ex = parse_equation(s)
            check_exponents(ex)
            syms = symbols!(Set{Symbol}(), ex)
            unknown = setdiff(syms, names, (:im,))
            isempty(unknown) || error("undeclared names $(collect(unknown))")
            union!(used, syms)
            v = evaluate(ex, env)
            isfinite(v) || error("evaluates to $v at a random point")
            push!(parsed, ex)
        catch e
            push!(errs, "$label[$i]: $(sprint(showerror, e))")
        end
    end
    if require_all_vars && length(errs) == nerrs
        for v in vars
            Symbol(v) in used || push!(errs, "$label: variable `$v` does not occur in any equation")
        end
    end
    return parsed, env
end

function check_homogeneity(parsed, vars, params, ambient, vgroups, errs)
    groups = if ambient == "multiprojective"
        vgroups
    else
        [vars]
    end
    base_env = Dict{Symbol, ComplexF64}(
        Symbol(n) => (0.65 + 0.3 * rand()) * cis(2π * rand()) for n in [vars; params]
    )
    λ1 = 1.37 * cis(0.73)
    λ2 = 1.83 * cis(-1.19)
    for (i, ex) in enumerate(parsed)
        v0 = evaluate(ex, base_env)
        abs(v0) > 1.0e-12 || continue
        for (gi, grp) in enumerate(groups)
            env1 = copy(base_env)
            env2 = copy(base_env)
            for v in grp
                env1[Symbol(v)] *= λ1
                env2[Symbol(v)] *= λ2
            end
            v1 = evaluate(ex, env1)
            v2 = evaluate(ex, env2)
            # If homogeneous of integer degree d >= 0 in group gi, then v1/v0 == λ1^d and v2/v0 == λ2^d
            r1 = v1 / v0
            d_est = round(Int, real(log(abs(r1)) / log(abs(λ1))))
            ok = d_est >= 0 &&
                abs(r1 - λ1^d_est) / max(1.0, abs(λ1^d_est)) < 1.0e-7 &&
                abs((v2 / v0) - λ2^d_est) / max(1.0, abs(λ2^d_est)) < 1.0e-7
            ok || push!(errs, "equations[$i]: failed homogeneity check in variable group $gi (ambient=$ambient)")
        end
    end
    return
end

function check_values(vals, params, key, errs)
    length(vals) == length(params) ||
        push!(errs, "$key has $(length(vals)) entries, expected $(length(params))")
    for v in vals
        try
            ex = parse_equation(string(v))
            isempty(setdiff(symbols!(Set{Symbol}(), ex), (:im,))) || error("not a number")
            val = evaluate(ex, Dict{Symbol, ComplexF64}())
            isfinite(val) || error("non-finite value $val")
        catch e
            push!(errs, "$key: cannot evaluate `$v` as a number ($(sprint(showerror, e)))")
        end
    end
    return
end

function validate(path)
    errs = String[]
    d = try
        TOML.parsefile(path)
    catch e
        return ["TOML parse error: $(sprint(showerror, e))"], nothing
    end

    catdir = basename(dirname(path))
    for key in (
            "name", "category", "description", "tags", "ambient_space",
            "variables", "parameters", "equations", "structure",
            "components", "source", "verification",
        )
        haskey(d, key) || push!(errs, "missing top-level key `$key`")
    end
    isempty(errs) || return errs, d

    d["name"] == splitext(basename(path))[1] || push!(errs, "name `$(d["name"])` does not match file name")
    d["category"] in CATEGORIES || push!(errs, "invalid category `$(d["category"])`")
    d["category"] == catdir || push!(errs, "category `$(d["category"])` does not match directory `$catdir`")
    isempty(d["tags"]) && push!(errs, "tags must not be empty")

    ambient = d["ambient_space"]
    ambient in AMBIENTS || push!(errs, "invalid ambient_space `$ambient`")

    vars, params, eqs = d["variables"], d["parameters"], d["equations"]
    isempty(vars) && push!(errs, "variables must not be empty")
    isempty(eqs) && push!(errs, "equations must not be empty")
    for n in [vars; params]
        isname(n) || push!(errs, "invalid identifier `$n`")
    end
    allunique([vars; params]) || push!(errs, "variable/parameter names are not unique")

    vgroups = get(d, "variable_groups", nothing)
    if ambient == "multiprojective"
        vgroups === nothing && push!(errs, "multiprojective systems require `variable_groups`")
    end
    if vgroups !== nothing
        flat = reduce(vcat, vgroups; init = String[])
        sort(flat) == sort(vars) || push!(errs, "variable_groups is not a partition of variables")
        all(g -> !isempty(g), vgroups) || push!(errs, "variable_groups must not contain empty groups")
    end

    if !isempty(params)
        haskey(d, "example_parameters") || push!(errs, "parametric system requires `example_parameters`")
    end
    if haskey(d, "example_parameters")
        check_values(d["example_parameters"], params, "example_parameters", errs)
    end

    parsed, _ = check_equations(eqs, vars, params, "equations", errs)
    if haskey(d, "exclude_zeros")
        check_equations(d["exclude_zeros"], vars, params, "exclude_zeros", errs; require_all_vars = false)
    end

    # Check [structure]
    st = d["structure"]
    for k in (
            "n_vars", "n_eqs", "is_square", "is_homogeneous", "is_complete_intersection",
            "is_equidimensional", "is_reduced", "has_embedded_components",
            "max_dim", "min_dim", "degrees_by_dim", "components_by_dim",
        )
        haskey(st, k) || push!(errs, "missing structure.$k")
    end
    if isempty(errs)
        st["n_vars"] == length(vars) || push!(errs, "structure.n_vars ($(st["n_vars"])) != length(variables) ($(length(vars)))")
        st["n_eqs"] == length(eqs) || push!(errs, "structure.n_eqs ($(st["n_eqs"])) != length(equations) ($(length(eqs)))")
        st["is_square"] == (length(vars) == length(eqs)) || push!(errs, "structure.is_square inconsistent with n_vars/n_eqs")
        if st["is_homogeneous"] == true
            check_homogeneity(parsed, vars, params, ambient, vgroups, errs)
        end
    end

    # Check [[components]] and cross-check arithmetic consistency with [structure]
    comps = d["components"]
    (comps isa AbstractVector && !isempty(comps)) || push!(errs, "components must be a non-empty array of tables")
    if comps isa AbstractVector && !isempty(comps)
        iso_deg = Dict{Int, Int}()
        iso_cnt = Dict{Int, Int}()
        iso_sch = Dict{Int, Int}()
        has_emb = false
        all_iso_reduced = true
        iso_dims = Int[]
        for (i, c) in enumerate(comps)
            for k in ("dim", "degree", "count", "multiplicity", "reduced", "embedded", "description")
                haskey(c, k) || push!(errs, "components[$i] missing `$k`")
            end
            haskey(c, "dim") && haskey(c, "degree") && haskey(c, "count") &&
                haskey(c, "multiplicity") && haskey(c, "reduced") && haskey(c, "embedded") || continue
            dim = c["dim"]
            deg = c["degree"]
            cnt = c["count"]
            mult = c["multiplicity"]
            red = c["reduced"]
            emb = c["embedded"]
            dim >= 0 || push!(errs, "components[$i].dim must be >= 0")
            deg >= 1 || push!(errs, "components[$i].degree must be >= 1")
            cnt >= 1 || push!(errs, "components[$i].count must be >= 1")
            mult >= 1 || push!(errs, "components[$i].multiplicity must be >= 1")
            if !emb
                red == (mult == 1) || push!(errs, "components[$i]: reduced=$red inconsistent with multiplicity=$mult")
                push!(iso_dims, dim)
                iso_deg[dim] = get(iso_deg, dim, 0) + deg * cnt
                iso_cnt[dim] = get(iso_cnt, dim, 0) + cnt
                iso_sch[dim] = get(iso_sch, dim, 0) + deg * mult * cnt
                if !red || mult != 1
                    all_iso_reduced = false
                end
            else
                has_emb = true
            end
        end

        if !isempty(iso_dims) && haskey(st, "degrees_by_dim") && haskey(st, "components_by_dim")
            expected_max = maximum(iso_dims)
            expected_min = minimum(iso_dims)
            st["max_dim"] == expected_max || push!(errs, "structure.max_dim ($(st["max_dim"])) != $expected_max")
            st["min_dim"] == expected_min || push!(errs, "structure.min_dim ($(st["min_dim"])) != $expected_min")
            st["is_equidimensional"] == (expected_max == expected_min) ||
                push!(errs, "structure.is_equidimensional inconsistent with component dims")
            st["is_reduced"] == all_iso_reduced ||
                push!(errs, "structure.is_reduced ($(st["is_reduced"])) != $all_iso_reduced")
            st["has_embedded_components"] == has_emb ||
                push!(errs, "structure.has_embedded_components ($(st["has_embedded_components"])) != $has_emb")

            dbd = Dict(parse(Int, k) => v for (k, v) in st["degrees_by_dim"])
            cbd = Dict(parse(Int, k) => v for (k, v) in st["components_by_dim"])
            dbd == iso_deg || push!(errs, "structure.degrees_by_dim ($dbd) != computed from isolated components ($iso_deg)")
            cbd == iso_cnt || push!(errs, "structure.components_by_dim ($cbd) != computed from isolated components ($iso_cnt)")

            if haskey(st, "scheme_degrees_by_dim")
                sbd = Dict(parse(Int, k) => v for (k, v) in st["scheme_degrees_by_dim"])
                sbd == iso_sch || push!(errs, "structure.scheme_degrees_by_dim ($sbd) != computed ($iso_sch)")
            end
        end

        if haskey(st, "multidegrees_by_dim") && vgroups !== nothing
            ng = length(vgroups)
            for (dk, mtbl) in st["multidegrees_by_dim"]
                for (mk, mv) in mtbl
                    parts = split(mk, ",")
                    length(parts) == ng || push!(errs, "multidegrees_by_dim[$dk][$mk] has $(length(parts)) entries, expected $ng")
                    mv isa Integer && mv >= 0 || push!(errs, "multidegrees_by_dim[$dk][$mk] must be a nonnegative integer")
                end
            end
        end
    end

    # Check [source] & [verification]
    for k in ("citation", "url", "original_solver")
        haskey(d["source"], k) || push!(errs, "missing source.$k")
    end
    ver = d["verification"]
    for k in ("status", "method", "hcjl_nid_matches")
        haskey(ver, k) || push!(errs, "missing verification.$k")
    end
    if haskey(ver, "status")
        ver["status"] in STATUSES || push!(errs, "invalid verification.status `$(ver["status"])`")
    end

    return errs, d
end

function main()
    Random.seed!(0x2026)
    files = sort(
        [
            joinpath(ROOT, cat, f) for cat in CATEGORIES if isdir(joinpath(ROOT, cat))
                for f in readdir(joinpath(ROOT, cat)) if endswith(f, ".toml")
        ]
    )
    nbad = 0
    for f in files
        errs, d = validate(f)
        rel = relpath(f, ROOT)
        if isempty(errs)
            st = d["structure"]
            dims = sort(collect(keys(st["degrees_by_dim"])), by = x -> -parse(Int, x))
            sig = join(["d$k:$(st["degrees_by_dim"][k])($(st["components_by_dim"][k])c)" for k in dims], " ")
            amb = d["ambient_space"]
            println("ok    $(rpad(rel, 54)) $(st["n_vars"])v/$(st["n_eqs"])e [$amb]  $sig")
        else
            nbad += 1
            println("FAIL  $rel")
            foreach(e -> println("        ", e), errs)
        end
    end
    println("\n$(length(files) - nbad)/$(length(files)) decomposition systems valid")
    return exit(nbad == 0 ? 0 : 1)
end

main()
