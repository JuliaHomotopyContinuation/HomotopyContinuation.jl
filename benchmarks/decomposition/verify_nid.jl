# Live-verify positive-dimensional decomposition benchmarks using HomotopyContinuation.jl `nid`.
#
# Usage:
#     julia --project=benchmarks/reference benchmarks/decomposition/verify_nid.jl [flags] [category_or_toml ...]
#
# Flags:
#     --reduced        Only run fully reduced benchmarks (`structure.is_reduced == true` and `!has_embedded_components`)
#     --tag=<tag>      Only run benchmarks containing `<tag>` in `tags` (e.g. `--tag=easy`, `--tag=surface`)
#
# For each benchmark TOML, builds the HomotopyContinuation.System (substituting
# `example_parameters` when parametric), runs `nid(F)` (and uses
# `sorted = :randomized` when specified), and compares the recovered
# reduced irreducible components (dimensions, degrees, component counts) against
# the TOML's `[structure]` / `[[components]]` ground truth.

using TOML
using Printf
using HomotopyContinuation

const ROOT = @__DIR__
const CATEGORIES = ("surfaces_curves", "mixed_dim", "high_dim_varieties", "nonreduced_embedded")

function build_expr(ex, env)
    ex isa Number && return ex
    ex isa Symbol && return ex === :im ? im : env[ex]
    ex isa Expr && ex.head == :call || error("Unsupported expr: $ex")
    op = ex.args[1]
    args = [build_expr(a, env) for a in ex.args[2:end]]
    op === :^ && return args[1]^Int(args[2])
    op === :sqrt && return sqrt(args[1])
    return getfield(Base, op)(args...)
end

function eval_num(s)
    ex = Meta.parse(string(s); raise = true)
    return build_expr(ex, Dict{Symbol, Any}())
end

function load_hc_system(d)
    var_names = d["variables"]
    param_names = d["parameters"]
    hc_vars = [Variable(Symbol(v)) for v in var_names]
    env = Dict{Symbol, Any}(Symbol(v) => hc_vars[i] for (i, v) in enumerate(var_names))
    if !isempty(param_names)
        pvals = [eval_num(v) for v in d["example_parameters"]]
        for (i, p) in enumerate(param_names)
            env[Symbol(p)] = pvals[i]
        end
    end
    eqs = Expression[Expression(build_expr(Meta.parse(s; raise = true), env)) for s in d["equations"]]
    return System(eqs; variables = hc_vars), hc_vars
end

function extract_nid_profile(N; exclude_exprs = nothing, hc_vars = nothing, dim_shift = 0)
    ws_dict = witness_sets(N)
    profile = Dict{Int, Vector{Int}}()
    for (dim, wsets) in ws_dict
        degs = Int[]
        for W in wsets
            pts = solutions(W)
            if exclude_exprs !== nothing && !isempty(exclude_exprs)
                # Filter out components lying identically inside an excluded zero locus
                keep = any(pts) do pt
                    all(ex -> abs(evaluate(ex, hc_vars => pt)) > 1.0e-6, exclude_exprs)
                end
                keep || continue
            end
            push!(degs, length(pts))
        end
        if !isempty(degs)
            profile[dim + dim_shift] = sort(degs; rev = true)
        end
    end
    return profile
end

function expected_reduced_profile(d)
    prof = Dict{Int, Vector{Int}}()
    for c in d["components"]
        c["embedded"] && continue
        c["reduced"] || continue
        dim = c["dim"]
        degs = get!(prof, dim, Int[])
        for _ in 1:c["count"]
            push!(degs, c["degree"])
        end
    end
    for (_, v) in prof
        sort!(v; rev = true)
    end
    return prof
end

function collect_files(args)
    if isempty(args)
        return sort(
            [
                joinpath(ROOT, cat, f) for cat in CATEGORIES if isdir(joinpath(ROOT, cat))
                    for f in readdir(joinpath(ROOT, cat)) if endswith(f, ".toml")
            ]
        )
    end
    out = String[]
    for a in args
        p = isabspath(a) ? a : joinpath(ROOT, a)
        if isfile(p)
            push!(out, p)
        elseif isdir(p)
            append!(out, sort([joinpath(p, f) for f in readdir(p) if endswith(f, ".toml")]))
        else
            error("Path not found: $a")
        end
    end
    return out
end

function main()
    only_reduced = false
    req_tags = String[]
    pos_args = String[]
    for a in ARGS
        if a == "--reduced"
            only_reduced = true
        elseif startswith(a, "--tag=")
            push!(req_tags, a[7:end])
        else
            push!(pos_args, a)
        end
    end
    files = collect_files(pos_args)
    n_match = 0
    n_run = 0
    for f in files
        d = TOML.parsefile(f)
        if only_reduced && !(get(d["structure"], "is_reduced", false) && !get(d["structure"], "has_embedded_components", true))
            continue
        end
        if !isempty(req_tags) && !all(t -> t in d["tags"], req_tags)
            continue
        end
        n_run += 1
        rel = relpath(f, ROOT)
        amb = d["ambient_space"]
        if amb == "multiprojective"
            println("SKIP  $(rpad(rel, 52)) [multiprojective: run specialized slice/multidegree check]")
            continue
        end
        F, hc_vars = load_hc_system(d)
        excl = nothing
        if haskey(d, "exclude_zeros") && !isempty(d["exclude_zeros"])
            env = Dict{Symbol, Any}(Symbol(v) => hc_vars[i] for (i, v) in enumerate(d["variables"]))
            excl = [Expression(build_expr(Meta.parse(s; raise = true), env)) for s in d["exclude_zeros"]]
        end
        sorted_opt = get(d["verification"], "hcjl_nid_sorted", "default")
        kw = sorted_opt == "randomized" ? (; sorted = :randomized) : (;)
        # HomotopyContinuation.nid auto-projectivizes homogeneous systems (returning projective dim).
        # Shift by +1 when comparing against affine-cone dimensions (ambient_space == "affine").
        dim_shift = (amb == "affine" && get(d["structure"], "is_homogeneous", false) == true) ? 1 : 0
        t0 = time()
        prof = try
            N = nid(F; show_progress = false, kw...)
            extract_nid_profile(N; exclude_exprs = excl, hc_vars = hc_vars, dim_shift = dim_shift)
        catch e
            println("ERR   $(rpad(rel, 52)) $(sprint(showerror, e))")
            continue
        end
        dt = time() - t0
        exp_red = expected_reduced_profile(d)
        matched = (prof == exp_red)
        n_match += matched ? 1 : 0
        tag = matched ? "MATCH" : "DIFF "
        @printf("%-5s %-52s %6.2fs  got=%s  exp_red=%s\n", tag, rel, dt, string(sort(collect(prof); rev = true)), string(sort(collect(exp_red); rev = true)))
    end
    return println("\nReduced-component nid verification: $n_match / $n_run matched")
end

main()
