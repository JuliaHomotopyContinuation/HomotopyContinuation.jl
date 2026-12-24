# Compare the endpoints of harness runs path by path with a reference run (certified
# endpoints; the default reference 61c77e5_issues is R7b's tracker on the full harness).
#   julia --project=benchmarks benchmarks/harness/compare.jl <sha> <label-prefix> [reference] [out.tsv]
# Every run `<sha>_<label-prefix>*_interpreted[_scaled]` is compared with the reference
# run of the same mode (`<reference>_interpreted[_scaled]`).
# Per path i whose ground-truth run succeeded:
#   ok       reldist(x, gt[i]) < 1e-6
#   visible  wrong and the endpoint coincides with another successful endpoint of this run
#   silent   wrong, equals some other ground-truth endpoint, and no duplicate in this run
#   unknown  wrong and matches no ground-truth endpoint (new point, or garbage)
#   fail     no success (paths where gt failed are skipped)
using Serialization, Printf
const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const EP = joinpath(ROOT, "benchmarks", "cache", "endpoints")
reldist(a, b) = maximum(abs, a .- b) / max(1.0, maximum(abs, b))

# indices j with reldist(x, xs[j]) < tol, using a sort on real(x[1])
struct Index
    xs; perm; keys
end
Index(xs) = (p = sortperm(xs; by = x -> real(x[1])); Index(xs, p, [real(xs[i][1]) for i in p]))
function matches(ix::Index, x; tol = 1.0e-6)
    w = 2tol * max(1.0, maximum(abs, x))
    lo = searchsortedfirst(ix.keys, real(x[1]) - w); hi = searchsortedlast(ix.keys, real(x[1]) + w)
    return [ix.perm[j] for j in lo:hi if reldist(x, ix.xs[ix.perm[j]]) < tol]
end

sha, prefix = ARGS[1], ARGS[2]
reference = length(ARGS) ≥ 3 ? ARGS[3] : "61c77e5_issues"
out = open(length(ARGS) ≥ 4 ? ARGS[4] : "compare_$(sha)_$(prefix).tsv", "w")
println(out, join(["variant", "scaled", "system", "paths", "gt_ok", "ok", "fail", "visible", "silent", "unknown"], '\t'))
for f in sort(readdir(EP))
    m = match(r"^(\w+?)_([^_]+)_interpreted(_scaled)?\.jls$", f)
    m === nothing && continue
    m.captures[1] == sha && startswith(m.captures[2], prefix) || continue
    variant = m.captures[2]; sc = m.captures[3] !== nothing
    run = deserialize(joinpath(EP, f))
    gt = deserialize(joinpath(EP, "$(reference)_interpreted$(sc ? "_scaled" : "").jls"))
    for name in sort(collect(keys(run)))
        g = gt[name]; r = run[name]
        gsucc = findall(==(:success), g.status)
        gix = Index(g.x[gsucc])
        rsucc = findall(==(:success), r.status)
        rix = Index(r.x[rsucc])
        ok = fail = vis = sil = unk = 0
        for i in gsucc
            if r.status[i] !== :success
                fail += 1; continue
            end
            x = r.x[i]
            if reldist(x, g.x[i]) < 1.0e-6
                ok += 1; continue
            end
            if length(matches(rix, x)) > 1
                vis += 1
            elseif isempty(matches(gix, x))
                unk += 1
            else
                sil += 1
            end
        end
        println(out, join(Any[variant, sc, name, length(r.status), length(gsucc), ok, fail, vis, sil, unk], '\t'))
    end
end
close(out)
