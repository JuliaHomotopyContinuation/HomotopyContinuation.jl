# Compare the two runtime inventories without loading either package.
using Test
rows(path) = (split(line, '\t') for line in Iterators.drop(readlines(path), 1))
function read_inventory(dir)
    bindings = Dict((a, b) => (kind, display) for (a, b, kind, display) in rows(joinpath(dir, "bindings.tsv")))
    signatures = Dict{Tuple{String, String}, Set{String}}()
    for (a, b, _, signature, keywords) in rows(joinpath(dir, "methods.tsv"))
        push!(get!(signatures, (a, b), Set{String}()), string(signature, "; ", keywords))
    end
    return bindings, signatures
end

base, target = ARGS
old, before = read_inventory(base)
new, after = read_inventory(target)
reference = readlines(joinpath(@__DIR__, "v2.24.1.tsv"))
@test sort!(collect(join(k, '\t') for k in keys(old))) == sort(reference)
println("module\tname\tv2_kind\tv3_kind\tv2_signatures\tv3_signatures\tidentical_signatures\tv2_show\tv3_show")
for key in sort!(collect(keys(old)))
    kind, display = old[key]
    newkind, newdisplay = get(new, key, ("absent", "-"))
    a, b = get(before, key, Set{String}()), get(after, key, Set{String}())
    println(
        join(
            (
                key..., kind, newkind, length(a), length(b), length(intersect(a, b)),
                display, newdisplay,
            ), '\t'
        )
    )
end
