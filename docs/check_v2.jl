# Check the names and page layout of the v2 manual independently of Documenter.
# Documenter resolves the actual v3 bindings and executes the examples in make.jl.
const release = "v2.24.1"
const commit = "7d4a682588ddbfed9a5c92dc3e03cf4459fead26"
git(args...) = readchomp(`git -C $(dirname(@__DIR__)) $args`)
git("rev-parse", "$release^{commit}") == commit || error("Unexpected $release commit")

# Only these v2 references can be replaced by a migration note on the same page.
const removed = Set(
    [
        "CompiledHomotopy", "MixedHomotopy", "CompiledSystem", "MixedSystem", "set_default_compile",
        "TrackerParameters", "DEFAULT_TRACKER_PARAMETERS", "CONSERVATIVE_TRACKER_PARAMETERS",
        "FAST_TRACKER_PARAMETERS", "bsp", "nleaves", "max_leaf_size", "oversized_leaves",
        "unsplittable_leaves", "nleaf_splits",
    ]
)

# The manual lists one signature per line. A v3 @docs block can document several
# v2 signatures together. Keep the original signature in the comparison output.
references(text) = [
    strip(line)
        for block in eachmatch(r"(?ms)^```@docs[ \t]*\n(.*?)^```", text)
        for line in eachline(IOBuffer(block.captures[1])) if !isempty(strip(line))
]
binding(line) = last(split(first(split(line, '(')), '.'))

function headings(text)
    prose = replace(text, r"(?ms)^```.*?^```[ \t]*$" => "")
    return [strip(line) for line in eachline(IOBuffer(prose)) if startswith(line, "#")]
end

function check_manual()
    pages = split(git("ls-tree", "--name-only", "$release:docs/src"), '\n')
    nav = read(joinpath(@__DIR__, "make.jl"), String)
    src = joinpath(@__DIR__, "src")
    current = Dict(p => read(joinpath(src, p), String) for p in readdir(src) if endswith(p, ".md"))
    canonical = Set(binding(ref) for s in values(current) for ref in references(s))
    counts = Dict{String, Int}()
    nheadings = 0
    println("page\tv2 signature\tv3 documentation")
    for page in pages
        text = current[page]
        occursin(repr(page), nav) || error("Page is missing from navigation: $page")
        old = git("show", "$release:docs/src/$page")
        original_headings = headings(old)
        absent = setdiff(original_headings, headings(text))
        isempty(absent) || error("Missing headings in $page: $absent")
        nheadings += length(original_headings)
        local_docs = binding.(references(text))
        for ref in references(old)
            name = binding(ref)
            status = if name in removed && occursin("`$name`", text)
                "migration note"
            elseif name in local_docs
                "reference"
            elseif name in canonical && occursin("[`$name`](@ref)", text)
                "link to shared reference"
            else
                error("Missing documentation in $page for $ref")
            end
            println(page, '\t', ref, '\t', status)
            counts[status] = get(counts, status, 0) + 1
        end
    end
    return println(
        stderr, "$release ($commit) · ", length(pages), " pages · ",
        nheadings, " headings · ", sum(values(counts)),
        " @docs entries · ", join(("$k = $(counts[k])" for k in sort!(collect(keys(counts)))), ", ")
    )
end

check_manual()
