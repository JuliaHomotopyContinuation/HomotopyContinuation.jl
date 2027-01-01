include("compare.jl")

# A readable index of the frozen reference. The .jls files retain the enclosures.
coordinates(x) = join((string(real(z), ",", imag(z)) for z in x), " ")

function export_reference(io, dir, inputs = nothing, limit = 64)
    row(io, :system, :start, :input_id, :proof, :steps, :rejections, :tier, :bits, :endpoint)
    return eachcase(inputs, limit) do d, ids
        ref = deserialize(joinpath(dir, d.name * ".jls"))
        ws = HC.CertifiedPathTracking.CertifiedTrackerWorkspace(HC.CertifiedPathTracking._prepare_certified_problem(d.F))
        boxes = validate_reference(ws, d, ids, ref)
        for (i, p) in zip(ids, ref.paths)
            row(
                io, d.name, i, ref.key, p.return_code, p.steps, p.rejections, p.max_tier,
                p.max_precision_bits, p.certified ? coordinates(boxes[i].center) : "-"
            )
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    BLAS.set_num_threads(1)
    1 <= length(ARGS) <= 3 || error("export.jl REFERENCE [INPUTS [SAMPLE]]")
    export_reference(
        stdout, ARGS[1], length(ARGS) >= 2 ? ARGS[2] : nothing,
        length(ARGS) == 3 ? parse(Int, ARGS[3]) : 64
    )
end
