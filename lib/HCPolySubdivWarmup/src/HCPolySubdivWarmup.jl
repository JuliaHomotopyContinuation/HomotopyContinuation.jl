module HCPolySubdivWarmup

import PolyhedralSubdivision
import PrecompileTools
import Random

PrecompileTools.@setup_workload begin
    supp = Matrix{Int32}[
        Int32[4 1 0; 0 1 0],
        Int32[0 1 0; 2 0 0],
    ]
    coeffs = Vector{ComplexF64}[
        ComplexF64[1.0, 1.0, -1.5],
        ComplexF64[1.0, 1.0, -1.2],
    ]
    PrecompileTools.@compile_workload begin
        rng = Random.Xoshiro(UInt32(1))
        PolyhedralSubdivision.unified_archimedean_subdivision(
            supp, coeffs, rng; workers = 1, balance = false, abort_if_mv_ge = typemax(Int),
        )
        nothing
    end
end

end # module HCPolySubdivWarmup
