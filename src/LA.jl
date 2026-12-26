module LA

import LinearAlgebra
using MultiFloats: Float64x2, Float64x4
using ..ModelKit: ModelKit, InterpretedSystem,
    WASM_BUILD, USE_LAPACK,
    ComplexDF64, ComplexQD, ComplexVec, ComplexVec8,
    dd_complex, dd_limbs, dd_submul_limbs, op_muladd

# Internal submodule: no `export`s (Documenter `checkdocs = :exports` walks submodules).
# Core and sibling submodules import the LA surface explicitly via `using .LA: ...` / `import .LA: ...`.

include("la/svd.jl")
include("la/factorizations.jl")
include("la/dense_lu.jl")
include("la/extended_lu.jl")
include("la/qr.jl")
include("la/extended_qr.jl")
include("la/schur_lu.jl")
include("la/block_lu.jl")
include("la/const_row_lu.jl")
include("la/tri_schur_lu.jl")
include("la/banded_lu.jl")
include("la/batch_lu.jl")
include("la/schur_tape.jl")
include("la/batch_block_lu.jl")
include("la/batch_const_row_lu.jl")
include("la/batch_tri_schur_lu.jl")
include("la/batch_banded_lu.jl")
include("la/batch_qr.jl")

end # module LA
