module LA

import LinearAlgebra
using MultiFloats: Float64x2, Float64x4
using ..ModelKit: ModelKit, sort!, sort, InterpretedSystem,
    WASM_BUILD, USE_LAPACK, @cold,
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

# Package-internal LA API (unexported; non-underscore bindings used across submodules)
const svd = _svd
const svd! = _svd!
const svdvals = _svdvals
const svdvals! = _svdvals!
const cond2 = _cond2
const nullspace = _nullspace
const numerical_rank = _numerical_rank
const get_svd_workspace = _get_svd_workspace
const damped_svd_solve = _damped_svd_solve
const dense_qr = _dense_qr
const least_squares_factor = _least_squares_factor
const least_squares_solve = _least_squares_solve
const dense_lu = _dense_lu
const dense_lu! = _dense_lu!
const dense_det = _dense_det
const dense_inv = _dense_inv
const solve_adjoint_upper = _solve_adjoint_upper
const dense_cholesky! = _dense_cholesky!
const dense_solve = _dense_solve
const blas_guard_enter! = _blas_guard_enter!
const blas_guard_exit! = _blas_guard_exit!
const InverseBlock = _InverseBlock
const inverse_block = _inverse_block
const inverse_columns! = _inverse_columns!
const StructInvWork = _StructInvWork
const structured_inv_work = _structured_inv_work
const structured_inverse! = _structured_inverse!
const invert_inner_schur! = _invert_inner_schur!
const compatible_solver_lu = _compatible_solver_lu
const invert_split_lu! = _invert_split_lu!
const condest_1norm_with_anorm! = _condest_1norm_with_anorm!
const ext_get = _ext_get
const qr_apply_vec! = _qr_apply_vec!
const batch_qr_apply_vec! = _batch_qr_apply_vec!
const factor_batch_split! = _factor_batch_split!
const factor_schur_tape! = _factor_schur_tape!
const factor_block_schur_tape! = _factor_block_schur_tape!
const factor_const_row_tape! = _factor_const_row_tape!
const factor_tri_schur_tape! = _factor_tri_schur_tape!
const factor_banded_tape! = _factor_banded_tape!
const factorize_batch_qr_inplace! = _factorize_batch_qr_inplace!
const ldiv_split_in_place! = _ldiv_split_in_place!
const overdet_consistent_step = _overdet_consistent_step

end # module LA
