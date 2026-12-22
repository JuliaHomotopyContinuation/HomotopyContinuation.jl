module CertifiedPathTracking

import Arblib
using Arblib: Acb, AcbRefVector, AcbRefMatrix
import LinearAlgebra
import Random
using MultiFloats: Float64x2

using HomotopyContinuationCore
using HomotopyContinuationCore: ModelKit
using HomotopyContinuationCore.ModelKit:
    TaylorModel3, arb_tm_interpreter, eval_tm_at, eval_tm_range_centered, mul_01
import HomotopyContinuationCore: orbits

using HomotopyContinuationCore:
    @named_result, BALL_U, CDisk, ComplexDF64, DDDisk,
    SplitDDLU, SplitLU, _CheckpointDestination,
    _InverseBlock, _SparseRow, _build_slice_system, _checkpoint_hash,
    _checkpoint_store, _count_string, _default_workers, _extract_modelkit_system,
    _inverse_block,
    _invert_split_lu!, _num, _print_block, _print_header, _print_warning,
    _println_warning, _progress, _progress_batch, _proves_row_rank,
    _sample_scaled_subspace, _short_list, _subspace_to_params,
    _syzygy_row_basis, abs_down, abs_up, dd_abs_down,
    dddisk_mag, disk_mag, down, each_path,
    factorize!, l1, outer_ball,
    overlapping_pairs, uf_find, uf_union!, up, worker_system

include("certified_tracker.jl")
include("certified_monodromy.jl")
include("checkpointed_paths.jl")
include("displays.jl")

end # module CertifiedPathTracking
