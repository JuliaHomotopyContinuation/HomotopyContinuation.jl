module CertifiedPathTracking

import Arblib
using Arblib: Acb, AcbRefVector, AcbRefMatrix
import LinearAlgebra
import Random
using MultiFloats: Float64x2

import HomotopyContinuationCore: orbits

using HomotopyContinuationCore:
    HomotopyContinuationCore, ModelKit,
    @named_result, Checkpoint, CheckpointRejected, LinearSubspace,
    SplitDDLU, SplitLU, _CheckpointDestination, _InverseBlock, _SparseRow,
    _build_slice_system, _checkpoint_hash, _checkpoint_store,
    _count_string, _default_workers, _extract_modelkit_system, _inverse_block,
    _invert_split_lu!, _num, _print_block, _print_header, _print_warning,
    _println_warning, _progress, _progress_batch, _proves_row_rank,
    _sample_scaled_subspace, _short_list, _subspace_to_params,
    _syzygy_row_basis, ambient_dim, checkpoint!, checkpoint_value, codim,
    each_path, factorize!, outer_ball, overlapping_pairs, uf_find,
    uf_union!, worker_system

using HomotopyContinuationCore.ModelKit:
    BALL_U, CDisk, ComplexDF64, DDDisk, TaylorModel3, abs_down, abs_up,
    arb_tm_interpreter, dd_abs_down, dddisk_mag, disk_mag, down,
    eval_tm_at, eval_tm_range_centered, mul_01, up

include("certified_tracker.jl")
include("certified_monodromy.jl")
include("checkpointed_paths.jl")
include("displays.jl")

end # module CertifiedPathTracking
