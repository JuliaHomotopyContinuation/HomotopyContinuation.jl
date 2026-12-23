module CertifiedPathTracking

import Arblib
using Arblib: Acb, AcbRefVector, AcbRefMatrix
import LinearAlgebra
import Random
using MultiFloats: Float64x2

import HomotopyContinuationCore: orbits

using ModelKit:
    ModelKit, BALL_U, CDisk, ComplexDF64, DDDisk, TaylorModel3, abs_down,
    abs_up, arb_tm_interpreter, dd_abs_down, dddisk_mag, disk_mag, down,
    eval_tm_at, eval_tm_range_centered, mul_01, up, worker_system

using HomotopyContinuationCore:
    HomotopyContinuationCore,
    @named_result, Checkpoint, CheckpointRejected, LinearSubspace,
    SplitDDLU, SplitLU, _CheckpointDestination, _InverseBlock, _SparseRow,
    _build_slice_system, _checkpoint_hash, _checkpoint_store,
    _count_string, _default_workers, _extract_modelkit_system, _inverse_block,
    _invert_split_lu!, _num, _print_block, _print_header, _print_warning,
    _println_warning, _progress, _progress_batch, _proves_row_rank,
    _sample_scaled_subspace, _short_list, _subspace_to_params,
    _syzygy_row_basis, ambient_dim, checkpoint!, checkpoint_value, codim,
    each_path, factorize!, outer_ball, overlapping_pairs, uf_find,
    uf_union!

include("certified_tracker.jl")
include("certified_monodromy.jl")
include("checkpointed_paths.jl")
include("displays.jl")

# Companion-package extension interface
public CertifiedTrackerWorkspace, ExactSegment, CertifiedPartitionTraces,
    StabilizerLevel,
    prepare_certified_problem, certify_disjoint_base_fiber, certify_point_box!,
    certify_paths_compiled, match_end_box_to_base, boxes_disjoint,
    make_exact_segment, to_exact_complex_rat, bezout_bound,
    certified_partition_traces, certified_tilted_traces, certified_trace_moves,
    certified_trace_parameters, certified_trace_verdict,
    schreier_sims, in_group, perm_orbits

end # module CertifiedPathTracking
