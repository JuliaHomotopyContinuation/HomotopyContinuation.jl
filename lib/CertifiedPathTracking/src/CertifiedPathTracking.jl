module CertifiedPathTracking

import Arblib
using Arblib: Acb, AcbRefVector, AcbRefMatrix
import LinearAlgebra
using MultiFloats: Float64x2
import Random

import HomotopyContinuationCore
using HomotopyContinuationCore.ModelKit: ModelKit,
    ComplexDF64, BALL_U, up, down,
    CDisk, DDDisk, abs_up, abs_down, dd_abs_down,
    disk_mag, dddisk_mag, TaylorModel3,
    mul_01, eval_tm_range_centered, eval_tm_at, arb_tm_interpreter,
    worker_system

using HomotopyContinuationCore.LA: LA, SplitLU, SplitDDLU, factorize!
using HomotopyContinuationCore.Printing: Printing, @named_result
using HomotopyContinuationCore.Progress: Progress
using HomotopyContinuationCore.Checkpoints: Checkpoints, Checkpoint, CheckpointRejected,
    checkpoint!, checkpoint_value
using HomotopyContinuationCore.Certification: outer_ball,
    overlapping_pairs, uf_find, uf_union!,
    SparseRow, proves_row_rank, syzygy_row_basis

using HomotopyContinuationCore.HCCore: HCCore,
    LinearSubspace, ambient_dim, codim,
    each_path, default_workers, ProgressMode

import HomotopyContinuationCore.HCCore: orbits

include("certified_path_tracking/certified_tracker.jl")
include("certified_path_tracking/certified_monodromy.jl")
include("certified_path_tracking/checkpointed_paths.jl")
include("certified_path_tracking/progress.jl")
include("certified_path_tracking/displays.jl")

# Clean unexported module API (no `_` prefixes across module boundaries)
const CertifiedPartitionTraces = _CertifiedPartitionTraces
const ExactSegment = _ExactSegment
const StabLevel = _StabLevel
const bezout_bound = _bezout_bound
const certified_partition_traces = _certified_partition_traces
const certified_tilted_traces = _certified_tilted_traces
const certified_trace_moves = _certified_trace_moves
const certified_trace_parameters = _certified_trace_parameters
const certified_trace_verdict = _certified_trace_verdict
const certify_disjoint_base_fiber = _certify_disjoint_base_fiber
const certify_paths_compiled = _certify_paths_compiled
const certify_point_box! = _certify_point_box!
const in_group = _in_group
const make_exact_segment = _make_exact_segment
const match_end_box_to_base = _match_end_box_to_base
const perm_orbits = _perm_orbits
const prepare_certified_problem = _prepare_certified_problem
const schreier_sims = _schreier_sims
const to_exact_complex_rat = _to_exact_complex_rat

function __init__()
    Progress.register_mode!(:certified_tracking, _ProofProgress())
    Progress.register_mode!(:certified_monodromy, _ProofProgress())
    return nothing
end

end # module CertifiedPathTracking
