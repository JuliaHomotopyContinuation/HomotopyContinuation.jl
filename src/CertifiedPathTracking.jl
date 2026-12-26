module CertifiedPathTracking

import Arblib
using Arblib: Acb, AcbRefVector, AcbRefMatrix
import LinearAlgebra
using MultiFloats: Float64x2
import Random

using ..ModelKit: ModelKit, System, InterpretedSystem,
    ComplexDF64, BALL_U, up, down, l1,
    CDisk, DDDisk, abs_up, abs_down, dd_abs_down,
    disk_mag, dddisk_mag, TaylorModel3,
    mul_01, eval_tm_range_centered, eval_tm_at, arb_tm_interpreter,
    variables, parameters, variable_groups, worker_system

using ..LA: SplitLU, SplitDDLU, _InverseBlock, _inverse_block, _invert_split_lu!, factorize!

using ..HomotopyContinuation:
    LinearSubspace, ambient_dim, codim, dim,
    _sample_scaled_subspace, _subspace_to_params, _build_slice_system,
    Tracker, Result, each_path, _default_workers, _extract_modelkit_system,
    Checkpoint, CheckpointRejected, _CheckpointDestination, _checkpoint_hash,
    _checkpoint_store, checkpoint!, checkpoint_value,
    TerminalProgress, _ProgressMode, _ProgressObserver, _emit_progress,
    _extra_values!, _label, _observer, _observing, _progress, _progress_batch,
    _progress_log, _progress_meter!, _progress_option, _progress_stride,
    _progress_title, _progress_values!, _register_progress_mode!, _v2_time,
    _with_progress, _advance_paths!, _finish_paths!, _path_progress,
    _box_table, _count_string, _num, _point_preview, _preview_number,
    _print_block, _print_fieldname, _print_header, _print_steps,
    _print_warning, _println_warning, _short_list, @named_result,
    certificates, certify, disjoint, inside, outer_ball,
    overlapping_pairs, uf_find, uf_union!,
    _SparseRow, _proves_row_rank, _syzygy_row_basis

import ..HomotopyContinuation:
    orbits,
    _progress_start_event, _progress_finish, _progress_stage,
    _update_mode_panel!, _render_mode_lines!

include("certification/certified_tracker.jl")
include("certification/certified_monodromy.jl")
include("certification/checkpointed_paths.jl")
include("certification/progress.jl")
include("certification/displays.jl")

end # module CertifiedPathTracking
