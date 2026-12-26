module Certification

using MultiFloats: Float64x2, Float64x4
import Arblib
using Arblib: Acb, AcbRefVector, AcbRefMatrix
import LinearAlgebra
import Random
import Serialization

using ModelKit: ModelKit, System, InterpretedSystem, WASM_BUILD,
    ComplexDF64, ComplexQD, BALL_U, up,
    CDisk, DDDisk, abs_up, dd_abs_down, disk_dist_up, disk_dist_down,
    disk_mag, dddisk_mag,
    degrees, nparameters, nvariables, parameters,
    certification_system
import ModelKit: is_real, worker_system

using ..LA: LA, SplitLU, SplitDDQR, SolverLU, LU_SPLIT,
    factorize!, inv_matrix!
import ..LA: symbolic_system, batch_eval_system, batch_scaling, solver_lu

using ..Printing: Printing

include("certification/point_sets.jl")
include("certification/krawczyk.jl")
include("certification/row_relations.jl")
include("certification/square_up.jl")
include("certification/duplicates.jl")
include("certification/root_index.jl")
include("certification/incremental.jl")
include("certification/streaming.jl")
include("certification/cache_api.jl")

# Clean unexported module API (no `_` prefixes across module boundaries)
const KDNode = _KDNode
const KD_LEAF = _KD_LEAF
const RootIndex = _RootIndex
const RootStore = _RootStore
const SparseRow = _SparseRow
const acb_mid_to_qd = _acb_mid_to_qd
const cball_to_acb! = _cball_to_acb!
const certificate_relation = _certificate_relation
const checked_cache_system = _checked_cache_system
const coordinate_scales = _coordinate_scales
const excess_solution_check_with_cache = _excess_solution_check
const insert_certificate! = _insert_certificate!
const kd_adjust_path_subsize! = _kd_adjust_path_subsize!
const kd_collect_all! = _kd_collect_all!
const kd_enc_coord = _kd_enc_coord
const kd_find_first = _kd_find_first
const kd_gather_cert! = _kd_gather_cert!
const kd_gather_scaled! = _kd_gather_scaled!
const kd_insert_id! = _kd_insert_id!
const kd_is_finite_enc = _kd_is_finite_enc
const kd_rebuild_subtree! = _kd_rebuild_subtree!
const kd_split_leaf! = _kd_split_leaf!
const kd_store_coord = _kd_store_coord
const kd_store_rad = _kd_store_rad
const kd_vec_coord = _kd_vec_coord
const probe_phases = _probe_phases
const projected_certificate! = _projected_certificate!
const proven_nonreal = _proven_nonreal
const proves_row_rank = _proves_row_rank
const reality_counts = _reality_counts
const reindex_certificate = _reindex_certificate
const squared_system = _squared_system
const syzygy_row_basis = _syzygy_row_basis
const tighten_undecided_certificates! = _tighten_undecided_certificates!
const widen_krawczyk_matrix! = _widen_krawczyk_matrix!
const with_candidate = _with_candidate
const write_certificate = _write_certificate

public CERTIFY_MAX_PRECISION, CertifyCache, DuplicateCache, NewtonEstimate,
    PackedKDTree, SparseRow, WEYL_A, acb_mid_to_qd, arb_certify!,
    ball_krawczyk_matrix!, cball_to_acb!, certifiable, certificate_relation,
    certify_cache, certify_endpoint!, dd_residual!, disjoint, distinct_classes,
    inside, is_converged, is_real_cert_system, jacobian_lu!, kd_collect_all!,
    kd_enc_coord, kd_find_first, kd_gather_cert!, kd_gather_scaled!,
    kd_insert_id!, kd_is_finite_enc, kd_store_coord, kd_store_rad,
    kd_vec_coord, newton_estimate!, outer_ball, overlapping_pairs,
    probe_phase, probe_phases, projection_coefficients, projection_interval,
    proves_row_rank, refine!, reindex_certificate, solutions,
    syzygy_row_basis, uf_find, uf_union!, weighted_krawczyk_rows!,
    widen_krawczyk_matrix!, wnorm

end # module Certification
