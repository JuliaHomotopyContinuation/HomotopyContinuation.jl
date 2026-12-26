using Test
using CheckConcreteStructs: all_concrete
using HomotopyContinuation
using ModelKit: ModelKit
using HomotopyContinuationCore: HomotopyContinuationCore
using PolyhedralHomotopy: PolyhedralHomotopy
using CertifiedPathTracking: CertifiedPathTracking
using MonodromyHomotopy: MonodromyHomotopy
using NumericalAlgebraicGeometry: NumericalAlgebraicGeometry

include(joinpath(dirname(dirname(@__DIR__)), "workloads", "workloads.jl"))
include(joinpath(@__DIR__, "helpers", "concrete_types_analysis.jl"))

const PACKAGES = (
    ModelKit,
    HomotopyContinuationCore,
    PolyhedralHomotopy,
    CertifiedPathTracking,
    MonodromyHomotopy,
    NumericalAlgebraicGeometry,
    HomotopyContinuation,
)

# Compile-time symbolic DAG/IR nodes (holding 12-member LitNum union) and
# intentional @cfunction vtable type-erasure carriers in Core.
const ALLOWLIST = Set{Tuple{Symbol, Symbol}}(
    [
        (:ModelKit, :IRStatement),
        (:ModelKit, :LitKey),
        (:ModelKit, :Node),
        (:ModelKit, :_HTerm),
        (:HomotopyContinuationCore, :BatchWorkspace),
        (:HomotopyContinuationCore, :DDResidualBuf),
        (:HomotopyContinuationCore, :Extended),
        (:HomotopyContinuationCore, :OpaqueHomotopy),
        (:HomotopyContinuationCore, :OpaqueSegment),
        (:HomotopyContinuationCore, :OpaqueSystem),
        (:HomotopyContinuationCore, :_PatchedBatchWork),
        (:HomotopyContinuationCore, :_ScaledBatchWork),
        (:HomotopyContinuationCore, :_SlicedBatchWork),
    ]
)

test_concrete_types(PACKAGES, Workloads.run, Workloads.workloads(); allowlist = ALLOWLIST)
