module HomotopyContinuationCore

import LinearAlgebra
import Random
using MultiFloats: Float64x2

import HomotopyContinuationModelKit
using HomotopyContinuationModelKit: ModelKit
using HomotopyContinuationModelKit.ModelKit: WASM_PROFILE, WASM_BUILD, EXTENDED_TRACKING, USE_LAPACK,
    ComplexDF64, ComplexQD, worker_system

# Layer 1: Linear algebra (dense LU/QR/SVD, extended-precision LU/QR, structured & SIMD batch LU/QR)
include("LA.jl")
using .LA

# Layers 2–4: Shared internal infrastructure (formatting, progress, checkpoints)
include("printing.jl")
using .Printing: Printing
include("progress.jl")
using .Progress
include("checkpoints.jl")
using .Checkpoints

# Layer 5: Self-contained Krawczyk/Arb certification, point sets, row relations,
# square-up, Kantorovich duplicate detection & PackedKDTree spatial index
include("Certification.jl")
using .Certification

# Layer 6: Core — Homotopy protocol, tracking, endgames, and solve pipeline
include("HCCore.jl")
using .HCCore

# Layer 7: Start systems (MixedSubdivisions-free: scaling, total-degree, multi-homogeneous, ab-initio solve)
include("StartSystems.jl")
using .StartSystems

# Layer 8: Polyhedral start-system module (merged into Core to avoid a serial precompile hop and invalidations)
include("PolyhedralHomotopy.jl")
using .PolyhedralHomotopy

end # module HomotopyContinuationCore
