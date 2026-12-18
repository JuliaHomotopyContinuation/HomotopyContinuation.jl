# Diagnostic for the affine regeneration code in HomotopyContinuation.jl 2.24.1.
# Use the same auxiliary variable and initial slice for both hypersurfaces.
using HomotopyContinuation
using LinearAlgebra, Random
const HC = HomotopyContinuation
BLAS.set_num_threads(1)
include("examples.jl")

@var u
println("seed\tdistance\ton_double_line\ton_simple_line")
for seed in seeds
    Random.seed!(UInt32(seed))
    F = example(:prefix)
    f = copy(expressions(F))
    HC.prepare_polynomials!(f, true, false)
    L = HC.linear_subspace(first(HC.initialize_witness_sets(2, 2)))
    x = variables(F)
    simple, double = HC.initialize_hypersurfaces(f, [x; u], x, L, false; threading = false)
    p = only(HC.points(simple))
    q = only(HC.points(double))
    on_double = membership(p, double; threading = false, show_progress = false)
    on_simple = membership(q, simple; threading = false, show_progress = false)
    println(join((seed, norm(p - q, Inf), on_double, on_simple), '\t'))
end
