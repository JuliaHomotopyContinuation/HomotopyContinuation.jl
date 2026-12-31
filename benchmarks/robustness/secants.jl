# Observe the steps without changing their acceptance or retry decisions.
using HomotopyContinuation, LinearAlgebra, Test
using HomotopyContinuation: set_scale!
include("phase_folds.jl")
const HC = HomotopyContinuation
BLAS.set_num_threads(1)

# D = J(x,p)⁻¹ [F(y,p) - F(x,p)] - (y-x). The same parameter p must
# be used in both evaluations, even though y lies on the next fiber.
function remainder_at(F, x, y, p)
    u, v = similar(x), similar(x)
    J = Matrix{ComplexF64}(undef, length(x), length(x))
    HC.ModelKit.evaluate_and_jacobian!(u, J, F, x, p)
    HC.ModelKit.evaluate!(v, F, y, p)
    return (J \ (v - u)) - (y - x)
end

function reversal(F, x, y, p, q)
    old = remainder_at(F, x, y, p)
    new = remainder_at(F, y, x, q)
    return real(dot(old, new)) < 0
end

function inspect_steps()
    o = HC.HCCore._regular_tracking_options(HC.HCCore.first_pass_options(:default))
    transitions = changes = hits = false_alarms = 0
    for (; name, system, start, goal, p₀, p₁) in direction_cases()
        F = InterpretedSystem(system)
        H = ParameterHomotopy(F, p₀, p₁; path = :linear)
        tracker = set_scale!(Tracker(H; options = o), [start])
        path = init!(tracker, start)
        params(s) = p₀ + s.t * (p₁ - p₀)
        branch(s) = let t = first(params(s))
            sign(real(s.x[1] - (2 + t^2 - t^3 / 3)))
        end
        a = path_info(path)
        while !is_finished(path)
            step!(path)
            b = path_info(path)
            b.accepted == a.accepted && continue
            changed = branch(a) != branch(b)
            flagged = reversal(F, a.x, b.x, params(a), params(b))
            transitions += 1
            changes += changed
            hits += changed && flagged
            false_alarms += !changed && flagged
            a = b
        end
        is_success(path) || error("Incomplete path $name")
        (branch(a) == 1) == (norm(a.x - goal, Inf) < 1.0e-8) || error("Unexpected endpoint $name")
    end
    return (; transitions, changes, hits, false_alarms)
end

@testset "Limits of a secant check" begin
    @var x t
    p, q = ComplexF64[-0.5], ComplexF64[0.5]
    # At t = -1/2 the positive branch starts at 2. At t = 1/2 the
    # negative branch also equals 2. The secant to this wrong root is zero.
    F = System([(x - 2 - 1.25t)^2 - (t^2 + (3 / 8)^2)], [x], [t])
    start = ComplexF64[2]
    proof = only(certify_paths(F, [start], p, q; workers = 1))
    @test proof.certified
    @test abs(only(proof.end_box.center) - 3.25) < 1.0e-10
    @test !reversal(InterpretedSystem(F), start, copy(start), p, q)

    # The exact regular branch x=t has J=1. A coefficient goes through
    # zero, so its secant remainder t*(Δx)^2 changes sign.
    G = System([x - t + t * (x - t)^2], [x], [t])
    proof = only(certify_paths(G, [p], p, q; workers = 1))
    @test proof.certified
    @test norm(proof.end_box.center - q, Inf) < 1.0e-10
    @test reversal(InterpretedSystem(G), p, q, p, q)
end
println(inspect_steps())
