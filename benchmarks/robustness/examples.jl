include("phase_folds.jl")

# The signs in these formulas follow the branch continuously along the real segment.
function examples()
    @var x y p e
    cases = NamedTuple[]
    function add(name, F, a, b, roots)
        return push!(
            cases, (;
                name, F, p₀ = ComplexF64.(a), p₁ = ComplexF64.(b),
                start = roots(first(a)), target = roots(first(b)),
            )
        )
    end
    add(
        "simple", System([x^17 - p], [x], [p]), [1.0], [2.0],
        t -> [ComplexF64[t^(1 / 17) * cispi(2k / 17)] for k in 0:16]
    )
    g = 0.01
    h = 2p^5 - 1
    add(
        "flat", System([(h^2 + e^2) * x^2 - (h - im * e)^2], [x], [p, e]),
        [-180.0, g], [20.0, g],
        t -> [ComplexF64[s * (2t^5 - 1 - im * g) / hypot(2t^5 - 1, g)] for s in (1, -1)]
    )
    # A step-size sweep and bisection found a change of branch in this case.
    c = 2p^3 - 1
    add(
        "cubic_turn", System([(c^2 + e^2) * x^2 - (c - im * e)^2], [x], [p, e]),
        [-112.0, 0.25], [16.0, 0.25],
        t -> [ComplexF64[s * (2t^3 - 1 - 0.25im) / hypot(2t^3 - 1, 0.25)] for s in (1, -1)]
    )
    for gap in (1.0e-8, 1.0e-14, 1.0e-22)
        add(
            "pole_$(gap)", System([x^2 - (p - im * e) / (p + im * e), y^4 - 1], [x, y], [p, e]),
            [-0.5, gap], [0.5, gap],
            t -> [ComplexF64[s * (t - im * gap) / hypot(t, gap), im^k] for k in 0:3 for s in (-1, 1)]
        )
    end
    for gap in (1.0e-8, 1.0e-18)
        add(
            "finish_$(gap)", System([(p^2 + e^2) * x^2 - (p - im * e)^2], [x], [p, e]),
            [-15 / 16, gap], [1 / 16, gap],
            t -> [ComplexF64[s * (t - im * gap) / hypot(t, gap)] for s in (1, -1)]
        )
    end
    return append!(cases, phase_fold_cases())
end
