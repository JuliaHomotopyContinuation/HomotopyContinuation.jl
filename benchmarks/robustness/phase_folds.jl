# Multiplication by (1 + i*a*t)^2 changes the phase of the determinant.
# It cannot change a root for real t and a. The two signs are continuous
# and distinct for every positive gap. Use the same order at both ends.
function phase_fold_cases()
    @var x y t e a
    cases = NamedTuple[]
    gap = 1.0e-6
    for (name, b, rate, cubic, packed) in (
            ("phase_default", 0.185, 10.0, true, false),
            ("phase_direct", 0.625, 4.0, true, false),
            ("phase_reverse", 0.26, 4.25, false, false),
            ("phase_batch", 0.185, 10.0, true, true),
        )
        center(s) = cubic ? 2 + s^2 - s^3 / 3 : 2 + s^2
        f = (1 + im * a * t)^2 * ((x - center(t))^2 - (t^2 + e^2))
        F = System([f, packed ? y^4 - 1 : y - 1], [x, y], [t, e, a])
        roots(s) = [
            ComplexF64[center(s) + sign * hypot(s, gap), im^j]
                for j in 0:(packed ? 3 : 0) for sign in (1, -1)
        ]
        push!(
            cases, (;
                name, F, p₀ = ComplexF64[-b, gap, rate], p₁ = ComplexF64[1 - b, gap, rate],
                start = roots(-b), target = roots(1 - b),
            )
        )
    end
    return cases
end

# For y = 1, adding -k*(y-1)^2 preserves the solutions and their Jacobians.
# In direction v the nonlinear remainder is proportional to v₁² - k*v₂².
# Fix v to the original PR 764 direction. A change to the tracker must not
# change the test system. The first coordinate follows the positive sign.
function direction_cases()
    @var x y z t e a k l
    c(s) = 2 + s^2 - s^3 / 3
    gap = 1.0e-6
    f = (x - c(t))^2 - k * (y - 1)^2 - (t^2 + e^2)
    F = System([(1 + im * a * t)^2 * f, y - 1], [x, y], [t, e, a, k])
    G = System([(1 + im * a * t)^2 * (f - l * (z - 1)^2), y - 1, z - 1], [x, y, z], [t, e, a, k, l])
    cases = NamedTuple[]
    function add(name, system, b, params...)
        p(s) = ComplexF64[s, gap, params...]
        p₀, p₁ = p(-b), p(1 - b)
        root(s) = vcat(ComplexF64[c(s) + hypot(s, gap)], ones(ComplexF64, size(system, 2) - 1))
        start, goal = root(-b), root(1 - b)
        return push!(cases, (; name, system, start, goal, p₀, p₁))
    end
    for (b, rate) in ((0.185, 10.0), (0.625, 4.0), (0.5, 0.0))
        w = c(-b) + hypot(b, gap)
        v₁ = w * (0.125 * cis(2.4))
        v₂ = 0.125 * cis(4.8)
        κ = (v₁ / v₂)^2
        for frac in (0.0, 1 - 1.0e-5, 1 - 1.0e-10, 1.0)
            add("b=$(b)_k=$(frac)", F, b, rate, frac * κ)
        end
        add("b=$(b)_mirror", F, b, rate, conj(κ))
        # With one more variable, real coefficients can cancel both
        # conjugate directions. Use 2cos(2θ) = exp(2iθ) + exp(-2iθ).
        add("b=$(b)_both", G, b, rate, 2 * w^2 * cos(4.8), -w^2)
    end
    return cases
end
