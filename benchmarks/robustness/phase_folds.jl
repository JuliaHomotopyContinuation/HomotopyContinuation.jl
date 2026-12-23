# Multiplication by (1 + i*a*t)^2 changes the phase of the determinant.
# It cannot change a root for real t and a. The two signs are continuous
# and distinct for every positive gap. Use the same order at both ends.
function phase_fold_cases()
    @var x y t e a
    cases = NamedTuple[]
    gap = 1e-6
    for (name, b, rate, cubic, packed) in (
        ("phase_default", 0.185, 10.0, true, false),
        ("phase_direct", 0.625, 4.0, true, false),
        ("phase_reverse", 0.26, 4.25, false, false),
        ("phase_batch", 0.185, 10.0, true, true),
    )
        center(s) = cubic ? 2 + s^2 - s^3 / 3 : 2 + s^2
        f = (1 + im*a*t)^2 * ((x - center(t))^2 - (t^2 + e^2))
        F = System([f, packed ? y^4 - 1 : y - 1], [x, y], [t, e, a])
        roots(s) = [ComplexF64[center(s) + sign*hypot(s, gap), im^j]
                    for j in 0:(packed ? 3 : 0) for sign in (1, -1)]
        push!(cases, (;name, F, p₀=ComplexF64[-b, gap, rate], p₁=ComplexF64[1-b, gap, rate],
                       start=roots(-b), target=roots(1-b)))
    end
    cases
end
