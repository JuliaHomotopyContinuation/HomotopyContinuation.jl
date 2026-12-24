# Independent check of equation (7) of 1605.04203 at t = 4.
# Solve the eleven linear rows before considering the common product.
function lift_central(v)
    u0, v0, u1, v1, s5, s6, s7 = v
    x = [4 - u0, 16 - v0, u1, v1, 2 * (u0 + v0) - v1, 4 * u0 - u1, 4 * v0 - u1]
    s = [2 * s5 + 4 * s6, 2 * s5 + 4 * s7 + 1, s6 + s7, s5, s5, s6, s7]
    return [u0, v0, u1, v1, x..., s...]
end

# Canonical row space of affine forms, with the constant term last.
function row_basis(A)
    R = Rational{BigInt}.(A)
    i = 0
    for j in axes(R, 2)
        k = findfirst(r -> r > i && !iszero(R[r, j]), axes(R, 1))
        isnothing(k) && continue
        i += 1
        R[i, :], R[k, :] = R[k, :], R[i, :]
        R[i, :] ./= R[i, j]
        for r in axes(R, 1)
            i == r || (R[r, :] .-= R[r, j] .* R[i, :])
        end
    end
    return R[1:i, :]
end

function central_flats()
    # Interpret the last column as the homogenizing coordinate.
    # When all x_i*s_i vanish, at least one of x_i and s_i vanishes for
    # each i. Discard duplicates and included flats.
    b = lift_central(zeros(Int, 7))
    A = hcat((lift_central(Int.(1:7 .== i)) - b for i in 1:7)..., b)
    flats = Set{Matrix{Rational{BigInt}}}()
    for mask in 0:127
        rows = [4 + i + (isodd(mask >> (i - 1)) ? 7 : 0) for i in 1:7]
        R = row_basis(A[rows, :])
        push!(flats, R)
    end
    maximal = [R for R in flats if !any(S -> size(S, 1) < size(R, 1) && row_basis([R;S]) == R, flats)]
    # A row with only the last entry nonzero forces the homogenizing coordinate to zero.
    infinite(R) = all(iszero, R[end, 1:7])
    profile(test) = sort([[7 - size(R, 1), 1] for R in maximal if test(R)])
    return (; affine = profile(!infinite), at_infinity = profile(infinite))
end

function central_slice(seed)
    # Force the common product to be nonzero with a reciprocal variable.
    # Slice the seven original free coordinates, never the reciprocal.
    @var u v a b c d e w
    vars = [u, v, a, b, c, d, e]
    p = lift_central(vars)
    products = p[5:11] .* p[12:18]
    rng = Random.Xoshiro(seed)
    cut = sum(randn(rng, ComplexF64) * t for t in vars) - randn(rng, ComplexF64)
    G = System([products[1] .- products[2:7]; cut; w * products[1] - 1], [vars; w])
    R = solve(
        G; seed, start_system = :total_degree, certify = :full,
        tearing = :none, targets = :all, workers = 1
    )
    return (; R, points = [lift_central(z[1:7]) for z in solutions(R)])
end
