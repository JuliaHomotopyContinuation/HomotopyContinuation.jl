# LU factorization and solve: HomotopyContinuation.SplitLU vs HomotopyContinuation.jl's lu!/lu_ldiv! and LAPACK.
# v2 cannot share an environment with HomotopyContinuation (SymEngine_jll versions differ), so its
# routines are copied below from v2.22.4 src/linear_algebra.jl (MIT, see
# LICENSE-HomotopyContinuation).
#
#   julia --project=benchmarks -e 'using Pkg; Pkg.instantiate()'   # once
#   julia --project=benchmarks benchmarks/linear_algebra.jl
#
# Prints ns per call (minimum over samples) and the solution error relative to A \ b.
using HomotopyContinuation, LinearAlgebra, BenchmarkTools, Random

module HC
    function lu!(A::AbstractMatrix{T}, ipiv) where {T}
        m, n = size(A)
        @inbounds for k in 1:min(m, n)
            kp = k
            amax = abs2(A[k, k])
            for i in (k + 1):m
                absi = abs2(A[i, k])
                kp, amax = ifelse(absi > amax, (i, absi), (kp, amax))
            end
            ipiv[k] = kp
            if !iszero(amax)
                if k != kp
                    for i in 1:n
                        A[k, i], A[kp, i] = A[kp, i], A[k, i]
                    end
                end
                Akk = A[k, k]
                for i in (k + 1):m
                    @fastmath A[i, k] = A[i, k] / Akk
                end
            end
            for j in (k + 1):n
                A_kj = A[k, j]
                for i in (k + 1):m
                    A[i, j] -= A[i, k] * A_kj
                end
            end
        end
        return A
    end
    function lu_ldiv!(x, A, ipiv, b)
        x === b || copyto!(x, b)
        n = size(A, 2)
        @inbounds begin
            for i in 1:n
                ipiv[i] != i && ((x[i], x[ipiv[i]]) = (x[ipiv[i]], x[i]))
            end
            for j in 1:n
                xj = x[j]
                for i in (j + 1):n
                    x[i] -= A[i, j] * xj
                end
            end
            for j in n:-1:1
                xj = x[j] = (@fastmath A[j, j] \ x[j])
                for i in 1:(j - 1)
                    x[i] -= A[i, j] * xj
                end
            end
        end
        return x
    end
end

Random.seed!(1)
println(join(["n", "HC_lu", "v3_lu", "LAPACK_lu", "HC_solve", "v3_solve", "LAPACK_solve", "v3_err"], '\t'))
for n in (6, 8, 11, 13, 17, 24, 32, 48)
    A = randn(ComplexF64, n, n)
    b = randn(ComplexF64, n)
    x = similar(b)
    H = copy(A); ipiv = zeros(Int, n)
    F = HomotopyContinuation.SplitLU(n)
    B = copy(A)
    t_hc_lu = @belapsed (copyto!($H, $A); HC.lu!($H, $ipiv)) seconds = 1
    t_lu = @belapsed HomotopyContinuation.factorize!($F, $A) seconds = 1
    t_lapack_lu = @belapsed (copyto!($B, $A); LAPACK.getrf!($B)) seconds = 1
    L = lu(A)
    HC.lu!(copyto!(H, A), ipiv)
    t_hc_solve = @belapsed HC.lu_ldiv!($x, $H, $ipiv, $b) seconds = 1
    t_solve = @belapsed ldiv!($x, $F, $b) seconds = 1
    t_lapack_solve = @belapsed ldiv!($x, $L, $b) seconds = 1
    ldiv!(x, F, b)
    err = norm(x - A \ b) / norm(A \ b)
    @assert norm(HC.lu_ldiv!(similar(b), H, ipiv, b) - A \ b) / norm(A \ b) < 1.0e-12
    ns(t) = round(1.0e9t, digits = 1)
    println(join(Any[n, ns(t_hc_lu), ns(t_lu), ns(t_lapack_lu), ns(t_hc_solve), ns(t_solve), ns(t_lapack_solve), err], '\t'))
end
