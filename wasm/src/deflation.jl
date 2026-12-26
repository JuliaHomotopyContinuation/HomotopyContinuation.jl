# Numerical Jacobian-minor deflation, as in HomotopyContinuation.deflate_witness. Work on
# coefficient rows instead of symbolic expressions. A successful rank test
# is for the augmented equations only, never a multiplicity certificate.
struct Deflation
    ranks::Vector{Int}
    x::Point
    residual::Float64
end
const deflated = Ref(Deflation(Int[], ComplexF64[], Inf))
function deflation_rank(k::Int32)
    seq = deflated[].ranks
    return 0 <= k < length(seq) ? Int32(seq[k + 1]) : Int32(-1)
end
function deflation_value(k::Int32)
    r = deflated[]
    k == -1 && return r.residual
    0 <= k < 2length(r.x) || return NaN
    z = r.x[1 + (k >> 1)]
    return iseven(k) ? real(z) : imag(z)
end

function normalize_row!(row)
    scale = 0.0
    for t in row
        scale = max(scale, abs(t.value))
    end
    0 < scale < Inf || return false
    for k in eachindex(row)
        t = row[k]
        row[k] = Term(t.powers, 0, t.value / scale)
    end
    return true
end
function derivative(row, j)
    out = Row()
    for t in row
        for k in eachindex(t.powers)
            v, d = t.powers[k]
            v == j || continue
            p = copy(t.powers)
            if d == 1
                deleteat!(p, k)
            else
                p[k] = (j, d - 1)
            end
            push!(out, Term(p, 0, t.value * d))
        end
    end
    return out
end
function evaluate_row(row, x)
    value = zero(ComplexF64)
    scale = 0.0
    for t in row
        z = t.value
        for (j, d) in t.powers
            z *= positive_power(x[j], d)
        end
        value += z
        scale += abs(z)
    end
    return value, max(1.0, scale)
end
function evaluate_rows!(values, J, rows, derivatives, x)
    worst = 0.0
    for i in eachindex(rows)
        v, scale = evaluate_row(rows[i], x)
        isfinite(v) && isfinite(scale) || return Inf
        worst = max(worst, abs(v) / scale)
        values[i] = v
        for j in eachindex(x)
            J[i, j] = first(evaluate_row(derivatives[i, j], x))
        end
    end
    return all(isfinite, J) ? worst : Inf
end

# Expand only nonzero cofactors. Bound the total number of minors and
# charge recursive expansion to the same budget as polynomial input.
function minor_row(s, D, I, K, i)::Row
    s.work -= 1
    s.work >= 0 || return fail!(s, -33)
    i == length(I) && return D[I[i], K[i]]
    row = Row()
    for j in i:length(K)
        entry = D[I[i], K[j]]
        isempty(entry) && continue
        K[i], K[j] = K[j], K[i]
        sub = minor_row(s, D, I, K, i + 1)
        K[i], K[j] = K[j], K[i]
        s.error == 0 || return Row()
        combine!(s, row, product(s, entry, sub), i == j ? 1 : -1)
        s.error == 0 || return Row()
    end
    return row
end
function minor_count(n, k)
    c = 1
    for j in 1:min(k, n - k)
        c = div(c * (n - j + 1), j)
        c > 10000 && return 10001
    end
    return c
end
function augment!(s, rows, D, k)
    m, n = size(D)
    minor_count(m, k) * minor_count(n, k) <= 10000 || return fail!(s, -33)
    subsets = HomotopyContinuation.index_subsets(n, k)
    for I in HomotopyContinuation.index_subsets(m, k), K in subsets
        # The 1x1 case borrows a derivative. Never rescale it in place.
        row = copy(minor_row(s, D, I, K, 1))
        s.error == 0 || return Row()
        isempty(row) && continue
        normalize_row!(row) || return fail!(s, -15)
        push!(rows, row)
    end
    return Row()
end

function _equilibrate_deflation_jac!(J_eq, J, rows, D, x)
    m, n = size(J)
    x_ref = Vector{ComplexF64}(undef, n)
    for j in 1:n
        sc = max(1.0, abs(x[j]))
        x_ref[j] = x[j] + 1.0e-2 * sc * cis(2π * j / 7)
    end
    v_ref = zeros(ComplexF64, m)
    J_ref = zeros(ComplexF64, m, n)
    evaluate_rows!(v_ref, J_ref, rows, D, x_ref)
    for i in 1:m
        rn = 0.0
        for j in 1:n
            a = abs(J[i, j])
            r = abs(J_ref[i, j])
            a > rn && (rn = a)
            isfinite(r) && r > rn && (rn = r)
        end
        inv_r = (rn > 0.0 && isfinite(rn)) ? inv(rn) : 1.0
        for j in 1:n
            J_eq[i, j] = J[i, j] * inv_r
        end
    end
    return J_eq
end

function deflate_point(a, c, x, max_depth)
    rows = Row[]
    n = length(x)
    for i in 1:n
        row = Row()
        for k in slots(a, i)
            iszero(c[k]) && continue
            p = a.powers[k]
            push!(row, Term([(j, p[j]) for j in 1:n if p[j] > 0], 0, c[k]))
        end
        normalize_row!(row) || return Int32(-23)
        push!(rows, row)
    end
    s = Cursor(1, 0, 0, Char[], 8_000_000)
    ranks = Int[]
    for depth in 0:Int(max_depth)
        m = length(rows)
        m * n <= 100000 || return Int32(-33)
        D = [derivative(rows[i], j) for i in 1:m, j in 1:n]
        J = zeros(ComplexF64, m, n)
        J_eq = zeros(ComplexF64, m, n)
        values = zeros(ComplexF64, m)
        err = evaluate_rows!(values, J, rows, D, x)
        (isfinite(err) && err <= 1.0e-4) || return Int32(-36)
        _equilibrate_deflation_jac!(J_eq, J, rows, D, x)
        rank = HomotopyContinuation.LA.numerical_rank(J_eq; atol = 1.0e-3)
        if rank == n
            # Verify regular full-rank deflation via Gauss–Newton polish with contraction check.
            # On a premature singular stage (linear contraction ~ 0.5 and shrinking J_eq),
            # reject full rank, keep the sharpened iterate, and continue deflating.
            x_try = copy(x)
            err_try = err
            J_try = copy(J)
            v_try = copy(values)
            prev_step = Inf
            quadratic = err_try <= 1.0e-13
            polish_ok = true
            for iter in 1:10
                err_try <= 1.0e-14 && (quadratic = true; break)
                F = HomotopyContinuation.LA.least_squares_factor(J_try)
                if !HomotopyContinuation.LinearAlgebra.issuccess(F)
                    polish_ok = false
                    break
                end
                step = HomotopyContinuation.LA.least_squares_solve(F, v_try)
                sn = all(isfinite, step) ? maximum(abs, step) : Inf
                if !(isfinite(sn) && sn <= 1.0e-2)
                    polish_ok = false
                    break
                end
                x_try .-= step
                err_try = evaluate_rows!(v_try, J_try, rows, D, x_try)
                if !isfinite(err_try)
                    polish_ok = false
                    break
                end
                if (iter > 1 && prev_step > 0.0 && sn <= 0.15 * prev_step) ||
                        (sn <= 1.0e-12 && err_try <= 1.0e-13)
                    quadratic = true
                end
                prev_step = sn
            end
            _equilibrate_deflation_jac!(J_eq, J_try, rows, D, x_try)
            rank_after = polish_ok ? HomotopyContinuation.LA.numerical_rank(J_eq; atol = 1.0e-3) : 0
            if polish_ok && quadratic && err_try <= 1.0e-10 && rank_after == n
                copyto!(x, x_try)
                err = err_try
                copyto!(J, J_try)
            else
                # Premature full-rank reading on a nearby singular endpoint: adopt the
                # improved iterate if residual decreased, drop rank, and keep deflating.
                if polish_ok && isfinite(err_try) && err_try < err
                    copyto!(x, x_try)
                    err = err_try
                    copyto!(J, J_try)
                end
                rank = min(n - 1, rank_after)
            end
        end
        push!(ranks, rank)
        deflated[] = Deflation(ranks, x, err)
        (rank == n || depth == max_depth) && break
        augment!(s, rows, D, rank + 1)
        s.error == 0 || return s.error
        length(rows) > m || break
    end
    return Int32(length(ranks))
end
function wasm_deflate(len::Int32, max_depth::Int32)
    deflated[] = Deflation(Int[], ComplexF64[], Inf)
    0 <= max_depth || return Int32(-37)
    n = read_system(len)
    n < 0 && return n
    length(staged) == n || return Int32(-24)
    return deflate_point(active[].support, active[].q, copy(staged), max_depth)
end
push!(
    prepared_exports, (wasm_deflate, (Int32, Int32)), (deflation_rank, (Int32,)),
    (deflation_value, (Int32,))
)

# Use the saved original slice, even after tracking the witnesses elsewhere.
function deflate_witness_point(max_depth::Int32)
    deflated[] = Deflation(Int[], ComplexF64[], Inf)
    max_depth >= 0 || return Int32(-37)
    isempty(witness_slice) && return Int32(-35)
    length(staged) == length(family[].names) || return Int32(-24)
    return deflate_point(prepared_system[].support, base_coefficients[], copy(staged), max_depth)
end
push!(prepared_exports, (deflate_witness_point, (Int32,)))
