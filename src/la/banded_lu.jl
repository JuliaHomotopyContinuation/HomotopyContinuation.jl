##################
##   BandedLU   ##
##################

# Pure banded complex LU with partial pivoting in split real/imag storage (`P A Q = B`).
# Partial pivoting inside the band is exact with fill bandwidth `ku_fill = kl + ku`.
struct BandedSpec
    kl::Int
    ku::Int
    rperm::Vector{Int}
    cperm::Vector{Int}
    cost::Float64
end

struct BandedLU
    n::Int
    kl::Int
    ku::Int
    ku_fill::Int      # kl + ku
    diag::Int         # kl + ku + 1 (diagonal row in Br/Bi)
    rperm::Vector{Int}
    cperm::Vector{Int}
    Br::Matrix{Float64}    # (2*kl + ku + 1) × n
    Bi::Matrix{Float64}    # (2*kl + ku + 1) × n
    ipiv::Vector{Int}      # length n
    yr::Vector{Float64}    # length n
    yi::Vector{Float64}    # length n
    nonsingular::Base.RefValue{Bool}
end

Base.size(F::BandedLU) = (F.n, F.n)
LinearAlgebra.issuccess(F::BandedLU) = F.nonsingular[]

# Reverse Cuthill-McKee column ordering on an undirected adjacency list of size `n`.
function _rcm_order(adj::Vector{Vector{Int}}, n::Int)
    visited = falses(n)
    rcm = Int[]
    sizehint!(rcm, n)
    q = Int[]
    v2 = falses(n)
    while length(rcm) < n
        start = 0
        min_d = typemax(Int)
        for u in 1:n
            if !visited[u]
                d = length(adj[u])
                if d < min_d
                    min_d = d; start = u
                end
            end
        end
        fill!(v2, false); empty!(q)
        push!(q, start); v2[start] = true
        last_u = start; head = 1
        while head <= length(q)
            u = q[head]; head += 1; last_u = u
            for w in adj[u]
                if !visited[w] && !v2[w]
                    v2[w] = true; push!(q, w)
                end
            end
        end
        empty!(q); push!(q, last_u); visited[last_u] = true
        comp = Int[]; head = 1
        while head <= length(q)
            u = q[head]; head += 1; push!(comp, u)
            nbrs = [w for w in adj[u] if !visited[w]]
            sort!(nbrs; by = w -> length(adj[w]))
            for w in nbrs
                visited[w] = true; push!(q, w)
            end
        end
        for i in length(comp):-1:1
            push!(rcm, comp[i])
        end
    end
    return rcm
end

function _detect_banded(row_vars::Vector{Vector{Int}}, col_rows::Vector{Vector{Int}}, n::Int)
    n >= 8 || return nothing
    matched, _, row_of_col = _max_bipartite_matching(row_vars, 1:n, n)
    matched == n || return nothing

    adj = [Int[] for _ in 1:n]
    for r in 1:n
        vs = row_vars[r]
        for a in vs, b in vs
            a != b && push!(adj[a], b)
        end
    end
    for j in 1:n
        sort!(unique!(adj[j]))
    end

    best = nothing
    best_cost = Inf
    for cperm in (collect(1:n), _rcm_order(adj, n))
        inv_c = zeros(Int, n)
        for (pos, c) in enumerate(cperm)
            inv_c[c] = pos
        end
        rperm_match = [row_of_col[c] for c in cperm]
        rkeys = map(1:n) do r
            mn = n + 1; mx = 0
            for c in row_vars[r]
                p = inv_c[c]
                p < mn && (mn = p)
                p > mx && (mx = p)
            end
            (mn, mx, r)
        end
        sort!(rkeys)
        rperm_min = [t[3] for t in rkeys]

        for rperm in (rperm_match, rperm_min)
            kl = 0; ku = 0
            for (i, r) in enumerate(rperm)
                for c in row_vars[r]
                    j = inv_c[c]
                    i > j && (kl = max(kl, i - j))
                    j > i && (ku = max(ku, j - i))
                end
            end
            kl + ku >= n - 1 && continue
            ku_f = kl + ku
            fac_cost = 2.0 * n * (kl + 1) * (ku_f + 1) + 200.0
            ldiv_cost = 2.0 * n * (kl + ku_f + 2) + 80.0
            cost = fac_cost + 4.0 * ldiv_cost
            if cost < best_cost
                best_cost = cost
                best = BandedSpec(kl, ku, rperm, cperm, cost)
            end
        end
    end
    return best
end

function BandedLU(spec, n::Int)
    kl, ku = spec.kl, spec.ku
    ku_fill = kl + ku
    diag = kl + ku + 1
    ld = 2 * kl + ku + 1
    return BandedLU(
        n, kl, ku, ku_fill, diag, spec.rperm, spec.cperm,
        zeros(ld, n), zeros(ld, n), zeros(Int, n), zeros(n), zeros(n), Ref(false)
    )
end

@noinline function _banded_pivot_safe!(Br, Bi, ipiv, k::Int, n::Int, ml::Int, ku_fill::Int, diag::Int)
    @inbounds begin
        kp_d = 0
        pmax = max(abs(Br[diag, k]), abs(Bi[diag, k]))
        for d in 1:ml
            pm = max(abs(Br[diag + d, k]), abs(Bi[diag + d, k]))
            if pm > pmax
                pmax = pm; kp_d = d
            end
        end
        ipiv[k] = k + kp_d
        if pmax == 0.0 || !isfinite(pmax)
            Br[diag, k] = NaN; Bi[diag, k] = NaN
            return false
        end
        jmax = min(n, k + ku_fill)
        if kp_d != 0
            for j in k:jmax
                ik = diag + k - j; ip = ik + kp_d
                Br[ik, j], Br[ip, j] = Br[ip, j], Br[ik, j]
                Bi[ik, j], Bi[ip, j] = Bi[ip, j], Bi[ik, j]
            end
        end
        pr, pi = Br[diag, k], Bi[diag, k]
        iz = inv(ComplexF64(pr, pi))
        Br[diag, k] = real(iz); Bi[diag, k] = imag(iz)
        sh = -exponent(pmax)
        pr_s, pi_s = ldexp(pr, sh), ldexp(pi, sh)
        d_s = pr_s * pr_s + pi_s * pi_s
        ir_s, ii_s = pr_s / d_s, -pi_s / d_s
        for d in 1:ml
            r_s, im_s = ldexp(Br[diag + d, k], sh), ldexp(Bi[diag + d, k], sh)
            Br[diag + d, k] = r_s * ir_s - im_s * ii_s
            Bi[diag + d, k] = r_s * ii_s + im_s * ir_s
        end
    end
    return true
end

function factorize!(F::BandedLU, A::AbstractMatrix{<:Complex})
    n = F.n
    size(A) == (n, n) || _la_dimension_error("expected a ", n, " × ", n, " matrix")
    Br, Bi, ipiv = F.Br, F.Bi, F.ipiv
    kl, ku, ku_fill, diag = F.kl, F.ku, F.ku_fill, F.diag
    rperm, cperm = F.rperm, F.cperm
    fill!(Br, 0.0); fill!(Bi, 0.0)
    nonsingular = true

    @inbounds begin
        for j in 1:n
            cj = cperm[j]
            i0 = max(1, j - ku); i1 = min(n, j + kl); off = diag - j
            for i in i0:i1
                Br[off + i, j], Bi[off + i, j] = reim(A[rperm[i], cj])
            end
        end
        for k in 1:n
            ml = min(kl, n - k)
            kp_d = 0
            amax = Br[diag, k]^2 + Bi[diag, k]^2
            for d in 1:ml
                a = Br[diag + d, k]^2 + Bi[diag + d, k]^2
                if a > amax
                    amax = a; kp_d = d
                end
            end
            jmax = min(n, k + ku_fill)
            if 1.0e-290 < amax < 1.0e290
                ipiv[k] = k + kp_d
                if kp_d != 0
                    for j in k:jmax
                        ik = diag + k - j; ip = ik + kp_d
                        Br[ik, j], Br[ip, j] = Br[ip, j], Br[ik, j]
                        Bi[ik, j], Bi[ip, j] = Bi[ip, j], Bi[ik, j]
                    end
                end
                ir, ii = Br[diag, k] / amax, -Bi[diag, k] / amax
                Br[diag, k] = ir; Bi[diag, k] = ii
                @simd ivdep for d in 1:ml
                    r, imv = Br[diag + d, k], Bi[diag + d, k]
                    Br[diag + d, k] = r * ir - imv * ii
                    Bi[diag + d, k] = r * ii + imv * ir
                end
            else
                if !_banded_pivot_safe!(Br, Bi, ipiv, k, n, ml, ku_fill, diag)
                    nonsingular = false
                    continue
                end
            end
            for j in (k + 1):jmax
                ik = diag + k - j
                br, bi = Br[ik, j], Bi[ik, j]
                @simd ivdep for d in 1:ml
                    lr, li = Br[diag + d, k], Bi[diag + d, k]
                    Br[ik + d, j] = muladd(-lr, br, muladd(li, bi, Br[ik + d, j]))
                    Bi[ik + d, j] = muladd(-lr, bi, muladd(-li, br, Bi[ik + d, j]))
                end
            end
        end
    end
    F.nonsingular[] = nonsingular
    return F
end

function LinearAlgebra.ldiv!(x::AbstractVector{<:Complex}, F::BandedLU, b::AbstractVector)
    n = F.n
    length(x) == length(b) == n || _la_dimension_error("expected vectors of length ", n)
    Br, Bi, ipiv = F.Br, F.Bi, F.ipiv
    kl, ku_fill, diag = F.kl, F.ku_fill, F.diag
    rperm, cperm, yr, yi = F.rperm, F.cperm, F.yr, F.yi
    @inbounds begin
        for i in 1:n
            yr[i], yi[i] = reim(b[rperm[i]])
        end
        for k in 1:n
            p = ipiv[k]
            if p != k
                yr[k], yr[p] = yr[p], yr[k]
                yi[k], yi[p] = yi[p], yi[k]
            end
            ykr, yki = yr[k], yi[k]
            ml = min(kl, n - k)
            @simd ivdep for d in 1:ml
                lr, li = Br[diag + d, k], Bi[diag + d, k]
                yr[k + d] = muladd(-lr, ykr, muladd(li, yki, yr[k + d]))
                yi[k + d] = muladd(-lr, yki, muladd(-li, ykr, yi[k + d]))
            end
        end
        for j in n:-1:1
            ir, ii = Br[diag, j], Bi[diag, j]
            rj, ij = yr[j], yi[j]
            xjr = rj * ir - ij * ii
            xji = rj * ii + ij * ir
            yr[j], yi[j] = xjr, xji
            i0 = max(1, j - ku_fill); off = diag - j
            @simd ivdep for i in i0:(j - 1)
                ur, ui = Br[off + i, j], Bi[off + i, j]
                yr[i] = muladd(-ur, xjr, muladd(ui, xji, yr[i]))
                yi[i] = muladd(-ur, xji, muladd(-ui, xjr, yi[i]))
            end
        end
        for i in 1:n
            x[cperm[i]] = complex(yr[i], yi[i])
        end
    end
    return x
end

function ldiv_adjoint!(x::AbstractVector{<:Complex}, F::BandedLU, b::AbstractVector)
    n = F.n
    length(x) == length(b) == n || _la_dimension_error("expected vectors of length ", n)
    Br, Bi, ipiv = F.Br, F.Bi, F.ipiv
    kl, ku_fill, diag = F.kl, F.ku_fill, F.diag
    rperm, cperm, yr, yi = F.rperm, F.cperm, F.yr, F.yi
    @inbounds begin
        for i in 1:n
            yr[i], yi[i] = reim(b[cperm[i]])
        end
        for j in 1:n
            sr, si = yr[j], yi[j]
            i0 = max(1, j - ku_fill); off = diag - j
            for i in i0:(j - 1)
                ur, ui = Br[off + i, j], Bi[off + i, j]
                sr = muladd(-ur, yr[i], muladd(-ui, yi[i], sr))
                si = muladd(-ur, yi[i], muladd(ui, yr[i], si))
            end
            ir, ii = Br[diag, j], Bi[diag, j]
            yr[j] = sr * ir + si * ii
            yi[j] = si * ir - sr * ii
        end
        for k in n:-1:1
            ml = min(kl, n - k)
            sr, si = yr[k], yi[k]
            for d in 1:ml
                lr, li = Br[diag + d, k], Bi[diag + d, k]
                sr = muladd(-lr, yr[k + d], muladd(-li, yi[k + d], sr))
                si = muladd(-lr, yi[k + d], muladd(li, yr[k + d], si))
            end
            yr[k], yi[k] = sr, si
            p = ipiv[k]
            if p != k
                yr[k], yr[p] = yr[p], yr[k]
                yi[k], yi[p] = yi[p], yi[k]
            end
        end
        for i in 1:n
            x[rperm[i]] = complex(yr[i], yi[i])
        end
    end
    return x
end

############################
## Cost-model dispatcher  ##
############################

function _compute_lu_plan(F, sys::ModelKit.System, n_int::Int)
    p = schur_layout(F)
    !isnothing(p) && return (:schur, p)
    n_int < 8 && return (:dense, nothing)

    sa = ModelKit.analyze_system(sys)
    dense_ldiv = n_int <= 12 ? 1.4 * n_int^2 : 2.0 * n_int^2
    dense_cost = (2.0 / 3.0) * n_int^3 + 4.0 * dense_ldiv
    best_kind = :dense
    best_cost = dense_cost
    best_spec = nothing

    dbbd = @cold _detect_block_schur(sa.row_vars, sa.col_rows, n_int)
    if dbbd !== nothing && dbbd.cost < 0.8 * dense_cost && dbbd.cost < best_cost
        best_kind = :dbbd; best_cost = dbbd.cost; best_spec = dbbd
    end

    band = @cold _detect_banded(sa.row_vars, sa.col_rows, n_int)
    if band !== nothing && band.cost < 0.75 * dense_cost && band.cost < best_cost
        best_kind = :band; best_cost = band.cost; best_spec = band
    end

    if best_kind === :dense && n_int >= 16
        cr = @cold _detect_const_row_schur(F, n_int)
        if cr !== nothing && cr.cost < 0.75 * dense_cost && cr.cost < best_cost
            best_kind = :const_row; best_cost = cr.cost; best_spec = cr
        end
    end

    if best_kind === :dense && n_int >= 10
        tri = @cold _detect_tri_schur(sa.row_vars, sa.col_rows, n_int)
        if tri !== nothing && tri.cost < 0.72 * dense_cost && tri.cost < best_cost
            best_kind = :tri_schur; best_cost = tri.cost; best_spec = tri
        end
    end

    return (best_kind, best_spec)
end

@noinline function _instantiate_cold_lu(kind::Symbol, spec, n_int::Int)
    kind === :schur     && return SchurLU(spec::Tuple{Vector{NTuple{5, Int}}, Vector{Int}})
    kind === :dbbd      && return BlockSchurLU(spec::BlockSchurSpec, n_int)
    kind === :band      && return BandedLU(spec::BandedSpec, n_int)
    kind === :const_row && return ConstRowSchurLU(spec::ConstRowSpec)
    kind === :tri_schur && return TriSchurLU(spec::TriSchurSpec)
    return SplitLU(n_int)
end

@inline function _instantiate_lu_plan(plan::Tuple{Symbol, Any}, n_int::Int)
    kind, spec = plan
    kind === :dense && return SplitLU(n_int)
    return @cold _instantiate_cold_lu(kind, spec, n_int)
end

# Reading ENV adds a host import in WasmGC; keep structural LU enabled in Wasm.
@inline _schur_enabled() = WASM_BUILD ? true : get(ENV, "HC_SCHUR", "1") != "0"

function block_schur_layout(F)
    _schur_enabled() || return nothing
    sys = symbolic_system(F)
    isnothing(sys) && return nothing
    m, n = size(F)
    (m == n && n >= 8 && schur_model(F) === sys) || return nothing
    plan = ModelKit.solver_cache!(sys, :lu_plan) do
        _compute_lu_plan(F, sys, n)
    end::Tuple{Symbol, Any}
    return plan[1] === :dbbd ? plan[2]::BlockSchurSpec : nothing
end

function const_row_layout(F)
    _schur_enabled() || return nothing
    sys = symbolic_system(F)
    isnothing(sys) && return nothing
    m, n = size(F)
    (m == n && n >= 16 && schur_model(F) === sys) || return nothing
    plan = ModelKit.solver_cache!(sys, :lu_plan) do
        _compute_lu_plan(F, sys, n)
    end::Tuple{Symbol, Any}
    return plan[1] === :const_row ? plan[2]::ConstRowSpec : nothing
end

function tri_schur_layout(F)
    _schur_enabled() || return nothing
    sys = symbolic_system(F)
    isnothing(sys) && return nothing
    m, n = size(F)
    (m == n && n >= 10 && schur_model(F) === sys) || return nothing
    plan = ModelKit.solver_cache!(sys, :lu_plan) do
        _compute_lu_plan(F, sys, n)
    end::Tuple{Symbol, Any}
    return plan[1] === :tri_schur ? plan[2]::TriSchurSpec : nothing
end

function banded_layout(F)
    _schur_enabled() || return nothing
    sys = symbolic_system(F)
    isnothing(sys) && return nothing
    m, n = size(F)
    (m == n && n >= 8 && schur_model(F) === sys) || return nothing
    plan = ModelKit.solver_cache!(sys, :lu_plan) do
        _compute_lu_plan(F, sys, n)
    end::Tuple{Symbol, Any}
    return plan[1] === :band ? plan[2]::BandedSpec : nothing
end

function make_lu(F, n::Integer)
    n_int = Int(n)
    _schur_enabled() || return SplitLU(n_int)

    sys = symbolic_system(F)
    if sys !== nothing && size(F) == (n_int, n_int) && schur_model(F) === sys
        plan = ModelKit.solver_cache!(sys, :lu_plan) do
            _compute_lu_plan(F, sys, n_int)
        end::Tuple{Symbol, Any}
        return _instantiate_lu_plan(plan, n_int)
    end

    p = schur_layout(F)
    !isnothing(p) && return SchurLU(p)
    (isnothing(sys) || size(F) != (n_int, n_int) || n_int < 6) && return SplitLU(n_int)
    return _instantiate_lu_plan(_compute_lu_plan(F, sys, n_int), n_int)
end
function make_lu(F, m::Integer, n::Integer)
    mi, ni = Int(m), Int(n)
    mi > ni && return SplitQR(mi, ni)
    return make_lu(F, ni)
end
const tracker_lu = make_lu

#########################################
## Unified non-parametric SolverLU     ##
#########################################

const LU_SPLIT = UInt8(1)
const LU_SCHUR = UInt8(2)
const LU_BLOCK_SCHUR = UInt8(3)
const LU_BANDED = UInt8(4)
const LU_CONST_ROW = UInt8(5)
const LU_QR = UInt8(6)
const LU_TRI_SCHUR = UInt8(7)

mutable struct SolverLU
    const tag::UInt8
    const split::Union{Nothing, SplitLU}
    const schur::Union{Nothing, SchurLU}
    const block_schur::Union{Nothing, BlockSchurLU}
    const banded::Union{Nothing, BandedLU}
    const const_row::Union{Nothing, ConstRowSchurLU}
    const qr::Union{Nothing, SplitQR}
    const tri_schur::Union{Nothing, TriSchurLU}
end

SolverLU(F::SplitLU) = SolverLU(LU_SPLIT, F, nothing, nothing, nothing, nothing, nothing, nothing)
SolverLU(F::SchurLU) = SolverLU(LU_SCHUR, nothing, F, nothing, nothing, nothing, nothing, nothing)
SolverLU(F::BlockSchurLU) = SolverLU(LU_BLOCK_SCHUR, nothing, nothing, F, nothing, nothing, nothing, nothing)
SolverLU(F::BandedLU) = SolverLU(LU_BANDED, nothing, nothing, nothing, F, nothing, nothing, nothing)
SolverLU(F::ConstRowSchurLU) = SolverLU(LU_CONST_ROW, nothing, nothing, nothing, nothing, F, nothing, nothing)
SolverLU(F::SplitQR) = SolverLU(LU_QR, nothing, nothing, nothing, nothing, nothing, F, nothing)
SolverLU(F::TriSchurLU) = SolverLU(LU_TRI_SCHUR, nothing, nothing, nothing, nothing, nothing, nothing, F)
SolverLU(F::SolverLU) = F

@noinline function _solver_lu_cold_plan(plan::Tuple{Symbol, Any}, n_int::Int)::SolverLU
    kind, spec = plan
    kind === :schur     && return SolverLU(SchurLU(spec::Tuple{Vector{NTuple{5, Int}}, Vector{Int}}))
    kind === :dbbd      && return SolverLU(BlockSchurLU(spec::BlockSchurSpec, n_int))
    kind === :band      && return SolverLU(BandedLU(spec::BandedSpec, n_int))
    kind === :const_row && return SolverLU(ConstRowSchurLU(spec::ConstRowSpec))
    kind === :tri_schur && return SolverLU(TriSchurLU(spec::TriSchurSpec))
    return SolverLU(SplitLU(n_int))
end

@noinline _solver_lu_cold_qr(mi::Int, ni::Int)::SolverLU = SolverLU(SplitQR(mi, ni))

function solver_lu(F, n::Integer)::SolverLU
    n_int = Int(n)
    _schur_enabled() || return SolverLU(SplitLU(n_int))
    sys = symbolic_system(F)
    if sys !== nothing && size(F) == (n_int, n_int) && schur_model(F) === sys
        plan = ModelKit.solver_cache!(sys, :lu_plan) do
            _compute_lu_plan(F, sys, n_int)
        end::Tuple{Symbol, Any}
        plan[1] === :dense && return SolverLU(SplitLU(n_int))
        return @cold _solver_lu_cold_plan(plan, n_int)::SolverLU
    end
    p = schur_layout(F)
    !isnothing(p) && return @cold _solver_lu_cold_plan((:schur, p), n_int)::SolverLU
    (isnothing(sys) || size(F) != (n_int, n_int) || n_int < 6) && return SolverLU(SplitLU(n_int))
    plan = _compute_lu_plan(F, sys, n_int)
    plan[1] === :dense && return SolverLU(SplitLU(n_int))
    return @cold _solver_lu_cold_plan(plan, n_int)::SolverLU
end
function solver_lu(F, m::Integer, n::Integer)::SolverLU
    mi, ni = Int(m), Int(n)
    mi > ni && return @cold _solver_lu_cold_qr(mi, ni)::SolverLU
    return solver_lu(F, ni)
end

@noinline _solver_lu_cold_orth(F::SolverLU)::Float64 = orth_residual(F.qr::SplitQR)
@inline orth_residual(F::SolverLU) = F.tag == LU_QR ? @cold(_solver_lu_cold_orth(F))::Float64 : 0.0

@noinline function _solver_lu_cold_size(F::SolverLU)::Tuple{Int, Int}
    t = F.tag
    return t == LU_SCHUR ? size(F.schur::SchurLU) :
        t == LU_QR ? size(F.qr::SplitQR) :
        t == LU_BLOCK_SCHUR ? size(F.block_schur::BlockSchurLU) :
        t == LU_CONST_ROW ? size(F.const_row::ConstRowSchurLU) :
        t == LU_TRI_SCHUR ? size(F.tri_schur::TriSchurLU) :
        size(F.banded::BandedLU)
end
@noinline function _solver_lu_cold_issuccess(F::SolverLU)::Bool
    t = F.tag
    return t == LU_SCHUR ? LinearAlgebra.issuccess(F.schur::SchurLU) :
        t == LU_QR ? LinearAlgebra.issuccess(F.qr::SplitQR) :
        t == LU_BLOCK_SCHUR ? LinearAlgebra.issuccess(F.block_schur::BlockSchurLU) :
        t == LU_CONST_ROW ? LinearAlgebra.issuccess(F.const_row::ConstRowSchurLU) :
        t == LU_TRI_SCHUR ? LinearAlgebra.issuccess(F.tri_schur::TriSchurLU) :
        LinearAlgebra.issuccess(F.banded::BandedLU)
end
@noinline function _solver_lu_cold_ldiv!(x::AbstractVector{<:Complex}, F::SolverLU, b::AbstractVector)
    t = F.tag
    if t == LU_SCHUR
        LinearAlgebra.ldiv!(x, F.schur::SchurLU, b)
    elseif t == LU_QR
        LinearAlgebra.ldiv!(x, F.qr::SplitQR, b)
    elseif t == LU_BLOCK_SCHUR
        LinearAlgebra.ldiv!(x, F.block_schur::BlockSchurLU, b)
    elseif t == LU_CONST_ROW
        LinearAlgebra.ldiv!(x, F.const_row::ConstRowSchurLU, b)
    elseif t == LU_TRI_SCHUR
        LinearAlgebra.ldiv!(x, F.tri_schur::TriSchurLU, b)
    else
        LinearAlgebra.ldiv!(x, F.banded::BandedLU, b)
    end
    return x
end
@noinline function _solver_lu_cold_ldiv_adjoint!(x::AbstractVector{<:Complex}, F::SolverLU, b::AbstractVector)
    t = F.tag
    if t == LU_SCHUR
        ldiv_adjoint!(x, F.schur::SchurLU, b)
    elseif t == LU_QR
        ldiv_adjoint!(x, F.qr::SplitQR, b)
    elseif t == LU_BLOCK_SCHUR
        ldiv_adjoint!(x, F.block_schur::BlockSchurLU, b)
    elseif t == LU_CONST_ROW
        ldiv_adjoint!(x, F.const_row::ConstRowSchurLU, b)
    elseif t == LU_TRI_SCHUR
        ldiv_adjoint!(x, F.tri_schur::TriSchurLU, b)
    else
        ldiv_adjoint!(x, F.banded::BandedLU, b)
    end
    return x
end
@noinline function _solver_lu_cold_factorize!(F::SolverLU, A::AbstractMatrix{<:Complex})
    t = F.tag
    if t == LU_SCHUR
        factorize!(F.schur::SchurLU, A)
    elseif t == LU_QR
        factorize!(F.qr::SplitQR, A)
    elseif t == LU_BLOCK_SCHUR
        factorize!(F.block_schur::BlockSchurLU, A)
    elseif t == LU_CONST_ROW
        factorize!(F.const_row::ConstRowSchurLU, A)
    elseif t == LU_TRI_SCHUR
        factorize!(F.tri_schur::TriSchurLU, A)
    else
        factorize!(F.banded::BandedLU, A)
    end
    return F
end

@inline function Base.size(F::SolverLU)
    F.tag == LU_SPLIT && return size(F.split::SplitLU)
    return @cold _solver_lu_cold_size(F)::Tuple{Int, Int}
end
@inline function LinearAlgebra.issuccess(F::SolverLU)
    F.tag == LU_SPLIT && return LinearAlgebra.issuccess(F.split::SplitLU)
    return @cold _solver_lu_cold_issuccess(F)::Bool
end
@inline function LinearAlgebra.ldiv!(x::AbstractVector{<:Complex}, F::SolverLU, b::AbstractVector)
    if F.tag == LU_SPLIT
        LinearAlgebra.ldiv!(x, F.split::SplitLU, b)
    else
        @cold _solver_lu_cold_ldiv!(x, F, b)
    end
    return x
end
@inline function ldiv_adjoint!(x::AbstractVector{<:Complex}, F::SolverLU, b::AbstractVector)
    if F.tag == LU_SPLIT
        ldiv_adjoint!(x, F.split::SplitLU, b)
    else
        @cold _solver_lu_cold_ldiv_adjoint!(x, F, b)
    end
    return x
end
@inline function factorize!(F::SolverLU, A::AbstractMatrix{<:Complex})
    if F.tag == LU_SPLIT
        factorize!(F.split::SplitLU, A)
    else
        @cold _solver_lu_cold_factorize!(F, A)
    end
    return F
end

function inv_matrix!(C::Matrix{ComplexF64}, F::SolverLU, e::Vector{ComplexF64}, Δ::Vector{ComplexF64})
    F.tag == LU_SPLIT && return inv_matrix!(C, F.split::SplitLU, e, Δ)
    n = length(e)
    @inbounds for j in 1:n
        fill!(e, zero(ComplexF64))
        e[j] = one(ComplexF64)
        LinearAlgebra.ldiv!(Δ, F, e)
        for i in 1:n
            C[i, j] = Δ[i]
        end
    end
    return C
end
