# The Krawczyk test proves F[S] = 0. Overlap of the remaining residuals with
# zero can only rule roots out. To prove inclusion, find exact identities
# H(x) F(x,p) = 0 and prove H[:, complement(S)] has full column rank.
const _RowScalar = Complex{Rational{BigInt}}
const _SparseRow = Dict{Int, _RowScalar}

function _subtract_row!(a::_SparseRow, b::_SparseRow, t::_RowScalar)
    for (j, v) in b
        z = get(a, j, zero(_RowScalar)) - t * v
        iszero(z) ? delete!(a, j) : (a[j] = z)
    end
    return
end

# Sparse elimination on the polynomials F_i, x_j F_i. Parameters remain
# indeterminates, so the identities also hold between parameter endpoints.
# With a prescribed basis, only its multiples may serve as pivots. A zero
# remainder for every other row proves a global implication along any path.
function _row_identities(F::ModelKit.System, basis = nothing; higher = false)
    m, n = size(F)
    none = _SparseRow[]
    m * (n + 1) <= 1500 || return none
    ModelKit.is_polynomial(F) || return none
    ModelKit.estimate_expanded_terms(F, 20_000) <= 20_000 || return none
    vars = [F.variables; F.parameters]
    polys = try
        [ModelKit.exponents_coefficients(f, vars) for f in ModelKit.inline_defs(F)]
    catch err
        err isa ModelKit.PolynomialError || rethrow()
        return none
    end
    exact(c) = c isa Union{Integer, Rational}
    for cs in polys
        for c in last(cs)
            (exact(real(c)) && exact(imag(c))) || return none
        end
    end
    monomials = Dict{Vector{Int}, Int}()
    pivots = Dict{Int, Tuple{_SparseRow, _SparseRow}}()
    relations = _SparseRow[]
    budget = 250_000
    rows = isnothing(basis) ? (1:m) : basis
    others = isnothing(basis) ? Int[] : setdiff(1:m, basis)
    # Encode each multiplier as its variable indices in base n+1.
    # Skip generic affine slices in the second pass to bound fill-in.
    # Homogeneous linear equations can be essential to higher identities.
    multipliers = collect(0:n)
    if higher
        degrees = ModelKit.degrees(F)
        rows = [
            i for i in 1:m if degrees[i] > 1 ||
                (degrees[i] == 1 && all(col -> any(!iszero, col[1:n]), eachcol(first(polys[i]))))
        ]
        for a in 1:n, b in a:n
            push!(multipliers, a * (n + 1) + b)
        end
        if n <= 4
            for a in 1:n, b in a:n, c in b:n
                push!(multipliers, (a * (n + 1) + b) * (n + 1) + c)
            end
        end
    end
    push!(multipliers, -1) # final reduction of omitted rows
    for j in multipliers
        check = j < 0
        for i in (check ? others : rows)
            E, C = polys[i]
            a = _SparseRow()
            h = _SparseRow((i + (check ? 0 : j) * m) => one(_RowScalar))
            for k in eachindex(C)
                iszero(C[k]) && continue
                e = E[:, k]
                t = j
                while t > 0
                    t, v = divrem(t, n + 1)
                    e[v] += 1
                end
                a[get!(monomials, e, length(monomials) + 1)] = C[k]
            end
            while !isempty(a)
                l = maximum(keys(a))
                if !haskey(pivots, l)
                    check && return none
                    pivots[l] = (a, h)
                    break
                end
                b, g = pivots[l]
                budget -= length(b) + length(g)
                budget >= 0 || return none
                t = a[l] / b[l]
                _subtract_row!(a, b, t)
                _subtract_row!(h, g, t)
            end
            isempty(a) && (check || isnothing(basis)) && push!(relations, h)
        end
    end
    return relations
end

function _certified_row_basis(F::ModelKit.System)
    m, n = size(F)
    for S in (collect(1:n), sortperm(ModelKit.degrees(F))[1:n])
        length(_row_identities(F, S)) == m - n && return S
    end
    return nothing
end

# Find a square tracking basis `S` (|S| = n) for an overdetermined polynomial system `F`
# (m > n): first try global ideal membership (`global_proven = true`), otherwise compute
# exact polynomial syzygies `H(x) F(x, p) ≡ 0` (indeterminate parameters) and select `m - n`
# generically independent columns `C` (preferring higher-degree rows in `C` so linear/slice
# rows stay in `S`). Combined with a start-box full-column-rank proof of `H[:, C](X₀)`, the
# Holomorphic Identity Theorem proves `F_{C} ≡ 0` along the entire certified path.
function _syzygy_row_basis(F::ModelKit.System)
    m, n = size(F)
    m <= n && return (collect(1:n), _SparseRow[], true)
    S_glob = _certified_row_basis(F)
    S_glob !== nothing && return (S_glob, _SparseRow[], true)

    rels = ModelKit.solver_cache!(F, :row_identities) do
        _row_identities(F)
    end::Vector{_SparseRow}
    all_rels = rels
    if n <= 6 && m <= 12
        higher = ModelKit.solver_cache!(F, :higher_row_identities) do
            _row_identities(F; higher = true)
        end::Vector{_SparseRow}
        !isempty(higher) && (all_rels = vcat(rels, higher))
    end
    need = m - n
    length(all_rels) >= need || return (nothing, _SparseRow[], false)

    rng = Random.Xoshiro(0x53595a5947593031)
    xr = ComplexF64[randn(rng, ComplexF64) for _ in 1:n]
    r = length(all_rels)
    Hm = zeros(ComplexF64, r, m)
    for (i, h) in enumerate(all_rels), (id, c) in h
        j, row = divrem(id - 1, m)
        a = ComplexF64(c)
        while j > 0
            j, v = divrem(j, n + 1)
            a *= xr[v]
        end
        Hm[i, row + 1] += a
    end

    col_ord = sortperm(ModelKit.degrees(F); rev = true)
    chosen = Int[]
    Q = Vector{Vector{ComplexF64}}()
    for col in col_ord
        v = copy(@view Hm[:, col])
        orig_nrm = LinearAlgebra.norm(v)
        orig_nrm > 0.0 || continue
        for q in Q
            v .-= LinearAlgebra.dot(q, v) .* q
        end
        vn = LinearAlgebra.norm(v)
        if vn > 1.0e-10 * orig_nrm
            push!(Q, v ./ vn)
            push!(chosen, col)
            length(chosen) == need && break
        end
    end
    length(chosen) == need || return (nothing, _SparseRow[], false)
    S = sort!(setdiff(1:m, chosen))
    return (S, all_rels, false)
end

@noinline function _full_column_rank!(A::Matrix{Acb})
    r, n = size(A)
    for j in 1:n
        k = findfirst(i -> isfinite(A[i, j]) && !Bool(Arblib.contains_zero(A[i, j])), j:r)
        isnothing(k) && return false
        i = k + j - 1
        for l in j:n
            A[j, l], A[i, l] = A[i, l], A[j, l]
        end
        for i in (j + 1):r
            iszero(A[i, j]) && continue
            t = A[i, j] / A[j, j]
            for l in (j + 1):n
                A[i, l] -= t * A[j, l]
            end
        end
    end
    return true
end

# Thread-safe immutable system cache for primal-only factor InstructionSequences.
function _shared_factor_cache(F::ModelKit.System)
    return ModelKit.solver_cache!(F, :shared_factors) do
        rows = ModelKit.inline_defs(F)
        ids = Vector{Vector{Int32}}(undef, length(rows))
        for (idx, f) in enumerate(rows)
            node = ModelKit.dag_node(f.id)
            ids[idx] = node.kind === ModelKit.NK_MUL ?
                Int32[id for (id, power) in node.mul_factors if power > 0] :
                Int32[f.id]
        end
        seqs = Dict{Int32, ModelKit.InstructionSequence}()
        vars = Symbol.(F.variables)
        params = Symbol.(F.parameters)
        for i in eachindex(ids)
            for j in eachindex(ids)
                i == j && continue
                common = intersect(ids[j], ids[i])
                isempty(common) && continue
                for id in ids[j]
                    (id in common || haskey(seqs, id)) && continue
                    g = ModelKit.expr_from_id(id)
                    seqs[id] = ModelKit.instruction_sequence(
                        ModelKit.System([g], F.variables, F.parameters)
                    )
                end
            end
        end
        (ids, vars, params, seqs)
    end::Tuple{Vector{Vector{Int32}}, Vector{Symbol}, Vector{Symbol}, Dict{Int32, ModelKit.InstructionSequence}}
end

# At a regular point of a product, only the factors whose interval can
# contain zero matter. If every such factor of a proved row divides an
# omitted row, the latter vanishes at the same point. Use the actual DAG
# factors so this proof does not depend on expanding high degree products.
@noinline function _shared_factor_proof(
        F, S, @nospecialize(X), @nospecialize(p);
        factor_interps::Union{Nothing, Dict{Int32, ModelKit.Interpreter{AcbRefVector}}} = nothing
    )
    ModelKit.is_polynomial(F) || return false
    ids, vars, params, seqs = _shared_factor_cache(F)
    prec = precision(first(X))
    out = AcbRefVector(1; prec)
    possible = Dict{Int32, Bool}()
    for i in setdiff(1:length(ids), S)
        any(S) do j
            isempty(ids[j]) && return false
            common = intersect(ids[j], ids[i])
            isempty(common) && return false
            all(setdiff(ids[j], common)) do id
                get!(possible, id) do
                    seq = get(seqs, id, nothing)
                    isnothing(seq) && return false
                    I = if factor_interps !== nothing
                        get!(factor_interps, id) do
                            ModelKit.interpreter(AcbRefVector, seq; variables = vars, parameters = params)
                        end
                    else
                        ModelKit.interpreter(AcbRefVector, seq; variables = vars, parameters = params)
                    end
                    ModelKit.setprecision!(I, prec)
                    ModelKit.execute!(out, I, X, p)
                    v = out[1]
                    isfinite(v) && !Bool(Arblib.contains_zero(v))
                end
            end
        end || return false
    end
    return true
end

@noinline function _proves_row_rank(rels, S, @nospecialize(X), m, n)
    if length(rels) >= m - n
        prec = max(192, precision(first(X)))
        H = [Acb(0; prec) for _ in eachindex(rels), _ in 1:(m - n)]
        cols = zeros(Int, m)
        cols[setdiff(1:m, S)] .= 1:(m - n)
        for (i, h) in enumerate(rels), (id, c) in h
            j, row = divrem(id - 1, m)
            col = cols[row + 1]
            iszero(col) && continue
            a = Acb(c; prec)
            while j > 0
                j, v = divrem(j, n + 1)
                a *= X[v]
            end
            H[i, col] += a
        end
        _full_column_rank!(H) && return true
    end

    return false
end

@noinline function _proves_common_zero_fallback(
        od::_OverdetCertState, F, S, K, U,
        @nospecialize(X), @nospecialize(p), arb
    )::Bool
    # A special fiber can have a common root without a global identity.
    # An exactly vanishing point in the uniqueness box is that same root.
    _is_ext_vec(p) && return false
    p_eval = _needs_exact_acb_params(p) ? _set_acb_exact!(AcbRefVector(length(p); prec = max(192, precision(first(X)))), p, max(192, precision(first(X)))) : p
    _shared_factor_proof(F, S, X, p_eval; factor_interps = od.factor_interps) && return true
    W = get!(() -> ArbWork(od.P_full, 192), od.arb_full, 192)
    p_192 = _needs_exact_acb_params(p) ? _set_acb_exact!(AcbRefVector(length(p); prec = 192), p, 192) : p
    xb = W.x_buf::AcbRefVector
    rf = W.r_full::AcbRefVector
    for point in (ComplexF64[b.m for b in K], ComplexF64[round(b.m) for b in K])
        if isnothing(arb)
            inside(CDisk[CDisk(z, 0.0) for z in point], U) || continue
        else
            all(i -> Bool(Arblib.contains(arb.x₀[i], Acb(point[i]))), eachindex(point)) || continue
        end
        xb .= point
        ModelKit.execute!(rf, W.eval, xb, p_192)
        all(iszero, rf) && return true
    end
    return false
end

@noinline function _proves_common_zero(od::_OverdetCertState, S, K, U, @nospecialize(p), arb = nothing)
    F = od.P_full.system
    rels = ModelKit.solver_cache!(F, :row_identities) do
        _row_identities(F)
    end::Vector{_SparseRow}
    m, n = size(F)
    X = isnothing(arb) ? _cball_to_acb!(AcbRefVector(n; prec = 192), K, Arblib.Mag()) : arb.x₁
    _proves_row_rank(rels, S, X, m, n) && return true
    if n <= 6 && m <= 12
        higher = ModelKit.solver_cache!(F, :higher_row_identities) do
            _row_identities(F; higher = true)
        end::Vector{_SparseRow}
        !isempty(higher) && _proves_row_rank([rels; higher], S, X, m, n) && return true
    end
    return Base.inferencebarrier(_proves_common_zero_fallback)(od, F, S, K, U, X, p, arb)::Bool
end
