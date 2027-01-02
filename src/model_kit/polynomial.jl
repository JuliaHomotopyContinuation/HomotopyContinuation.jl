# Bit-packed sparse multivariate polynomial expansion, Horner factoring, rational
# numerator/denominator extraction, and monomial utilities — 100% pure Julia.

struct PolynomialError <: Exception
    msg::String
end
PolynomialError() = PolynomialError("Encountered an unexpected non-polynomial expression.")
Base.showerror(io::IO, e::PolynomialError) = print(io, e.msg)

struct ExpVec
    v::Vector{Int64}
    h::UInt
end
function ExpVec(v::Vector{Int64})
    h = 0x9e3779b97f4a7c15 % UInt
    @inbounds for x in v
        h = hash(x, h)
    end
    return ExpVec(v, h)
end
Base.hash(a::ExpVec, h::UInt) = hash(a.h, h)
Base.:(==)(a::ExpVec, b::ExpVec) = a.h == b.h && a.v == b.v

@inline _zero_key(::Type{UInt128}, ::Int) = UInt128(0)
@inline _zero_key(::Type{ExpVec}, ng::Int) = ExpVec(zeros(Int64, ng))
@inline _unit_key(::Type{UInt128}, ::Int, idx::Int, deg::Int) = UInt128(deg) << (8 * (idx - 1))
@inline function _unit_key(::Type{ExpVec}, ng::Int, idx::Int, deg::Int)
    v = zeros(Int64, ng); v[idx] = Int64(deg)
    return ExpVec(v)
end
@inline _add_key(a::UInt128, b::UInt128) = a + b
@inline function _add_key(a::ExpVec, b::ExpVec)
    n = length(a.v); out = Vector{Int64}(undef, n)
    @inbounds for i in 1:n
        out[i] = Base.Checked.checked_add(a.v[i], b.v[i])
    end
    return ExpVec(out)
end
@inline _scale_key(a::UInt128, k::Int) = a * UInt128(k)
@inline function _scale_key(a::ExpVec, k::Int)
    n = length(a.v); out = Vector{Int64}(undef, n); ki = Int64(k)
    @inbounds for i in 1:n
        out[i] = Base.Checked.checked_mul(a.v[i], ki)
    end
    return ExpVec(out)
end
@inline _extract_exp(k::UInt128, j::Int) = Int64((k >> (8 * (j - 1))) & UInt128(0xff))
@inline _extract_exp(k::ExpVec, j::Int) = k.v[j]

const SparsePoly{K} = Dict{K, LitVal}

function _poly_const(::Type{K}, ng::Int, c::LitVal) where {K}
    d = SparsePoly{K}()
    lit_iszero(c) || (d[_zero_key(K, ng)] = c)
    return d
end
function _poly_gen(::Type{K}, ng::Int, idx::Int, deg::Int = 1) where {K}
    d = SparsePoly{K}(); d[_unit_key(K, ng, idx, deg)] = LIT_ONE
    return d
end

@inline function _poly_accum!(acc::SparsePoly{K}, k::K, v::LitVal) where {K}
    lit_iszero(v) && return acc
    if haskey(acc, k)
        tot = lit_add(acc[k], v)
        lit_iszero(tot) ? delete!(acc, k) : (acc[k] = tot)
    else
        acc[k] = v
    end
    return acc
end

function _poly_add_scaled!(acc::SparsePoly{K}, p::SparsePoly{K}, s::LitVal) where {K}
    lit_iszero(s) && return acc
    for (k, v) in p
        _poly_accum!(acc, k, lit_mul(s, v))
    end
    return acc
end

function _poly_mul(a::SparsePoly{K}, b::SparsePoly{K}) where {K}
    (isempty(a) || isempty(b)) && return SparsePoly{K}()
    length(a) > length(b) && ((a, b) = (b, a))
    out = SparsePoly{K}()
    sizehint!(out, min(length(a) * length(b), 4 * (length(a) + length(b))))
    for (ka, va) in a, (kb, vb) in b
        _poly_accum!(out, _add_key(ka, kb), lit_mul(va, vb))
    end
    return out
end

function _poly_pow(::Type{K}, ng::Int, base::SparsePoly{K}, e::Int) where {K}
    e == 0 && return _poly_const(K, ng, LIT_ONE)
    e == 1 && return copy(base)
    isempty(base) && return SparsePoly{K}()
    if length(base) == 1
        k0, v0 = first(base)
        out = SparsePoly{K}(); out[_scale_key(k0, e)] = lit_pow(v0, e); return out
    end
    res = _poly_const(K, ng, LIT_ONE); cur = base; rem_e = e
    while rem_e > 0
        isodd(rem_e) && (res = _poly_mul(res, cur))
        rem_e >>= 1
        rem_e > 0 && (cur = _poly_mul(cur, cur))
    end
    return res
end

@inline _sat_add_deg(a::Int, b::Int) = (a >= 256 || b >= 256) ? 256 : min(a + b, 256)
@inline _sat_mul_deg(a::Int, b::Int64) = (a == 0 || b == 0) ? 0 :
    ((a >= 256 || b >= 256) ? 256 : min(a * Int(b), 256))

@inline function _reg_gen!(gen_idx::Dict{Int, Int}, gens::Vector{Int32}, id::Int32)
    iid = Int(id)
    return haskey(gen_idx, iid) || (push!(gens, id); gen_idx[iid] = length(gens))
end

function _discover_poly_gens!(
        gen_idx::Dict{Int, Int}, gens::Vector{Int32},
        deg_memo::Dict{Int, Int}, up_cache::IdMap{Int32}, id::Int32
    )
    iid = Int(id)
    haskey(deg_memo, iid) && return deg_memo[iid]
    nd = _node(id)
    d = if nd.kind === NK_NUM
        0
    elseif nd.kind in (NK_VAR, NK_CONST)
        _reg_gen!(gen_idx, gens, id); 1
    elseif nd.kind === NK_ADD
        largest = 0
        for (tid, _) in nd.add_terms
            largest = max(largest, _discover_poly_gens!(gen_idx, gens, deg_memo, up_cache, tid))
        end
        largest
    elseif nd.kind === NK_MUL
        sd = 0
        for (bid, bexp) in nd.mul_factors
            if bexp > 0
                sd = _sat_add_deg(sd, _sat_mul_deg(_discover_poly_gens!(gen_idx, gens, deg_memo, up_cache, bid), bexp))
            else
                _reg_gen!(gen_idx, gens, _make_mul(LIT_ONE, Tuple{Int32, Int64}[(bid, Int64(-1))]))
                sd = _sat_add_deg(sd, _sat_mul_deg(1, -bexp))
            end
        end
        sd
    else
        if !haskey(up_cache, iid)
            up_cache[iid] = nd.kind === NK_UNARY ?
                _apply_unary_expr(UnaryOp(nd.aux), expand(_expr_from_id(nd.aux2))).id :
                (expand(_expr_from_id(nd.aux))^expand(_expr_from_id(nd.aux2))).id
        end
        exp_self = up_cache[iid]
        sk = _node(exp_self).kind
        sk === NK_NUM ? 0 :
            !(sk in (NK_UNARY, NK_POW)) ? _discover_poly_gens!(gen_idx, gens, deg_memo, up_cache, exp_self) :
            (_reg_gen!(gen_idx, gens, exp_self); 1)
    end
    return deg_memo[iid] = d
end

function _eval_poly_dag!(
        ::Type{K}, ng::Int, memo::IdMap{SparsePoly{K}},
        gen_idx::Dict{Int, Int}, up_cache::IdMap{Int32}, id::Int32
    ) where {K}
    iid = Int(id)
    haskey(memo, iid) && return memo[iid]
    nd = _node(id)
    p = if nd.kind === NK_NUM
        _poly_const(K, ng, nd.num)
    elseif haskey(gen_idx, iid)
        _poly_gen(K, ng, gen_idx[iid], 1)
    elseif nd.kind === NK_ADD
        acc = _poly_const(K, ng, nd.num)
        for (tid, tc) in nd.add_terms
            _poly_add_scaled!(acc, _eval_poly_dag!(K, ng, memo, gen_idx, up_cache, tid), tc)
        end
        acc
    elseif nd.kind === NK_MUL
        acc_m = _poly_const(K, ng, nd.num)
        for (bid, bexp) in nd.mul_factors
            if bexp > 0
                acc_m = _poly_mul(acc_m, _poly_pow(K, ng, _eval_poly_dag!(K, ng, memo, gen_idx, up_cache, bid), Int(bexp)))
            else
                inv_id = _make_mul(LIT_ONE, Tuple{Int32, Int64}[(bid, Int64(-1))])
                acc_m = _poly_mul(acc_m, _poly_gen(K, ng, gen_idx[Int(inv_id)], Int(-bexp)))
            end
        end
        acc_m
    else
        exp_self = up_cache[iid]; sk = _node(exp_self).kind
        sk === NK_NUM ? _poly_const(K, ng, _node(exp_self).num) :
            !(sk in (NK_UNARY, NK_POW)) ? _eval_poly_dag!(K, ng, memo, gen_idx, up_cache, exp_self) :
            _poly_gen(K, ng, gen_idx[Int(exp_self)], 1)
    end
    return memo[iid] = p
end

@inline function _push_gen_factor!(
        coeff::Base.RefValue{LitVal}, facs::Vector{Tuple{Int32, Int64}},
        gid::Int32, ej::Int64
    )
    gnd = _node(gid)
    return if gnd.kind === NK_MUL && lit_isone(gnd.num) && length(gnd.mul_factors) == 1 && gnd.mul_factors[1][2] == -1
        _push_mul_operand!(coeff, facs, gnd.mul_factors[1][1], -ej)
    else
        _push_mul_operand!(coeff, facs, gid, ej)
    end
end

@noinline _eval_poly_dag_expvec(
    ng::Int, gen_idx::Dict{Int, Int},
    up_cache::IdMap{Int32}, id::Int32
) =
    _eval_poly_dag!(ExpVec, ng, IdMap{SparsePoly{ExpVec}}(), gen_idx, up_cache, id)

function _expand_to_sparse_poly(id::Int32; allow_sqrt::Bool = false)
    gen_idx = Dict{Int, Int}(); gens = Int32[]
    deg_memo = Dict{Int, Int}(); up_cache = IdMap{Int32}()
    max_d = _discover_poly_gens!(gen_idx, gens, deg_memo, up_cache, id)
    ng = length(gens)
    if !allow_sqrt
        for gid in gens
            gnd = _node(gid)
            gnd.kind === NK_UNARY && gnd.aux == Int32(UOP_SQRT) && return nothing
        end
    end
    if ng <= 16 && max_d < 255
        return (_eval_poly_dag!(UInt128, ng, IdMap{SparsePoly{UInt128}}(), gen_idx, up_cache, id), gens)
    end
    return (Base.inferencebarrier(_eval_poly_dag_expvec)(ng, gen_idx, up_cache, id), gens)
end

Base.@nospecializeinfer function _sparse_poly_to_expr(@nospecialize(poly::SparsePoly), gens::Vector{Int32})
    isempty(poly) && return (zero(Expression), false)
    K = keytype(poly)
    ng = length(gens); zkey = _zero_key(K, ng)
    offset = Ref{LitVal}(LIT_ZERO); pairs = Tuple{Int32, LitVal}[]; sizehint!(pairs, length(poly))
    needs_reexpand = false
    for (k, c) in poly
        lit_iszero(c) && continue
        k == zkey && (offset[] = lit_add(offset[], c); continue)
        coeff = Ref{LitVal}(c); facs = Tuple{Int32, Int64}[]
        for j in 1:ng
            ej = _extract_exp(k, j); ej == 0 && continue
            gid = gens[j]; gnd = _node(gid)
            if ej >= 2 && gnd.kind === NK_UNARY && gnd.aux == Int32(UOP_SQRT) &&
                    _node(gnd.aux2).kind in (NK_ADD, NK_MUL)
                needs_reexpand = true
            end
            _push_gen_factor!(coeff, facs, gid, ej)
        end
        _push_add_operand!(offset, pairs, _make_mul(coeff[], facs), LIT_ONE)
    end
    return (_expr_from_id(_make_add(offset[], pairs)), needs_reexpand)
end

"""
    expand(f)

Expand a given expression.

```julia-repl
julia> @var x y;

julia> expand((x + y)^2)
x^2 + 2*x*y + y^2
```
"""
function expand(ex::Symbolic)
    id = Expression(ex).id
    _node(id).kind in (NK_NUM, NK_VAR, NK_CONST) && return _expr_from_id(id)
    poly, gens = _expand_to_sparse_poly(id; allow_sqrt = true)
    res, needs_reexpand = _sparse_poly_to_expr(poly, gens)
    return (needs_reexpand && res.id != id) ? expand(res) : res
end

############################################################
## `to_dict`, `exponents_coefficients`, `degree`, `monomials`
############################################################

function td_order(x::AbstractVector, y::AbstractVector)
    sx, sy = sum(x), sum(y)
    return sx == sy ? (x > y) : (sx > sy)
end

_depends_on_id(root::Int32, target::Int32) =
    root == target || (root > target && (target in _reachable_dag_ids((root,); min_id = target)))

function _classify_poly_gens(gens::Vector{Int32}, vars::AbstractVector{Variable})
    ng = length(gens)
    var_pos = _id_positions(vars)
    gen_var_pos = zeros(Int, ng)
    gen_forbidden = falses(ng)
    all_target = true
    for j in 1:ng
        pos = get(var_pos, Int(gens[j]), 0)
        if pos > 0
            gen_var_pos[j] = pos
        else
            all_target = false
            for vid in keys(var_pos)
                _depends_on_id(gens[j], Int32(vid)) && (gen_forbidden[j] = true; break)
            end
        end
    end
    return gen_var_pos, gen_forbidden, all_target
end

function _push_bucket_term!(buckets, d::Vector{Int}, c_expr::Expression)
    iszero(c_expr) && return
    off_ref, pairs = get!(buckets, d) do
        (Ref{LitVal}(LIT_ZERO), Tuple{Int32, LitVal}[])
    end
    id = c_expr.id; nd = _node(id)
    if nd.kind === NK_NUM
        off_ref[] = lit_add(off_ref[], nd.num)
    elseif nd.kind === NK_ADD
        lit_iszero(nd.num) || (off_ref[] = lit_add(off_ref[], nd.num))
        for (tid, tc) in nd.add_terms
            push!(pairs, (tid, tc))
        end
    else
        c, core = _split_coeff_core(id); push!(pairs, (core, c))
    end
    return nothing
end

Base.@nospecializeinfer function _sparse_poly_to_dict(@nospecialize(poly::SparsePoly), gens::Vector{Int32}, @nospecialize(vars::AbstractVector{Variable}))
    n, ng = length(vars), length(gens)
    gen_var_pos, gen_forbidden, _ = _classify_poly_gens(gens, vars)
    buckets = Dict{Vector{Int}, Tuple{Base.RefValue{LitVal}, Vector{Tuple{Int32, LitVal}}}}()
    for (k, c) in poly
        lit_iszero(c) && continue
        e = zeros(Int, n); coeff_facs = Tuple{Int32, Int64}[]; coeff_num = Ref{LitVal}(c)
        for j in 1:ng
            ej = _extract_exp(k, j); ej == 0 && continue
            pos = gen_var_pos[j]
            if pos > 0
                e[pos] += Int(ej)
            elseif gen_forbidden[j]
                throw(PolynomialError("Non-polynomial or negative-power occurrence of target variable"))
            else
                _push_gen_factor!(coeff_num, coeff_facs, gens[j], ej)
            end
        end
        c_ex = isempty(coeff_facs) ? Expression(coeff_num[]) : _expr_from_id(_make_mul(coeff_num[], coeff_facs))
        _push_bucket_term!(buckets, e, c_ex)
    end
    D = Dict{Vector{Int}, Expression}(); sizehint!(D, length(buckets))
    for (e, (off_ref, pairs)) in buckets
        ex = _expr_from_id(_make_add(off_ref[], pairs))
        iszero(ex) || (D[e] = ex)
    end
    return D
end

function _to_sparse_poly_clean(f::Symbolic)
    id = Expression(f).id
    sp = _expand_to_sparse_poly(id; allow_sqrt = false)
    sp !== nothing && return sp
    return _expand_to_sparse_poly(expand(f).id; allow_sqrt = true)
end

"""
    to_dict(f, vars)

Return the coefficients of `f` w.r.t. the given variables `vars`. The result is a dictionary
where the keys are the exponent vectors. Throws a `PolynomialError` if `f` is not a polynomial in `vars`.
"""
function to_dict(expr::Symbolic, vars::AbstractVector{Variable})
    poly, gens = _to_sparse_poly_clean(expr)
    return _sparse_poly_to_dict(poly, gens, vars)
end

function _poly_direct_deg_range(poly::SparsePoly{K}, gens::Vector{Int32}, vars::AbstractVector{Variable}) where {K}
    ng = length(gens)
    gen_var_pos, gen_forbidden, _ = _classify_poly_gens(gens, vars)
    lo, hi = typemax(Int), -1
    for (k, c) in poly
        lit_iszero(c) && continue
        s = 0
        @inbounds for j in 1:ng
            ej = Int(_extract_exp(k, j)); ej == 0 && continue
            if gen_var_pos[j] > 0
                s += ej
            elseif gen_forbidden[j]
                throw(PolynomialError("Non-polynomial or negative-power occurrence of target variable"))
            end
        end
        s < lo && (lo = s); s > hi && (hi = s)
    end
    return hi < 0 ? (0, 0) : (lo, hi)
end

function _dict_to_exp_coeff(D::Dict{Vector{Int}, Expression}, n::Int, unpack_coeffs::Bool)
    m = length(D)
    m == 0 && return zeros(Int, n, 1), unpack_coeffs ? [0] : [zero(Expression)]
    E = sort!(collect(keys(D)); lt = td_order)
    M = Matrix{Int}(undef, n, m)
    raw_c = Vector{Any}(undef, m)
    for (j, e) in enumerate(E)
        for i in 1:n
            M[i, j] = e[i]
        end
        raw_c[j] = unpack_coeffs ? to_number(D[e]) : D[e]
    end
    return M, (isconcretetype(eltype(raw_c)) ? raw_c : _narrow_array(raw_c))
end

"""
    exponents_coefficients(f, vars)

Return a matrix `M` containing the exponents for all occurring terms
(one term per column) and a vector `c` containing the corresponding coefficients.
Throws a `PolynomialError` if `f` is not a polynomial in `vars`.
See also [`poly_from_exponents_coefficients`](@ref).
"""
function exponents_coefficients(
        f::Symbolic, vars::AbstractVector{Variable};
        expanded::Bool = false, unpack_coeffs::Bool = true
    )
    poly, gens = _to_sparse_poly_clean(f)
    n, ng = length(vars), length(gens)
    gen_var_pos, _, all_target = _classify_poly_gens(gens, vars)
    if all_target
        # Pure-numeric polynomial in `vars`: zero arena nodes interned when `unpack_coeffs=true`
        entries = Tuple{Vector{Int}, LitVal}[]; sizehint!(entries, length(poly))
        for (k, c) in poly
            lit_iszero(c) && continue
            e = zeros(Int, n)
            @inbounds for j in 1:ng
                ej = Int(_extract_exp(k, j)); ej > 0 && (e[gen_var_pos[j]] += ej)
            end
            push!(entries, (e, c))
        end
        isempty(entries) && return zeros(Int, n, 1), unpack_coeffs ? [0] : [zero(Expression)]
        sort!(entries; lt = (a, b) -> td_order(a[1], b[1]))
        m = length(entries); M = Matrix{Int}(undef, n, m); raw_c = Vector{Any}(undef, m)
        @inbounds for j in 1:m
            e, c = entries[j]
            for i in 1:n
                M[i, j] = e[i]
            end
            raw_c[j] = unpack_coeffs ? lit_to_num(c) : Expression(c)
        end
        return M, (isconcretetype(eltype(raw_c)) ? raw_c : _narrow_array(raw_c))
    end
    return _dict_to_exp_coeff(_sparse_poly_to_dict(poly, gens, vars), n, unpack_coeffs)
end

"""
    poly_from_exponents_coefficients(M, c, vars)

Construct the polynomial from the matrix of exponent vectors `M`, coefficient vector `c` and variables `vars`.
This is the inverse of [`exponents_coefficients`](@ref).
"""
function poly_from_exponents_coefficients(
        M::AbstractMatrix{<:Integer}, c::AbstractVector,
        vars::AbstractVector{<:Symbolic}
    )
    size(M, 1) == length(vars) || throw(DimensionMismatch("Exponent rows must match length(vars)"))
    size(M, 2) == length(c) || throw(DimensionMismatch("Exponent cols must match length(c)"))
    return _sum_of_monomials(M, c, vars)
end
function _sum_of_monomials(M, c, vars)
    terms = Expression[]
    for j in axes(M, 2)
        factors = Expression[Expression(c[j])]
        for i in eachindex(vars)
            M[i, j] != 0 && push!(factors, Expression(vars[i])^Int(M[i, j]))
        end
        push!(terms, dag_prod(factors))
    end
    return dag_sum(terms)
end

"""
    coefficients(f, vars; expanded = false)

Return all coefficients of the given polynomial `f` for the given variables `vars`.
The order is the same as in [`exponents_coefficients`](@ref).
"""
coefficients(f::Symbolic, vars::AbstractVector{Variable}; expanded::Bool = false) =
    exponents_coefficients(f, vars; expanded)[2]

"""
    degree(f, vars = variables(f); expanded = false)

Compute the degree of the expression `f` in `vars`.
"""
function degree(f::Symbolic, vars::AbstractVector{Variable} = variables(f); expanded::Bool = false)
    poly, gens = _to_sparse_poly_clean(f)
    return _poly_direct_deg_range(poly, gens, vars)[2]
end
"""
    degrees(fs, vars = variables(fs); expanded = false)
    degrees(F::System)

Compute the degrees of the expressions `fs` in `vars`, or the degrees of the given system `F`.
"""
degrees(fs::AbstractVector{<:Symbolic}, vars::AbstractVector{Variable} = variables(fs); expanded::Bool = false) =
    [degree(f, vars; expanded) for f in fs]

"""
    is_homogeneous(f, vars = variables(f))
    is_homogeneous(F::System)

Checks whether a given polynomial `f` is homogeneous in `vars`, or whether a given system `F` is homogeneous
w.r.t. its variables (resp. variable groups).
"""
function is_homogeneous(f::Symbolic, vars::AbstractVector{Variable} = variables(f); expanded::Bool = false)
    poly, gens = _to_sparse_poly_clean(f)
    lo, hi = _poly_direct_deg_range(poly, gens, vars)
    return lo == hi
end

function monomials_exponents(n::Integer, d::Integer; affine::Bool = true)
    pred = affine ? (x -> sum(x) <= d) : (x -> sum(x) == d)
    return sort!([collect(Int, e) for e in Iterators.filter(pred, Iterators.product(Iterators.repeated(0:d, n)...))]; lt = td_order)
end

"""
    monomials(vars, d; affine = true, homogeneous = !affine)

Create all monomials of degree at most `d` in the given variables `vars`. If `affine = false` or
`homogeneous = true`, only the monomials of degree `d` are created.

```jldoctest
julia> using HomotopyContinuation

julia> @var x y;

julia> Set(monomials([x, y], 2; affine = false)) == Set([x^2, x*y, y^2])
true

julia> length(monomials([x, y], 2))
6
```
"""
function monomials(vars::AbstractVector{<:Symbolic}, d::Integer; affine::Bool = true, homogeneous::Bool = !affine)
    n = length(vars)
    return [
        dag_prod(Expression(vars[i])^e[i] for i in 1:n if e[i] != 0)
            for e in monomials_exponents(n, d; affine = !homogeneous)
    ]
end

"""
    dense_poly(vars, d; homogeneous = false, coeff_name = gensym(:c))

Create a dense polynomial of degree `d` in the given variables `vars` where
each coefficient is a parameter. Returns a tuple with the first argument being the polynomial
and the second the parameters.

```julia-repl
julia> @var x y;

julia> f, c = dense_poly([x, y], 2; coeff_name = :q);

julia> length(c)
6
```
"""
function dense_poly(vars::AbstractVector{<:Symbolic}, d::Integer; homogeneous::Bool = false, coeff_name::Symbol = gensym(:c))
    M = monomials(vars, d; affine = !homogeneous)
    c = [Variable(coeff_name, i) for i in 1:length(M)]
    return dag_sum(c[i] * M[i] for i in eachindex(M)), c
end

"""
    coeffs_as_dense_poly(f, vars, d; homogeneous = false)

Given a polynomial `f` this returns a vector `c` of coefficients such that `f` is equal to the polynomial
[`dense_poly`](@ref)`(vars, d; homogeneous = homogeneous)` with coefficients `c`.
"""
function coeffs_as_dense_poly(f::Symbolic, vars::AbstractVector{<:Symbolic}, d::Integer; homogeneous::Bool = false)
    vvars = Variable[v isa Variable ? v : error("Expected Variable") for v in vars]
    D = to_dict(f, vvars)
    return _narrow_array([haskey(D, e) ? to_number(D[e]) : 0 for e in monomials_exponents(length(vvars), d; affine = !homogeneous)])
end

"""
    rand_poly(T = ComplexF64, vars, d; homogeneous = false)

Create a random dense polynomial of degree `d` in the given variables `vars`.
Each coefficient is sampled independently via `randn(T)`.
"""
rand_poly(::Type{T}, vars::AbstractVector{<:Symbolic}, d::Integer; homogeneous::Bool = false) where {T} =
    dag_sum(randn(T) * m for m in monomials(vars, d; affine = !homogeneous))
rand_poly(vars::AbstractVector{<:Symbolic}, d::Integer; kwargs...) = rand_poly(ComplexF64, vars, d; kwargs...)

####################################
## `get_num_den` & `is_polynomial`
####################################

function _den_factor_pows(id::Int32)
    dnd = _node(id); pows = Dict{Int, Int64}(); c_den = LIT_ONE
    if dnd.kind === NK_MUL
        c_den = dnd.num
        for (bid, bexp) in dnd.mul_factors
            pows[Int(bid)] = bexp
        end
    elseif dnd.kind === NK_NUM
        c_den = dnd.num
    elseif id != ID_ONE
        pows[Int(id)] = Int64(1)
    end
    return c_den, pows
end

"""
    get_num_den(f)

Computes numerator and denominator of `f`.

Note that common factors are only compared symbolically. For instance, `(x-1)^2` and `x^2 - 2x + 1` are
considered different.
"""
function get_num_den(expr::Symbolic)
    id = Expression(expr).id; nd = _node(id)
    if nd.kind === NK_ADD
        terms = Tuple{Expression, Expression}[]
        lit_iszero(nd.num) || push!(terms, (Expression(nd.num), one(Expression)))
        for (tid, tc) in nd.add_terms
            n, d = get_num_den(_expr_from_id(tid))
            push!(terms, (Expression(tc) * n, d))
        end
        isempty(terms) && return (zero(Expression), one(Expression))
        max_powers = Dict{Int, Int64}()
        all_unit_den = true
        for (_, den) in terms
            den.id == ID_ONE && continue
            all_unit_den = false
            _, dpows = _den_factor_pows(den.id)
            for (bid, bexp) in dpows
                max_powers[bid] = max(get(max_powers, bid, Int64(0)), bexp)
            end
        end
        all_unit_den && return (Expression(expr), one(Expression))
        Q_coeff = Ref{LitVal}(LIT_ONE); Q_facs = Tuple{Int32, Int64}[]
        for (b, p) in max_powers
            p > 0 && _push_mul_operand!(Q_coeff, Q_facs, Int32(b), p)
        end
        Q = _expr_from_id(_make_mul(Q_coeff[], Q_facs))
        P_terms = Expression[]
        for (n, d) in terms
            c_den, d_pows = _den_factor_pows(d.id)
            mc = Ref{LitVal}(lit_div(LIT_ONE, c_den)); mfacs = Tuple{Int32, Int64}[]
            for (b, p) in max_powers
                rem_p = p - get(d_pows, b, Int64(0))
                rem_p > 0 && _push_mul_operand!(mc, mfacs, Int32(b), rem_p)
            end
            push!(P_terms, n * _expr_from_id(_make_mul(mc[], mfacs)))
        end
        return (dag_sum(P_terms), Q)
    elseif nd.kind === NK_MUL
        P_facs = Expression[Expression(nd.num)]; Q_facs = Expression[]
        for (bid, bexp) in nd.mul_factors
            p, q = get_num_den(_expr_from_id(bid))
            if bexp > 0
                p.id != ID_ONE && push!(P_facs, p^bexp)
                q.id != ID_ONE && push!(Q_facs, q^bexp)
            else
                k = -bexp
                q.id != ID_ONE && push!(P_facs, q^k)
                p.id != ID_ONE && push!(Q_facs, p^k)
            end
        end
        return (dag_prod(P_facs), isempty(Q_facs) ? one(Expression) : dag_prod(Q_facs))
    end
    return (_expr_from_id(id), one(Expression))
end

"""
    is_polynomial(f)

Returns `true` if `f` is a polynomial (or a vector or system of polynomials).
Returns `false` if `f` is not a polynomial but, e.g., a rational function.
"""
is_polynomial(ex::Symbolic) = _is_poly_dag!(IdMap{Bool}(), Expression(ex).id)
is_polynomial(fs::AbstractArray{<:Symbolic}) = all(is_polynomial, fs)

function _is_poly_dag!(memo::IdMap{Bool}, id::Int32)
    iid = Int(id)
    haskey(memo, iid) && return memo[iid]
    nd = _node(id)
    ok = nd.kind in (NK_NUM, NK_CONST, NK_VAR) ? true :
        nd.kind === NK_ADD ? all(((tid, _),) -> _is_poly_dag!(memo, tid), nd.add_terms) :
        nd.kind === NK_MUL ? all(((bid, bexp),) -> (bexp > 0 ? _is_poly_dag!(memo, bid) : _node(bid).kind === NK_NUM), nd.mul_factors) :
        isempty(variables(_expr_from_id(id)))
    return memo[iid] = ok
end

#########################################################
## Exact Structural Multivariate Horner Factoring on DAG
#########################################################

struct _HTerm
    coeff::LitVal
    other::Vector{Tuple{Int32, Int64}}
    syms::Dict{Int, Int64}
end

function _extract_hterm(tid::Int32, tc::LitVal)
    nd = _node(tid); syms = Dict{Int, Int64}(); other = Tuple{Int32, Int64}[]; c = tc
    if nd.kind === NK_VAR
        syms[Int(tid)] = Int64(1)
    elseif nd.kind === NK_MUL
        c = lit_mul(c, nd.num)
        for (bid, bexp) in nd.mul_factors
            (bexp > 0 && _node(bid).kind === NK_VAR) ? (syms[Int(bid)] = get(syms, Int(bid), Int64(0)) + bexp) : push!(other, (bid, bexp))
        end
    else
        push!(other, (tid, Int64(1)))
    end
    return _HTerm(c, other, syms)
end

function _rebuild_hterm(t::_HTerm)
    facs = copy(t.other)
    for (vid, p) in t.syms
        p > 0 && push!(facs, (Int32(vid), p))
    end
    return _expr_from_id(_make_mul(t.coeff, facs))
end

function _shift_hterm(t::_HTerm, vid::Int, delta::Int64)
    s2 = copy(t.syms)
    s2[vid] == delta ? delete!(s2, vid) : (s2[vid] -= delta)
    return _HTerm(t.coeff, t.other, s2)
end

function _most_frequent_variable(counts::Dict{Int, Int}, prefer::Set{Int})
    best_v, best_c, best_pref, best_name = 0, 1, false, ""
    for (vid, cnt) in counts
        cnt <= 1 && continue
        pr, nm = vid in prefer, String(_node(Int32(vid)).sym)
        if cnt > best_c || (cnt == best_c && (pr > best_pref || (pr == best_pref && nm < best_name)))
            best_v, best_c, best_pref, best_name = vid, cnt, pr, nm
        end
    end
    return best_v
end

function _horner_terms(terms::Vector{_HTerm}, prefer::Set{Int})
    isempty(terms) && return zero(Expression)
    length(terms) == 1 && return _rebuild_hterm(terms[1])
    counts = Dict{Int, Int}()
    for t in terms, (vid, k) in t.syms
        k > 0 && (counts[vid] = get(counts, vid, 0) + 1)
    end
    best_v = _most_frequent_variable(counts, prefer)
    best_v == 0 && return dag_sum(Expression[_rebuild_hterm(t) for t in terms])

    with_v, without_v = _HTerm[], _HTerm[]
    minp, maxp = typemax(Int64), Int64(0)
    for t in terms
        k = get(t.syms, best_v, Int64(0))
        if k > 0
            k < minp && (minp = k); k > maxp && (maxp = k); push!(with_v, t)
        else
            push!(without_v, t)
        end
    end
    if !isempty(without_v) && length(with_v) >= 8 && maxp >= 32
        split = prevpow(2, maxp - 1)
        lo, hi = _HTerm[], _HTerm[]
        for t in terms
            get(t.syms, best_v, Int64(0)) < split ? push!(lo, t) : push!(hi, _shift_hterm(t, best_v, split))
        end
        if !isempty(lo) && !isempty(hi)
            return _horner_terms(lo, prefer) + (_expr_from_id(Int32(best_v)))^split * _horner_terms(hi, prefer)
        end
    end
    prod_ex = (_expr_from_id(Int32(best_v)))^minp * _horner_terms(_HTerm[_shift_hterm(t, best_v, minp) for t in with_v], prefer)
    return isempty(without_v) ? prod_ex : (prod_ex + _horner_terms(without_v, prefer))
end

"""
    horner(f, vars = variables(f))

Rewrite `f` using a multivariate Horner scheme. This reduces the number of multiplications.
"""
horner(ex::Symbolic, vars::AbstractVector{Variable} = variables(ex)) =
    _horner_dag!(IdMap{Expression}(), Expression(ex).id, _variable_ids(vars))

function _collect_flat_add_terms!(
        offset::Base.RefValue{LitVal}, out::Vector{Tuple{Int32, LitVal}},
        id::Int32, scale::LitVal
    )
    nd = _node(id)
    return if nd.kind === NK_ADD
        lit_iszero(nd.num) || (offset[] = lit_add(offset[], lit_mul(scale, nd.num)))
        for (tid, tc) in nd.add_terms
            sc = lit_mul(scale, tc)
            _node(tid).kind === NK_ADD ? _collect_flat_add_terms!(offset, out, tid, sc) : push!(out, (tid, sc))
        end
    elseif nd.kind === NK_NUM
        offset[] = lit_add(offset[], lit_mul(scale, nd.num))
    else
        push!(out, (id, scale))
    end
end

function _horner_dag!(memo::IdMap{Expression}, id::Int32, prefer::Set{Int})
    iid = Int(id)
    haskey(memo, iid) && return memo[iid]
    nd = _node(id)
    res = if nd.kind === NK_ADD
        offset = Ref{LitVal}(LIT_ZERO); flat = Tuple{Int32, LitVal}[]
        _collect_flat_add_terms!(offset, flat, id, LIT_ONE)
        if length(flat) > 1
            sort!(flat; by = first)
            merged = Tuple{Int32, LitVal}[]; sizehint!(merged, length(flat))
            cur_id, cur_c = flat[1]
            for k in 2:length(flat)
                tid, tc = flat[k]
                if tid == cur_id
                    cur_c = lit_add(cur_c, tc)
                else
                    lit_iszero(cur_c) || push!(merged, (cur_id, cur_c))
                    cur_id, cur_c = tid, tc
                end
            end
            lit_iszero(cur_c) || push!(merged, (cur_id, cur_c))
            flat = merged
        end
        terms = _HTerm[_extract_hterm(_horner_dag!(memo, tid, prefer).id, tc) for (tid, tc) in flat]
        Expression(offset[]) + _horner_terms(terms, prefer)
    elseif nd.kind === NK_MUL
        factors = Expression[Expression(nd.num)]
        for (bid, bexp) in nd.mul_factors
            push!(factors, _horner_dag!(memo, bid, prefer)^bexp)
        end
        dag_prod(factors)
    else
        _expr_from_id(id)
    end
    return memo[iid] = res
end
