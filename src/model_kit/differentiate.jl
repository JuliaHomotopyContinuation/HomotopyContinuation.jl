# DAG-memoized reverse-mode symbolic differentiation (`differentiate` & `symbolic_gradient`)
# and division-free symbolic adjugate (`symbolic_adjugate`).

"""
    symbolic_adjugate(M::AbstractMatrix)

Compute the adjugate matrix of a square matrix `M` of expressions. That is, the matrix `adj(M)` with
`M * adj(M) = det(M) * I`. The entries are computed without divisions.
"""
function symbolic_adjugate(M::AbstractMatrix)
    m, n = size(M)
    m == n || throw(DimensionMismatch("Adjugate requires a square matrix, got $m × $n"))
    m == 0 && return Matrix{Expression}(undef, 0, 0)
    m == 1 && return fill(one(Expression), 1, 1)
    if m == 2
        e11, e12, e21, e22 = Expression(M[1, 1]), Expression(M[1, 2]), Expression(M[2, 1]), Expression(M[2, 2])
        return Expression[e22 -e12; -e21 e11]
    end
    M_expr = vec(Expression.(M))
    packed = with_arena() do
        P = [unique_variable(:_adjM) for _ in 1:m, _ in 1:m]
        grad_M = subs(symbolic_gradient(symbolic_det(P), vec(P)), vec(P) => M_expr)
        _pack_dag_roots(Int32[e.id for e in grad_M])
    end
    unpacked = _unpack_dag_roots(packed)
    return Expression[_expr_from_id(unpacked[(i - 1) * m + j]) for i in 1:m, j in 1:m]
end

function _diff_unary(uop::UnaryOp, u::Expression)
    ONE = one(Expression)
    return uop === UOP_SIN ? cos(u) :
        uop === UOP_COS ? -sin(u) :
        uop === UOP_TAN ? ONE + tan(u)^2 :
        uop === UOP_ASIN ? ONE / sqrt(ONE - u^2) :
        uop === UOP_ACOS ? -ONE / sqrt(ONE - u^2) :
        uop === UOP_SINH ? cosh(u) :
        uop === UOP_COSH ? sinh(u) :
        uop === UOP_TANH ? ONE - tanh(u)^2 :
        uop === UOP_EXP ? exp(u) :
        uop === UOP_LOG ? ONE / u :
        uop === UOP_ATAN ? ONE / (ONE + u^2) :
        uop === UOP_ASINH ? ONE / sqrt(u^2 + ONE) :
        uop === UOP_ACOSH ? ONE / (sqrt(u - ONE) * sqrt(u + ONE)) :
        uop === UOP_ATANH ? ONE / (ONE - u^2) :
        uop === UOP_CBRT ? ONE / (Expression(3) * cbrt(u)^2) :
        uop === UOP_LOG1P ? ONE / (ONE + u) :
        uop === UOP_EXPM1 ? exp(u) : ONE / (Expression(2) * sqrt(u))
end

"""
    symbolic_gradient(f::Symbolic, vars::AbstractVector{Variable})

Compute the partial derivatives of `f` with respect to the given variables `vars`. All partial
derivatives are computed at once by reverse mode differentiation. See also `differentiate`.
"""
Base.@nospecializeinfer function symbolic_gradient(@nospecialize(f::Symbolic), @nospecialize(vars))
    root = Expression(f).id
    n = length(vars)
    (root == ID_ZERO || n == 0) && return fill(zero(Expression), n)
    var_ids = _variable_ids(vars)
    min_vid = Int32(minimum(var_ids))
    root < min_vid && return fill(zero(Expression), n)

    # Topological forward filter: mark ONLY nodes that depend on at least one target variable
    topo = Int32[id for id in _reachable_dag_ids((root,); min_id = min_vid)]
    has_var = Set{Int}()
    for id in topo
        if id in var_ids
            push!(has_var, id)
        else
            dep = false
            _each_dag_child(cid -> (cid in has_var) && (dep = true), _node(id))
            dep && push!(has_var, id)
        end
    end
    root in has_var || return fill(zero(Expression), n)

    adj_terms = IdMap{Vector{Expression}}()
    adj_terms[root] = Expression[one(Expression)]
    @inline function acc_adj!(cid::Int32, delta::Expression)
        (cid in has_var && delta.id != ID_ZERO) || return
        vt = get(adj_terms, cid, nothing)
        vt === nothing ? (adj_terms[cid] = Expression[delta]) : push!(vt, delta)
    end

    for idx in length(topo):-1:1
        id = topo[idx]
        vt = get(adj_terms, id, nothing)
        vt === nothing && continue
        bar = length(vt) == 1 ? vt[1] : dag_sum(vt)
        bar.id == ID_ZERO && continue
        nd = _node(id)
        if nd.kind === NK_ADD
            for (tid, tc) in nd.add_terms
                tid in has_var && acc_adj!(tid, bar * Expression(tc))
            end
        elseif nd.kind === NK_MUL
            nf = length(nd.mul_factors)
            for k in 1:nf
                bid, bexp = nd.mul_factors[k]
                bid in has_var || continue
                facs = Tuple{Int32, Int64}[]
                for r in 1:nf
                    rb, re = nd.mul_factors[r]
                    if r == k
                        (re - 1) != 0 && push!(facs, (rb, re - 1))
                    else
                        push!(facs, (rb, re))
                    end
                end
                acc_adj!(bid, bar * _expr_from_id(_make_mul(lit_mul(nd.num, _lit_int(Int64(bexp))), facs)))
            end
        elseif nd.kind === NK_UNARY
            acc_adj!(nd.aux2, bar * Base.inferencebarrier(_diff_unary)(UnaryOp(nd.aux), _expr_from_id(nd.aux2))::Expression)
        elseif nd.kind === NK_POW
            u, v = _expr_from_id(nd.aux), _expr_from_id(nd.aux2)
            nd.aux in has_var && acc_adj!(nd.aux, bar * v * (u^(v - one(Expression))))
            nd.aux2 in has_var && acc_adj!(nd.aux2, bar * _expr_from_id(id) * log(u))
        end
    end

    Expression[
        let vt = get(adj_terms, v.expr_id, nothing)
            vt === nothing ? zero(Expression) : (length(vt) == 1 ? vt[1] : dag_sum(vt))
        end for v in vars
    ]
end

"""
    differentiate(expr, var::Variable, k = 1)

Compute the `k`-th derivative of `expr` with respect to the given variable `var`.

    differentiate(expr, vars::AbstractVector{Variable})

Compute the partial derivatives of `expr` with respect to the given variables `vars`.
Returns a `Vector` containing the partial derivatives.

    differentiate(exprs::AbstractVector, vars::AbstractVector{Variable})

Compute the partial derivatives of `exprs` with respect to the given variables `vars`.
Returns a `Matrix` where each row contains the partial derivatives for a given expression.
"""
function differentiate(f::Symbolic, v::Variable, k::Int = 1)
    k < 0 && throw(DomainError(k, "Derivative order must be non-negative"))
    ex = Expression(f)
    for _ in 1:k
        ex = symbolic_gradient(ex, (v,))[1]
        ex.id == ID_ZERO && break
    end
    return ex
end

differentiate(f::Symbolic, vars::AbstractVector{Variable}) = symbolic_gradient(f, vars)
differentiate(fs::AbstractVector{<:Symbolic}, v::Variable, k::Int = 1) =
    Expression[differentiate(f, v, k) for f in fs]

function differentiate(fs::AbstractVector{<:Symbolic}, vars::AbstractVector{Variable}; mode::Symbol = :auto)
    m, n = length(fs), length(vars)
    J = Matrix{Expression}(undef, m, n)
    for i in 1:m
        g = symbolic_gradient(fs[i], vars)
        for j in 1:n
            J[i, j] = g[j]
        end
    end
    return J
end
