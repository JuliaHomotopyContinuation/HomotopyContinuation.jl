# DAG-native `System`, `Homotopy`, `DAGBuilder`, bottom-up `O(|DAG|)` structural analysis,
# non-expanding algebraic tearing (`tear`), and matroid-circuit-localized squaring.

"""
    DAGBuilder()

A data structure for collecting intermediate expressions of a system or homotopy.
Definitions are added with `ModelKit.let_var!`. The collected definitions can then be passed to
the constructor of [`System`](@ref) or [`Homotopy`](@ref) with `defs = builder.defs`.
"""
mutable struct DAGBuilder
    defs::Vector{Pair{Variable, Expression}}
end
DAGBuilder() = DAGBuilder(Pair{Variable, Expression}[])

Base.show(io::IO, b::DAGBuilder) =
    print(io, "DAGBuilder with ", _count_noun(length(b.defs), "definition"))
function Base.show(io::IO, ::MIME"text/plain", b::DAGBuilder)
    show(io, b)
    for (variable, rhs) in b.defs
        print(io, "\n ", variable, " = ", rhs)
    end
    return
end

"""
    let_var!(builder, rhs; name = :w)
    let_var!(builder, name, rhs)

Create a new variable for the expression `rhs` and add its definition to `builder`.
Returns the new variable. Note that `rhs` can contain variables which were defined earlier.
"""
function let_var!(b::DAGBuilder, rhs::Symbolic; name::Symbol = :w)
    v = unique_variable(name)
    push!(b.defs, v => Expression(rhs))
    return v
end
let_var!(b::DAGBuilder, name::Symbol, rhs::Symbolic) = let_var!(b, rhs; name)

function _validate_defs(
        defs::Vector{Pair{Variable, Expression}},
        vars::Vector{Variable}, params::Vector{Variable}
    )
    isempty(defs) && return
    known = union!(_variable_ids(vars), _variable_ids(params))
    defined_so_far = Set{Int}()
    all_def_lhs = _variable_ids(Variable[first(d) for d in defs])
    length(all_def_lhs) == length(defs) || throw(ArgumentError("Duplicate LHS variable in `defs`"))
    for (lhs, rhs) in defs
        lhs.expr_id in known &&
            throw(ArgumentError("Definition variable $lhs clashes with system variables/parameters"))
        for u in variables(rhs)
            if u.expr_id in all_def_lhs && !(u.expr_id in defined_so_far)
                throw(ArgumentError("Definition $lhs => $rhs references $u before $u is defined (cyclic or out-of-order `defs`)"))
            end
            (u.expr_id in known || u.expr_id in defined_so_far) ||
                throw(ArgumentError("Definition $lhs => $rhs references undeclared variable $u"))
        end
        push!(defined_so_far, lhs.expr_id)
    end
    return
end

function _check_declared_vars(
        exprs::Vector{Expression}, vars::Vector{Variable},
        params::Vector{Variable}, defs::Vector{Pair{Variable, Expression}}
    )
    allowed = union!(_variable_ids(vars), _variable_ids(params))
    for (lhs, _) in defs
        push!(allowed, lhs.expr_id)
    end
    for u in variables(exprs)
        u.expr_id in allowed || throw(ArgumentError("Variable $u appears in expressions but is not declared in variables, parameters, or defs"))
    end
    return
end

# A name that is used twice would get two values, and only one of them would count.
function _check_distinct_symbols(vars::Vector{Variable}, params::Vector{Variable})
    param_ids = _variable_ids(params)
    length(_variable_ids(vars)) == length(vars) || throw(ArgumentError("a variable is declared more than once"))
    length(param_ids) == length(params) || throw(ArgumentError("a parameter is declared more than once"))
    both = Variable[v for v in vars if v.expr_id in param_ids]
    return isempty(both) || throw(
        ArgumentError(
            string(join(both, ", "), " declared both as variable and as parameter")
        )
    )
end

struct System
    expressions::Vector{Expression}
    variables::Vector{Variable}
    parameters::Vector{Variable}
    variable_groups::Union{Nothing, Vector{Vector{Variable}}}
    defs::Vector{Pair{Variable, Expression}}
    _jacobian::Base.RefValue{Union{Nothing, Matrix{Expression}}}
    _analysis::Base.RefValue{Any}
    solver_cache::Dict{Symbol, Any}
    _cache_lock::ReentrantLock
    # Set for a homogeneous system with the last row cᵀx = 1: the original system and c.
    _chart::Base.RefValue{Any}

    function System(
            exprs::Vector{Expression}, vars::Vector{Variable},
            params::Vector{Variable} = Variable[],
            variable_groups::Union{Nothing, Vector{Vector{Variable}}} = nothing,
            defs::Vector{Pair{Variable, Expression}} = Pair{Variable, Expression}[],
        )
        _check_distinct_symbols(vars, params)
        _validate_defs(defs, vars, params)
        _check_declared_vars(exprs, vars, params, defs)
        if variable_groups !== nothing
            flat = reduce(vcat, variable_groups; init = Variable[])
            (_variable_ids(flat) == _variable_ids(vars) && length(flat) == length(vars)) ||
                throw(ArgumentError("variable_groups must partition `variables`"))
        end
        return new(
            exprs, vars, params, variable_groups, defs,
            Ref{Union{Nothing, Matrix{Expression}}}(nothing), Ref{Any}(nothing),
            Dict{Symbol, Any}(), ReentrantLock(), Ref{Any}(nothing)
        )
    end
end

"""
    Homotopy(expressions, variables, t; parameters = Variable[])
    Homotopy(expressions, variables, t, parameters)

Create a homotopy `H(x, t)` from the given [`Expression`](@ref)s `expressions` where `variables` are the
given variables and `t` is the dedicated variable parameterizing the family of systems.
The `parameters` argument allows to declare certain [`Variable`](@ref)s as parameters.
The functions [`solve`](@ref HomotopyContinuation.HCCore.solve) and
[`track`](@ref HomotopyContinuation.HCCore.track) follow the solutions from `t = 1` to `t = 0`.

## Example
```julia-repl
julia> @var x t;

julia> H = Homotopy([x^2 - (4 - 3t)], [x], t);

julia> solutions(solve(H, [[1.0], [-1.0]]))
2-element Vector{Vector{ComplexF64}}:
 [2.0 + 0.0im]
 [-2.0 + 0.0im]
```
"""
struct Homotopy
    expressions::Vector{Expression}
    variables::Vector{Variable}
    t::Variable
    parameters::Vector{Variable}
    defs::Vector{Pair{Variable, Expression}}

    function Homotopy(
            exprs::Vector{Expression}, vars::Vector{Variable}, t::Variable,
            params::Vector{Variable} = Variable[],
            defs::Vector{Pair{Variable, Expression}} = Pair{Variable, Expression}[],
        )
        vt = vcat(vars, [t])
        _check_distinct_symbols(vt, params)
        _validate_defs(defs, vt, params)
        _check_declared_vars(exprs, vt, params, defs)
        return new(exprs, vars, t, params, defs)
    end
end

const _SymContainer = Union{System, Homotopy}

_coerce_exprs_defs(exprs, defs) =
    (Expression[Expression(e) for e in exprs], Pair{Variable, Expression}[first(d)::Variable => Expression(last(d)) for d in defs])

function System(
        exprs::AbstractVector, variables::AbstractVector{Variable},
        parameters::AbstractVector{Variable} = Variable[];
        variable_groups::Union{Nothing, Vector{Vector{Variable}}} = nothing,
        defs::AbstractVector = Pair{Variable, Expression}[]
    )
    exs, ds = _coerce_exprs_defs(exprs, defs)
    vars_ordered = variable_groups === nothing ? collect(Variable, variables) :
        reduce(vcat, variable_groups; init = Variable[])
    return System(exs, vars_ordered, collect(Variable, parameters), variable_groups, ds)
end

function System(
        exprs::AbstractVector;
        variables::Union{Nothing, AbstractVector{Variable}} = nothing,
        parameters::Union{Nothing, AbstractVector{Variable}} = nothing,
        variable_groups::Union{Nothing, Vector{Vector{Variable}}} = nothing,
        defs::AbstractVector = Pair{Variable, Expression}[]
    )
    exs, ds = _coerce_exprs_defs(exprs, defs)
    all_rhs = isempty(ds) ? exs : vcat(exs, Expression[last(d) for d in ds])
    all_v = ModelKit.variables(all_rhs; parameters = Variable[first(d) for d in ds])
    if variable_groups === nothing
        pvec = parameters === nothing ? Variable[] : collect(Variable, parameters)
        vvec = variables === nothing ? _without(all_v, pvec) : collect(Variable, variables)
    elseif variables === nothing
        vvec = reduce(vcat, variable_groups; init = Variable[])
        pvec = parameters === nothing ? _without(all_v, vvec) : collect(Variable, parameters)
    else
        vvec = collect(Variable, variables)
        pvec = parameters === nothing ? Variable[] : collect(Variable, parameters)
    end
    return System(exs, vvec, pvec, variable_groups, ds)
end

function _mp_variables(F::AbstractVector{<:MP.AbstractPolynomialLike})
    isempty(F) && return MP.AbstractVariable[]
    if isconcretetype(eltype(F))
        return collect(MP.variables(F))
    end
    # Concrete-element fallback: `MP.variables(::AbstractArray{PT})` invokes
    # `MP.constant_monomial(PT)` / `MP.term_type(PT)`, which fails when `PT` is abstract
    # (e.g., `Vector{DynamicPolynomials.Polynomial{C,M}}` or `Vector{MP.AbstractPolynomial}`).
    seen = Set{Any}()
    vars = Any[]
    for f in F
        for v in MP.variables(f)
            if !(v in seen)
                push!(seen, v)
                push!(vars, v)
            end
        end
    end
    isempty(vars) && return MP.AbstractVariable[]
    if length(vars) > 1
        try
            sort!(vars; rev = true)
        catch
        end
    end
    return _narrow_array(vars)
end

function System(
        F::AbstractVector{<:MP.AbstractPolynomialLike};
        parameters = nothing,
        variables = nothing,
        variable_groups = nothing
    )
    all_mp = _mp_variables(F)
    params_mp = parameters === nothing ? similar(all_mp, 0) : collect(parameters)
    vars_mp = if variables !== nothing
        collect(variables)
    elseif variable_groups !== nothing
        reduce(vcat, (collect(g) for g in variable_groups); init = similar(all_mp, 0))
    else
        setdiff(all_mp, params_mp)
    end
    _mp_var(v) = ((nm, ind) = MP.name_base_indices(v); Variable(nm, ind...))
    vars = Variable[_mp_var(v) for v in vars_mp]
    params = Variable[_mp_var(v) for v in params_mp]
    var_groups = variable_groups === nothing ? nothing :
        Vector{Variable}[Variable[_mp_var(v) for v in g] for g in variable_groups]
    vp_mp, vp_mk = [vars_mp; params_mp], [vars; params]
    G = Expression[
        dag_sum(
            MP.coefficient(t) * dag_prod(
                w^MP.degree(t, v) for (v, w) in zip(vp_mp, vp_mk) if MP.degree(t, v) > 0
            ) for t in MP.terms(f)
        ) for f in F
    ]
    return System(G; variables = vars, parameters = params, variable_groups = var_groups)
end

function System(
        support::AbstractVector{<:AbstractMatrix{<:Integer}},
        coefficients::AbstractVector{<:AbstractVector};
        variables::AbstractVector{Variable}, parameters::AbstractVector{Variable} = Variable[]
    )
    exs = map((A, c) -> _sum_of_monomials(A, c, variables), support, coefficients)
    return System(exs, collect(Variable, variables), collect(Variable, parameters))
end
System(F::System) = F

function Homotopy(
        exprs::AbstractVector, variables::AbstractVector{Variable}, t::Variable;
        parameters::AbstractVector{Variable} = Variable[], defs::AbstractVector = Pair{Variable, Expression}[]
    )
    exs, ds = _coerce_exprs_defs(exprs, defs)
    return Homotopy(exs, collect(Variable, variables), t, collect(Variable, parameters), ds)
end
Homotopy(
    exprs::AbstractVector, variables::AbstractVector{Variable}, t::Variable,
    parameters::AbstractVector{Variable}; defs::AbstractVector = Pair{Variable, Expression}[]
) =
    Homotopy(exprs, variables, t; parameters, defs)

# Shared container accessors & equality/hash/show/evaluate/inline_defs for System & Homotopy
Base.size(F::_SymContainer) = (length(F.expressions), length(F.variables))
Base.size(F::_SymContainer, i::Integer) = size(F)[i]
Base.length(F::_SymContainer) = length(F.expressions)
Base.iterate(F::System, st...) = iterate(F.expressions, st...)
Base.eltype(::Type{System}) = Expression
Base.getindex(F::System, i) = F.expressions[i]
Base.firstindex(::System) = 1
Base.lastindex(F::System) = length(F)
nvariables(F::_SymContainer) = length(F.variables)
nparameters(F::_SymContainer) = length(F.parameters)
"""
    expressions(F)

Returns the expressions of the given system or homotopy `F`.
"""
expressions(F::_SymContainer) = F.expressions
variables(F::_SymContainer) = F.variables
parameters(F::_SymContainer) = F.parameters
"""
    definitions(F)

Returns the intermediate variables of the given system or homotopy `F` as pairs `variable => expression`.
See also [`inline_defs`](@ref).
"""
definitions(F::_SymContainer) = F.defs
variable_groups(F::System) = F.variable_groups
variable_groups(::Homotopy) = nothing

# Only equivalent rewrites preserve the normalization equation and its
# original homogeneous system. Keep mutable rows and coefficients separate.
function _copy_chart!(G::System, F::System)
    chart = F._chart[]
    if !isnothing(chart)
        G._chart[] = (; system = copy(chart.system), coefficients = copy(chart.coefficients))
    end
    return G
end

function Base.copy(F::System)
    groups = isnothing(F.variable_groups) ? nothing : copy.(F.variable_groups)
    G = System(copy(F.expressions), copy(F.variables), copy(F.parameters), groups, copy(F.defs))
    return _copy_chart!(G, F)
end
Base.:(==)(A::System, B::System) =
    A.expressions == B.expressions && A.variables == B.variables && A.parameters == B.parameters && A.defs == B.defs
Base.:(==)(H::Homotopy, G::Homotopy) =
    H.expressions == G.expressions && H.variables == G.variables && H.t == G.t && H.parameters == G.parameters && H.defs == G.defs
Base.hash(S::System, h::UInt) = hash(S.defs, hash(S.expressions, hash(S.variables, hash(S.parameters, h))))
Base.hash(H::Homotopy, h::UInt) = hash(H.defs, hash(H.expressions, hash(H.variables, hash(H.t, hash(H.parameters, h)))))

_count_noun(n, word) = string(n, " ", word, n == 1 ? "" : "s")
function Base.show(io::IO, F::_SymContainer)
    if get(io, :compact, false)
        print(io, "[", join(F.expressions, ", "), "]")
        return
    end
    if F isa Homotopy
        println(io, "Homotopy in ", F.t, " of length ", length(F.expressions))
        print(io, " ", _count_noun(length(F.variables), "variable"), ": ", join(F.variables, ", "))
    else
        println(io, "System of length $(length(F.expressions))")
        if F.variable_groups === nothing
            print(io, " ", _count_noun(length(F.variables), "variable"), ": ", join(F.variables, ", "))
        else
            print(
                io, _count_noun(length(F.variables), "variable"), " (", _count_noun(length(F.variable_groups), "group"), "): ",
                join(["[" * join(g, ", ") * "]" for g in F.variable_groups], ", ")
            )
        end
    end
    isempty(F.parameters) || print(io, "\n ", _count_noun(length(F.parameters), "parameter"), ": ", join(F.parameters, ", "))
    isempty(F.defs) || print(io, "\n $(length(F.defs)) shared defs: ", join([string(first(d)) for d in F.defs], ", "))
    print(io, "\n\n")
    for (v, rhs) in F.defs
        println(io, " let ", v, " = ", rhs)
    end
    for i in eachindex(F.expressions)
        print(io, " ", F.expressions[i])
        i < length(F.expressions) && print(io, "\n")
    end
    return
end

function _eval_sym_container(F::_SymContainer, x::AbstractVector, t_val, p::Union{Nothing, AbstractVector})
    memo = IdMap{Any}()
    F isa Homotopy && (memo[Int(F.t.expr_id)] = t_val)
    length(x) == length(F.variables) || throw(DimensionMismatch("Expected $(length(F.variables)) variables, got $(length(x))"))
    for (v, xv) in zip(F.variables, x)
        memo[Int(v.expr_id)] = xv
    end
    if !isempty(F.parameters)
        p === nothing && throw(ArgumentError("Expected $(length(F.parameters)) parameters, none supplied"))
        length(p) == length(F.parameters) || throw(DimensionMismatch("Expected $(length(F.parameters)) parameters, got $(length(p))"))
        for (pv, val) in zip(F.parameters, p)
            memo[Int(pv.expr_id)] = val
        end
    end
    for (lhs, rhs) in F.defs
        memo[Int(lhs.expr_id)] = _eval_dag!(memo, rhs.id)
    end
    out = [_eval_dag!(memo, e.id) for e in F.expressions]
    return isconcretetype(eltype(out)) ? out : _narrow_array(out)
end

evaluate(F::System, x::AbstractVector, p::Union{Nothing, AbstractVector} = nothing) =
    _eval_sym_container(F, x, nothing, p)
evaluate(H::Homotopy, x::AbstractVector, t_val, p::Union{Nothing, AbstractVector} = nothing) =
    _eval_sym_container(H, x, t_val, p)
(F::System)(x::AbstractVector, p::Nothing = nothing) = evaluate(F, x)
(F::System)(x::AbstractVector, p::AbstractVector) = evaluate(F, x, p)
(H::Homotopy)(x::AbstractVector, t_val, p::Nothing = nothing) = evaluate(H, x, t_val)
(H::Homotopy)(x::AbstractVector, t_val, p::AbstractVector) = evaluate(H, x, t_val, p)

"""
    inline_defs(F)

Returns the expressions of the given system or homotopy `F` after all intermediate variables have been
replaced by their definitions.
"""
function inline_defs(F::_SymContainer)
    isempty(F.defs) && return copy(F.expressions)
    memo = IdMap{Expression}()
    for (lhs, rhs) in F.defs
        memo[Int(lhs.expr_id)] = _subs_dag!(memo, rhs.id)
    end
    return Expression[_subs_dag!(memo, e.id) for e in F.expressions]
end

export support_coefficients
"""
    support_coefficients(F::System)

Return the support of the system and the corresponding coefficients. The support is a vector of matrices.
The columns of the `i`-th matrix are the exponent vectors of the `i`-th equation.
"""
function support_coefficients(F::System)
    rows = isempty(F.defs) ? F.expressions : inline_defs(F)
    data = [exponents_coefficients(f, F.variables) for f in rows]
    return first.(data), last.(data)
end

function solver_cache!(f::F, S::System, key::Symbol) where {F}
    lock(S._cache_lock)
    try
        val = get(S.solver_cache, key, nothing)
        val === nothing || return val
    finally
        unlock(S._cache_lock)
    end
    computed = f()
    lock(S._cache_lock)
    return try
        get!(S.solver_cache, key, computed)
    finally
        unlock(S._cache_lock)
    end
end

function _invalidate_caches!(F::System)
    F._jacobian[] = nothing; F._analysis[] = nothing
    lock(F._cache_lock) do;
        empty!(F.solver_cache)
    end
    return F
end

"""
    sub_system(F::System, indices)

Returns the system which consists of the equations of `F` with the given `indices`.
The variables and parameters are the same as those of `F`.
"""
function sub_system(S::System, eq_indices::AbstractVector{<:Integer})
    sub_exprs = Expression[S.expressions[i] for i in eq_indices]
    vg = S.variable_groups === nothing ? nothing : [copy(g) for g in S.variable_groups]
    isempty(S.defs) && return System(sub_exprs, copy(S.variables), copy(S.parameters), vg, Pair{Variable, Expression}[])
    def_by_id = _id_positions(Variable[first(d) for d in S.defs])
    needed = falses(length(S.defs))
    visited = Set{Int}()
    stack = Int32[e.id for e in sub_exprs]
    while !isempty(stack)
        id = pop!(stack)
        id in visited && continue
        push!(visited, id)
        nd = _node(id)
        if nd.kind === NK_VAR
            dk = get(def_by_id, Int(id), 0)
            if dk != 0 && !needed[dk]
                needed[dk] = true; push!(stack, S.defs[dk][2].id)
            end
        else
            _each_dag_child(cid -> push!(stack, cid), nd)
        end
    end
    return System(
        sub_exprs, copy(S.variables), copy(S.parameters), vg,
        Pair{Variable, Expression}[S.defs[k] for k in eachindex(S.defs) if needed[k]]
    )
end

function _mutable_equations(F::System)
    isnothing(F._chart[]) || throw(
        ArgumentError(
            "cannot add equations after the chart equation. Add them before choosing a chart."
        )
    )
    return F.expressions
end
Base.push!(F::System, f::Symbolic) = (push!(_mutable_equations(F), Expression(f)); _invalidate_caches!(F))
Base.append!(F::System, fs::AbstractVector{<:Symbolic}) = (append!(_mutable_equations(F), Expression.(fs)); _invalidate_caches!(F))
function Base.intersect(F::System, G::System)
    (isempty(F.defs) && isempty(G.defs)) || error("intersect on Systems with defs is not supported; inline_defs first")
    return System(
        [F.expressions; G.expressions], [F.variables; setdiff(G.variables, F.variables)],
        [F.parameters; setdiff(G.parameters, F.parameters)], F.variable_groups
    )
end
Base.intersect(F::System, G::AbstractVector{<:Symbolic}) =
    System(
    [F.expressions; Expression.(G)], [F.variables; setdiff(variables(G), F.variables)],
    F.parameters, F.variable_groups, F.defs
)
Base.intersect(F::AbstractVector{<:Symbolic}, G::System) = intersect(G, F)

function jacobian(F::System)
    return lock(F._cache_lock) do
        cached = F._jacobian[]
        cached === nothing || return cached::Matrix{Expression}
        F._jacobian[] = differentiate(isempty(F.defs) ? F.expressions : inline_defs(F), F.variables)
    end
end
jacobian(F::System, x::AbstractVector, p::Union{Nothing, AbstractVector} = nothing) =
    p === nothing ? evaluate(jacobian(F), F.variables => x) :
    evaluate(jacobian(F), F.variables => x, F.parameters => p)

"""
    optimize(F::System)
    optimize(H::Homotopy)

Optimize the evaluation cost of the given system `F` or homotopy `H`. This applies a multivariate Horner
scheme to the given expressions. See also [`horner`](@ref).
"""
function optimize(F::System)
    rows, defs, _ = _horner_rows(F.expressions, F.variables, F.defs)
    return _copy_chart!(System(rows, F.variables, F.parameters, F.variable_groups, defs), F)
end
function optimize(H::Homotopy)
    rows, defs, _ = _horner_rows(H.expressions, H.variables, H.defs)
    return Homotopy(rows, H.variables, H.t, H.parameters, defs)
end

# `F` itself if all its numbers are exact already.
"""
    exact_system(F::System)

Returns the system `F` where all floating point numbers are replaced by exact numbers of the same value.
"""
function exact_system(F::System)
    roots = Int32[e.id for e in F.expressions]
    append!(roots, (rhs.id for (_, rhs) in F.defs))
    all(id -> _has_exact_literals(_node(Int32(id))), _reachable_dag_ids(roots)) && return F
    memo = IdMap{Expression}()
    new_defs = Pair{Variable, Expression}[lhs => _exactify_dag!(memo, rhs.id) for (lhs, rhs) in F.defs]
    G = System(
        Expression[_exactify_dag!(memo, e.id) for e in F.expressions],
        F.variables, F.parameters, F.variable_groups, new_defs
    )
    return _copy_chart!(G, F)
end

# Exactify finite floating-point literals for program lowering while preserving raw `F`
# when any literal is non-finite (`NaN`/`Inf`) or under `WASM_BUILD`.
function _exact_system_for_program(F::System)::System
    @static if WASM_BUILD
        return F
    end
    roots = Int32[e.id for e in F.expressions]
    append!(roots, (rhs.id for (_, rhs) in F.defs))
    all_exact = true
    for id in _reachable_dag_ids(roots)
        nd = _node(Int32(id))
        if !_has_exact_literals(nd)
            all_exact = false
            _has_finite_literals(nd) || return F
        end
    end
    all_exact && return F
    memo = IdMap{Expression}()
    new_defs = Pair{Variable, Expression}[lhs => _exactify_dag!(memo, rhs.id) for (lhs, rhs) in F.defs]
    G = System(
        Expression[_exactify_dag!(memo, e.id) for e in F.expressions],
        F.variables, F.parameters, F.variable_groups, new_defs
    )
    return _copy_chart!(G, F)
end

is_polynomial(F::System) = analyze_system(F).is_polynomial
degrees(F::System) = analyze_system(F).total_degrees

_with_inlined_exprs(f, F::System) = isempty(F.defs) ? f(F.expressions) : with_arena(() -> f(inline_defs(F)))

"""
    multi_degrees(F::System)

Return the degrees with respect to the given variable groups. This is a matrix with one row for each
variable group and one column for each equation.
"""
multi_degrees(F::System) = _with_inlined_exprs(F) do inlined
    F.variable_groups === nothing ? reshape(degrees(inlined, F.variables), 1, length(F.expressions)) :
        reduce(vcat, [reshape(degrees(inlined, g), 1, length(F.expressions)) for g in F.variable_groups])
end
is_homogeneous(F::System) = _with_inlined_exprs(F) do inlined
    F.variable_groups === nothing ? all(e -> is_homogeneous(e, F.variables), inlined) :
        all(f -> all(g -> is_homogeneous(f, g), F.variable_groups), inlined)
end

########################################################################
## Bottom-Up `O(|DAG|)` Structural Analysis
########################################################################

"""
    SystemAnalysis

A data structure for the result of `ModelKit.analyze_system`. It has the following fields:

* `row_vars`: the entry `row_vars[i]` contains the indices of the variables in equation `i`.
* `col_rows`: the entry `col_rows[j]` contains the indices of the equations which depend on variable `j`.
* `is_polynomial`: is `true` if all equations are polynomials.
* `total_degrees`, `var_degrees`: upper bounds for the degree of each equation, in total and in each variable.
  A negative number indicates that no bound was found.
* `linear_in_parameters`: is `true` if the degree of all equations in the parameters is at most one.
* `dag_nodes`: the number of nodes of the expression graph.
"""
struct SystemAnalysis
    row_vars::Vector{Vector{Int}}
    col_rows::Vector{Vector{Int}}
    is_polynomial::Bool
    total_degrees::Vector{Int}
    var_degrees::Matrix{Int}
    linear_in_parameters::Bool
    dag_nodes::Int
end

function Base.show(io::IO, A::SystemAnalysis)
    return print(
        io, "SystemAnalysis of ", _count_noun(length(A.row_vars), "equation"),
        " in ", _count_noun(length(A.col_rows), "variable"),
        A.is_polynomial ? " (polynomial)" : " (nonpolynomial)"
    )
end
function Base.show(io::IO, ::MIME"text/plain", A::SystemAnalysis)
    show(io, A)
    A.is_polynomial && print(io, "\n• degrees: ", A.total_degrees)
    return print(
        io, "\n• linear in parameters: ", A.linear_in_parameters,
        "\n• expression graph nodes: ", A.dag_nodes
    )
end

const _DEG_CAP = Int(min(Int64(10)^12, Int64(typemax(Int)) ÷ 2))
@inline _deg_add(a::Int, b::Int) = (a < 0 || b < 0) ? -1 : max(a, b)
@inline function _deg_mul(a::Int, b::Int)
    (a < 0 || b < 0) && return -1
    s = a + b
    return (s < 0 || s > _DEG_CAP) ? _DEG_CAP : s
end
@inline function _deg_pow(a::Int, k::Int64)
    (k == 0 || a == 0) && return 0
    (a < 0 || k < 0) && return -1
    ki = Int(k)
    return a > div(_DEG_CAP, ki) ? _DEG_CAP : a * ki
end

function _matches_parameter_degrees(F::System, degrees::Vector{Int})
    memo = Dict{Int, Int}()
    for p in F.parameters
        memo[Int(p.expr_id)] = 1
    end
    function pdegree(id::Int32)::Int
        return get!(memo, Int(id)) do
            nd = _node(id)
            if nd.kind === NK_ADD
                d = lit_iszero(nd.num) ? nothing : 0
                for (tid, _) in nd.add_terms
                    t = pdegree(tid)
                    isnothing(d) || d == t || return -1
                    d = t
                end
                return something(d, 0)
            elseif nd.kind === NK_MUL
                d = 0
                for (bid, k) in nd.mul_factors
                    d = _deg_mul(d, _deg_pow(pdegree(bid), k))
                end
                return d
            elseif nd.kind === NK_UNARY
                return pdegree(nd.aux2) == 0 ? 0 : -1
            elseif nd.kind === NK_POW
                return (pdegree(nd.aux) == 0 && pdegree(nd.aux2) == 0) ? 0 : -1
            end
            return 0
        end
    end
    for (lhs, rhs) in F.defs
        memo[Int(lhs.expr_id)] = pdegree(rhs.id)
    end
    return all(i -> pdegree(F.expressions[i].id) == degrees[i], eachindex(degrees))
end

# Mutable, because every use of the recursive result would otherwise copy it to the heap.
mutable struct _NodeInfo
    const vars::BitSet
    const tdeg::Int
    const vdeg::Vector{Int}
    const pdeg::Int
end

function _analyze_node!(memo::IdMap{_NodeInfo}, id::Int32, n::Int)
    haskey(memo, id) && return memo[id]
    nd = _node(id)
    info = if nd.kind in (NK_NUM, NK_CONST, NK_VAR)
        _NodeInfo(BitSet(), 0, zeros(Int, n), 0)
    elseif nd.kind === NK_ADD
        bs, td, vd, pd = BitSet(), 0, zeros(Int, n), 0
        for (tid, _) in nd.add_terms
            sub = _analyze_node!(memo, tid, n)
            union!(bs, sub.vars); td = _deg_add(td, sub.tdeg); pd = _deg_add(pd, sub.pdeg)
            @inbounds for j in 1:n
                vd[j] = _deg_add(vd[j], sub.vdeg[j])
            end
        end
        _NodeInfo(bs, td, vd, pd)
    elseif nd.kind === NK_MUL
        bs, td, vd, pd = BitSet(), 0, zeros(Int, n), 0
        for (bid, bexp) in nd.mul_factors
            sub = _analyze_node!(memo, bid, n); union!(bs, sub.vars)
            if bexp > 0
                td = _deg_mul(td, _deg_pow(sub.tdeg, bexp)); pd = _deg_mul(pd, _deg_pow(sub.pdeg, bexp))
                @inbounds for j in 1:n
                    vd[j] = _deg_mul(vd[j], _deg_pow(sub.vdeg[j], bexp))
                end
            else
                td = sub.tdeg == 0 ? td : -1; pd = sub.pdeg == 0 ? pd : -1
                @inbounds for j in 1:n
                    vd[j] = sub.vdeg[j] == 0 ? vd[j] : -1
                end
            end
        end
        _NodeInfo(bs, td, vd, pd)
    elseif nd.kind === NK_UNARY
        sub = _analyze_node!(memo, nd.aux2, n)
        _NodeInfo(
            copy(sub.vars), (isempty(sub.vars) && sub.tdeg == 0) ? 0 : -1,
            [sub.vdeg[j] == 0 ? 0 : -1 for j in 1:n], sub.pdeg == 0 ? 0 : -1
        )
    else # NK_POW
        s1, s2 = _analyze_node!(memo, nd.aux, n), _analyze_node!(memo, nd.aux2, n)
        _NodeInfo(
            union(copy(s1.vars), s2.vars), (s1.tdeg == 0 && s2.tdeg == 0) ? 0 : -1,
            [(s1.vdeg[j] == 0 && s2.vdeg[j] == 0) ? 0 : -1 for j in 1:n],
            (s1.pdeg == 0 && s2.pdeg == 0) ? 0 : -1
        )
    end
    return memo[id] = info
end

"""
    analyze_system(F::System)

Analyze which variables occur in which equations of `F`, and compute bounds for the degrees.
Returns a `ModelKit.SystemAnalysis`. Note that products are not expanded. Therefore, the
actual degrees can be smaller if terms cancel.
"""
function analyze_system(F::System)
    return lock(F._cache_lock) do
        cached = F._analysis[]
        cached === nothing || return cached::SystemAnalysis
        m, n = size(F)
        memo = IdMap{_NodeInfo}()
        for (j, v) in enumerate(F.variables)
            vd = zeros(Int, n); vd[j] = 1
            memo[v.expr_id] = _NodeInfo(BitSet((j,)), 1, vd, 0)
        end
        for pv in F.parameters
            memo[pv.expr_id] = _NodeInfo(BitSet(), 0, zeros(Int, n), 1)
        end
        for (lhs, rhs) in F.defs
            memo[lhs.expr_id] = _analyze_node!(memo, rhs.id, n)
        end

        row_vars = [Int[] for _ in 1:m]
        col_rows = [Int[] for _ in 1:n]
        total_degrees = Vector{Int}(undef, m)
        var_degrees = Matrix{Int}(undef, m, n)
        is_poly = lin_p = true

        for (i, ex) in enumerate(F.expressions)
            inf = _analyze_node!(memo, ex.id, n)
            for j in inf.vars
                push!(row_vars[i], j); push!(col_rows[j], i)
            end
            sort!(row_vars[i])
            total_degrees[i] = inf.tdeg
            @inbounds for j in 1:n
                var_degrees[i, j] = inf.vdeg[j]
            end
            is_poly &= (inf.tdeg >= 0)
            lin_p &= (0 <= inf.pdeg <= 1)
        end
        F._analysis[] = SystemAnalysis(
            row_vars, col_rows, is_poly, total_degrees, var_degrees, lin_p,
            dag_node_count(vcat(F.expressions, Expression[last(d) for d in F.defs]))
        )
    end
end

#################################################################
## Non-Expanding Algebraic Tearing (`tear` -> `TornSystem`)
#################################################################

"""
    TornElimination

A data structure for a variable that was eliminated by `ModelKit.tear`. Here, `variable` is the
eliminated variable, `rhs` is the expression by which it is replaced, and `pivot` is the coefficient
of the variable in the equation with index `equation_index`.
"""
struct TornElimination
    equation_index::Int
    variable::Variable
    orig_var_index::Int
    pivot::Expression
    rhs::Expression
    constant_pivot::Bool
end

"""
    TornSystem

A data structure for the result of `ModelKit.tear`. The field `original` is the original system
and `system` is the reduced system. The indices of the remaining variables and equations are
`core_var_indices` and `core_eq_indices`. The field `eliminations` is a vector of
`ModelKit.TornElimination`s.
"""
struct TornSystem
    original::System
    system::System
    core_var_indices::Vector{Int}
    core_eq_indices::Vector{Int}
    eliminations::Vector{TornElimination}
end

function Base.show(io::IO, e::TornElimination)
    print(io, "Equation ", e.equation_index, " gives ", e.variable, " = ", e.rhs)
    return e.constant_pivot || print(io, " when ", e.pivot, " ≠ 0")
end
function Base.show(io::IO, T::TornSystem)
    m, n = size(T.original)
    r, s = size(T.system)
    return print(
        io, "TornSystem from ", m, "×", n, " to ", r, "×", s, " with ",
        _count_noun(length(T.eliminations), "elimination")
    )
end
function Base.show(io::IO, ::MIME"text/plain", T::TornSystem)
    show(io, T)
    for e in T.eliminations
        print(io, "\n• ", e)
    end
    return isempty(T.core_var_indices) || print(io, "\n• remaining variables: ", join(variables(T.system), ", "))
end

function _topo_sort_defs(defs::Vector{Pair{Variable, Expression}})
    length(defs) <= 1 && return defs
    idx_of = _id_positions(Variable[first(d) for d in defs])
    state = zeros(UInt8, length(defs))
    ordered = Pair{Variable, Expression}[]; sizehint!(ordered, length(defs))
    function visit(i::Int)
        state[i] == 2 && return
        state[i] == 1 && throw(ArgumentError("Cycle detected while topologically sorting `defs`"))
        state[i] = 1
        for u in variables(last(defs[i]))
            j = get(idx_of, Int(u.expr_id), 0); j > 0 && visit(j)
        end
        state[i] = 2
        return push!(ordered, defs[i])
    end
    for i in eachindex(defs)
        visit(i)
    end
    return ordered
end

"""
    tear(F::System; allow_rational = false, preserve_bezout = false)

Eliminate variables of `F` that appear linearly in one of the equations. Returns a `ModelKit.TornSystem`.
By default, a variable is only eliminated if its coefficient is a nonzero constant.
See also `ModelKit.reconstruct`.

### Options
* `allow_rational = false`: If `true`, it is also possible to divide by a coefficient which is not constant.
  In this case, the solutions for which this coefficient vanishes can be missed.
* `preserve_bezout = false`: If `true` and `F` is a polynomial system, only those variables are eliminated for
  which the Bézout number does not increase.
"""
function tear(F::System; allow_rational::Bool = false, preserve_bezout::Bool = false)
    if !allow_rational && !preserve_bezout
        return solver_cache!(F, :torn) do;
            _tear_impl(F, false, false)
        end::TornSystem
    end
    return _tear_impl(F, allow_rational, preserve_bezout)
end

function _bezout_bound(total_degrees::Vector{Int})
    bound = BigInt(1)
    for d in total_degrees
        bound *= max(d, 1)
    end
    return bound
end

function _tear_impl(F::System, allow_rational::Bool, preserve_bezout::Bool)
    m, n = size(F)
    active_eqs, active_vars = trues(m), trues(n)
    orig_var_idx = _id_positions(F.variables)
    new_defs = copy(F.defs)
    trans_deps = IdMap{BitSet}()
    elims = TornElimination[]
    eq_vars_cache = Vector{Variable}[variables(e) for e in F.expressions]

    while true
        cur_eq_idx, cur_var_idx = findall(active_eqs), findall(active_vars)
        (isempty(cur_eq_idx) || isempty(cur_var_idx)) && break
        sorted_defs = _topo_sort_defs(new_defs)

        empty!(trans_deps)
        for j in cur_var_idx
            trans_deps[F.variables[j].expr_id] = BitSet((j,))
        end
        for pv in F.parameters
            trans_deps[pv.expr_id] = BitSet()
        end
        for (lhs, rhs) in sorted_defs
            bs = BitSet()
            for u in variables(rhs)
                haskey(trans_deps, u.expr_id) && union!(bs, trans_deps[u.expr_id])
            end
            trans_deps[lhs.expr_id] = bs
        end

        ana = analyze_system(System(F.expressions[cur_eq_idx], F.variables[cur_var_idx], F.parameters, nothing, sorted_defs))
        cur_bezout = (preserve_bezout && ana.is_polynomial) ? _bezout_bound(ana.total_degrees) : BigInt(0)

        best_cand = nothing
        best_score = (typemax(Int), typemax(Int), typemax(Int), typemax(Int), typemax(Int), typemax(Int))

        for (loc_i, glob_i) in enumerate(cur_eq_idx)
            f_i, f_syms = F.expressions[glob_i], eq_vars_cache[glob_i]
            rhs_nvars = max(length(ana.row_vars[loc_i]) - 1, 0)
            eq_deg = max(ana.total_degrees[loc_i], 0)
            for (loc_j, glob_j) in enumerate(cur_var_idx)
                ana.var_degrees[loc_i, loc_j] == 1 || continue
                vj = F.variables[glob_j]
                explicit = hidden = false
                for u in f_syms
                    if u == vj
                        explicit = true
                    elseif u.expr_id != vj.expr_id && haskey(trans_deps, u.expr_id)
                        orig_j = get(orig_var_idx, Int(u.expr_id), 0)
                        if orig_j == 0 || !active_vars[orig_j]
                            (glob_j in trans_deps[u.expr_id]) && (hidden = true; break)
                        end
                    end
                end
                (explicit && !hidden) || continue

                c_ij = differentiate(f_i, vj)
                (iszero(c_ij) || !iszero(differentiate(c_ij, vj))) && continue
                is_const_piv = _node(c_ij.id).kind === NK_NUM && !iszero(c_ij)
                if !is_const_piv
                    allow_rational || continue
                    any(u -> u == vj || (haskey(trans_deps, u.expr_id) && glob_j in trans_deps[u.expr_id]), variables(c_ij)) && continue
                    dag_node_count(c_ij) <= 64 && iszero(expand(c_ij)) && continue
                end

                rhs = -(subs(f_i, vj => zero(Expression)) / c_ij)
                if preserve_bezout && ana.is_polynomial
                    is_const_piv || continue
                    rem_eqs = deleteat!(F.expressions[cur_eq_idx], loc_i)
                    rem_vars = deleteat!(F.variables[cur_var_idx], loc_j)
                    if !isempty(rem_eqs) && !isempty(rem_vars)
                        trial_ana = analyze_system(System(rem_eqs, rem_vars, F.parameters, nothing, _topo_sort_defs(push!(copy(new_defs), vj => rhs))))
                        (!trial_ana.is_polynomial || _bezout_bound(trial_ana.total_degrees) > cur_bezout) && continue
                    end
                end

                other_occ = deg_impact = 0
                for other_i in ana.col_rows[loc_j]
                    other_i == loc_i && continue
                    other_occ += 1
                    eq_deg > 1 && (vd = ana.var_degrees[other_i, loc_j]; deg_impact += (vd < 0 ? 10 : vd))
                end
                score = (is_const_piv ? 1 : 2, rhs_nvars, deg_impact, other_occ, dag_node_count(rhs), eq_deg)
                if score < best_score
                    best_score = score; best_cand = (glob_i, glob_j, vj, c_ij, rhs, is_const_piv)
                end
            end
        end

        best_cand === nothing && break
        glob_i, glob_j, vj, c_ij, rhs, is_const_piv = best_cand
        active_eqs[glob_i] = false; active_vars[glob_j] = false
        push!(new_defs, vj => rhs)
        push!(elims, TornElimination(glob_i, vj, glob_j, c_ij, rhs, is_const_piv))
    end

    core_eq_idx, core_var_idx = findall(active_eqs), findall(active_vars)
    return TornSystem(
        F, System(F.expressions[core_eq_idx], F.variables[core_var_idx], F.parameters, nothing, _topo_sort_defs(new_defs)),
        core_var_idx, core_eq_idx, elims
    )
end

"""
    reconstruct(T::TornSystem, x_core, p = nothing)

Given a solution `x_core` of the reduced system `T.system`, compute the values of the eliminated variables.
Returns a point in the variables of `T.original`. If the system has parameters, their values `p` are also needed.
"""
function reconstruct(T::TornSystem, x_core::AbstractVector, p::Union{Nothing, AbstractVector} = nothing)
    length(x_core) == length(T.core_var_indices) ||
        throw(DimensionMismatch("Expected $(length(T.core_var_indices)) core coordinates, got $(length(x_core))"))
    memo = IdMap{Any}()
    for (k, orig_j) in enumerate(T.core_var_indices)
        memo[T.original.variables[orig_j].expr_id] = x_core[k]
    end
    if !isempty(T.original.parameters)
        p === nothing && throw(ArgumentError("System requires parameters"))
        for (pv, val) in zip(T.original.parameters, p)
            memo[Int(pv.expr_id)] = val
        end
    end
    for (lhs, rhs) in T.system.defs
        memo[Int(lhs.expr_id)] = _eval_dag!(memo, rhs.id)
    end
    out = [memo[Int(v.expr_id)] for v in T.original.variables]
    return isconcretetype(eltype(out)) ? out : _narrow_array(out)
end

##########################################################################
## Matroid-Circuit-Localized Squaring for Overdetermined (`m > n`) Systems
##########################################################################

"""
    MatroidSquaring

A data structure for the result of `ModelKit.matroid_circuit_squaring`. The rows of the Jacobian with
indices `basis` are linearly independent. The indices of the other rows are `excess`, and `circuits[i]`
contains the basis elements on which row `i` depends. The rows of the matrix `A` are the linear combinations
of the equations.
"""
struct MatroidSquaring
    basis::Vector{Int}
    excess::Vector{Int}
    circuits::Dict{Int, Vector{Int}}
    A::Matrix{ComplexF64}
    preserved_row_vars::Vector{Vector{Int}}
end

function Base.show(io::IO, M::MatroidSquaring)
    return print(
        io, "MatroidSquaring from ", size(M.A, 2), " to ",
        _count_noun(size(M.A, 1), "equation"), " with ", _count_noun(length(M.circuits), "circuit")
    )
end
function Base.show(io::IO, ::MIME"text/plain", M::MatroidSquaring)
    show(io, M)
    return print(io, "\n• basis rows: ", M.basis, "\n• excess rows: ", M.excess)
end

@inline function _det_complex(seed::UInt64, idx::Int)
    z = seed + UInt64(idx) * 0x9e3779b97f4a7c15
    z = (z ⊻ (z >> 30)) * 0xbf58476d1ce4e5b9
    z = (z ⊻ (z >> 27)) * 0x94d049bb133111eb
    z = z ⊻ (z >> 31)
    return (0.6 + 0.8 * ((z >> 32) / 4294967296.0)) * cis(2π * ((z & 0xffffffff) / 4294967296.0))
end

function _row(A::Matrix{ComplexF64}, i::Int)
    row = Vector{ComplexF64}(undef, size(A, 2))
    for j in eachindex(row)
        row[j] = A[i, j]
    end
    return row
end

"""
    matroid_circuit_squaring(F::System; seed, tol = 1e-9)

Compute linear combinations of the equations of an overdetermined system `F` such that the number of equations
is the rank of the Jacobian at a random point. For this, we use the linear dependencies between the
rows of the Jacobian, such that each combination involves only few equations. Returns a `ModelKit.MatroidSquaring`.
Note that the new system can have more solutions than `F`.
"""
function matroid_circuit_squaring(F::System; seed::UInt64 = 0x5eedcafe12345678, tol::Float64 = 1.0e-9)
    m, n = size(F); np = nparameters(F)
    ana = analyze_system(F); FI = InterpretedSystem(F)
    x_rand = ComplexF64[_det_complex(seed, j) for j in 1:n]
    p_rand = ComplexF64[_det_complex(seed ⊻ 0xdeadbeefcafebabe, j) for j in 1:np]
    J = zeros(ComplexF64, m, n)
    evaluate_and_jacobian!(zeros(ComplexF64, m), J, FI, x_rand, np == 0 ? nothing : p_rand)

    row_norms = Float64[LinearAlgebra.norm(_row(J, i)) for i in 1:m]
    rn_tol = tol * maximum(row_norms; init = 0.0)
    J_eq = copy(J)
    for i in 1:m
        row_norms[i] > 0 || continue
        for j in 1:n
            J_eq[i, j] /= row_norms[i]
        end
    end

    order = sortperm(
        1:m; by = i -> (
            ana.total_degrees[i] < 0 ? typemax(Int) : ana.total_degrees[i],
            length(ana.row_vars[i]), i,
        )
    )
    basis = Int[]; Q_orth = Matrix{ComplexF64}(undef, n, 0)
    for i in order
        row_norms[i] <= rn_tol && continue
        v = _row(J_eq, i)
        for j in 1:n
            v[j] = conj(v[j])
        end
        if size(Q_orth, 2) > 0
            v .-= Q_orth * (Q_orth' * v); v .-= Q_orth * (Q_orth' * v)
        end
        nv = LinearAlgebra.norm(v)
        if nv > 100 * eps(Float64) * sqrt(n)
            push!(basis, i)
            Q_next = Matrix{ComplexF64}(undef, n, length(basis))
            copyto!(Q_next, Q_orth)
            for j in 1:n
                Q_next[j, end] = v[j] / nv
            end
            Q_orth = Q_next
            length(basis) == n && break
        end
    end

    r = length(basis)
    basis_pos = zeros(Int, m)
    for (k, b) in enumerate(basis)
        basis_pos[b] = k
    end
    excess = Int[]
    for j in 1:m
        basis_pos[j] == 0 && push!(excess, j)
    end
    A = zeros(ComplexF64, r, m)
    for (k, b) in enumerate(basis)
        A[k, b] = one(ComplexF64)
    end

    B_transposed = Matrix{ComplexF64}(undef, n, r)
    for (k, b) in enumerate(basis), j in 1:n
        B_transposed[j, k] = J_eq[b, j]
    end
    qr_BT = _mk_ls_factor(B_transposed)
    circuits = Dict{Int, Vector{Int}}()
    for (e_idx, j) in enumerate(excess)
        if row_norms[j] <= rn_tol || r == 0
            circuits[j] = Int[]; continue
        end
        c_vec = _mk_ls_solve(qr_BT, _row(J_eq, j))
        cmax = maximum(abs, c_vec; init = 0.0)
        circ = Int[]
        for k in 1:r
            abs(c_vec[k]) > tol * max(cmax, 1.0) && push!(circ, basis[k])
        end
        circuits[j] = circ
        scale_j = row_norms[j] > 0 ? row_norms[j] : 1.0
        for b_i in circ
            k = basis_pos[b_i]
            scale_bi = row_norms[b_i] > 0 ? row_norms[b_i] : 1.0
            A[k, j] = _det_complex(seed ⊻ 0x123456789abcdef0, e_idx * 131 + k) * (scale_bi / scale_j)
        end
    end

    preserved_vars = BitSet[BitSet(ana.row_vars[b]) for b in basis]
    for j in excess, b_i in circuits[j]
        union!(preserved_vars[basis_pos[b_i]], ana.row_vars[j])
    end
    return MatroidSquaring(basis, excess, circuits, A, Vector{Int}[collect(s) for s in preserved_vars])
end

##########################################################################
## DAG-Native Homogenization (`homogenize` / `dehomogenize`) & Deflation
##########################################################################

@inline function _hom_scale_expr(ex::Expression, hom_vars::Vector{Variable}, diffs::Vector{Int})
    facs = Expression[ex]
    for g in eachindex(hom_vars)
        diffs[g] > 0 && push!(facs, Expression(hom_vars[g])^diffs[g])
    end
    return length(facs) == 1 ? ex : dag_prod(facs)
end

function _homogenize_node!(
        memo::IdMap{Tuple{Expression, Vector{Int}}}, id::Int32,
        var_group::Dict{Int, Int}, hom_vars::Vector{Variable}, G::Int
    )::Tuple{Expression, Vector{Int}}
    haskey(memo, id) && return memo[id]
    nd = _node(id)
    res = if nd.kind in (NK_NUM, NK_CONST)
        (_expr_from_id(id), zeros(Int, G))
    elseif nd.kind === NK_VAR
        d = zeros(Int, G); g = get(var_group, Int(id), 0); g > 0 && (d[g] = 1)
        (_expr_from_id(id), d)
    elseif nd.kind === NK_MUL
        facs = Expression[Expression(nd.num)]; d = zeros(Int, G)
        for (bid, bexp) in nd.mul_factors
            bh, bd = _homogenize_node!(memo, bid, var_group, hom_vars, G)
            (bexp < 0 && any(>(0), bd)) && throw(PolynomialError("Cannot homogenize negative variable power $bexp"))
            push!(facs, bh^bexp)
            for g in 1:G
                d[g] += Int(bexp) * bd[g]
            end
        end
        (dag_prod(facs), d)
    elseif nd.kind === NK_ADD
        t_hom = Tuple{LitVal, Expression, Vector{Int}}[]; D = zeros(Int, G)
        for (tid, tc) in nd.add_terms
            th, td = _homogenize_node!(memo, tid, var_group, hom_vars, G)
            push!(t_hom, (tc, th, td))
            for g in 1:G
                td[g] > D[g] && (D[g] = td[g])
            end
        end
        terms = Expression[]
        lit_iszero(nd.num) || push!(terms, _hom_scale_expr(Expression(nd.num), hom_vars, D))
        for (tc, th, td) in t_hom
            push!(terms, Expression(tc) * _hom_scale_expr(th, hom_vars, D .- td))
        end
        (isempty(terms) ? zero(Expression) : dag_sum(terms), D)
    elseif nd.kind === NK_UNARY
        sh, sd = _homogenize_node!(memo, nd.aux2, var_group, hom_vars, G)
        any(>(0), sd) && throw(PolynomialError("Cannot homogenize non-polynomial unary expression"))
        (_apply_unary_expr(UnaryOp(nd.aux), sh), sd)
    else # NK_POW
        sh1, sd1 = _homogenize_node!(memo, nd.aux, var_group, hom_vars, G)
        sh2, sd2 = _homogenize_node!(memo, nd.aux2, var_group, hom_vars, G)
        (any(>(0), sd1) || any(>(0), sd2)) && throw(PolynomialError("Cannot homogenize non-integer power of variables"))
        (sh1^sh2, zeros(Int, G))
    end
    return memo[id] = res
end

"""
    homogenize(F::System; variable_groups, hom_vars)

Homogenize the equations of `F`. This adds a new variable, or one new variable for each variable group.
The names of the new variables can be given by `hom_vars`. See also [`dehomogenize`](@ref).
"""
function homogenize(
        F::System;
        variable_groups::Union{Nothing, AbstractVector{<:AbstractVector{Variable}}} = nothing,
        hom_vars::Union{Nothing, AbstractVector{Variable}} = nothing
    )
    groups = variable_groups !== nothing ? Vector{Variable}[collect(Variable, g) for g in variable_groups] :
        F.variable_groups !== nothing ? Vector{Variable}[copy(g) for g in F.variable_groups] :
        Vector{Variable}[copy(F.variables)]
    G = length(groups)
    all_existing = vcat(F.variables, F.parameters, Variable[first(d) for d in F.defs])
    hvars = if hom_vars !== nothing
        length(hom_vars) == G || throw(DimensionMismatch("Expected $G hom_vars, got $(length(hom_vars))"))
        collect(Variable, hom_vars)
    else
        Variable[unique_variable(G == 1 ? :x₀ : Symbol(:h_, g), all_existing, Variable[]) for g in 1:G]
    end
    var_group = Dict{Int, Int}()
    for (g, group) in enumerate(groups), v in group
        var_group[Int(v.expr_id)] = g
    end
    memo = IdMap{Tuple{Expression, Vector{Int}}}()
    new_defs = Pair{Variable, Expression}[]
    for (lhs, rhs) in F.defs
        rh, rd = _homogenize_node!(memo, rhs.id, var_group, hvars, G)
        hlhs = unique_variable(Symbol(name(lhs), "_h"))
        push!(new_defs, hlhs => rh); memo[lhs.expr_id] = (Expression(hlhs), rd)
    end
    new_eqs = Expression[first(_homogenize_node!(memo, ex.id, var_group, hvars, G)) for ex in F.expressions]
    new_groups = Vector{Variable}[vcat(groups[g], [hvars[g]]) for g in 1:G]
    new_vars = reduce(vcat, new_groups; init = Variable[])
    seen_v = _variable_ids(new_vars)
    unlisted = Variable[v for v in F.variables if !(v.expr_id in seen_v)]
    return isempty(unlisted) ? System(new_eqs, new_vars, F.parameters, new_groups, new_defs) :
        System(new_eqs, vcat(new_vars, unlisted), F.parameters, nothing, new_defs)
end

"""
    dehomogenize(F::System; hom_vars)

Dehomogenize the equations of `F` by setting the variables `hom_vars` to one. By default, this is the last
variable, or the last variable of each variable group. This is the inverse of [`homogenize`](@ref).
"""
function dehomogenize(F::System; hom_vars::Union{Nothing, Variable, AbstractVector{Variable}} = nothing)
    hvars = hom_vars isa Variable ? Variable[hom_vars] :
        hom_vars !== nothing ? collect(Variable, hom_vars) :
        F.variable_groups !== nothing ? Variable[last(g) for g in F.variable_groups] :
        isempty(F.variables) ? Variable[] : Variable[last(F.variables)]
    hset = _variable_ids(hvars)
    sub = Dict{Variable, Expression}(v => one(Expression) for v in hvars)
    new_defs = Pair{Variable, Expression}[lhs => subs(rhs, sub) for (lhs, rhs) in F.defs]
    new_eqs = Expression[subs(ex, sub) for ex in F.expressions]
    new_vars = Variable[v for v in F.variables if !(v.expr_id in hset)]
    new_groups = F.variable_groups === nothing ? nothing : begin
            gs = Vector{Variable}[Variable[v for v in g if !(v.expr_id in hset)] for g in F.variable_groups]
            all(!isempty, gs) ? gs : nothing
        end
    return System(new_eqs, new_vars, F.parameters, new_groups, new_defs)
end

function _dir_deriv_via_grad(ex::Expression, tang_map::Dict{Int32, Variable})
    vs = Variable[v for v in variables(ex) if haskey(tang_map, v.expr_id)]
    isempty(vs) && return zero(Expression)
    g = symbolic_gradient(ex, vs)
    terms = Expression[g[k] * Expression(tang_map[vs[k].expr_id]) for k in eachindex(vs) if !iszero(g[k])]
    return isempty(terms) ? zero(Expression) : dag_sum(terms)
end

"""
    deflate_system(F::System; patch = nothing, v_vars = nothing)

Construct the system ``F(x) = 0``, ``J(x) v = 0``, ``aᵀv = 1`` in the variables ``x`` and ``v``, where ``J`` is the
Jacobian of ``F``. The vector ``a`` can be given by `patch`, and the variables ``v`` by `v_vars`.
"""
function deflate_system(
        F::System; patch::Union{Nothing, AbstractVector} = nothing,
        v_vars::Union{Nothing, AbstractVector{Variable}} = nothing
    )
    n = nvariables(F)
    all_existing = vcat(F.variables, F.parameters, Variable[first(d) for d in F.defs])
    vs = if v_vars !== nothing
        length(v_vars) == n || throw(DimensionMismatch("Expected $n tangent variables, got $(length(v_vars))"))
        collect(Variable, v_vars)
    else
        Variable[unique_variable(Symbol("v_", name(F.variables[j])), all_existing, Variable[]) for j in 1:n]
    end
    ξ = if patch !== nothing
        length(patch) == n || throw(DimensionMismatch("Expected patch of length $n, got $(length(patch))"))
        Expression[Expression(c) for c in patch]
    else
        Expression[
            Expression(
                Complex{Rational{Int64}}(
                    (2 * ((7 * k + 3) % 11) - 9) // 10, (2 * ((5 * k + 2) % 9) - 7) // 10
                )
            ) for k in 1:n
        ]
    end
    tang_map = Dict{Int32, Variable}(F.variables[j].expr_id => vs[j] for j in 1:n)
    new_defs = Pair{Variable, Expression}[]; sizehint!(new_defs, 2 * length(F.defs))
    for (lhs, rhs) in F.defs
        push!(new_defs, lhs => rhs)
        d_rhs = _dir_deriv_via_grad(rhs, tang_map)
        if !iszero(d_rhs)
            d_lhs = unique_variable(Symbol("d_", name(lhs)))
            push!(new_defs, d_lhs => d_rhs); tang_map[lhs.expr_id] = d_lhs
        end
    end
    jv_eqs = Expression[_dir_deriv_via_grad(ex, tang_map) for ex in F.expressions]
    patch_eq = isempty(vs) ? -one(Expression) : (dag_sum(ξ[j] * Expression(vs[j]) for j in 1:n) - one(Expression))
    return System(vcat(F.expressions, jv_eqs, Expression[patch_eq]), vcat(F.variables, vs), F.parameters, nothing, new_defs)
end

##########################################################################
## Safe Cross-Process Serialization for `System`, `Homotopy`, `TornElimination`
##########################################################################

function _ser_sym_common(s, F::_SymContainer)
    Serialization.serialize_cycle(s, F) && return false
    Serialization.serialize_type(s, typeof(F), true)
    n_eqs = length(F.expressions)
    root_ids = vcat(Int32[e.id for e in F.expressions], Int32[last(d).id for d in F.defs])
    Serialization.serialize(s, n_eqs)
    Serialization.serialize(s, _pack_dag_roots(root_ids))
    Serialization.serialize(s, Symbol[name(v) for v in F.variables])
    Serialization.serialize(s, Symbol[name(p) for p in F.parameters])
    Serialization.serialize(s, Symbol[name(first(d)) for d in F.defs])
    return true
end

function _deser_sym_common(s)
    n_eqs = Serialization.deserialize(s)::Int
    ids = _unpack_dag_roots(Serialization.deserialize(s)::_SerializedDAG)
    vars = Variable[Variable(sym) for sym in Serialization.deserialize(s)::Vector{Symbol}]
    params = Variable[Variable(sym) for sym in Serialization.deserialize(s)::Vector{Symbol}]
    def_syms = Serialization.deserialize(s)::Vector{Symbol}
    exprs = Expression[_expr_from_id(ids[i]) for i in 1:n_eqs]
    defs = Pair{Variable, Expression}[Variable(def_syms[i]) => _expr_from_id(ids[n_eqs + i]) for i in eachindex(def_syms)]
    return exprs, vars, params, defs
end

function Serialization.serialize(s::Serialization.AbstractSerializer, F::System)
    _ser_sym_common(s, F) || return
    vg_syms = F.variable_groups === nothing ? nothing :
        Vector{Symbol}[Symbol[name(v) for v in g] for g in F.variable_groups]
    # Keep the original last field for systems without a projective chart.
    # An extra field would consume the next object when reading older streams.
    chart = F._chart[]
    return Serialization.serialize(s, isnothing(chart) ? vg_syms : (; vg_syms, chart))
end
function Serialization.deserialize(s::Serialization.AbstractSerializer, ::Type{System})
    exprs, vars, params, defs = _deser_sym_common(s)
    data = Serialization.deserialize(s)
    vg_syms = (data isa NamedTuple ? data.vg_syms : data)::Union{Nothing, Vector{Vector{Symbol}}}
    vgroups = vg_syms === nothing ? nothing : Vector{Variable}[Variable[Variable(sym) for sym in g] for g in vg_syms]
    F = System(exprs, vars, params, vgroups, defs)
    data isa NamedTuple && (F._chart[] = data.chart)
    Serialization.deserialize_cycle(s, F)
    return F
end

function Serialization.serialize(s::Serialization.AbstractSerializer, H::Homotopy)
    _ser_sym_common(s, H) || return
    return Serialization.serialize(s, name(H.t))
end
function Serialization.deserialize(s::Serialization.AbstractSerializer, ::Type{Homotopy})
    exprs, vars, params, defs = _deser_sym_common(s)
    H = Homotopy(exprs, vars, Variable(Serialization.deserialize(s)::Symbol), params, defs)
    Serialization.deserialize_cycle(s, H)
    return H
end

function Serialization.serialize(s::Serialization.AbstractSerializer, te::TornElimination)
    Serialization.serialize_type(s, TornElimination, true)
    Serialization.serialize(s, (te.equation_index, name(te.variable), te.orig_var_index, te.constant_pivot))
    return Serialization.serialize(s, _pack_dag_roots(Int32[te.pivot.id, te.rhs.id]))
end
function Serialization.deserialize(s::Serialization.AbstractSerializer, ::Type{TornElimination})
    eq_idx, var_sym, orig_idx, const_piv = Serialization.deserialize(s)::Tuple{Int, Symbol, Int, Bool}
    ids = _unpack_dag_roots(Serialization.deserialize(s)::_SerializedDAG)
    return TornElimination(eq_idx, Variable(var_sym), orig_idx, _expr_from_id(ids[1]), _expr_from_id(ids[2]), const_piv)
end

function _ser_torn_payload(s, C)
    v = vec(C); n = length(v)
    Serialization.serialize(s, Int[te.equation_index for te in v])
    Serialization.serialize(s, Symbol[name(te.variable) for te in v])
    Serialization.serialize(s, Int[te.orig_var_index for te in v])
    Serialization.serialize(s, Bool[te.constant_pivot for te in v])
    rids = Vector{Int32}(undef, 2 * n)
    @inbounds for i in 1:n
        rids[2i - 1] = v[i].pivot.id; rids[2i] = v[i].rhs.id
    end
    return Serialization.serialize(s, _pack_dag_roots(rids))
end
function _deser_torn_payload(s)
    eq_idxs = Serialization.deserialize(s)::Vector{Int}
    var_syms = Serialization.deserialize(s)::Vector{Symbol}
    orig_idxs = Serialization.deserialize(s)::Vector{Int}
    const_pivs = Serialization.deserialize(s)::Vector{Bool}
    ids = _unpack_dag_roots(Serialization.deserialize(s)::_SerializedDAG)
    return TornElimination[
        TornElimination(
            eq_idxs[i], Variable(var_syms[i]), orig_idxs[i],
            _expr_from_id(ids[2i - 1]), _expr_from_id(ids[2i]), const_pivs[i]
        ) for i in eachindex(eq_idxs)
    ]
end

for CT in (:(Array{TornElimination, N} where {N}), :(Memory{TornElimination}))
    @eval Serialization.serialize(s::Serialization.AbstractSerializer, A::$CT) =
        _ser_container(s, A, typeof(A), _ser_torn_payload)
end
Serialization.deserialize(s::Serialization.AbstractSerializer, ::Type{Array{TornElimination, N}}) where {N} =
    _deser_container(s, Array{TornElimination, N}, _deser_torn_payload)
Serialization.deserialize(s::Serialization.AbstractSerializer, ::Type{Memory{TornElimination}}) =
    _deser_container(s, Memory{TornElimination}, _deser_torn_payload)
