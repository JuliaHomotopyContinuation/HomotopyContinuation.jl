# Pure-Julia DAG-native IR lowering + static masked Welsh-Powell forward/reverse/bicolored AD.

struct IRStatementRef
    i::Int
end

const IRStatementArg = Union{Nothing, Number, Symbol, IRStatementRef}

struct IRStatement
    op::OpType
    target::IRStatementRef
    args::NTuple{4, IRStatementArg}
    Base.@nospecializeinfer IRStatement(
        op::OpType, target::IRStatementRef,
        @nospecialize(args::NTuple{4, IRStatementArg})
    ) =
        new(op, target, args)
end

struct _IRVNKey
    op::OpType
    a1::IRStatementArg
    a2::IRStatementArg
    a3::IRStatementArg
    a4::IRStatementArg
    Base.@nospecializeinfer _IRVNKey(
        op::OpType, @nospecialize(a1::IRStatementArg),
        @nospecialize(a2::IRStatementArg), @nospecialize(a3::IRStatementArg),
        @nospecialize(a4::IRStatementArg)
    ) = new(op, a1, a2, a3, a4)
end
Base.hash(k::_IRVNKey, h::UInt) =
    hash(k.a4, hash(k.a3, hash(k.a2, hash(k.a1, hash(k.op, h)))))
Base.isequal(x::_IRVNKey, y::_IRVNKey) =
    x.op === y.op && isequal(x.a1, y.a1) && isequal(x.a2, y.a2) &&
    isequal(x.a3, y.a3) && isequal(x.a4, y.a4)

const _IRVN = Dict{_IRVNKey, IRStatementRef}

struct IntermediateRepresentation
    statements::Vector{IRStatement}
    assignments::Vector{Tuple{Int, IRStatementArg}}
    output_dim::Int
    vn::Union{Nothing, _IRVN}
end
IntermediateRepresentation() =
    IntermediateRepresentation(IRStatement[], Tuple{Int, IRStatementArg}[], 0, nothing)
IntermediateRepresentation(output_dim::Integer) =
    IntermediateRepresentation(IRStatement[], Tuple{Int, IRStatementArg}[], Int(output_dim), _IRVN())

Base.show(io::IO, i::IRStatementRef) = print(io, "ι_", i.i)

for (n, sig, tup) in (
        (1, (:(a::IRStatementArg),), :(a, nothing, nothing, nothing)),
        (2, (:(a::IRStatementArg), :(b::IRStatementArg)), :(a, b, nothing, nothing)),
        (3, (:(a::IRStatementArg), :(b::IRStatementArg), :(c::IRStatementArg)), :(a, b, c, nothing)),
        (4, (:(a::IRStatementArg), :(b::IRStatementArg), :(c::IRStatementArg), :(d::IRStatementArg)), :(a, b, c, d)),
    )
    nsig = [:(@nospecialize($s)) for s in sig]
    @eval Base.@nospecializeinfer function IRStatement(op::OpType, target::IRStatementRef, $(nsig...))
        arity(op) == $n || error("IRStatement has arity $(arity(op)) but called with $($n) arg(s)")
        IRStatement(op, target, $tup)
    end
end
Base.getindex(I::IRStatement, i) = I.args[i]
Base.length(v::IntermediateRepresentation) = length(v.statements)
Base.iterate(I::IntermediateRepresentation, st...) = iterate(I.statements, st...)

function Base.show(io::IO, ir::IntermediateRepresentation)
    for stmt in ir
        println(io, "$(stmt.target) <- $(Expr(:call, Symbol(stmt.op), filter(!isnothing, stmt.args)...))")
    end
    return
end

function Base.push!(ir::IntermediateRepresentation, x::IRStatement)
    push!(ir.statements, x)
    return IRStatementRef(length(ir))
end

@inline _ir_arg_rank(::Nothing) = 0
@inline _ir_arg_rank(::Number) = 1
@inline _ir_arg_rank(::Symbol) = 2
@inline _ir_arg_rank(::IRStatementRef) = 3

Base.@nospecializeinfer @noinline function _ir_arg_lt(@nospecialize(a::IRStatementArg), @nospecialize(b::IRStatementArg))
    ra, rb = _ir_arg_rank(a), _ir_arg_rank(b)
    ra != rb && return ra < rb
    a isa IRStatementRef && return a.i < (b::IRStatementRef).i
    a isa Symbol && return a < (b::Symbol)
    (a isa Real && b isa Real) && return a < b
    hash(a) < hash(b)
end
Base.@nospecializeinfer @inline _ord2(@nospecialize(a), @nospecialize(b)) = _ir_arg_lt(b, a) ? (b, a) : (a, b)

Base.@nospecializeinfer add_op!(ir::IntermediateRepresentation, op::OpType, @nospecialize(a1::IRStatementArg)) =
    add_op!(ir, op, a1, nothing, nothing, nothing)
Base.@nospecializeinfer add_op!(
    ir::IntermediateRepresentation, op::OpType, @nospecialize(a1::IRStatementArg),
    @nospecialize(a2::IRStatementArg)
) =
    add_op!(ir, op, a1, a2, nothing, nothing)
Base.@nospecializeinfer add_op!(
    ir::IntermediateRepresentation, op::OpType, @nospecialize(a1::IRStatementArg),
    @nospecialize(a2::IRStatementArg), @nospecialize(a3::IRStatementArg)
) =
    add_op!(ir, op, a1, a2, a3, nothing)

Base.@nospecializeinfer @noinline function add_op!(
        ir::IntermediateRepresentation, op::OpType,
        @nospecialize(a1::IRStatementArg), @nospecialize(a2::IRStatementArg),
        @nospecialize(a3::IRStatementArg), @nospecialize(a4::IRStatementArg)
    )
    vn = ir.vn
    if vn !== nothing && op !== OP_IDENTITY
        k1, k2, k3, k4 = a1, a2, a3, a4
        if op === OP_ADD || op === OP_MUL || op === OP_MULADD || op === OP_MULSUB || op === OP_SUBMUL
            k1, k2 = _ord2(k1, k2)
        elseif op === OP_ADD3 || op === OP_MUL3
            k1, k2 = _ord2(k1, k2); k2, k3 = _ord2(k2, k3); k1, k2 = _ord2(k1, k2)
        elseif op === OP_ADD4 || op === OP_MUL4
            k1, k2 = _ord2(k1, k2); k3, k4 = _ord2(k3, k4)
            k1, k3 = _ord2(k1, k3); k2, k4 = _ord2(k2, k4); k2, k3 = _ord2(k2, k3)
        elseif op === OP_MULMULADD || op === OP_MULMULSUB
            k1, k2 = _ord2(k1, k2); k3, k4 = _ord2(k3, k4)
            if op === OP_MULMULADD && (_ir_arg_lt(k3, k1) || (k3 == k1 && _ir_arg_lt(k4, k2)))
                k1, k2, k3, k4 = k3, k4, k1, k2
            end
        end
        key = _IRVNKey(op, k1, k2, k3, k4)
        existing = get(vn, key, nothing)
        existing !== nothing && return existing
        ref = IRStatementRef(length(ir) + 1)
        push!(ir.statements, IRStatement(op, ref, (a1, a2, a3, a4)))
        vn[key] = ref
        return ref
    end
    ref = IRStatementRef(length(ir) + 1)
    push!(ir.statements, IRStatement(op, ref, (a1, a2, a3, a4)))
    ref
end

# Exact literal predicates for IR simplification
@inline _ir_is_zero(x::Number) = iszero(x)
@inline _ir_is_zero(_) = false
@inline _ir_is_one(x::Number) = isone(x)
@inline _ir_is_one(_) = false
@inline _ir_is_minus_one(x::Real) = x == -1
@inline _ir_is_minus_one(x::Complex) = iszero(imag(x)) && real(x) == -1
@inline _ir_is_minus_one(_) = false

Base.@nospecializeinfer function add!(ir::IntermediateRepresentation, @nospecialize(a), @nospecialize(b))
    if a === nothing || _ir_is_zero(a)
        (b === nothing || _ir_is_zero(b)) ? nothing : b
    elseif b === nothing || _ir_is_zero(b)
        a
    else
        add_op!(ir, OP_ADD, a, b)
    end
end
Base.@nospecializeinfer neg!(ir::IntermediateRepresentation, @nospecialize(a)) =
    (a === nothing || _ir_is_zero(a)) ? nothing :
    a isa LitNum ? lit_neg(a) : add_op!(ir, OP_NEG, a)
Base.@nospecializeinfer function sub!(ir::IntermediateRepresentation, @nospecialize(a), @nospecialize(b))
    (a === nothing || _ir_is_zero(a)) ? neg!(ir, b) :
        (b === nothing || _ir_is_zero(b)) ? a : add_op!(ir, OP_SUB, a, b)
end

Base.@nospecializeinfer function mul!(ir::IntermediateRepresentation, @nospecialize(a), @nospecialize(b))
    (a === nothing || b === nothing || _ir_is_zero(a) || _ir_is_zero(b)) && return nothing
    _ir_is_one(a) && return b
    _ir_is_one(b) && return a
    _ir_is_minus_one(a) && return neg!(ir, b)
    _ir_is_minus_one(b) && return neg!(ir, a)
    (a isa Integer && a == 2) && return add_op!(ir, OP_ADD, b, b)
    (b isa Integer && b == 2) && return add_op!(ir, OP_ADD, a, a)
    add_op!(ir, OP_MUL, a, b)
end

Base.@nospecializeinfer function muladd!(ir::IntermediateRepresentation, @nospecialize(a), @nospecialize(b), @nospecialize(c))
    (a === nothing || b === nothing || _ir_is_zero(a) || _ir_is_zero(b)) && return c
    (c === nothing || _ir_is_zero(c)) && return mul!(ir, a, b)
    _ir_is_one(a) && return add!(ir, b, c)
    _ir_is_one(b) && return add!(ir, a, c)
    _ir_is_minus_one(a) && return sub!(ir, c, b)
    _ir_is_minus_one(b) && return sub!(ir, c, a)
    add_op!(ir, OP_MULADD, a, b, c)
end
Base.@nospecializeinfer function mulsub!(ir::IntermediateRepresentation, @nospecialize(a), @nospecialize(b), @nospecialize(c))
    (a === nothing || b === nothing || _ir_is_zero(a) || _ir_is_zero(b)) && return neg!(ir, c)
    (c === nothing || _ir_is_zero(c)) && return mul!(ir, a, b)
    _ir_is_one(a) && return sub!(ir, b, c)
    _ir_is_one(b) && return sub!(ir, a, c)
    add_op!(ir, OP_MULSUB, a, b, c)
end
Base.@nospecializeinfer function submul!(ir::IntermediateRepresentation, @nospecialize(a), @nospecialize(b), @nospecialize(c))
    (a === nothing || b === nothing || _ir_is_zero(a) || _ir_is_zero(b)) && return c
    (c === nothing || _ir_is_zero(c)) && return neg!(ir, mul!(ir, a, b))
    _ir_is_one(a) && return sub!(ir, c, b)
    _ir_is_one(b) && return sub!(ir, c, a)
    _ir_is_minus_one(a) && return add!(ir, c, b)
    _ir_is_minus_one(b) && return add!(ir, c, a)
    add_op!(ir, OP_SUBMUL, a, b, c)
end

mulmuladd!(
    ir::IntermediateRepresentation, @nospecialize(a), @nospecialize(b),
    @nospecialize(c), @nospecialize(d)
) = add_op!(ir, OP_MULMULADD, a, b, c, d)
div!(ir::IntermediateRepresentation, @nospecialize(a), @nospecialize(b)) =
    (a === nothing || _ir_is_zero(a)) ? nothing :
    _ir_is_one(b) ? a : _ir_is_minus_one(b) ? neg!(ir, a) : add_op!(ir, OP_DIV, a, b)
sqr!(ir::IntermediateRepresentation, @nospecialize(a)) =
    (a === nothing || _ir_is_zero(a)) ? nothing : add_op!(ir, OP_SQR, a)

function pow!(ir::IntermediateRepresentation, @nospecialize(a), @nospecialize(b))
    _ir_is_zero(b) && return Int64(1)
    _ir_is_one(b) && return a
    if b isa Integer
        k = Int64(b)
        k == 2 && return sqr!(ir, a)
        k == 3 && return add_op!(ir, OP_CB, a)
        k == -1 && return add_op!(ir, OP_INV, a)
        k == -2 && return add_op!(ir, OP_INVSQR, a)
        typemin(Int32) < k <= typemax(Int32) && return add_op!(ir, OP_POW_INT, a, Int32(k))
        ae = abs(k)
        cur = k < 0 ? add_op!(ir, OP_INV, a) : a
        res = nothing
        while ae > 0
            isodd(ae) && (res = res === nothing ? cur : mul!(ir, res, cur))
            ae >>= 1
            ae > 0 && (cur = sqr!(ir, cur))
        end
        return res
    elseif (b isa Rational && b == 1 // 2) || (b isa Float64 && b == 0.5)
        return add_op!(ir, OP_SQRT, a)
    elseif b isa Number || b isa IRStatementRef || b isa Symbol
        return add_op!(ir, OP_POW, a, b)
    else
        error("Cannot handle exponent: $b")
    end
end

function _reduce_nary!(
        ir::IntermediateRepresentation, parts::Vector{IRStatementArg},
        op2::OpType, op3::OpType, op4::OpType
    )
    while length(parts) > 1
        if length(parts) >= 4
            a = pop!(parts); b = pop!(parts); c = pop!(parts); d = pop!(parts)
            push!(parts, add_op!(ir, op4, a, b, c, d))
        elseif length(parts) == 3
            a = pop!(parts); b = pop!(parts); c = pop!(parts)
            push!(parts, add_op!(ir, op3, a, b, c))
        else
            a = pop!(parts); b = pop!(parts)
            push!(parts, op2 === OP_MUL ? mul!(ir, a, b) : add_op!(ir, op2, a, b))
        end
    end
    return parts[1]
end

prod_parts!(ir::IntermediateRepresentation, exs::Vector{IRStatementArg}) =
    isempty(exs) ? nothing : _reduce_nary!(ir, reverse(exs), OP_MUL, OP_MUL3, OP_MUL4)

function sum_products!(ir::IntermediateRepresentation, tuples::Vector{Tuple{IRStatementArg, IRStatementArg}})
    isempty(tuples) && return nothing
    singles = IRStatementArg[]
    pairs = Tuple{IRStatementArg, IRStatementArg}[]
    for (a, b) in tuples
        b === nothing ? push!(singles, a) : push!(pairs, (a, b))
    end
    n = length(pairs)
    for k in 1:2:(n - 1)
        push!(singles, mulmuladd!(ir, pairs[k][1], pairs[k][2], pairs[k + 1][1], pairs[k + 1][2]))
    end
    if isodd(n)
        isempty(singles) && return mul!(ir, pairs[n][1], pairs[n][2])
        push!(singles, muladd!(ir, pairs[n][1], pairs[n][2], pop!(singles)))
    end
    return _reduce_nary!(ir, singles, OP_ADD, OP_ADD3, OP_ADD4)
end

const _UOP_TO_OP = (
    OP_SIN, OP_COS, OP_TAN, OP_ASIN, OP_ACOS, OP_SINH, OP_COSH, OP_TANH,
    OP_EXP, OP_LOG, OP_SQRT, OP_ATAN, OP_ASINH, OP_ACOSH, OP_ATANH,
    OP_CBRT, OP_LOG1P, OP_EXPM1,
)

# Count parent references to each reachable DAG node (including through `defs`) so single-use
# `NK_MUL` children inside `NK_ADD` fuse into `OP_MULADD` / `OP_MULMULADD`.
function _count_dag_uses(exprs::Vector{Expression}, def_map::Dict{Int32, Expression})
    uses = Dict{Int32, Int}()
    visited = Set{Int32}()
    stack = Int32[]
    @inline function _touch!(cid::Int32)
        uses[cid] = get(uses, cid, 0) + 1
        return if !(cid in visited)
            push!(visited, cid); push!(stack, cid)
        end
    end
    for ex in exprs
        iszero(ex) || _touch!(ex.id)
    end
    while !isempty(stack)
        id = pop!(stack)
        if haskey(def_map, id)
            _touch!(def_map[id].id)
            continue
        end
        nd = _node(id)
        if nd.kind === NK_ADD
            for (tid, _) in nd.add_terms
                _touch!(tid)
            end
        elseif nd.kind === NK_MUL
            for (bid, _) in nd.mul_factors
                _touch!(bid)
            end
        elseif nd.kind === NK_POW
            _touch!(nd.aux); _touch!(nd.aux2)
        elseif nd.kind === NK_UNARY
            _touch!(nd.aux2)
        end
    end
    return uses
end

# Candidate order for flat monomials. Leave powers, reciprocals and composite
# operands alone. The most frequently used factors form the prefix. A single-use
# product in a sum can still fuse its last multiplication into the addition.
struct _ProductOrder
    counts::Dict{Int32, Int}
    reorder::Bool
end

function _can_reorder_product(nd::Node, counts)
    nd.kind === NK_MUL || return false
    facs = nd.mul_factors
    length(facs) >= 3 || return false
    return all(f -> last(f) == 1 && _node(first(f)).kind === NK_VAR, facs) &&
        !issorted(facs; by = f -> -counts[first(f)])
end

function _lower_mul_factors!(
        ir::IntermediateRepresentation, nd::Node, memo::Dict{Int32, IRStatementArg},
        def_map::Dict{Int32, Expression}, uses::_ProductOrder,
    )
    nums, denoms = IRStatementArg[], IRStatementArg[]
    sign, c = 1, nd.num
    if c isa Real && c < 0
        sign = -1; c = lit_neg(c)
    end
    lit_isone(c) || push!(nums, c)
    facs = nd.mul_factors
    if uses.reorder && _can_reorder_product(nd, uses.counts)
        facs = sort!(collect(facs); by = f -> -uses.counts[first(f)])
    end
    for (bid, bexp) in facs
        bref = _lower_dag_node!(ir, bid, memo, def_map, uses)
        bexp > 0 ? push!(nums, pow!(ir, bref, bexp)) : push!(denoms, pow!(ir, bref, -bexp))
    end
    return sign, nums, denoms
end

function _lower_dag_node!(
        ir::IntermediateRepresentation, id::Int32, memo::Dict{Int32, IRStatementArg},
        def_map::Dict{Int32, Expression}, uses::_ProductOrder,
    )::IRStatementArg
    haskey(memo, id) && return memo[id]
    if haskey(def_map, id)
        return (memo[id] = _lower_dag_node!(ir, def_map[id].id, memo, def_map, uses))
    end
    nd = _node(id)
    val::IRStatementArg = if nd.kind === NK_NUM
        nd.num
    elseif nd.kind === NK_CONST
        _math_const_val(nd.sym)
    elseif nd.kind === NK_VAR
        nd.sym
    elseif nd.kind === NK_UNARY
        add_op!(ir, _UOP_TO_OP[Int(nd.aux)], _lower_dag_node!(ir, nd.aux2, memo, def_map, uses))
    elseif nd.kind === NK_POW
        pow!(
            ir, _lower_dag_node!(ir, nd.aux, memo, def_map, uses),
            _lower_dag_node!(ir, nd.aux2, memo, def_map, uses)
        )
    elseif nd.kind === NK_MUL
        sign, nums, denoms = _lower_mul_factors!(ir, nd, memo, def_map, uses)
        np, dp = prod_parts!(ir, nums), prod_parts!(ir, denoms)
        ref = (np === nothing && dp === nothing) ? Int64(1) :
            np === nothing ? add_op!(ir, OP_INV, dp) :
            dp === nothing ? np : div!(ir, np, dp)
        sign == -1 ? neg!(ir, ref) : ref
    else # NK_ADD
        pos = Tuple{IRStatementArg, IRStatementArg}[]
        neg = Tuple{IRStatementArg, IRStatementArg}[]
        for (tid, tc) in nd.add_terms
            is_neg = (tc isa Real && tc < 0)
            mag_c = is_neg ? lit_neg(tc) : tc
            tlist = is_neg ? neg : pos
            if lit_isone(mag_c)
                tnd = _node(tid)
                if tnd.kind === NK_MUL && !haskey(memo, tid) && get(uses.counts, tid, 0) <= 1 &&
                        all(e > 0 for (_, e) in tnd.mul_factors)
                    sign_m, nums_m, _ = _lower_mul_factors!(ir, tnd, memo, def_map, uses)
                    dest = sign_m == -1 ? (is_neg ? pos : neg) : tlist
                    if isempty(nums_m)
                        push!(dest, (Int64(1), nothing))
                    elseif length(nums_m) == 1
                        push!(dest, (nums_m[1], nothing))
                    elseif length(nums_m) == 2
                        push!(dest, (nums_m[1], nums_m[2]))
                    else
                        push!(dest, (nums_m[end], prod_parts!(ir, nums_m[1:(end - 1)])))
                    end
                else
                    push!(tlist, (_lower_dag_node!(ir, tid, memo, def_map, uses), nothing))
                end
            else
                push!(tlist, (mag_c, _lower_dag_node!(ir, tid, memo, def_map, uses)))
            end
        end
        trailing_c = nothing
        if !lit_iszero(nd.num)
            if length(pos) == 1 && length(neg) == 1
                trailing_c = nd.num
            elseif nd.num isa Real && nd.num < 0
                isempty(neg) ? push!(neg, (lit_neg(nd.num), nothing)) : push!(pos, (nd.num, nothing))
            else
                push!(pos, (nd.num, nothing))
            end
        end
        acc = if length(pos) == 1 && length(neg) == 1
            (a, b), (c, d) = pos[1], neg[1]
            (b !== nothing && d !== nothing) ? add_op!(ir, OP_MULMULSUB, a, b, c, d) :
                b !== nothing ? mulsub!(ir, a, b, c) :
                d !== nothing ? submul!(ir, c, d, a) : sub!(ir, a, c)
        elseif length(neg) == 1 && !isempty(pos)
            a = sum_products!(ir, pos); (c, d) = neg[1]
            d !== nothing ? submul!(ir, c, d, a) : sub!(ir, a, c)
        elseif length(pos) == 1 && !isempty(neg)
            c = sum_products!(ir, neg); (a, b) = pos[1]
            b !== nothing ? mulsub!(ir, a, b, c) : sub!(ir, a, c)
        else
            sub!(ir, sum_products!(ir, pos), sum_products!(ir, neg))
        end
        if trailing_c !== nothing
            (trailing_c isa Real && trailing_c < 0) ? sub!(ir, acc, lit_neg(trailing_c)) : add!(ir, acc, trailing_c)
        else
            acc
        end
    end
    return memo[id] = val
end

@inline function _assign_ir_output!(
        ir::IntermediateRepresentation,
        slot::Int, @nospecialize(val::IRStatementArg)
    )
    push!(ir.assignments, (slot, val))
    return nothing
end

intermediate_representation(ex::Symbolic; kwargs...) =
    intermediate_representation(Expression[Expression(ex)]; kwargs...)

function intermediate_representation(
        exprs::AbstractVector{<:Symbolic};
        output_dim::Integer = length(exprs),
        defs::AbstractVector{Pair{Variable, Expression}} = Pair{Variable, Expression}[],
        subexpressions::Dict{Expression, Expression} = Dict{Expression, Expression}(),
        perform_cse::Bool = true,
        optimize_products::Bool = false,
    )
    exs = exprs isa Vector{Expression} ? exprs : Expression[Expression(e) for e in exprs]
    def_map = Dict{Int32, Expression}()
    for (lhs, rhs) in defs
        def_map[lhs.expr_id] = rhs
    end
    for (k, v) in subexpressions
        def_map[k.id] = v
    end
    counts = _count_dag_uses(exs, def_map)
    ir = _lower_ir(exs, defs, def_map, output_dim, _ProductOrder(counts, false))
    if optimize_products && length(ir) >= 16 &&
            any(id -> _can_reorder_product(_node(id), counts), keys(counts))
        ordered = _lower_ir(exs, defs, def_map, output_dim, _ProductOrder(counts, true))
        length(ordered) < length(ir) && return ordered
    end
    return ir
end

function _lower_ir(exs, defs, def_map, output_dim, uses)
    ir = IntermediateRepresentation(output_dim)
    memo = Dict{Int32, IRStatementArg}()
    for (lhs, rhs) in defs
        get(uses.counts, lhs.expr_id, 0) > 0 || continue
        memo[lhs.expr_id] = _lower_dag_node!(ir, rhs.id, memo, def_map, uses)
    end
    for (k, ex) in enumerate(exs)
        iszero(ex) && continue
        _assign_ir_output!(ir, k, _lower_dag_node!(ir, ex.id, memo, def_map, uses))
    end
    return ir
end

############################################################################
## Static Masked Welsh-Powell Forward / Reverse / Direct-Bicolored AD IR
############################################################################

function _ir_build_line_masks(sp::BitMatrix, by_row::Bool)
    m, n = size(sp)
    nlines, nbits = by_row ? (m, n) : (n, m)
    nwords = cld(max(nbits, 1), 64)
    masks = zeros(UInt64, nwords, nlines)
    nnz = zeros(Int, nlines)
    @inbounds for j in 1:n, i in 1:m
        sp[i, j] || continue
        line, bit_idx = by_row ? (i, j) : (j, i)
        nnz[line] += 1
        masks[((bit_idx - 1) >> 6) + 1, line] |= (UInt64(1) << ((bit_idx - 1) & 63))
    end
    return masks, nnz
end

function _ir_color_lines_masked(
        full_masks::Matrix{UInt64}, req_masks::Matrix{UInt64},
        req_nnz::Vector{Int}, full_nnz::Vector{Int},
    )
    nwords, nlines = size(full_masks)
    order = sortperm(1:nlines; by = i -> (-req_nnz[i], -full_nnz[i], i))
    colors = zeros(Int, nlines)
    color_full = Vector{UInt64}[]
    color_req = Vector{UInt64}[]
    for i in order
        req_nnz[i] == 0 && continue
        placed = 0
        for c in 1:length(color_full)
            cf, cr = color_full[c], color_req[c]
            ok = true
            @inbounds for w in 1:nwords
                if ((req_masks[w, i] & cf[w]) != 0) || ((full_masks[w, i] & cr[w]) != 0)
                    ok = false; break
                end
            end
            if ok
                placed = c
                @inbounds for w in 1:nwords
                    cf[w] |= full_masks[w, i]; cr[w] |= req_masks[w, i]
                end
                break
            end
        end
        if placed == 0
            push!(color_full, UInt64[full_masks[w, i] for w in 1:nwords])
            push!(color_req, UInt64[req_masks[w, i] for w in 1:nwords])
            placed = length(color_full)
        end
        colors[i] = placed
    end
    return colors, length(color_full)
end

function _ir_bicolor_sparsity(
        sp::BitMatrix, full_row_masks::Matrix{UInt64}, full_row_nnz::Vector{Int},
        full_col_masks::Matrix{UInt64}, full_col_nnz::Vector{Int}, cap_cost::Int,
    )
    m, n = size(sp)
    sp_rem = copy(sp)
    req_fwd_peel, req_rev_peel = falses(m, n), falses(m, n)
    rdeg, cdeg = copy(full_row_nnz), copy(full_col_nnz)
    best_cost, best_res = typemax(Int), nothing
    for _ in 1:min(max(cap_cost - 2, 0), 16, m + n)
        rmax, ridx = findmax(rdeg)
        cmax, cidx = findmax(cdeg)
        max(rmax, cmax) <= 2 && break
        if cmax >= rmax
            for i in 1:m
                sp_rem[i, cidx] && (sp_rem[i, cidx] = false; req_fwd_peel[i, cidx] = true; rdeg[i] -= 1)
            end
            cdeg[cidx] = 0
        else
            for j in 1:n
                sp_rem[ridx, j] && (sp_rem[ridx, j] = false; req_rev_peel[ridx, j] = true; cdeg[j] -= 1)
            end
            rdeg[ridx] = 0
        end
        for rem_to_rev in (true, false)
            req_f = rem_to_rev ? req_fwd_peel : (req_fwd_peel .| sp_rem)
            req_r = rem_to_rev ? (req_rev_peel .| sp_rem) : req_rev_peel
            rf_masks, rf_nnz = _ir_build_line_masks(req_f, false)
            rr_masks, rr_nnz = _ir_build_line_masks(req_r, true)
            cc, nf = _ir_color_lines_masked(full_col_masks, rf_masks, rf_nnz, full_col_nnz)
            rc, nr = _ir_color_lines_masked(full_row_masks, rr_masks, rr_nnz, full_row_nnz)
            if nf + nr < best_cost
                best_cost = nf + nr
                best_res = (rc, cc, nr, nf, copy(req_f), copy(req_r))
            end
        end
    end
    return best_res
end

function _ir_fwd_needed(
        ir::IntermediateRepresentation, primal_len::Int, dep_x::BitVector,
        fwd_entries::Vector{Tuple{Int, Int}}, out_ref_by_eq::Vector{IRStatementArg}
    )
    needed = falses(primal_len)
    for (i, _) in fwd_entries
        ref = out_ref_by_eq[i]
        (ref isa IRStatementRef && dep_x[ref.i]) && (needed[ref.i] = true)
    end
    @inbounds for idx in primal_len:-1:1
        needed[idx] || continue
        stmt = ir.statements[idx]
        for k in 1:arity(stmt.op)
            should_use_index_not_reference(stmt.op, k) && continue
            arg = stmt.args[k]
            arg isa IRStatementRef && dep_x[arg.i] && (needed[arg.i] = true)
        end
    end
    return needed
end

function _ir_rev_dep_x(dep_masks::Matrix{UInt64}, primal_len::Int, rev_entries::Vector{Tuple{Int, Int}})
    nwords = size(dep_masks, 1)
    rev_col_mask = zeros(UInt64, nwords)
    for (_, j) in rev_entries
        rev_col_mask[((j - 1) >> 6) + 1] |= (UInt64(1) << ((j - 1) & 63))
    end
    rdep = falses(primal_len)
    @inbounds for idx in 1:primal_len
        for w in 1:nwords
            if (dep_masks[w, idx] & rev_col_mask[w]) != 0
                rdep[idx] = true; break
            end
        end
    end
    return rdep, rev_col_mask
end

# Shared local partial derivatives for BOTH forward and reverse static AD IR.
# Returns `(n_active_args, (s1, p1), (s2, p2), (s3, p3), (s4, p4))` where `s_k ∈ (+1, -1)`
# gives the sign and `p_k::IRStatementArg` gives the magnitude partial (only emitted if `k_i != 0`).
Base.@nospecializeinfer @noinline function _ir_local_partials!(
        ir::IntermediateRepresentation, op::OpType, o_ref::IRStatementRef,
        @nospecialize(a::IRStatementArg), @nospecialize(b::IRStatementArg),
        @nospecialize(d::IRStatementArg), @nospecialize(e::IRStatementArg),
        ka::Int, kb::Int, kd::Int, ke::Int,
    )
    ONE = Int64(1)
    z = (1, nothing)
    if op === OP_IDENTITY
        return (1, (1, ONE), z, z, z)
    elseif op === OP_NEG
        return (1, (-1, ONE), z, z, z)
    elseif op === OP_ADD
        return (2, (1, ONE), (1, ONE), z, z)
    elseif op === OP_SUB
        return (2, (1, ONE), (-1, ONE), z, z)
    elseif op === OP_ADD3
        return (3, (1, ONE), (1, ONE), (1, ONE), z)
    elseif op === OP_ADD4
        return (4, (1, ONE), (1, ONE), (1, ONE), (1, ONE))
    elseif op === OP_MUL
        return (2, (1, b), (1, a), z, z)
    elseif op === OP_MULADD
        return (3, (1, b), (1, a), (1, ONE), z)
    elseif op === OP_MULSUB
        return (3, (1, b), (1, a), (-1, ONE), z)
    elseif op === OP_SUBMUL
        return (3, (-1, b), (-1, a), (1, ONE), z)
    elseif op === OP_MULMULADD
        return (4, (1, b), (1, a), (1, e), (1, d))
    elseif op === OP_MULMULSUB
        return (4, (1, b), (1, a), (-1, e), (-1, d))
    elseif op === OP_MUL3
        da = ka != 0 ? mul!(ir, b, d) : nothing
        db = kb != 0 ? mul!(ir, a, d) : nothing
        dd = kd != 0 ? mul!(ir, a, b) : nothing
        return (3, (1, da), (1, db), (1, dd), z)
    elseif op === OP_MUL4
        ab = (kd != 0 || ke != 0) ? mul!(ir, a, b) : nothing
        de = (ka != 0 || kb != 0) ? mul!(ir, d, e) : nothing
        return (
            4, (1, ka != 0 ? mul!(ir, b, de) : nothing),
            (1, kb != 0 ? mul!(ir, a, de) : nothing),
            (1, kd != 0 ? mul!(ir, ab, e) : nothing),
            (1, ke != 0 ? mul!(ir, ab, d) : nothing),
        )
    elseif op === OP_DIV
        inv_b = add_op!(ir, OP_INV, b)
        db = kb != 0 ? neg!(ir, mul!(ir, o_ref, inv_b)) : nothing
        return (2, (1, inv_b), (1, db), z, z)
    elseif op === OP_POW
        da = if ka != 0
            bm1 = (b isa Number && !(b isa AbstractIrrational)) ? (b - 1) : sub!(ir, b, ONE)
            mul!(ir, b, pow!(ir, a, bm1))
        else
            nothing
        end
        db = kb != 0 ? mul!(ir, o_ref, add_op!(ir, OP_LOG, a)) : nothing
        return (2, (1, da), (1, db), z, z)
    else
        # Unary & OP_POW_INT: single active argument `a`
        ka == 0 && return (1, z, z, z, z)
        da = if op === OP_SQR
            add!(ir, a, a)
        elseif op === OP_CB
            mul!(ir, Int64(3), sqr!(ir, a))
        elseif op === OP_POW_INT
            k = Int64(b::Integer)
            k == 2 ? add!(ir, a, a) : mul!(ir, k, pow!(ir, a, k - 1))
        elseif op === OP_INV
            neg!(ir, sqr!(ir, o_ref))
        elseif op === OP_INVSQR
            mul!(ir, Int64(-2), div!(ir, o_ref, a))
        elseif op === OP_SIN
            add_op!(ir, OP_COS, a)
        elseif op === OP_COS
            neg!(ir, add_op!(ir, OP_SIN, a))
        elseif op === OP_TAN
            add!(ir, ONE, sqr!(ir, o_ref))
        elseif op === OP_ASIN
            add_op!(ir, OP_INV, add_op!(ir, OP_SQRT, sub!(ir, ONE, sqr!(ir, a))))
        elseif op === OP_ACOS
            neg!(ir, add_op!(ir, OP_INV, add_op!(ir, OP_SQRT, sub!(ir, ONE, sqr!(ir, a)))))
        elseif op === OP_SINH
            add_op!(ir, OP_COSH, a)
        elseif op === OP_COSH
            add_op!(ir, OP_SINH, a)
        elseif op === OP_TANH
            sub!(ir, ONE, sqr!(ir, o_ref))
        elseif op === OP_EXP
            o_ref
        elseif op === OP_LOG
            add_op!(ir, OP_INV, a)
        elseif op === OP_SQRT
            add_op!(ir, OP_INV, add!(ir, o_ref, o_ref))
        elseif op === OP_ATAN
            add_op!(ir, OP_INV, add!(ir, ONE, sqr!(ir, a)))
        elseif op === OP_ASINH
            add_op!(ir, OP_INV, add_op!(ir, OP_SQRT, add!(ir, ONE, sqr!(ir, a))))
        elseif op === OP_ACOSH
            add_op!(
                ir, OP_INV, mul!(
                    ir,
                    add_op!(ir, OP_SQRT, sub!(ir, a, ONE)),
                    add_op!(ir, OP_SQRT, add!(ir, a, ONE))
                )
            )
        elseif op === OP_ATANH
            add_op!(ir, OP_INV, sub!(ir, ONE, sqr!(ir, a)))
        elseif op === OP_CBRT
            add_op!(ir, OP_INV, mul!(ir, Int64(3), sqr!(ir, o_ref)))
        elseif op === OP_LOG1P
            add_op!(ir, OP_INV, add!(ir, ONE, a))
        else # OP_EXPM1
            add_op!(ir, OP_EXP, a)
        end
        return (1, (1, da), z, z, z)
    end
end

function _emit_forward_ad_ir!(
        ir::IntermediateRepresentation, primal_len::Int, dep_x::BitVector, fwd_needed::BitVector,
        var_sym_to_idx::Dict{Symbol, Int}, col_color::Vector{Int}, nfwd::Int,
        fwd_entries::Vector{Tuple{Int, Int}}, out_ref_by_eq::Vector{IRStatementArg},
        assigned_refs::Set{IRStatementRef}, odim::Int,
    )
    n = length(col_color)
    tang = Dict{Tuple{Int, Int}, IRStatementArg}()
    nwords = cld(nfwd, 64)
    node_cmask = zeros(UInt64, nwords, primal_len)
    var_cmask = zeros(UInt64, nwords, n)
    for j in 1:n
        c = col_color[j]
        if c > 0
            tang[(c, -j)] = Int64(1)
            var_cmask[((c - 1) >> 6) + 1, j] |= (UInt64(1) << ((c - 1) & 63))
        end
    end

    @inline function _key_of(arg::IRStatementArg)::Int
        arg isa IRStatementRef && return (dep_x[arg.i] && fwd_needed[arg.i]) ? arg.i : 0
        if arg isa Symbol
            j = get(var_sym_to_idx, arg, 0)
            return (j > 0 && col_color[j] > 0) ? -j : 0
        end
        return 0
    end
    cs = Int[]; sizehint!(cs, nfwd)

    for idx in 1:primal_len
        (dep_x[idx] && fwd_needed[idx]) || continue
        stmt = ir.statements[idx]
        op = stmt.op
        a, b, d, e = stmt.args
        keys4 = (_key_of(a), _key_of(b), _key_of(d), _key_of(e))

        for k in 1:arity(op)
            should_use_index_not_reference(op, k) && continue
            kk = keys4[k]
            kk == 0 && continue
            if kk > 0
                @inbounds for w in 1:nwords
                    node_cmask[w, idx] |= node_cmask[w, kk]
                end
            else
                @inbounds for w in 1:nwords
                    node_cmask[w, idx] |= var_cmask[w, -kk]
                end
            end
        end

        empty!(cs)
        @inbounds for w in 1:nwords
            m = node_cmask[w, idx]; base = (w - 1) << 6
            while m != 0
                push!(cs, base + trailing_zeros(m) + 1)
                m &= m - UInt64(1)
            end
        end
        isempty(cs) && continue

        n_act, p1, p2, p3, p4 = _ir_local_partials!(ir, op, stmt.target, a, b, d, e, keys4...)
        ps = (p1, p2, p3, p4)
        for c in cs
            acc::IRStatementArg = nothing
            # Accumulate positive terms first so `d - a*b` fuses into `submul!` cleanly
            for pass in 1:2
                want = pass == 1 ? 1 : -1
                for k in 1:n_act
                    s, pk = ps[k]
                    (s == want && keys4[k] != 0 && pk !== nothing) || continue
                    tk = get(tang, (c, keys4[k]), nothing)
                    tk === nothing && continue
                    acc = want == 1 ? muladd!(ir, pk, tk, acc) : submul!(ir, pk, tk, acc)
                end
            end
            acc !== nothing && (tang[(c, idx)] = acc)
        end
    end

    for (i, j) in fwd_entries
        ref = out_ref_by_eq[i]
        val = if ref isa IRStatementRef
            get(tang, (col_color[j], ref.i), nothing)
        elseif ref isa Symbol && get(var_sym_to_idx, ref, 0) == j
            Int64(1)
        else
            nothing
        end
        (val === nothing || _ir_is_zero(val)) && continue
        _assign_ir_output!(ir, odim + (j - 1) * odim + i, val)
    end
    return ir
end

Base.@nospecializeinfer @noinline function _acc_adj_ir!(
        ir::IntermediateRepresentation,
        adj::Dict{Tuple{Int, Int}, IRStatementArg},
        node_colors::Vector{Vector{Int}},
        c::Int, key::Int, s::Int,
        @nospecialize(g::IRStatementArg),
        @nospecialize(p::IRStatementArg),
    )
    (key == 0 || g === nothing || p === nothing || _ir_is_zero(g) || _ir_is_zero(p)) && return nothing
    cur = get(adj, (c, key), nothing)
    if cur === nothing && key > 0
        push!(node_colors[key], c)
    end
    adj[(c, key)] = s == 1 ? muladd!(ir, g, p, cur) : submul!(ir, g, p, cur)
    nothing
end

function _emit_reverse_ad_ir!(
        ir::IntermediateRepresentation, primal_len::Int, rev_dep_x::BitVector,
        rev_col_mask::Vector{UInt64}, var_sym_to_idx::Dict{Symbol, Int}, row_color::Vector{Int},
        rev_entries::Vector{Tuple{Int, Int}}, primal_assignments::Vector{Tuple{Int, IRStatementArg}},
        assigned_refs::Set{IRStatementRef}, odim::Int,
    )
    adj = Dict{Tuple{Int, Int}, IRStatementArg}()
    node_colors = [Int[] for _ in 1:primal_len]

    @inline function _key_of(arg::IRStatementArg)::Int
        arg isa IRStatementRef && return rev_dep_x[arg.i] ? arg.i : 0
        if arg isa Symbol
            j = get(var_sym_to_idx, arg, 0)
            if j > 0 && (rev_col_mask[((j - 1) >> 6) + 1] & (UInt64(1) << ((j - 1) & 63))) != 0
                return -j
            end
        end
        return 0
    end

    for (eq_idx, ref) in primal_assignments
        c = row_color[eq_idx]
        c > 0 || continue
        if ref isa IRStatementRef && rev_dep_x[ref.i]
            _acc_adj_ir!(ir, adj, node_colors, c, ref.i, 1, Int64(1), Int64(1))
        elseif ref isa Symbol
            k = _key_of(ref)
            k != 0 && _acc_adj_ir!(ir, adj, node_colors, c, k, 1, Int64(1), Int64(1))
        end
    end

    for idx in primal_len:-1:1
        rev_dep_x[idx] || continue
        cs = node_colors[idx]
        isempty(cs) && continue
        stmt = ir.statements[idx]
        a, b, d, e = stmt.args
        keys4 = (_key_of(a), _key_of(b), _key_of(d), _key_of(e))
        n_act, p1, p2, p3, p4 = _ir_local_partials!(ir, stmt.op, stmt.target, a, b, d, e, keys4...)
        ps = (p1, p2, p3, p4)
        for c in cs
            g = adj[(c, idx)]
            for k in 1:n_act
                s, pk = ps[k]
                _acc_adj_ir!(ir, adj, node_colors, c, keys4[k], s, g, pk)
            end
        end
    end

    for (i, j) in rev_entries
        val = get(adj, (row_color[i], -j), nothing)
        (val === nothing || _ir_is_zero(val)) && continue
        _assign_ir_output!(ir, odim + (j - 1) * odim + i, val)
    end
    return ir
end

function _ir_count_fwd_work(
        ir::IntermediateRepresentation, primal_len::Int, dep_x::BitVector, fwd_needed::BitVector,
        var_sym_to_idx::Dict{Symbol, Int}, col_color::Vector{Int}, nfwd::Int,
    )
    nfwd == 0 && return 0
    nwords = cld(nfwd, 64)
    node_cmask = zeros(UInt64, nwords, primal_len)
    var_cmask = zeros(UInt64, nwords, length(col_color))
    @inbounds for (j, c) in enumerate(col_color)
        c > 0 && (var_cmask[((c - 1) >> 6) + 1, j] |= (UInt64(1) << ((c - 1) & 63)))
    end
    work = 0
    @inbounds for idx in 1:primal_len
        (dep_x[idx] && fwd_needed[idx]) || continue
        stmt = ir.statements[idx]
        for k in 1:arity(stmt.op)
            should_use_index_not_reference(stmt.op, k) && continue
            arg = stmt.args[k]
            if arg isa IRStatementRef && dep_x[arg.i] && fwd_needed[arg.i]
                for w in 1:nwords
                    node_cmask[w, idx] |= node_cmask[w, arg.i]
                end
            elseif arg isa Symbol
                j = get(var_sym_to_idx, arg, 0)
                if j > 0 && col_color[j] > 0
                    for w in 1:nwords
                        node_cmask[w, idx] |= var_cmask[w, j]
                    end
                end
            end
        end
        for w in 1:nwords
            work += count_ones(node_cmask[w, idx])
        end
    end
    return work
end

function _ir_count_rev_work(
        ir::IntermediateRepresentation, primal_len::Int, rev_dep_x::BitVector,
        row_color::Vector{Int}, nrev::Int, primal_assignments::Vector{Tuple{Int, IRStatementArg}},
    )
    nrev == 0 && return 0
    nwords = cld(nrev, 64)
    node_cmask = zeros(UInt64, nwords, primal_len)
    @inbounds for (eq_idx, ref) in primal_assignments
        c = row_color[eq_idx]
        if c > 0 && ref isa IRStatementRef && rev_dep_x[ref.i]
            node_cmask[((c - 1) >> 6) + 1, ref.i] |= (UInt64(1) << ((c - 1) & 63))
        end
    end
    work = 0
    @inbounds for idx in primal_len:-1:1
        rev_dep_x[idx] || continue
        cnt = 0
        for w in 1:nwords
            cnt += count_ones(node_cmask[w, idx])
        end
        cnt == 0 && continue
        work += cnt
        stmt = ir.statements[idx]
        for k in 1:arity(stmt.op)
            should_use_index_not_reference(stmt.op, k) && continue
            arg = stmt.args[k]
            if arg isa IRStatementRef && rev_dep_x[arg.i]
                for w in 1:nwords
                    node_cmask[w, arg.i] |= node_cmask[w, idx]
                end
            end
        end
    end
    return work
end

function _colored_jacobian_ir(
        exprs::Vector{Expression}, vars::Vector{Variable};
        defs::Vector{Pair{Variable, Expression}} = Pair{Variable, Expression}[],
        primal_ir::Union{Nothing, IntermediateRepresentation} = nothing,
        mode::Symbol = :auto,
    )
    mode in (:auto, :forward, :reverse, :bicolored) ||
        throw(ArgumentError("AD mode must be :auto, :forward, :reverse, or :bicolored"))

    odim, n = length(exprs), length(vars)
    ir = primal_ir === nothing ?
        _best_ir(exprs, vars; defs, output_dim = odim) :
        IntermediateRepresentation(
            copy(primal_ir.statements), copy(primal_ir.assignments),
            odim, primal_ir.vn === nothing ? _IRVN() : copy(primal_ir.vn)
        )

    primal_len = length(ir.statements)
    n == 0 && return ir
    var_sym_to_idx = Dict{Symbol, Int}(Symbol(v) => j for (j, v) in enumerate(vars))

    nwords = cld(n, 64)
    dep_masks = zeros(UInt64, nwords, primal_len)
    dep_x = falses(primal_len)
    @inbounds for idx in 1:primal_len
        stmt = ir.statements[idx]
        for k in 1:arity(stmt.op)
            should_use_index_not_reference(stmt.op, k) && continue
            arg = stmt.args[k]
            if arg isa IRStatementRef
                for w in 1:nwords
                    dep_masks[w, idx] |= dep_masks[w, arg.i]
                end
            elseif arg isa Symbol
                j = get(var_sym_to_idx, arg, 0)
                j > 0 && (dep_masks[((j - 1) >> 6) + 1, idx] |= (UInt64(1) << ((j - 1) & 63)))
            end
        end
        for w in 1:nwords
            dep_masks[w, idx] != 0 && (dep_x[idx] = true; break)
        end
    end

    sp = falses(odim, n)
    out_ref_by_eq = Vector{IRStatementArg}(fill(nothing, odim))
    @inbounds for (eq_idx, ref) in ir.assignments
        out_ref_by_eq[eq_idx] = ref
        if ref isa IRStatementRef && dep_x[ref.i]
            for w in 1:nwords
                m = dep_masks[w, ref.i]; base = (w - 1) << 6
                while m != 0
                    sp[eq_idx, base + trailing_zeros(m) + 1] = true
                    m &= m - UInt64(1)
                end
            end
        elseif ref isa Symbol
            j = get(var_sym_to_idx, ref, 0)
            j > 0 && (sp[eq_idx, j] = true)
        end
    end

    nnz_entries = Tuple{Int, Int}[(i, j) for j in 1:n for i in 1:odim if sp[i, j]]
    isempty(nnz_entries) && return ir

    full_row_masks, full_row_nnz = _ir_build_line_masks(sp, true)
    full_col_masks, full_col_nnz = _ir_build_line_masks(sp, false)
    primal_assignments = copy(ir.assignments)

    row_color, col_color = zeros(Int, odim), zeros(Int, n)
    nrev = nfwd = 0
    fwd_entries = Tuple{Int, Int}[]
    rev_entries = Tuple{Int, Int}[]

    if mode === :reverse
        row_color, nrev = _ir_color_lines_masked(full_row_masks, full_row_masks, full_row_nnz, full_row_nnz)
        rev_entries = nnz_entries
    elseif mode === :forward
        col_color, nfwd = _ir_color_lines_masked(full_col_masks, full_col_masks, full_col_nnz, full_col_nnz)
        fwd_entries = nnz_entries
    else
        rc_pure, nr_pure = _ir_color_lines_masked(full_row_masks, full_row_masks, full_row_nnz, full_row_nnz)
        cc_pure, nf_pure = _ir_color_lines_masked(full_col_masks, full_col_masks, full_col_nnz, full_col_nnz)
        all_fwd_needed = _ir_fwd_needed(ir, primal_len, dep_x, nnz_entries, out_ref_by_eq)
        work_rev = _ir_count_rev_work(ir, primal_len, dep_x, rc_pure, nr_pure, primal_assignments)
        work_fwd = _ir_count_fwd_work(ir, primal_len, dep_x, all_fwd_needed, var_sym_to_idx, cc_pure, nf_pure)
        best_work, best_kind = work_fwd < work_rev ? (work_fwd, :forward) : (work_rev, :reverse)

        bires = (mode === :bicolored || (odim >= 4 && n >= 4 && min(nr_pure, nf_pure) >= 5)) ?
            _ir_bicolor_sparsity(
                sp, full_row_masks, full_row_nnz, full_col_masks, full_col_nnz,
                mode === :bicolored ? max(odim, n) + 2 : min(nr_pure, nf_pure)
            ) : nothing
        if bires !== nothing
            bi_rc, bi_cc, bi_nr, bi_nf, req_f, _ = bires
            bi_fe = Tuple{Int, Int}[e for e in nnz_entries if req_f[e[1], e[2]]]
            bi_re = Tuple{Int, Int}[e for e in nnz_entries if !req_f[e[1], e[2]]]
            bi_fneed = _ir_fwd_needed(ir, primal_len, dep_x, bi_fe, out_ref_by_eq)
            bi_rdep, _ = _ir_rev_dep_x(dep_masks, primal_len, bi_re)
            work_bi = _ir_count_rev_work(ir, primal_len, bi_rdep, bi_rc, bi_nr, primal_assignments) +
                _ir_count_fwd_work(ir, primal_len, dep_x, bi_fneed, var_sym_to_idx, bi_cc, bi_nf)
            if mode === :bicolored || (bi_nf > 0 && bi_nr > 0 && work_bi < best_work)
                best_kind = :bicolored
                row_color, col_color, nrev, nfwd = bi_rc, bi_cc, bi_nr, bi_nf
                fwd_entries, rev_entries = bi_fe, bi_re
            end
        end
        if best_kind === :forward
            col_color, nfwd, fwd_entries = cc_pure, nf_pure, nnz_entries
        elseif best_kind === :reverse
            row_color, nrev, rev_entries = rc_pure, nr_pure, nnz_entries
        end
    end

    assigned_refs = Set{IRStatementRef}(ref for (_, ref) in primal_assignments if ref isa IRStatementRef)
    if nfwd > 0
        fwd_needed = _ir_fwd_needed(ir, primal_len, dep_x, fwd_entries, out_ref_by_eq)
        _emit_forward_ad_ir!(
            ir, primal_len, dep_x, fwd_needed, var_sym_to_idx, col_color, nfwd,
            fwd_entries, out_ref_by_eq, assigned_refs, odim
        )
    end
    if nrev > 0
        rev_dep_x, rev_col_mask = _ir_rev_dep_x(dep_masks, primal_len, rev_entries)
        _emit_reverse_ad_ir!(
            ir, primal_len, rev_dep_x, rev_col_mask, var_sym_to_idx, row_color,
            rev_entries, primal_assignments, assigned_refs, odim
        )
    end
    return ir
end
