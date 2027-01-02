# Pure-Julia DAG-native IR lowering + static masked Welsh-Powell forward/reverse/bicolored AD.

struct IRStatementRef
    i::Int
end

@enum IRArgKind::UInt8 begin
    IR_NONE = 0
    IR_REF = 1
    IR_SYM = 2
    IR_LIT = 3
    IR_CONST = 4
end

struct IRArg
    kind::IRArgKind
    ref::Int32
    sym::Symbol
    lit::LitVal
end

const IR_EMPTY = IRArg(IR_NONE, Int32(0), :none, LIT_ZERO)
const IR_ONE = IRArg(IR_LIT, Int32(0), :none, LIT_ONE)
const IR_MONE = IRArg(IR_LIT, Int32(0), :none, LIT_MONE)
const IR_THREE = IRArg(IR_LIT, Int32(0), :none, _lit_int(Int64(3)))
const IR_MTWO = IRArg(IR_LIT, Int32(0), :none, _lit_int(Int64(-2)))

@inline _ir_ref(r::IRStatementRef) = IRArg(IR_REF, Int32(r.i), :none, LIT_ZERO)
@inline _ir_ref(i::Integer) = IRArg(IR_REF, Int32(i), :none, LIT_ZERO)
@inline _ir_sym(s::Symbol) = IRArg(IR_SYM, Int32(0), s, LIT_ZERO)
@inline _ir_lit(v::LitVal) = IRArg(IR_LIT, Int32(0), :none, v)
@inline _ir_const(s::Symbol) = IRArg(IR_CONST, Int32(0), s, LIT_ZERO)

@inline _as_ir_arg(a::IRArg) = a
@inline _as_ir_arg(::Nothing) = IR_EMPTY
@inline _as_ir_arg(r::IRStatementRef) = _ir_ref(r)
@inline _as_ir_arg(s::Symbol) = _ir_sym(s)
@inline _as_ir_arg(v::LitVal) = _ir_lit(v)
@inline _as_ir_arg(::Irrational{S}) where {S} = _ir_const(S)
@inline _as_ir_arg(x::Union{Real, Complex}) = _ir_lit(lit_val(x))

@inline _ir_is_none(a::IRArg) = a.kind === IR_NONE
@inline _ir_is_zero(a::IRArg) = a.kind === IR_LIT && lit_iszero(a.lit)
@inline _ir_is_one(a::IRArg) = a.kind === IR_LIT && lit_isone(a.lit)
@inline _ir_is_minus_one(a::IRArg) = a.kind === IR_LIT && lit_isminusone(a.lit)
@inline _ir_is_two(a::IRArg) = a.kind === IR_LIT && a.lit.tag === LIT_INT && _lit_as_int(a.lit) == Int64(2)

function Base.isequal(a::IRArg, b::IRArg)::Bool
    a.kind === b.kind || return false
    k = a.kind
    k === IR_NONE && return true
    k === IR_REF && return a.ref == b.ref
    (k === IR_SYM || k === IR_CONST) && return a.sym === b.sym
    return _lit_same(a.lit, b.lit)
end
Base.:(==)(a::IRArg, b::IRArg) = isequal(a, b)

function Base.hash(a::IRArg, h::UInt)::UInt
    k = a.kind
    k === IR_NONE && return hash(IR_NONE, h)
    k === IR_REF && return hash(a.ref, hash(IR_REF, h))
    (k === IR_SYM || k === IR_CONST) && return hash(a.sym, hash(k, h))
    return _lit_hash(a.lit, hash(IR_LIT, h))
end

function Base.show(io::IO, a::IRArg)
    k = a.kind
    k === IR_NONE && return print(io, "nothing")
    k === IR_REF && return print(io, "ι_", a.ref)
    (k === IR_SYM || k === IR_CONST) && return print(io, a.sym)
    return print(io, lit_to_num(a.lit))
end

struct IRStatement
    op::OpType
    target::IRStatementRef
    args::NTuple{4, IRArg}
end

# Value numbering: the hash of an operation with ordered arguments and its statement. The
# arguments stay in the statement, which is compared on a hit.
const _IRVN = Dict{Int, Int}
operation_hash(op::OpType, (a1, a2, a3, a4)::NTuple{4, IRArg}) =
    hash(a4, hash(a3, hash(a2, hash(a1, hash(op, UInt(0)))))) % Int

struct IntermediateRepresentation
    statements::Vector{IRStatement}
    assignments::Vector{Tuple{Int, IRArg}}
    output_dim::Int
    vn::_IRVN
    use_vn::Bool
end
IntermediateRepresentation() =
    IntermediateRepresentation(IRStatement[], Tuple{Int, IRArg}[], 0, _IRVN(), false)
IntermediateRepresentation(output_dim::Integer) =
    IntermediateRepresentation(IRStatement[], Tuple{Int, IRArg}[], Int(output_dim), _IRVN(), true)

Base.show(io::IO, i::IRStatementRef) = print(io, "ι_", i.i)

IRStatement(op::OpType, target::IRStatementRef, a::IRArg) =
    (arity(op) == 1 || error("IRStatement has arity $(arity(op)) but called with 1 arg(s)"); IRStatement(op, target, (a, IR_EMPTY, IR_EMPTY, IR_EMPTY)))
IRStatement(op::OpType, target::IRStatementRef, a::IRArg, b::IRArg) =
    (arity(op) == 2 || error("IRStatement has arity $(arity(op)) but called with 2 arg(s)"); IRStatement(op, target, (a, b, IR_EMPTY, IR_EMPTY)))
IRStatement(op::OpType, target::IRStatementRef, a::IRArg, b::IRArg, c::IRArg) =
    (arity(op) == 3 || error("IRStatement has arity $(arity(op)) but called with 3 arg(s)"); IRStatement(op, target, (a, b, c, IR_EMPTY)))
IRStatement(op::OpType, target::IRStatementRef, a::IRArg, b::IRArg, c::IRArg, d::IRArg) =
    (arity(op) == 4 || error("IRStatement has arity $(arity(op)) but called with 4 arg(s)"); IRStatement(op, target, (a, b, c, d)))

Base.getindex(I::IRStatement, i) = I.args[i]
Base.length(v::IntermediateRepresentation) = length(v.statements)
Base.iterate(I::IntermediateRepresentation, st...) = iterate(I.statements, st...)

function Base.show(io::IO, ir::IntermediateRepresentation)
    for stmt in ir
        println(io, "$(stmt.target) <- $(Expr(:call, Symbol(stmt.op), filter(!_ir_is_none, stmt.args)...))")
    end
    return
end

function Base.push!(ir::IntermediateRepresentation, x::IRStatement)
    push!(ir.statements, x)
    return IRStatementRef(length(ir))
end

@noinline function _ir_arg_lt(a::IRArg, b::IRArg)::Bool
    a.kind !== b.kind && return a.kind < b.kind
    k = a.kind
    k === IR_NONE && return false
    k === IR_REF && return a.ref < b.ref
    (k === IR_SYM || k === IR_CONST) && return a.sym < b.sym
    la, lb = a.lit, b.lit
    la.tag !== lb.tag && return la.tag < lb.tag
    la.tag === LIT_INT && return _lit_as_int(la) < _lit_as_int(lb)
    la.tag === LIT_FLOAT && return _lit_as_float(la) < _lit_as_float(lb)
    return _lit_hash(la, UInt(0)) < _lit_hash(lb, UInt(0))
end
@inline _ord2(a::IRArg, b::IRArg) = _ir_arg_lt(b, a) ? (b, a) : (a, b)

# The arguments in an order that is the same for equal operations.
@noinline function ordered_args(op::OpType, (k1, k2, k3, k4)::NTuple{4, IRArg})::NTuple{4, IRArg}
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
    return (k1, k2, k3, k4)
end
same_operation(st::IRStatement, op::OpType, args::NTuple{4, IRArg}) =
    st.op === op && all(map(isequal, ordered_args(op, st.args), args))

@noinline function _add_op_ref!(
        ir::IntermediateRepresentation, op::OpType,
        a1::IRArg, a2::IRArg, a3::IRArg, a4::IRArg
    )::IRStatementRef
    if ir.use_vn && op !== OP_IDENTITY
        args = ordered_args(op, (a1, a2, a3, a4))
        key = operation_hash(op, args)
        known = get(ir.vn, key, 0)
        known != 0 && same_operation(ir.statements[known], op, args) && return IRStatementRef(known)
        known == 0 && (ir.vn[key] = length(ir) + 1)
    end
    ref = IRStatementRef(length(ir) + 1)
    push!(ir.statements, IRStatement(op, ref, (a1, a2, a3, a4)))
    return ref
end

@inline _add_op!(ir::IntermediateRepresentation, op::OpType, a1::IRArg) =
    _ir_ref(_add_op_ref!(ir, op, a1, IR_EMPTY, IR_EMPTY, IR_EMPTY))
@inline _add_op!(ir::IntermediateRepresentation, op::OpType, a1::IRArg, a2::IRArg) =
    _ir_ref(_add_op_ref!(ir, op, a1, a2, IR_EMPTY, IR_EMPTY))
@inline _add_op!(ir::IntermediateRepresentation, op::OpType, a1::IRArg, a2::IRArg, a3::IRArg) =
    _ir_ref(_add_op_ref!(ir, op, a1, a2, a3, IR_EMPTY))
@inline _add_op!(ir::IntermediateRepresentation, op::OpType, a1::IRArg, a2::IRArg, a3::IRArg, a4::IRArg) =
    _ir_ref(_add_op_ref!(ir, op, a1, a2, a3, a4))

add_op!(ir::IntermediateRepresentation, op::OpType, a1) =
    _add_op_ref!(ir, op, _as_ir_arg(a1), IR_EMPTY, IR_EMPTY, IR_EMPTY)
add_op!(ir::IntermediateRepresentation, op::OpType, a1, a2) =
    _add_op_ref!(ir, op, _as_ir_arg(a1), _as_ir_arg(a2), IR_EMPTY, IR_EMPTY)
add_op!(ir::IntermediateRepresentation, op::OpType, a1, a2, a3) =
    _add_op_ref!(ir, op, _as_ir_arg(a1), _as_ir_arg(a2), _as_ir_arg(a3), IR_EMPTY)
add_op!(ir::IntermediateRepresentation, op::OpType, a1, a2, a3, a4) =
    _add_op_ref!(ir, op, _as_ir_arg(a1), _as_ir_arg(a2), _as_ir_arg(a3), _as_ir_arg(a4))

function add!(ir::IntermediateRepresentation, a::IRArg, b::IRArg)::IRArg
    if _ir_is_none(a) || _ir_is_zero(a)
        return (_ir_is_none(b) || _ir_is_zero(b)) ? IR_EMPTY : b
    elseif _ir_is_none(b) || _ir_is_zero(b)
        return a
    else
        return _add_op!(ir, OP_ADD, a, b)
    end
end
function neg!(ir::IntermediateRepresentation, a::IRArg)::IRArg
    (_ir_is_none(a) || _ir_is_zero(a)) && return IR_EMPTY
    a.kind === IR_LIT && return _ir_lit(lit_neg(a.lit))
    return _add_op!(ir, OP_NEG, a)
end
function sub!(ir::IntermediateRepresentation, a::IRArg, b::IRArg)::IRArg
    (_ir_is_none(a) || _ir_is_zero(a)) && return neg!(ir, b)
    (_ir_is_none(b) || _ir_is_zero(b)) && return a
    return _add_op!(ir, OP_SUB, a, b)
end

function mul!(ir::IntermediateRepresentation, a::IRArg, b::IRArg)::IRArg
    (_ir_is_none(a) || _ir_is_none(b) || _ir_is_zero(a) || _ir_is_zero(b)) && return IR_EMPTY
    _ir_is_one(a) && return b
    _ir_is_one(b) && return a
    _ir_is_minus_one(a) && return neg!(ir, b)
    _ir_is_minus_one(b) && return neg!(ir, a)
    _ir_is_two(a) && return _add_op!(ir, OP_ADD, b, b)
    _ir_is_two(b) && return _add_op!(ir, OP_ADD, a, a)
    return _add_op!(ir, OP_MUL, a, b)
end

function muladd!(ir::IntermediateRepresentation, a::IRArg, b::IRArg, c::IRArg)::IRArg
    (_ir_is_none(a) || _ir_is_none(b) || _ir_is_zero(a) || _ir_is_zero(b)) && return c
    (_ir_is_none(c) || _ir_is_zero(c)) && return mul!(ir, a, b)
    _ir_is_one(a) && return add!(ir, b, c)
    _ir_is_one(b) && return add!(ir, a, c)
    _ir_is_minus_one(a) && return sub!(ir, c, b)
    _ir_is_minus_one(b) && return sub!(ir, c, a)
    return _add_op!(ir, OP_MULADD, a, b, c)
end
function mulsub!(ir::IntermediateRepresentation, a::IRArg, b::IRArg, c::IRArg)::IRArg
    (_ir_is_none(a) || _ir_is_none(b) || _ir_is_zero(a) || _ir_is_zero(b)) && return neg!(ir, c)
    (_ir_is_none(c) || _ir_is_zero(c)) && return mul!(ir, a, b)
    _ir_is_one(a) && return sub!(ir, b, c)
    _ir_is_one(b) && return sub!(ir, a, c)
    return _add_op!(ir, OP_MULSUB, a, b, c)
end
function submul!(ir::IntermediateRepresentation, a::IRArg, b::IRArg, c::IRArg)::IRArg
    (_ir_is_none(a) || _ir_is_none(b) || _ir_is_zero(a) || _ir_is_zero(b)) && return c
    (_ir_is_none(c) || _ir_is_zero(c)) && return neg!(ir, mul!(ir, a, b))
    _ir_is_one(a) && return sub!(ir, c, b)
    _ir_is_one(b) && return sub!(ir, c, a)
    _ir_is_minus_one(a) && return add!(ir, c, b)
    _ir_is_minus_one(b) && return add!(ir, c, a)
    return _add_op!(ir, OP_SUBMUL, a, b, c)
end

mulmuladd!(ir::IntermediateRepresentation, a::IRArg, b::IRArg, c::IRArg, d::IRArg)::IRArg =
    _add_op!(ir, OP_MULMULADD, a, b, c, d)
div!(ir::IntermediateRepresentation, a::IRArg, b::IRArg)::IRArg =
    (_ir_is_none(a) || _ir_is_zero(a)) ? IR_EMPTY :
    _ir_is_one(b) ? a : _ir_is_minus_one(b) ? neg!(ir, a) : _add_op!(ir, OP_DIV, a, b)
sqr!(ir::IntermediateRepresentation, a::IRArg)::IRArg =
    (_ir_is_none(a) || _ir_is_zero(a)) ? IR_EMPTY : _add_op!(ir, OP_SQR, a)

function pow!(ir::IntermediateRepresentation, a::IRArg, k::Int64)::IRArg
    k == 0 && return IR_ONE
    k == 1 && return a
    k == 2 && return sqr!(ir, a)
    k == 3 && return _add_op!(ir, OP_CB, a)
    k == -1 && return _add_op!(ir, OP_INV, a)
    k == -2 && return _add_op!(ir, OP_INVSQR, a)
    typemin(Int32) < k <= typemax(Int32) && return _add_op!(ir, OP_POW_INT, a, _ir_lit(_lit_int(k)))
    ae = k < 0 ? unsigned(-k) : unsigned(k)
    cur = k < 0 ? _add_op!(ir, OP_INV, a) : a
    res = IR_EMPTY
    while ae > UInt64(0)
        isodd(ae) && (res = _ir_is_none(res) ? cur : mul!(ir, res, cur))
        ae >>= 1
        ae > UInt64(0) && (cur = sqr!(ir, cur))
    end
    return res
end

function pow!(ir::IntermediateRepresentation, a::IRArg, b::IRArg)::IRArg
    _ir_is_zero(b) && return IR_ONE
    _ir_is_one(b) && return a
    if b.kind === IR_LIT
        lb = b.lit
        lb.tag === LIT_INT && return pow!(ir, a, _lit_as_int(lb))
        if (lb.tag === LIT_RAT64 && _lit_as_rat64_parts(lb) == (Int64(1), Int64(2))) ||
                (lb.tag === LIT_FLOAT && _lit_as_float(lb) == 0.5)
            return _add_op!(ir, OP_SQRT, a)
        end
        return _add_op!(ir, OP_POW, a, b)
    elseif b.kind !== IR_NONE
        return _add_op!(ir, OP_POW, a, b)
    end
    error("Cannot handle exponent: $b")
end

function _reduce_nary!(
        ir::IntermediateRepresentation, parts::Vector{IRArg},
        op2::OpType, op3::OpType, op4::OpType
    )::IRArg
    while length(parts) > 1
        if length(parts) >= 4
            a = pop!(parts); b = pop!(parts); c = pop!(parts); d = pop!(parts)
            push!(parts, _add_op!(ir, op4, a, b, c, d))
        elseif length(parts) == 3
            a = pop!(parts); b = pop!(parts); c = pop!(parts)
            push!(parts, _add_op!(ir, op3, a, b, c))
        else
            a = pop!(parts); b = pop!(parts)
            push!(parts, op2 === OP_MUL ? mul!(ir, a, b) : _add_op!(ir, op2, a, b))
        end
    end
    return parts[1]
end

prod_parts!(ir::IntermediateRepresentation, exs::Vector{IRArg})::IRArg =
    isempty(exs) ? IR_EMPTY : _reduce_nary!(ir, reverse(exs), OP_MUL, OP_MUL3, OP_MUL4)

function sum_products!(ir::IntermediateRepresentation, tuples::Vector{Tuple{IRArg, IRArg}})::IRArg
    isempty(tuples) && return IR_EMPTY
    singles = IRArg[]
    pairs = Tuple{IRArg, IRArg}[]
    for (a, b) in tuples
        _ir_is_none(b) ? push!(singles, a) : push!(pairs, (a, b))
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
function _count_dag_uses(exprs::Vector{Expression}, def_map::IdMap{Expression})
    uses = Dict{Int, Int}()
    visited = Set{Int}()
    stack = Int32[]
    @inline function _touch!(cid::Int32)
        icid = Int(cid)
        uses[icid] = get(uses, icid, 0) + 1
        return if !(icid in visited)
            push!(visited, icid); push!(stack, cid)
        end
    end
    for ex in exprs
        iszero(ex) || _touch!(ex.id)
    end
    while !isempty(stack)
        id = pop!(stack)
        iid = Int(id)
        if haskey(def_map, iid)
            _touch!(def_map[iid].id)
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
    counts::Dict{Int, Int}
    reorder::Bool
end

function _can_reorder_product(nd::Node, counts::Dict{Int, Int})
    nd.kind === NK_MUL || return false
    facs = nd.mul_factors
    length(facs) >= 3 || return false
    return all(f -> last(f) == 1 && _node(first(f)).kind === NK_VAR, facs) &&
        !issorted(facs; by = f -> -counts[Int(first(f))])
end

function _lower_mul_factors!(
        ir::IntermediateRepresentation, nd::Node, memo::IdMap{IRArg},
        def_map::IdMap{Expression}, uses::_ProductOrder,
    )
    nums, denoms = IRArg[], IRArg[]
    sign, c = 1, nd.num
    if lit_isnegreal(c)
        sign = -1; c = lit_neg(c)
    end
    lit_isone(c) || push!(nums, _ir_lit(c))
    facs = nd.mul_factors
    if uses.reorder && _can_reorder_product(nd, uses.counts)
        facs = sort!(collect(facs); by = f -> -uses.counts[Int(first(f))])
    end
    for (bid, bexp) in facs
        bref = _lower_dag_node!(ir, bid, memo, def_map, uses)
        bexp > 0 ? push!(nums, pow!(ir, bref, bexp)) : push!(denoms, pow!(ir, bref, -bexp))
    end
    return sign, nums, denoms
end

function _lower_dag_node!(
        ir::IntermediateRepresentation, id::Int32, memo::IdMap{IRArg},
        def_map::IdMap{Expression}, uses::_ProductOrder,
    )::IRArg
    iid = Int(id)
    haskey(memo, iid) && return memo[iid]
    if haskey(def_map, iid)
        return (memo[iid] = _lower_dag_node!(ir, def_map[iid].id, memo, def_map, uses))
    end
    nd = _node(id)
    val::IRArg = if nd.kind === NK_NUM
        _ir_lit(nd.num)
    elseif nd.kind === NK_CONST
        _ir_const(nd.sym)
    elseif nd.kind === NK_VAR
        _ir_sym(nd.sym)
    elseif nd.kind === NK_UNARY
        _add_op!(ir, _UOP_TO_OP[Int(nd.aux)], _lower_dag_node!(ir, nd.aux2, memo, def_map, uses))
    elseif nd.kind === NK_POW
        pow!(
            ir, _lower_dag_node!(ir, nd.aux, memo, def_map, uses),
            _lower_dag_node!(ir, nd.aux2, memo, def_map, uses)
        )
    elseif nd.kind === NK_MUL
        sign, nums, denoms = _lower_mul_factors!(ir, nd, memo, def_map, uses)
        np, dp = prod_parts!(ir, nums), prod_parts!(ir, denoms)
        ref = (_ir_is_none(np) && _ir_is_none(dp)) ? IR_ONE :
            _ir_is_none(np) ? _add_op!(ir, OP_INV, dp) :
            _ir_is_none(dp) ? np : div!(ir, np, dp)
        sign == -1 ? neg!(ir, ref) : ref
    else # NK_ADD
        pos = Tuple{IRArg, IRArg}[]
        neg = Tuple{IRArg, IRArg}[]
        for (tid, tc) in nd.add_terms
            is_neg = lit_isnegreal(tc)
            mag_c = is_neg ? lit_neg(tc) : tc
            tlist = is_neg ? neg : pos
            if lit_isone(mag_c)
                tnd = _node(tid)
                itid = Int(tid)
                if tnd.kind === NK_MUL && !haskey(memo, itid) && get(uses.counts, itid, 0) <= 1 &&
                        all(f -> last(f) > 0, tnd.mul_factors)
                    sign_m, nums_m, _ = _lower_mul_factors!(ir, tnd, memo, def_map, uses)
                    dest = sign_m == -1 ? (is_neg ? pos : neg) : tlist
                    if isempty(nums_m)
                        push!(dest, (IR_ONE, IR_EMPTY))
                    elseif length(nums_m) == 1
                        push!(dest, (nums_m[1], IR_EMPTY))
                    elseif length(nums_m) == 2
                        push!(dest, (nums_m[1], nums_m[2]))
                    else
                        push!(dest, (nums_m[end], prod_parts!(ir, nums_m[1:(end - 1)])))
                    end
                else
                    push!(tlist, (_lower_dag_node!(ir, tid, memo, def_map, uses), IR_EMPTY))
                end
            else
                push!(tlist, (_ir_lit(mag_c), _lower_dag_node!(ir, tid, memo, def_map, uses)))
            end
        end
        has_trailing = false
        trailing_c = LIT_ZERO
        if !lit_iszero(nd.num)
            if length(pos) == 1 && length(neg) == 1
                has_trailing = true
                trailing_c = nd.num
            elseif lit_isnegreal(nd.num)
                isempty(neg) ? push!(neg, (_ir_lit(lit_neg(nd.num)), IR_EMPTY)) : push!(pos, (_ir_lit(nd.num), IR_EMPTY))
            else
                push!(pos, (_ir_lit(nd.num), IR_EMPTY))
            end
        end
        acc = if length(pos) == 1 && length(neg) == 1
            (a, b), (c, d) = pos[1], neg[1]
            (!_ir_is_none(b) && !_ir_is_none(d)) ? _add_op!(ir, OP_MULMULSUB, a, b, c, d) :
                !_ir_is_none(b) ? mulsub!(ir, a, b, c) :
                !_ir_is_none(d) ? submul!(ir, c, d, a) : sub!(ir, a, c)
        elseif length(neg) == 1 && !isempty(pos)
            a = sum_products!(ir, pos); (c, d) = neg[1]
            !_ir_is_none(d) ? submul!(ir, c, d, a) : sub!(ir, a, c)
        elseif length(pos) == 1 && !isempty(neg)
            c = sum_products!(ir, neg); (a, b) = pos[1]
            !_ir_is_none(b) ? mulsub!(ir, a, b, c) : sub!(ir, a, c)
        else
            sub!(ir, sum_products!(ir, pos), sum_products!(ir, neg))
        end
        if has_trailing
            lit_isnegreal(trailing_c) ? sub!(ir, acc, _ir_lit(lit_neg(trailing_c))) : add!(ir, acc, _ir_lit(trailing_c))
        else
            acc
        end
    end
    return memo[iid] = val
end

@inline function _assign_ir_output!(
        ir::IntermediateRepresentation,
        slot::Int, val::IRArg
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
    def_map = IdMap{Expression}()
    for (lhs, rhs) in defs
        def_map[Int(lhs.expr_id)] = rhs
    end
    for (k, v) in subexpressions
        def_map[Int(k.id)] = v
    end
    counts = _count_dag_uses(exs, def_map)
    ir = _lower_ir(exs, defs, def_map, output_dim, _ProductOrder(counts, false))
    if optimize_products && length(ir) >= 16 &&
            any(id -> _can_reorder_product(_node(Int32(id)), counts), keys(counts))
        ordered = _lower_ir(exs, defs, def_map, output_dim, _ProductOrder(counts, true))
        length(ordered) < length(ir) && return ordered
    end
    return ir
end

function _lower_ir(exs, defs, def_map, output_dim, uses)
    ir = IntermediateRepresentation(output_dim)
    memo = IdMap{IRArg}()
    for (lhs, rhs) in defs
        get(uses.counts, Int(lhs.expr_id), 0) > 0 || continue
        memo[Int(lhs.expr_id)] = _lower_dag_node!(ir, rhs.id, memo, def_map, uses)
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
        fwd_entries::Vector{Tuple{Int, Int}}, out_ref_by_eq::Vector{IRArg}
    )
    needed = falses(primal_len)
    for (i, _) in fwd_entries
        ref = out_ref_by_eq[i]
        (ref.kind === IR_REF && dep_x[Int(ref.ref)]) && (needed[Int(ref.ref)] = true)
    end
    @inbounds for idx in primal_len:-1:1
        needed[idx] || continue
        stmt = ir.statements[idx]
        for k in 1:arity(stmt.op)
            should_use_index_not_reference(stmt.op, k) && continue
            arg = stmt.args[k]
            arg.kind === IR_REF && dep_x[Int(arg.ref)] && (needed[Int(arg.ref)] = true)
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
# gives the sign and `p_k::IRArg` gives the magnitude partial (only emitted if `k_i != 0`).
@noinline function _ir_local_partials!(
        ir::IntermediateRepresentation, op::OpType, o_ref::IRStatementRef,
        a::IRArg, b::IRArg, d::IRArg, e::IRArg,
        ka::Int, kb::Int, kd::Int, ke::Int,
    )
    o_arg = _ir_ref(o_ref)
    z = (1, IR_EMPTY)
    if op === OP_IDENTITY
        return (1, (1, IR_ONE), z, z, z)
    elseif op === OP_NEG
        return (1, (-1, IR_ONE), z, z, z)
    elseif op === OP_ADD
        return (2, (1, IR_ONE), (1, IR_ONE), z, z)
    elseif op === OP_SUB
        return (2, (1, IR_ONE), (-1, IR_ONE), z, z)
    elseif op === OP_ADD3
        return (3, (1, IR_ONE), (1, IR_ONE), (1, IR_ONE), z)
    elseif op === OP_ADD4
        return (4, (1, IR_ONE), (1, IR_ONE), (1, IR_ONE), (1, IR_ONE))
    elseif op === OP_MUL
        return (2, (1, b), (1, a), z, z)
    elseif op === OP_MULADD
        return (3, (1, b), (1, a), (1, IR_ONE), z)
    elseif op === OP_MULSUB
        return (3, (1, b), (1, a), (-1, IR_ONE), z)
    elseif op === OP_SUBMUL
        return (3, (-1, b), (-1, a), (1, IR_ONE), z)
    elseif op === OP_MULMULADD
        return (4, (1, b), (1, a), (1, e), (1, d))
    elseif op === OP_MULMULSUB
        return (4, (1, b), (1, a), (-1, e), (-1, d))
    elseif op === OP_MUL3
        da = ka != 0 ? mul!(ir, b, d) : IR_EMPTY
        db = kb != 0 ? mul!(ir, a, d) : IR_EMPTY
        dd = kd != 0 ? mul!(ir, a, b) : IR_EMPTY
        return (3, (1, da), (1, db), (1, dd), z)
    elseif op === OP_MUL4
        ab = (kd != 0 || ke != 0) ? mul!(ir, a, b) : IR_EMPTY
        de = (ka != 0 || kb != 0) ? mul!(ir, d, e) : IR_EMPTY
        return (
            4, (1, ka != 0 ? mul!(ir, b, de) : IR_EMPTY),
            (1, kb != 0 ? mul!(ir, a, de) : IR_EMPTY),
            (1, kd != 0 ? mul!(ir, ab, e) : IR_EMPTY),
            (1, ke != 0 ? mul!(ir, ab, d) : IR_EMPTY),
        )
    elseif op === OP_DIV
        inv_b = _add_op!(ir, OP_INV, b)
        db = kb != 0 ? neg!(ir, mul!(ir, o_arg, inv_b)) : IR_EMPTY
        return (2, (1, inv_b), (1, db), z, z)
    elseif op === OP_POW
        da = if ka != 0
            bm1 = b.kind === IR_LIT ? _ir_lit(lit_sub(b.lit, LIT_ONE)) : sub!(ir, b, IR_ONE)
            mul!(ir, b, pow!(ir, a, bm1))
        else
            IR_EMPTY
        end
        db = kb != 0 ? mul!(ir, o_arg, _add_op!(ir, OP_LOG, a)) : IR_EMPTY
        return (2, (1, da), (1, db), z, z)
    else
        # Unary & OP_POW_INT: single active argument `a`
        ka == 0 && return (1, z, z, z, z)
        da = if op === OP_SQR
            add!(ir, a, a)
        elseif op === OP_CB
            mul!(ir, IR_THREE, sqr!(ir, a))
        elseif op === OP_POW_INT
            k = _lit_as_int(b.lit)
            k == 2 ? add!(ir, a, a) : mul!(ir, _ir_lit(_lit_int(k)), pow!(ir, a, k - Int64(1)))
        elseif op === OP_INV
            neg!(ir, sqr!(ir, o_arg))
        elseif op === OP_INVSQR
            mul!(ir, IR_MTWO, div!(ir, o_arg, a))
        elseif op === OP_SIN
            _add_op!(ir, OP_COS, a)
        elseif op === OP_COS
            neg!(ir, _add_op!(ir, OP_SIN, a))
        elseif op === OP_TAN
            add!(ir, IR_ONE, sqr!(ir, o_arg))
        elseif op === OP_ASIN
            _add_op!(ir, OP_INV, _add_op!(ir, OP_SQRT, sub!(ir, IR_ONE, sqr!(ir, a))))
        elseif op === OP_ACOS
            neg!(ir, _add_op!(ir, OP_INV, _add_op!(ir, OP_SQRT, sub!(ir, IR_ONE, sqr!(ir, a)))))
        elseif op === OP_SINH
            _add_op!(ir, OP_COSH, a)
        elseif op === OP_COSH
            _add_op!(ir, OP_SINH, a)
        elseif op === OP_TANH
            sub!(ir, IR_ONE, sqr!(ir, o_arg))
        elseif op === OP_EXP
            o_arg
        elseif op === OP_LOG
            _add_op!(ir, OP_INV, a)
        elseif op === OP_SQRT
            _add_op!(ir, OP_INV, add!(ir, o_arg, o_arg))
        elseif op === OP_ATAN
            _add_op!(ir, OP_INV, add!(ir, IR_ONE, sqr!(ir, a)))
        elseif op === OP_ASINH
            _add_op!(ir, OP_INV, _add_op!(ir, OP_SQRT, add!(ir, IR_ONE, sqr!(ir, a))))
        elseif op === OP_ACOSH
            _add_op!(
                ir, OP_INV, mul!(
                    ir,
                    _add_op!(ir, OP_SQRT, sub!(ir, a, IR_ONE)),
                    _add_op!(ir, OP_SQRT, add!(ir, a, IR_ONE))
                )
            )
        elseif op === OP_ATANH
            _add_op!(ir, OP_INV, sub!(ir, IR_ONE, sqr!(ir, a)))
        elseif op === OP_CBRT
            _add_op!(ir, OP_INV, mul!(ir, IR_THREE, sqr!(ir, o_arg)))
        elseif op === OP_LOG1P
            _add_op!(ir, OP_INV, add!(ir, IR_ONE, a))
        else # OP_EXPM1
            _add_op!(ir, OP_EXP, a)
        end
        return (1, (1, da), z, z, z)
    end
end

# One key for the derivative of node or variable `key` in the direction of color `c`.
@inline _color_key(c::Int, key::Int, ncolors::Int) = key * (ncolors + 1) + c

function _emit_forward_ad_ir!(
        ir::IntermediateRepresentation, primal_len::Int, dep_x::BitVector, fwd_needed::BitVector,
        var_sym_to_idx::Dict{Symbol, Int}, col_color::Vector{Int}, nfwd::Int,
        fwd_entries::Vector{Tuple{Int, Int}}, out_ref_by_eq::Vector{IRArg}, odim::Int,
    )
    n = length(col_color)
    tang = IdMap{IRArg}()
    nwords = cld(nfwd, 64)
    node_cmask = zeros(UInt64, nwords, primal_len)
    var_cmask = zeros(UInt64, nwords, n)
    for j in 1:n
        c = col_color[j]
        if c > 0
            tang[_color_key(c, -j, nfwd)] = IR_ONE
            var_cmask[((c - 1) >> 6) + 1, j] |= (UInt64(1) << ((c - 1) & 63))
        end
    end

    @inline function _key_of(arg::IRArg)::Int
        if arg.kind === IR_REF
            ri = Int(arg.ref)
            return (dep_x[ri] && fwd_needed[ri]) ? ri : 0
        elseif arg.kind === IR_SYM
            j = get(var_sym_to_idx, arg.sym, 0)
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
            acc = IR_EMPTY
            # Accumulate positive terms first so `d - a*b` fuses into `submul!` cleanly
            for pass in 1:2
                want = pass == 1 ? 1 : -1
                for k in 1:n_act
                    s, pk = ps[k]
                    (s == want && keys4[k] != 0 && !_ir_is_none(pk)) || continue
                    tk = get(tang, _color_key(c, keys4[k], nfwd), IR_EMPTY)
                    _ir_is_none(tk) && continue
                    acc = want == 1 ? muladd!(ir, pk, tk, acc) : submul!(ir, pk, tk, acc)
                end
            end
            _ir_is_none(acc) || (tang[_color_key(c, idx, nfwd)] = acc)
        end
    end

    for (i, j) in fwd_entries
        ref = out_ref_by_eq[i]
        val = if ref.kind === IR_REF
            get(tang, _color_key(col_color[j], Int(ref.ref), nfwd), IR_EMPTY)
        elseif ref.kind === IR_SYM && get(var_sym_to_idx, ref.sym, 0) == j
            IR_ONE
        else
            IR_EMPTY
        end
        (_ir_is_none(val) || _ir_is_zero(val)) && continue
        _assign_ir_output!(ir, odim + (j - 1) * odim + i, val)
    end
    return ir
end

@noinline function _acc_adj_ir!(
        ir::IntermediateRepresentation,
        adj::IdMap{IRArg}, ncolors::Int,
        node_colors::Vector{Vector{Int}},
        c::Int, key::Int, s::Int,
        g::IRArg, p::IRArg,
    )
    (key == 0 || _ir_is_none(g) || _ir_is_none(p) || _ir_is_zero(g) || _ir_is_zero(p)) && return nothing
    adj_key = _color_key(c, key, ncolors)
    cur = get(adj, adj_key, IR_EMPTY)
    if _ir_is_none(cur) && key > 0
        push!(node_colors[key], c)
    end
    adj[adj_key] = s == 1 ? muladd!(ir, g, p, cur) : submul!(ir, g, p, cur)
    return nothing
end

function _emit_reverse_ad_ir!(
        ir::IntermediateRepresentation, primal_len::Int, rev_dep_x::BitVector,
        rev_col_mask::Vector{UInt64}, var_sym_to_idx::Dict{Symbol, Int}, row_color::Vector{Int},
        rev_entries::Vector{Tuple{Int, Int}}, primal_assignments::Vector{Tuple{Int, IRArg}},
        odim::Int,
    )
    adj = IdMap{IRArg}()
    ncolors = maximum(row_color; init = 0)
    node_colors = [Int[] for _ in 1:primal_len]

    @inline function _key_of(arg::IRArg)::Int
        if arg.kind === IR_REF
            ri = Int(arg.ref)
            return rev_dep_x[ri] ? ri : 0
        elseif arg.kind === IR_SYM
            j = get(var_sym_to_idx, arg.sym, 0)
            if j > 0 && (rev_col_mask[((j - 1) >> 6) + 1] & (UInt64(1) << ((j - 1) & 63))) != 0
                return -j
            end
        end
        return 0
    end

    for (eq_idx, ref) in primal_assignments
        c = row_color[eq_idx]
        c > 0 || continue
        if ref.kind === IR_REF && rev_dep_x[Int(ref.ref)]
            _acc_adj_ir!(ir, adj, ncolors, node_colors, c, Int(ref.ref), 1, IR_ONE, IR_ONE)
        elseif ref.kind === IR_SYM
            k = _key_of(ref)
            k != 0 && _acc_adj_ir!(ir, adj, ncolors, node_colors, c, k, 1, IR_ONE, IR_ONE)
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
            g = adj[_color_key(c, idx, ncolors)]
            for k in 1:n_act
                s, pk = ps[k]
                _acc_adj_ir!(ir, adj, ncolors, node_colors, c, keys4[k], s, g, pk)
            end
        end
    end

    for (i, j) in rev_entries
        val = get(adj, _color_key(row_color[i], -j, ncolors), IR_EMPTY)
        (_ir_is_none(val) || _ir_is_zero(val)) && continue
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
            if arg.kind === IR_REF
                ri = Int(arg.ref)
                if dep_x[ri] && fwd_needed[ri]
                    for w in 1:nwords
                        node_cmask[w, idx] |= node_cmask[w, ri]
                    end
                end
            elseif arg.kind === IR_SYM
                j = get(var_sym_to_idx, arg.sym, 0)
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
        row_color::Vector{Int}, nrev::Int, primal_assignments::Vector{Tuple{Int, IRArg}},
    )
    nrev == 0 && return 0
    nwords = cld(nrev, 64)
    node_cmask = zeros(UInt64, nwords, primal_len)
    @inbounds for (eq_idx, ref) in primal_assignments
        c = row_color[eq_idx]
        if c > 0 && ref.kind === IR_REF && rev_dep_x[Int(ref.ref)]
            node_cmask[((c - 1) >> 6) + 1, Int(ref.ref)] |= (UInt64(1) << ((c - 1) & 63))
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
            if arg.kind === IR_REF && rev_dep_x[Int(arg.ref)]
                ri = Int(arg.ref)
                for w in 1:nwords
                    node_cmask[w, ri] |= node_cmask[w, idx]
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
        in_arena::Bool = false,
    )
    mode in (:auto, :forward, :reverse, :bicolored) ||
        throw(ArgumentError("AD mode must be :auto, :forward, :reverse, or :bicolored"))

    odim, n = length(exprs), length(vars)
    ir = primal_ir === nothing ?
        (in_arena ? _best_ir_in_arena(exprs, vars; defs, output_dim = odim) : _best_ir(exprs, vars; defs, output_dim = odim)) :
        IntermediateRepresentation(
            copy(primal_ir.statements), copy(primal_ir.assignments),
            odim, primal_ir.use_vn ? copy(primal_ir.vn) : _IRVN(), true
        )

    primal_len = length(ir.statements)
    n == 0 && return ir
    var_sym_to_idx = Dict{Symbol, Int}()
    for (j, v) in enumerate(vars)
        var_sym_to_idx[Symbol(v)] = j
    end

    nwords = cld(n, 64)
    dep_masks = zeros(UInt64, nwords, primal_len)
    dep_x = falses(primal_len)
    @inbounds for idx in 1:primal_len
        stmt = ir.statements[idx]
        for k in 1:arity(stmt.op)
            should_use_index_not_reference(stmt.op, k) && continue
            arg = stmt.args[k]
            if arg.kind === IR_REF
                ri = Int(arg.ref)
                for w in 1:nwords
                    dep_masks[w, idx] |= dep_masks[w, ri]
                end
            elseif arg.kind === IR_SYM
                j = get(var_sym_to_idx, arg.sym, 0)
                j > 0 && (dep_masks[((j - 1) >> 6) + 1, idx] |= (UInt64(1) << ((j - 1) & 63)))
            end
        end
        for w in 1:nwords
            dep_masks[w, idx] != 0 && (dep_x[idx] = true; break)
        end
    end

    sp = falses(odim, n)
    out_ref_by_eq = fill(IR_EMPTY, odim)
    @inbounds for (eq_idx, ref) in ir.assignments
        out_ref_by_eq[eq_idx] = ref
        if ref.kind === IR_REF && dep_x[Int(ref.ref)]
            ri = Int(ref.ref)
            for w in 1:nwords
                m = dep_masks[w, ri]; base = (w - 1) << 6
                while m != 0
                    sp[eq_idx, base + trailing_zeros(m) + 1] = true
                    m &= m - UInt64(1)
                end
            end
        elseif ref.kind === IR_SYM
            j = get(var_sym_to_idx, ref.sym, 0)
            j > 0 && (sp[eq_idx, j] = true)
        end
    end

    nnz_entries = Tuple{Int, Int}[]
    for j in 1:n, i in 1:odim
        sp[i, j] && push!(nnz_entries, (i, j))
    end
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
            bi_fe, bi_re = Tuple{Int, Int}[], Tuple{Int, Int}[]
            for (i, j) in nnz_entries
                push!(req_f[i, j] ? bi_fe : bi_re, (i, j))
            end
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

    if nfwd > 0
        fwd_needed = _ir_fwd_needed(ir, primal_len, dep_x, fwd_entries, out_ref_by_eq)
        _emit_forward_ad_ir!(
            ir, primal_len, dep_x, fwd_needed, var_sym_to_idx, col_color, nfwd,
            fwd_entries, out_ref_by_eq, odim
        )
    end
    if nrev > 0
        rev_dep_x, rev_col_mask = _ir_rev_dep_x(dep_masks, primal_len, rev_entries)
        _emit_reverse_ad_ir!(
            ir, primal_len, rev_dep_x, rev_col_mask, var_sym_to_idx, row_color,
            rev_entries, primal_assignments, odim
        )
    end
    return ir
end

# `IntermediateRepresentation` stores `IRArg`s whose non-inline `LitVal`s reference the
# active `DAGArena`'s `_BigLitPool`. When returning an `IntermediateRepresentation` out
# of a scratch `with_arena()` block, promote only the surviving big literals into `dst`
# (zero cost when `src.big_literals === nothing`).
@inline function _promote_ir_arg(a::IRArg, src::DAGArena, dst::DAGArena)::IRArg
    (a.kind === IR_LIT && a.lit.tag > LIT_CF64) || return a
    new_lit = _promote_lit(a.lit, src, dst)
    return new_lit === a.lit ? a : _ir_lit(new_lit)
end

@noinline function _promote_ir_literals!(
        ir::IntermediateRepresentation, src::DAGArena, dst::DAGArena
    )::IntermediateRepresentation
    changed = false
    stmts = ir.statements
    @inbounds for i in eachindex(stmts)
        st = stmts[i]
        a1 = _promote_ir_arg(st.args[1], src, dst)
        a2 = _promote_ir_arg(st.args[2], src, dst)
        a3 = _promote_ir_arg(st.args[3], src, dst)
        a4 = _promote_ir_arg(st.args[4], src, dst)
        if a1 !== st.args[1] || a2 !== st.args[2] || a3 !== st.args[3] || a4 !== st.args[4]
            stmts[i] = IRStatement(st.op, st.target, (a1, a2, a3, a4))
            changed = true
        end
    end
    assigns = ir.assignments
    @inbounds for i in eachindex(assigns)
        slot, a = assigns[i]
        a2 = _promote_ir_arg(a, src, dst)
        if a2 !== a
            assigns[i] = (slot, a2)
            changed = true
        end
    end
    if changed && !isempty(ir.vn)
        known = Int[i for (_, i) in ir.vn]
        empty!(ir.vn)
        for i in known
            st = stmts[i]
            ir.vn[operation_hash(st.op, ordered_args(st.op, st.args))] = i
        end
    end
    return ir
end

function _with_arena_ir(f::F) where {F}
    dst = _current_arena()
    ir, src = with_arena() do
        (f(), _current_arena())
    end
    return src.big_literals === nothing ? ir : @cold(_promote_ir_literals!(ir, src, dst))::IntermediateRepresentation
end
