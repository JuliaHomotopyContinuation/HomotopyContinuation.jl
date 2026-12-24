# The host copies code units. Julia reads the numbers and expands the
# polynomial. No eval, macros, symbolic compiler or Julia runtime in the page.
const MAX_TEXT = 65536
const MAX_DEPTH = 32
const input = zeros(UInt8, MAX_TEXT)
mutable struct Cursor
    i::Int
    n::Int
    error::Int32
    parameters::Vector{Char}
    work::Int
end
function put_char(i::Int32, c::Int32)
    0 <= i < MAX_TEXT || return Int32(-10)
    input[i + 1] = c == 0x2212 ? 0x2d : 1 <= c <= 127 ? UInt8(c) : 0xff
    return Int32(0)
end

# Use two bits per exponent. Only 20 of the 64 indices have total degree ≤ 3.
power_at(k, j) = (k >> (2j - 2)) & 3
degree_of(k) = power_at(k, 1) + power_at(k, 2) + power_at(k, 3)
const terms = [k for k in 0:63 if degree_of(k) <= 3]
const families = [filter(k -> k < 4^n, terms) for n in 1:3]
# Terms store (variable id, exponent) pairs in canonical order. Parameter
# products cannot follow the straight coefficient path of a prepared family.
const Powers = Vector{Tuple{Int, Int}}
struct Term
    powers::Powers
    parameter::Int
    value::ComplexF64
end
const Row = Vector{Term}
function fail!(s, status)
    s.error == 0 && (s.error = Int32(status))
    s.i = s.n + 1
    return Row()
end
constant(x) = iszero(x) ? Row() : Term[Term(Powers(), 0, x)]
function addterm!(s, out, powers, parameter, value)
    iszero(value) && return out
    # Charge for comparisons as well as products. Reject explosive expansions
    # before they exhaust the browser's memory.
    s.work -= length(out) + 1
    s.work < 0 && return fail!(s, -33)
    for k in eachindex(out)
        t = out[k]
        if t.parameter == parameter && t.powers == powers
            value += t.value
            isfinite(value) || return fail!(s, -15)
            if iszero(value)
                out[k] = last(out)
                pop!(out)
            else
                out[k] = Term(powers, parameter, value)
            end
            return out
        end
    end
    isfinite(value) || return fail!(s, -15)
    push!(out, Term(powers, parameter, value))
    return out
end
function product(s, p, q)
    out = Row()
    for a in p, b in q
        a.parameter > 0 && b.parameter > 0 && return fail!(s, -25)
        powers = copy(a.powers)
        degree = 0
        for (j, d) in powers
            degree += d
        end
        for (j, d) in b.powers
            degree += d
            degree <= typemax(Int32) || return fail!(s, -14)
            k = 1
            while k <= length(powers) && powers[k][1] < j
                k += 1
            end
            if k <= length(powers) && powers[k][1] == j
                powers[k] = (j, powers[k][2] + d)
            else
                insert!(powers, k, (j, d))
            end
        end
        addterm!(s, out, powers, a.parameter + b.parameter, a.value * b.value)
        s.error == 0 || return Row()
    end
    return out
end
function combine!(s, p, q, sign)
    for t in q
        addterm!(s, p, t.powers, t.parameter, sign * t.value)
        s.error == 0 || return Row()
    end
    return p
end
raw(s) = s.i <= s.n ? Char(input[s.i]) : '\0'
function token(s)
    while raw(s) in (' ', '\r', '\t', '\v', '\f')
        s.i += 1
    end
    return raw(s)
end
function eat(s, c)
    token(s) == c || return false
    s.i += 1
    return true
end
digit(c) = '0' <= c <= '9'
function literal(s)
    a = s.i
    while digit(raw(s))
        s.i += 1
    end
    if raw(s) == '.'
        s.i += 1
        while digit(raw(s))
            s.i += 1
        end
    end
    if raw(s) in ('e', 'E')
        s.i += 1
        raw(s) in ('+', '-') && (s.i += 1)
        while digit(raw(s))
            s.i += 1
        end
    end
    a < s.i || return NaN
    x = tryparse(Float64, String(input[a:(s.i - 1)]))
    return x === nothing ? NaN : x
end
# Parse one expression tree at a time. Children precede their parent, so
# lowering needs no recursion even for a long sum or product.
@enum Operation::UInt8 LITERAL IMAGINARY VARIABLE PARAMETER ADD SUB MUL DIV POW NEG
struct ExprNode
    op::Operation
    left::Int
    right::Int
    value::Float64
end
function leaf!(tree, value)
    push!(tree, ExprNode(LITERAL, 0, 0, value))
    return length(tree)
end
function branch!(tree, op, left, right = 0)
    push!(tree, ExprNode(op, left, right, 0))
    return length(tree)
end
function syntax_error!(s, code)
    fail!(s, code)
    return 0
end
const _RESERVED_WORDS = (
    "sin", "cos", "tan", "exp", "log", "sqrt", "cbrt", "abs",
    "asin", "acos", "atan", "sinh", "cosh", "tanh", "pi", "im", "inf", "nan",
)

function _matches_reserved_word(s)
    start = s.i
    stop = start
    while stop <= s.n && UInt8('a') <= input[stop] <= UInt8('z')
        stop += 1
    end
    len = stop - start
    len < 2 && return false
    for w in _RESERVED_WORDS
        ncodeunits(w) == len || continue
        same = true
        for k in 1:len
            if input[start + k - 1] != codeunit(w, k)
                same = false
                break
            end
        end
        same && return true
    end
    return false
end

function atom(s, tree, depth)
    c = token(s)
    if c == '('
        depth < MAX_DEPTH || return syntax_error!(s, -16)
        s.i += 1
        a = expression(s, tree, depth + 1)
        eat(s, ')') || return syntax_error!(s, -17)
        return a
    elseif 'a' <= c <= 'z' && c != 'e'
        _matches_reserved_word(s) && return syntax_error!(s, -12)
        s.i += 1
        c == 'i' && return branch!(tree, IMAGINARY, 0)
        for j in eachindex(s.parameters)
            if c == s.parameters[j]
                return branch!(tree, PARAMETER, j)
            end
        end
        id = c == 'x' ? 1 : c == 'y' ? 2 : c == 'z' ? 3 : Int(c) - 93
        if c == 'x' && digit(raw(s))
            raw(s) == '0' && return syntax_error!(s, -12)
            index = 0
            while digit(raw(s))
                index = 10index + Int(raw(s)) - 48
                index <= typemax(Int32) - 26 || return syntax_error!(s, -12)
                s.i += 1
            end
            id = 26 + index
        end
        return branch!(tree, VARIABLE, id)
    end
    x = literal(s)
    isfinite(x) || return syntax_error!(s, -12)
    return leaf!(tree, x)
end
function factor(s, tree, depth)
    sign = 1
    while token(s) in ('+', '-')
        raw(s) == '-' && (sign = -sign)
        s.i += 1
    end
    a = atom(s, tree, depth)
    d = 1
    stars = token(s) == '*' && s.i < s.n && input[s.i + 1] == 0x2a
    if stars || eat(s, '^')
        stars && (s.i += 2)
        token(s)
        x = literal(s)
        0 <= x <= typemax(Int32) && isinteger(x) || return syntax_error!(s, -13)
        d = Int(x)
    end
    d != 1 && (a = branch!(tree, POW, a, d))
    return sign == 1 ? a : branch!(tree, NEG, a)
end
function term(s, tree, depth)
    p = factor(s, tree, depth)
    while true
        if eat(s, '/')
            p = branch!(tree, DIV, p, factor(s, tree, depth))
        elseif eat(s, '*') || token(s) == '(' || 'a' <= token(s) <= 'z'
            p = branch!(tree, MUL, p, factor(s, tree, depth))
        else
            return p
        end
    end
    return
end
function expression(s, tree, depth)::Int
    p = term(s, tree, depth)
    while token(s) in ('+', '-')
        op = raw(s) == '-' ? SUB : ADD
        s.i += 1
        p = branch!(tree, op, p, term(s, tree, depth))
    end
    return p
end
function parse_equation(s)
    tree = ExprNode[]
    root = expression(s, tree, 0)
    eat(s, '=') && branch!(tree, SUB, root, expression(s, tree, 0))
    return tree
end

# Coefficient homotopies need a common monomial basis at both ends.
# Normalize the tree once, before preparing the standard interpreter.
function coefficient_row(s, tree)
    values = Row[]
    for node in tree
        op, l, r = node.op, node.left, node.right
        if op == LITERAL
            p = constant(node.value)
        elseif op == IMAGINARY
            p = constant(im)
        elseif op == VARIABLE
            p = Term[Term([(l, 1)], 0, 1)]
        elseif op == PARAMETER
            p = Term[Term(Powers(), l, 1)]
        elseif op == POW
            a = values[l]
            p = constant(1)
            while r > 0 && s.error == 0
                isodd(r) && (p = product(s, p, a))
                r >>= 1
                r > 0 && (a = product(s, a, a))
            end
        elseif op == NEG
            p = product(s, constant(-1), values[l])
        elseif op == DIV
            q = values[r]
            length(q) == 1 && isempty(q[1].powers) && q[1].parameter == 0 && !iszero(q[1].value) ||
                return fail!(s, -18)
            denom = q[1].value
            p = Term[Term(t.powers, t.parameter, t.value / denom) for t in values[l]]
        elseif op == MUL
            p = product(s, values[l], values[r])
        else
            p = combine!(s, values[l], values[r], op == ADD ? 1 : -1)
        end
        s.error == 0 || return Row()
        push!(values, p)
    end
    return last(values)
end

const variables = [1, 2, 3]
const equation_index = Ref(0)
function read_rows!(rows, names, len, parameters)
    equation_index[] = 0
    0 <= len <= MAX_TEXT || return Int32(-10)
    s = Cursor(1, Int(len), 0, parameters, 8_000_000)
    while token(s) != '\0'
        (eat(s, ';') || eat(s, '\n')) && continue
        equation_index[] = length(rows) + 1
        tree = parse_equation(s)
        s.error == 0 || return s.error
        p = coefficient_row(s, tree)
        s.error == 0 || return s.error
        token(s) in ('\0', ';', '\n') || return Int32(-19)
        used = false
        for t in p, (id, d) in t.powers
            used = true
            id in names && continue
            k = 1
            while k <= length(names) && names[k] < id
                k += 1
            end
            insert!(names, k, id)
        end
        used || return Int32(-20)
        push!(rows, p)
    end
    equation_index[] = 0
    return Int32(0)
end

function unit_power(n, j, d)
    a = zeros(Int, n)
    a[j] = d
    return a
end
function include_power!(powers, first, v)
    for k in first:length(powers)
        powers[k] == v && return k
    end
    push!(powers, v)
    return length(powers)
end

# Keep the original cubic coefficient order when possible. Other systems
# need only the input terms, total-degree starts and linear mixing terms.
function configure!(rows, names)
    n = length(names)
    maxdegree = 1
    count = 0
    for row in rows, t in row
        degree = 0
        for (id, d) in t.powers
            degree += d
        end
        maxdegree = max(degree, maxdegree)
        count += 1
    end
    # Bound workspace size before allocating dense Jacobians or term storage.
    # Include all possible linear coefficients in slice rows. For the other
    # rows a cyclic coupling suffices to mix otherwise independent variables.
    m = length(rows)
    n * (2count + 3m + (n - m) * (n + 1)) <= 2_000_000 && n * n <= 100_000 || return Int32(-33)
    resize!(variables, n)
    copyto!(variables, names)
    if n <= 3 && maxdegree <= 3
        active[] = systems[n]
        dimension[] = n
        return Int32(0)
    end
    powers = Vector{Int}[]
    offsets = Int[1]
    for i in 1:n
        first = offsets[i]
        push!(powers, zeros(Int, n))
        if i <= length(rows)
            push!(powers, unit_power(n, i, 1))
            n > 1 && push!(powers, unit_power(n, mod(i, n) + 1, 1))
            for t in rows[i]
                v = exponent_vector(t, names)
                include_power!(powers, first, v)
                include_power!(powers, first, unit_power(n, i, sum(v)))
            end
        else
            for j in 1:n
                push!(powers, unit_power(n, j, 1))
            end
        end
        push!(offsets, length(powers) + 1)
    end
    activate(Support(powers, offsets))
    return Int32(0)
end
function exponent_vector(t, names)
    v = zeros(Int, length(names))
    for (id, d) in t.powers
        for j in eachindex(names)
            names[j] == id && (v[j] = d)
        end
    end
    return v
end
function pack_rows!(dest, rows, names, block)
    fill!(dest, 0)
    a = active[].support
    for i in eachindex(rows), t in rows[i]
        t.parameter == block || continue
        v = exponent_vector(t, names)
        for k in slots(a, i)
            a.powers[k] == v && (dest[k] = t.value; break)
        end
    end
    return
end

function read_system(len::Int32)
    rows = Row[]
    names = Int[]
    status = read_rows!(rows, names, len, Char[])
    status < 0 && return status
    isempty(rows) && return Int32(-11)
    length(names) == length(rows) || return Int32(-21)
    status = configure!(rows, names)
    status < 0 && return status
    pack_rows!(active[].q, rows, names, 0)
    return Int32(length(names))
end
