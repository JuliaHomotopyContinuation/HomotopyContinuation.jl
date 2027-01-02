# Taylor coefficients as ordinary programs. Coefficient `r` of an instruction is a sum of
# products of coefficients of its operands, so every pass is a program on a flat tape. The
# executors of the values and the Jacobian run it: `_exec_fused!` for hardware floats,
# `execute_instructions!` for all other numbers and for transcendental operations.

const TAYLOR_MAX_ORDER = 4

# `fused` is used if `runs` is empty.
struct _RowProgram
    fused::_FusedProgram
    instructions::Vector{Instruction}
    runs::Vector{OpRun}
    polynomial::Bool
end

# `inputs[r + 1, j]` is the slot of coefficient `r` of input column `j` (0 = absent).
struct _RowPlan
    programs::Vector{_RowProgram}
    inputs::Matrix{Int32}
    outputs::Matrix{Int32}
    highest::Matrix{Int32} # coefficient `K` found by pass `K`, before `x_K` is known
    constants::fieldtype(InstructionSequence, :constants)
    slope_offset::Int
    slots::Int
    # Slots of the base and the exponent of each power whose exponent is not a constant of
    # the sequence, in the form of `outputs` and `highest`.
    power_series::Matrix{Int32}
    power_highest::Matrix{Int32}
    exponents::Vector{BigFloat} # the exponents that the programs take as known, or none
end

struct _RowTape{T}
    key::Tuple{Int, Int, Bool, Bool} # series order, parameter degree, uniform slopes, both rows
    plan::_RowPlan
    programs::Vector{_RowProgram}
    constants::Vector{ComplexF64}
    tape::Vector{T}
    offset::Int
    slope_tag::Base.RefValue{Tuple{UInt, Int}}
end

const _ROW_REF_BASE = 10^8

# Operations in terms of new columns. `OP_IDENTITY` can select the value or the higher
# coefficients of its operand. For the other functions with a derivative `y' = x' h`, inputs
# 3 and 4 are the columns of `x` and `h`.
const _ROW_VALUE = Int32(1)
const _ROW_HIGHER = Int32(2)

mutable struct _RowExpansion
    const instructions::Vector{Instruction}
    const constants::fieldtype(InstructionSequence, :constants)
    const constant_columns::Vector{Int32}
    const pairs::Dict{Tuple{Int32, Bool}, Tuple{Int32, Int32}}
    const power_columns::Vector{Int32} # base and exponent of each power without a constant exponent
    const exponents::Vector{BigFloat}
    columns::Int32
end
_new_column!(E::_RowExpansion) = (E.columns += Int32(1))
function _define!(E::_RowExpansion, o::Int32, op::OpType, a::Int32, b::Int32 = Int32(0), c::Int32 = Int32(0), d::Int32 = Int32(0))
    push!(E.instructions, Instruction((a, b, c, d), op, o))
    return o
end
_column!(E::_RowExpansion, op::OpType, a::Int32, b::Int32 = Int32(0), c::Int32 = Int32(0), d::Int32 = Int32(0)) =
    _define!(E, _new_column!(E), op, a, b, c, d)
function _constant!(E::_RowExpansion, @nospecialize(value::Number))
    for i in eachindex(E.constants)
        E.constants[i] == value && return E.constant_columns[i]
    end
    push!(E.constants, value)
    push!(E.constant_columns, _new_column!(E))
    return E.constant_columns[end]
end

function _expand_integer_power!(E::_RowExpansion, base::Int32, k::Int, o::Int32)
    k == 0 && return _define!(E, o, OP_IDENTITY, _constant!(E, 1))
    k < 0 && (base = _column!(E, OP_INV, base))
    k = abs(k)
    acc = Int32(0)
    while true
        isodd(k) && (acc = acc == 0 ? base : _column!(E, OP_MUL, acc, base))
        k >>= 1
        k == 0 && break
        base = _column!(E, OP_SQR, base)
    end
    return _define!(E, o, OP_IDENTITY, acc)
end

# The function `a^b` as its Taylor polynomial at the value `v` of `a`. `root` is `v^(b - m)`
# with `m <= b`, so a zero value makes only those coefficients singular that are.
function _expand_real_power!(E::_RowExpansion, a::Int32, v::Int32, root::Int32, b::Rational{BigInt}, m::Int, o::Int32)
    top = min(m, TAYLOR_MAX_ORDER)
    powers = zeros(Int32, TAYLOR_MAX_ORDER + 1)
    powers[top + 1] = m == top ? root :
        _column!(E, OP_MUL, root, _expand_integer_power!(E, v, m - top, _new_column!(E)))
    for i in (top - 1):-1:0
        powers[i + 1] = _column!(E, OP_MUL, powers[i + 2], v)
    end
    if top < TAYLOR_MAX_ORDER
        inverse = _column!(E, OP_INV, v)
        for i in (top + 1):TAYLOR_MAX_ORDER
            powers[i + 1] = _column!(E, OP_MUL, powers[i], inverse)
        end
    end
    h1 = _column!(E, OP_IDENTITY, a, _ROW_HIGHER)
    h2 = _column!(E, OP_SQR, h1)
    increments = (h1, h2, _column!(E, OP_MUL, h2, h1), _column!(E, OP_SQR, h2))
    acc = powers[1]
    binomial = one(Rational{BigInt})
    for i in 1:TAYLOR_MAX_ORDER
        binomial *= (b - i + 1) / i
        factor = _column!(E, OP_MUL, _constant!(E, binomial), powers[i + 1])
        acc = _define!(E, i == TAYLOR_MAX_ORDER ? o : _new_column!(E), OP_MULADD, factor, increments[i], acc)
    end
    return acc
end
function _expand_root!(E::_RowExpansion, op::OpType, a::Int32, o::Int32)
    v = _column!(E, OP_IDENTITY, a, _ROW_VALUE)
    b = Rational{BigInt}(op === OP_SQRT ? 1 // 2 : 1 // 3)
    return _expand_real_power!(E, a, v, _column!(E, op, v), b, 0, o)
end

function _real_exponent(@nospecialize(c::Number))
    (isreal(c) && isfinite(c)) || return (false, zero(Rational{BigInt}))
    x = real(c)
    exact = x isa Union{Integer, Rational, Base.IEEEFloat, BigFloat}
    return (true, exact ? Rational{BigInt}(x) : Rational{BigInt}(BigFloat(x; precision = 256)))
end
function _expand_power!(E::_RowExpansion, a::Int32, b::Int32, seq::InstructionSequence, o::Int32)
    is_real, exponent = if b in seq.constants_range
        _real_exponent(seq.constants[b - first(seq.constants_range) + 1])
    else
        push!(E.power_columns, a, b)
        power = length(E.power_columns) ÷ 2
        power <= length(E.exponents) ? _real_exponent(E.exponents[power]) : (false, zero(Rational{BigInt}))
    end
    if is_real
        small = abs(exponent) <= 1024
        small && isinteger(exponent) && return _expand_integer_power!(E, a, Int(exponent), o)
        m = exponent < 0 ? 0 : small ? floor(Int, exponent) : TAYLOR_MAX_ORDER
        v = _column!(E, OP_IDENTITY, a, _ROW_VALUE)
        root = _column!(E, OP_POW, v, m == 0 ? b : _constant!(E, exponent - m))
        return _expand_real_power!(E, a, v, root, exponent, m, o)
    end
    logarithm = _expand_function!(E, OP_LOG, a, _new_column!(E))
    return _define!(E, o, OP_POW, a, b, _column!(E, OP_MUL, b, logarithm), o)
end

function _expand_function!(E::_RowExpansion, op::OpType, a::Int32, o::Int32)
    z = Int32(0)
    if op === OP_SQRT || op === OP_CBRT
        return _expand_root!(E, op, a, o)
    elseif op === OP_EXP
        return _define!(E, o, op, a, z, a, o)
    elseif op === OP_EXPM1
        return _define!(E, o, op, a, z, a, _expand_function!(E, OP_EXP, a, _new_column!(E)))
    elseif op === OP_SIN || op === OP_COS || op === OP_SINH || op === OP_COSH
        hyperbolic = op === OP_SINH || op === OP_COSH
        even = op === OP_COS || op === OP_COSH
        s, c = get(E.pairs, (a, hyperbolic), (z, z))
        s == 0 || return _define!(E, o, OP_IDENTITY, even ? c : s)
        s, c = even ? (_new_column!(E), o) : (o, _new_column!(E))
        _define!(E, s, hyperbolic ? OP_SINH : OP_SIN, a, z, a, c)
        _define!(E, c, hyperbolic ? OP_COSH : OP_COS, a, z, a, s)
        E.pairs[(a, hyperbolic)] = (s, c)
        return o
    elseif op === OP_TAN || op === OP_TANH
        square = _new_column!(E)
        _define!(E, o, op, a, z, a, square)
        _define!(E, square, OP_SQR, o)
        return o
    end
    unit = _constant!(E, 1)
    g = if op === OP_LOG
        a
    elseif op === OP_LOG1P
        _column!(E, OP_ADD, a, unit)
    elseif op === OP_ACOSH
        _column!(
            E, OP_MUL, _expand_root!(E, OP_SQRT, _column!(E, OP_SUB, a, unit), _new_column!(E)),
            _expand_root!(E, OP_SQRT, _column!(E, OP_ADD, a, unit), _new_column!(E))
        )
    elseif op === OP_ATAN || op === OP_ATANH || op === OP_ASIN || op === OP_ACOS || op === OP_ASINH
        square = _column!(E, OP_SQR, a)
        plus = op === OP_ATAN || op === OP_ASINH
        w = _column!(E, plus ? OP_ADD : OP_SUB, unit, square)
        op === OP_ATAN || op === OP_ATANH ? w : _expand_root!(E, OP_SQRT, w, _new_column!(E))
    else
        error("no Taylor program for ", op)
    end
    return _define!(E, o, op, a, z, a, _column!(E, OP_INV, g))
end

function _expand_instructions(raw::Vector{Instruction}, n::Int32, seq::InstructionSequence, exponents::Vector{BigFloat})
    E = _RowExpansion(
        Instruction[], similar(seq.constants, 0), Int32[],
        Dict{Tuple{Int32, Bool}, Tuple{Int32, Int32}}(), Int32[], exponents, n
    )
    weights = zeros(Int32, TAYLOR_MAX_ORDER, TAYLOR_MAX_ORDER)
    for ins in raw
        op, o = ins.op, ins.output
        a, b, c, d = ins.input
        k = arity(op)
        if op === OP_STOP
            break
        elseif op === OP_POW_INT
            _expand_integer_power!(E, a, Int(b), o)
        elseif _is_rat_op(op)
            z = Int32(0)
            _define!(E, o, op, a, k >= 2 ? b : z, k >= 3 ? c : z, k >= 4 ? d : z)
        elseif WASM_BUILD
            # The expansions need big numbers, which WebAssembly does not have.
            error("the browser build supports only polynomial systems")
        else
            if weights[1, 2] == 0
                for r in 2:TAYLOR_MAX_ORDER, j in 1:(r - 1)
                    weights[j, r] = _constant!(E, j // r)
                end
            end
            op === OP_POW ? _expand_power!(E, a, b, seq, o) : _expand_function!(E, op, a, o)
        end
    end
    return E, weights
end

struct _RowBuilder
    source::Vector{Instruction}
    refs::Matrix{Int32}
    weights::Matrix{Int32} # column of the constant j / r
end
@inline function _row_emit!(B::_RowBuilder, op::OpType, a::Int32, b::Int32 = Int32(0), c::Int32 = Int32(0), d::Int32 = Int32(0))
    push!(B.source, Instruction((a, b, c, d), op, Int32(0)))
    return Int32(length(B.source))
end
@inline _row_ref(B::_RowBuilder, r::Int, c::Int32) = @inbounds B.refs[r + 1, c]
function _row_add!(B::_RowBuilder, a::Int32, b::Int32)
    return a == 0 ? b : b == 0 ? a : _row_emit!(B, OP_ADD, a, b)
end
function _row_sub!(B::_RowBuilder, a::Int32, b::Int32)
    return b == 0 ? a : a == 0 ? _row_emit!(B, OP_NEG, b) : _row_emit!(B, OP_SUB, a, b)
end
function _row_product!(B::_RowBuilder, acc::Int32, x::Int32, y::Int32, negative::Bool)
    acc == 0 || return _row_emit!(B, negative ? OP_SUBMUL : OP_MULADD, x, y, acc)
    v = _row_emit!(B, OP_MUL, x, y)
    return negative ? _row_emit!(B, OP_NEG, v) : v
end
# acc + sum of a_i * b_(r - i) for i in lo:hi
function _row_products!(B::_RowBuilder, acc::Int32, a::Int32, b::Int32, r::Int, lo::Int, hi::Int, negative::Bool)
    for i in lo:hi
        x, y = _row_ref(B, i, a), _row_ref(B, r - i, b)
        (x == 0 || y == 0) || (acc = _row_product!(B, acc, x, y, negative))
    end
    return acc
end
# acc + sum of (j / r) * x_j * h_(r - j) for j in 1:r, coefficient `r` of the integral of x' h
function _row_integral!(B::_RowBuilder, acc::Int32, x::Int32, h::Int32, r::Int, negative::Bool)
    for j in 1:r
        u, v = _row_ref(B, j, x), _row_ref(B, r - j, h)
        (u == 0 || v == 0) && continue
        j < r && (u = _row_emit!(B, OP_MUL, _row_ref(B, 0, B.weights[j, r]), u))
        acc = _row_product!(B, acc, u, v, negative)
    end
    return acc
end

function _row_value!(B::_RowBuilder, ins::Instruction, r::Int)::Int32
    op = ins.op
    a, b, c, d = ins.input
    z = Int32(0)
    if op === OP_IDENTITY
        return (b == _ROW_VALUE && r > 0) || (b == _ROW_HIGHER && r == 0) ? z : _row_ref(B, r, a)
    elseif op === OP_NEG
        return _row_sub!(B, z, _row_ref(B, r, a))
    elseif op === OP_ADD
        return _row_add!(B, _row_ref(B, r, a), _row_ref(B, r, b))
    elseif op === OP_SUB
        return _row_sub!(B, _row_ref(B, r, a), _row_ref(B, r, b))
    elseif op === OP_ADD3
        return _row_add!(B, _row_add!(B, _row_ref(B, r, a), _row_ref(B, r, b)), _row_ref(B, r, c))
    elseif op === OP_ADD4
        return _row_add!(
            B, _row_add!(B, _row_ref(B, r, a), _row_ref(B, r, b)),
            _row_add!(B, _row_ref(B, r, c), _row_ref(B, r, d))
        )
    elseif op === OP_MUL
        return _row_products!(B, z, a, b, r, 0, r, false)
    elseif op === OP_MULADD
        return _row_products!(B, _row_ref(B, r, c), a, b, r, 0, r, false)
    elseif op === OP_SUBMUL
        return _row_products!(B, _row_ref(B, r, c), a, b, r, 0, r, true)
    elseif op === OP_MULSUB
        return _row_sub!(B, _row_products!(B, z, a, b, r, 0, r, false), _row_ref(B, r, c))
    elseif op === OP_MULMULADD
        return _row_products!(B, _row_products!(B, z, a, b, r, 0, r, false), c, d, r, 0, r, false)
    elseif op === OP_MULMULSUB
        return _row_products!(B, _row_products!(B, z, a, b, r, 0, r, false), c, d, r, 0, r, true)
    elseif op === OP_SQR
        half = _row_products!(B, z, a, a, r, 0, fld(r - 1, 2), false)
        twice = half == 0 ? half : _row_emit!(B, OP_ADD, half, half)
        middle = iseven(r) ? _row_ref(B, r ÷ 2, a) : z
        return middle == 0 ? twice : _row_add!(B, twice, _row_emit!(B, OP_SQR, middle))
    elseif op === OP_INV
        r == 0 && return _row_emit!(B, OP_INV, _row_ref(B, 0, a))
        s = _row_products!(B, z, a, ins.output, r, 1, r, false)
        return s == 0 ? s : _row_emit!(B, OP_MUL, _row_emit!(B, OP_NEG, s), _row_ref(B, 0, ins.output))
    elseif op === OP_DIV # a = o * b
        s = _row_products!(B, _row_ref(B, r, a), b, ins.output, r, 1, r, true)
        s == 0 && return s
        return _row_emit!(B, OP_MUL, s, _row_emit!(B, OP_INV, _row_ref(B, 0, b)))
    end
    r == 0 && return _row_emit!(B, op, _row_ref(B, 0, a), op === OP_POW ? _row_ref(B, 0, b) : z)
    c == 0 && return z
    acc = op === OP_TAN || op === OP_TANH ? _row_ref(B, r, a) : z
    return _row_integral!(B, acc, c, d, r, op === OP_COS || op === OP_ACOS || op === OP_TANH)
end
# The first of two instructions that need the lower coefficients of each other.
_opens_pair(op::OpType) = op === OP_SIN || op === OP_SINH || op === OP_TAN || op === OP_TANH

# References to coefficients that an earlier pass stores. Their slots are assigned when the
# passes are traced back.
_saved_ref(r::Int, column::Int) = -Int32(_ROW_REF_BASE + 8 * (column - 1) + r)
function _saved_coefficient(ref::Int32)
    e = -Int(ref) - _ROW_REF_BASE
    return (e & 7, (e >> 3) + 1)
end
function _row_slot(slots::Matrix{Int32}, ref::Int32)
    ref <= -_ROW_REF_BASE || return ref
    r, c = _saved_coefficient(ref)
    return -slots[r + 1, c]
end
function _mark_needed!(used::BitVector, needed::Vector{Vector{Tuple{Int, Int}}}, slots::Matrix{Int32}, next::Int32, ref::Int32)
    if ref > 0
        used[ref] = true
    elseif ref <= -_ROW_REF_BASE
        r, c = _saved_coefficient(ref)
        if slots[r + 1, c] == 0
            next += Int32(1)
            slots[r + 1, c] = next
            push!(needed[r + 1], (r, c))
        end
    end
    return next
end

# A program without fused operations. Temporary values use the slots after `slots`.
function _plain_row_program(source::Vector{Instruction}, targets::Vector{Int32}, refs::Vector{Int32}, slots::Int)
    n = length(source)
    slot = zeros(Int32, n)
    last_use = zeros(Int, n)
    for target in targets
        slot[refs[target]] = target
        last_use[refs[target]] = n + 1
    end
    for i in n:-1:1
        last_use[i] == 0 && continue
        for k in 1:arity(source[i].op)
            v = source[i].input[k]
            v > 0 && last_use[v] == 0 && (last_use[v] = i)
        end
    end
    instructions = Instruction[]
    free = Int32[]
    polynomial = true
    args = zeros(Int32, 4)
    for i in 1:n
        last_use[i] == 0 && continue
        op = source[i].op
        polynomial &= _is_poly_op(op)
        fill!(args, 0)
        for k in 1:arity(op)
            v = source[i].input[k]
            args[k] = v < 0 ? -v : slot[v]
        end
        if slot[i] == 0
            slot[i] = isempty(free) ? Int32(slots += 1) : pop!(free)
        end
        push!(instructions, Instruction((args[1], args[2], args[3], args[4]), op, slot[i]))
        for k in 1:arity(op)
            v = source[i].input[k]
            if v > 0 && last_use[v] == i
                push!(free, slot[v])
                last_use[v] = n + 1
            end
        end
    end
    fused = _FusedProgram(_FusedInstruction[], _FusedRun[], Int32[], ComplexF64[], slots)
    return _RowProgram(fused, instructions, _build_op_runs(instructions), polynomial)
end

# Pass `K` of a predictor (`series_order == 0`) finds coefficient `K` for `x_K = 0` and stores
# coefficient `K - 1`, now with the known `x_(K - 1)`, for the later passes. A pass writes
# only slots that no pass up to `K` reads, so it can be repeated. A series finds
# coefficients 0:series_order in one program. The plan uses the slots after `offset`.
# With `parameter_offset >= 0` it reads the parameters in the slots after that. `exponents`
# gives the values of exponents that are constant along the path (NaN = not known).
function _row_plan(
        seq::InstructionSequence, series_order::Int, parameter_degree::Int, uniform_slopes::Bool,
        both_rows::Bool, fusible::Bool, offset::Int, parameter_offset::Int, exponents::Vector{BigFloat}
    )
    raw, column, n0 = _to_ssa_instructions(seq; lower_mul = true, lower_rat = true)
    E, weights = _expand_instructions(raw, n0, seq, exponents)
    instructions = E.instructions
    ncols = Int(E.columns)
    series = series_order > 0
    nrows = series ? series_order + 1 : 4
    ti = seq.continuation_parameter_index
    varying = collect(seq.parameters_range)
    ti === nothing || push!(varying, ti)
    constants = append!(copy(seq.constants), E.constants)
    slope_offset = length(constants)
    slots = zeros(Int32, max(nrows, TAYLOR_MAX_ORDER + 1), ncols)
    next = Int32(offset)
    for j in seq.constants_range
        slots[1, j] = (next += Int32(1))
    end
    for j in E.constant_columns
        slots[1, j] = (next += Int32(1))
    end
    if uniform_slopes && parameter_degree >= 1
        for j in varying
            slots[2, j] = (next += Int32(1))
        end
    end
    nuniform = Int(next) - offset
    if parameter_offset >= 0
        for (i, j) in enumerate(seq.parameters_range)
            slots[1, j] = parameter_offset + i
        end
    end
    for j in varying, r in 0:min(parameter_degree, nrows - 1)
        slots[r + 1, j] == 0 && (slots[r + 1, j] = (next += Int32(1)))
    end
    for j in seq.variables_range, r in 0:(series ? series_order : 2)
        slots[r + 1, j] = (next += Int32(1))
    end
    m = seq.output_dim
    nresults = m + length(E.power_columns)
    outputs = zeros(Int32, nrows, nresults)
    for i in 1:nresults, r in 0:(nrows - 1)
        outputs[r + 1, i] = (next += Int32(1))
    end
    highest = series ? outputs : similar(outputs)
    if !series
        for i in 1:nresults, r in 0:(nrows - 1)
            highest[r + 1, i] = (next += Int32(1))
        end
    end
    orders = series ? (series_order:series_order) : (1:3)
    builders = _RowBuilder[]
    # References of the later passes: 0, the slot of an input, or a saved coefficient.
    stored = zeros(Int32, nrows, ncols)
    for K in orders
        refs = zeros(Int32, nrows, ncols)
        for c in 1:last(seq.variables_range), r in 0:K
            !series && r == K && c in seq.variables_range && continue
            refs[r + 1, c] = -slots[r + 1, c]
        end
        for c in E.constant_columns
            refs[1, c] = -slots[1, c]
        end
        B = _RowBuilder(Instruction[], refs, weights)
        low = series ? 0 : K - 1
        i = 1
        while i <= length(instructions)
            members = i:(_opens_pair(instructions[i].op) ? i + 1 : i)
            for q in members, r in 0:(low - 1)
                o = Int(instructions[q].output)
                refs[r + 1, o] = stored[r + 1, o]
            end
            for r in low:K, q in members
                o = Int(instructions[q].output)
                v = _row_value!(B, instructions[q], r)
                refs[r + 1, o] = v
                r < K && (stored[r + 1, o] = v > 0 ? _saved_ref(r, o) : v)
            end
            i = last(members) + 1
        end
        push!(builders, B)
    end
    # Trace the needed coefficients back from the last pass.
    assigned = [Tuple{Int32, Int32}[] for _ in orders]
    needed = [Tuple{Int, Int}[] for _ in 1:nrows]
    for q in length(builders):-1:1
        B = builders[q]
        K = orders[q]
        list = assigned[q]
        for (i, k) in seq.u_assignments
            c = Int(column[k])
            for r in (series ? (0:K) : both_rows ? ((K - 1):K) : (K:K))
                v = B.refs[r + 1, c]
                v == 0 || push!(list, (r == K ? highest[r + 1, i] : outputs[r + 1, i], v))
            end
        end
        for (i, c) in enumerate(E.power_columns), r in (series ? (0:K) : ((K - 1):K))
            v = B.refs[r + 1, c]
            v == 0 || push!(list, ((r == K ? highest : outputs)[r + 1, m + i], v))
        end
        if !series
            for (r, c) in needed[K]
                push!(list, (slots[r + 1, c], B.refs[r + 1, c]))
            end
        end
        used = falses(length(B.source))
        for (_, v) in list
            next = _mark_needed!(used, needed, slots, next, v)
        end
        for i in length(B.source):-1:1
            used[i] || continue
            ins = B.source[i]
            for k in 1:arity(ins.op)
                next = _mark_needed!(used, needed, slots, next, ins.input[k])
            end
        end
    end
    fusible = fusible && all(ins -> _is_rat_op(ins.op), instructions)
    fused_constants = fusible ? ComplexF64[ComplexF64(c) for c in constants] : ComplexF64[]
    fusible && append!(fused_constants, zeros(ComplexF64, nuniform - slope_offset))
    programs = _RowProgram[]
    total = Int(next)
    for q in eachindex(builders)
        source = builders[q].source
        for i in eachindex(source)
            ins = source[i]
            a, b, c, d = ins.input
            source[i] = Instruction(
                (_row_slot(slots, a), _row_slot(slots, b), _row_slot(slots, c), _row_slot(slots, d)),
                ins.op, ins.output
            )
        end
        refs = zeros(Int32, next)
        targets = Int32[]
        taken = Set{Int32}()
        for (slot, v0) in assigned[q]
            v = _row_slot(slots, v0)
            if v < 0 || v in taken
                push!(source, Instruction((v, Int32(0), Int32(0), Int32(0)), OP_IDENTITY, Int32(0)))
                v = Int32(length(source))
            end
            push!(taken, v)
            refs[slot] = v
            push!(targets, slot)
        end
        program = if fusible
            uses = zeros(Int, length(source))
            for ins in source, k in 1:arity(ins.op)
                ins.input[k] > 0 && (uses[ins.input[k]] += 1)
            end
            fused = _fuse_instructions(
                targets, fused_constants, (offset + 1):(offset + nuniform), Int(next), refs, source,
                uses, zeros(Int32, length(source)), true
            )::_FusedProgram
            _RowProgram(fused, Instruction[], OpRun[], true)
        else
            _plain_row_program(source, targets, refs, Int(next))
        end
        total = max(total, program.fused.slots)
        push!(programs, program)
    end
    return _RowPlan(
        programs, slots[:, 1:last(seq.variables_range)], outputs[:, 1:m], highest[:, 1:m], constants,
        slope_offset, total, outputs[:, (m + 1):end], highest[:, (m + 1):end], exponents
    )
end

"""
    TaylorTape{T}(sequence)

Programs and storage for the Taylor coefficients of `sequence` in numbers of type `T`.
A program is built when it is first needed.
"""
mutable struct TaylorTape{T}
    const sequence::InstructionSequence
    const rows::Vector{_RowTape{T}}
    const zero_base_rows::Vector{_RowTape{T}} # at most one for each key
    # The batch predictor extends the tape of the Jacobian and reads its parameters there.
    const jacobian_tape::Vector{T}
    const parameter_offset::Int
    active::Int # the entry of `rows` that ran last
    pass::Int   # its last predictor pass, 0 after a series
end
TaylorTape{T}(seq::InstructionSequence, jacobian_tape::Vector{T} = T[], parameter_offset::Int = 0) where {T} =
    TaylorTape{T}(seq, _RowTape{T}[], _RowTape{T}[], jacobian_tape, parameter_offset, 0, 0)
function Base.show(io::IO, A::TaylorTape{T}) where {T}
    return print(io, "TaylorTape{", T, "} for ", _count_noun(A.sequence.output_dim, "output"))
end

function shared_row_plan(seq::InstructionSequence, key::Tuple{Int, Int, Bool, Bool}, fusible::Bool, offset::Int, parameter_offset::Int)
    shared = seq.taylor_plans
    full_key = (key, fusible, offset, parameter_offset)
    # The browser build has one thread. A lock there would import functions of the host.
    WASM_BUILD || lock(shared.lock)
    try
        for i in eachindex(shared.keys)
            shared.keys[i] == full_key && return shared.plans[i]::_RowPlan
        end
        plan = _row_plan(seq, key..., fusible, offset, parameter_offset, BigFloat[])
        push!(shared.keys, full_key)
        push!(shared.plans, plan)
        return plan
    finally
        WASM_BUILD || unlock(shared.lock)
    end
end
# The slopes of a chord are constants of the fused programs, so each tape needs its own.
function with_constants(P::_RowProgram, constants::Vector{ComplexF64})
    F = P.fused
    fused = _FusedProgram(F.instructions, F.runs, F.dot_args, constants, F.slots)
    return _RowProgram(fused, P.instructions, P.runs, P.polynomial)
end

@noinline function new_row_tape(
        I::TaylorTape{T}, key::Tuple{Int, Int, Bool, Bool}, exponents::Vector{BigFloat}
    ) where {T}
    shared = key[3] && !isempty(I.jacobian_tape)
    # The slot after the values of the Jacobian is the zero of the structured linear solvers.
    offset = shared ? length(I.jacobian_tape) + 1 : 0
    fusible = !WASM_BUILD && T <: _FastPolynomialScalar
    parameter_offset = shared ? I.parameter_offset : -1
    plan = isempty(exponents) ? shared_row_plan(I.sequence, key, fusible, offset, parameter_offset) :
        _row_plan(I.sequence, key..., fusible, offset, parameter_offset, exponents)
    tape = shared ? resize!(I.jacobian_tape, plan.slots) : Vector{T}(undef, plan.slots)
    @inbounds for i in max(offset, 1):plan.slots
        tape[i] = zero(T)
    end
    for i in eachindex(plan.constants)
        tape[offset + i] = _convert_tape_const(T, plan.constants[i])
    end
    shared_constants = first(plan.programs).fused.consts # one vector for all programs
    own = key[3] && !isempty(shared_constants)
    constants = own ? copy(shared_constants) : shared_constants
    programs = own ? [with_constants(P, constants) for P in plan.programs] : plan.programs
    return _RowTape{T}(key, plan, programs, constants, tape, offset, Ref((UInt(0), 0)))
end
@inline function _row_tape_index(I::TaylorTape, key::Tuple{Int, Int, Bool, Bool})
    for i in eachindex(I.rows)
        I.rows[i].key == key && return i
    end
    push!(I.rows, new_row_tape(I, key, BigFloat[]))
    return length(I.rows)
end

@inline function _exec_row_program!(tape::Vector{T}, P::_RowProgram) where {T <: _FastPolynomialScalar}
    if isempty(P.runs)
        _exec_fused!(tape, P.fused)
    else
        @cold execute_instructions!(tape, P.instructions, P.runs)
    end
    return nothing
end
@inline function _exec_row_program!(tape::Vector, P::_RowProgram)
    if P.polynomial
        execute_instructions_poly!(tape, P.instructions, P.runs)
    else
        @cold execute_instructions!(tape, P.instructions, P.runs)
    end
    return nothing
end

# Series data: a matrix with one row per coefficient, or a collection of numbers, tuples or series.
taylor_coefficient(v::Number, k) = k == 0 ? v : zero(v)
taylor_coefficient(v::ComplexVec, k) = k == 0 ? v : zero(v)
taylor_coefficient(v::Tuple, k) = k < length(v) ? v[k + 1] : zero(v[1])
taylor_coefficient(v::TruncatedTaylorSeries, k) = taylor_coefficient(v.val, k)
@inline _row_data(x::TaylorVector) = x.data
@inline _row_data(x) = x
@inline _row_count(::Nothing) = 0
@inline _row_count(::Union{Number, ComplexVec}) = 1
@inline _row_count(v::Union{Tuple, TruncatedTaylorSeries}) = length(v)
@inline _row_count(::TaylorVector{N}) where {N} = N
@inline _row_count(::AbstractArray{<:Union{Number, ComplexVec}}) = 1
_row_count(x::AbstractArray) = maximum(_row_count, x; init = 1)
@inline _row_entry(::Type{T}, data::Matrix, r::Int, i::Int) where {T} = convert(T, @inbounds(data[r + 1, i]))
@inline _row_entry(::Type{T}, data::AbstractVector, r::Int, i::Int) where {T} =
    convert(T, taylor_coefficient(@inbounds(data[i]), r))

@inline function _store_row!(R::_RowTape{T}, columns::UnitRange{Int}, r::Int, data, count::Int) where {T}
    slots = R.plan.inputs
    tape = R.tape
    @inbounds for i in eachindex(columns)
        s = slots[r + 1, columns[i]]
        s == 0 || (tape[s] = r < count ? _row_entry(T, data, r, i) : zero(T))
    end
    return nothing
end
@inline _is_zero(v) = iszero(v)
@inline _is_zero(v::ComplexVec) = v === zero(v)
function _row_is_zero(::Type{T}, data, r::Int, n::Int) where {T}
    for i in 1:n
        _is_zero(_row_entry(T, data, r, i)) || return false
    end
    return true
end

@inline function _load_parameter_rows!(R::_RowTape{T}, seq::InstructionSequence, t, p, count::Int, rows::UnitRange{Int}) where {T}
    ti = seq.continuation_parameter_index
    for r in rows
        p === nothing || _store_row!(R, seq.parameters_range, r, p, count)
        if t !== nothing && ti !== nothing
            s = R.plan.inputs[r + 1, ti]
            s == 0 || (R.tape[s] = r < _row_count(t) ? convert(T, taylor_coefficient(t, r)) : zero(T))
        end
    end
    return nothing
end

# The first pass to run. An incremental call continues the passes of the previous one.
@inline function _resume_passes!(I::TaylorTape, index::Int, K::Int, incremental::Bool)
    first_pass = incremental && I.active == index && I.pass >= K - 1 ? K : 1
    I.active = index
    I.pass = K
    return first_pass
end
@inline function _run_row_passes!(R::_RowTape, seq::InstructionSequence, x, count::Int, passes::UnitRange{Int})
    for k in passes
        _store_row!(R, seq.variables_range, k - 1, x, count)
        _exec_row_program!(R.tape, @inbounds R.programs[k])
    end
    return nothing
end

# The program of `a^b` with a variable exponent needs the logarithm of `a`. If `a` is zero and
# `b` is constant, the coefficients can still be finite: find them with the value of `b` known.
@inline all_lanes_zero(v) = iszero(v)
@inline all_lanes_zero(v::ComplexVec) = all(iszero, v.r) && all(iszero, v.i)
common_exponent(v::Number) = iszero(imag(v)) ? BigFloat(real(v)) : BigFloat(NaN)
common_exponent(v::ComplexVec) =
    all(iszero, v.i) && all(==(v.r[1]), v.r) ? BigFloat(v.r[1]) : BigFloat(NaN)
@inline function has_zero_base(R::_RowTape)
    WASM_BUILD && return false # no powers with a variable exponent, see `_expand_instructions`
    series = R.plan.power_series
    for i in 1:2:size(series, 2)
        _any_lane_zero(R.tape[series[1, i]]) && return true
    end
    return false
end
function zero_base_exponents(R::_RowTape, K::Int)
    series, highest, tape = R.plan.power_series, R.plan.power_highest, R.tape
    exponents = BigFloat[]
    for i in 1:2:size(series, 2)
        constant = _any_lane_zero(tape[series[1, i]]) && all_lanes_zero(tape[highest[K + 1, i + 1]]) &&
            all(r -> all_lanes_zero(tape[series[r + 1, i + 1]]), 1:(K - 1))
        push!(exponents, constant ? common_exponent(tape[series[1, i + 1]]) : BigFloat(NaN))
    end
    return exponents
end
function zero_base_tape!(I::TaylorTape, key::Tuple{Int, Int, Bool, Bool}, exponents::Vector{BigFloat})
    index = findfirst(R -> R.key == key, I.zero_base_rows)
    if index === nothing
        push!(I.zero_base_rows, new_row_tape(I, key, exponents))
        return last(I.zero_base_rows)
    end
    R = I.zero_base_rows[index]
    isequal(R.plan.exponents, exponents) && return R
    return I.zero_base_rows[index] = new_row_tape(I, key, exponents)
end
@noinline function run_zero_base!(
        I::TaylorTape{T}, R::_RowTape{T}, K::Int, x, x_count::Int, t, p, p_count::Int, both_rows::Bool
    ) where {T}
    exponents = zero_base_exponents(R, K)
    all(isnan, exponents) && return R
    series_order, degree = R.key
    Z = zero_base_tape!(I, (series_order, degree, false, both_rows), exponents)
    load_and_run!(Z, I.sequence, K, x, x_count, t, p, p_count, 1)
    return Z
end

@inline function load_and_run!(
        R::_RowTape, seq::InstructionSequence, K::Int, x, x_count::Int, t, p, p_count::Int, first_pass::Int
    )
    series_order, degree = R.key
    _load_parameter_rows!(R, seq, t, p, p_count, (first_pass == 1 ? 0 : K):min(K, degree))
    if series_order == 0
        _run_row_passes!(R, seq, x, x_count, first_pass:K)
    else
        for r in 0:K
            _store_row!(R, seq.variables_range, r, x, x_count)
        end
        _exec_row_program!(R.tape, @inbounds R.programs[1])
    end
    return nothing
end

@noinline function _run_taylor!(
        I::TaylorTape{T}, K::Int, x, x_count::Int, t, p, p_count::Int, incremental::Bool, both_rows::Bool
    ) where {T}
    seq = I.sequence
    degree = min(max(p_count, _row_count(t), 1) - 1, TAYLOR_MAX_ORDER)
    predictor = K <= 3 && (x_count <= K || _row_is_zero(T, x, K, length(seq.variables_range)))
    index = _row_tape_index(I, (predictor ? 0 : K, degree, false, predictor && both_rows))
    R = I.rows[index]
    first_pass = predictor ? _resume_passes!(I, index, K, incremental) : 1
    if !predictor
        I.active = index
        I.pass = 0
    end
    load_and_run!(R, seq, K, x, x_count, t, p, p_count, first_pass)
    if has_zero_base(R)
        return @cold run_zero_base!(I, R, K, x, x_count, t, p, p_count, predictor && both_rows)::_RowTape{T}
    end
    return R
end

@inline function _read_rows!(u::TaylorVector, ::Val{K}, R::_RowTape, highest_only::Bool) where {K}
    out, high = R.plan.outputs, R.plan.highest
    data = u.data
    nrows = min(K, size(data, 1))
    @inbounds for i in axes(out, 2)
        if !highest_only
            for r in 1:nrows
                data[r, i] = R.tape[out[r, i]]
            end
        end
        K < size(data, 1) && (data[K + 1, i] = R.tape[high[K + 1, i]])
    end
    return u
end
@inline function _read_rows!(u::AbstractArray, ::Val{K}, R::_RowTape, highest_only::Bool) where {K}
    highest_only && return _read_highest!(u, K, R)
    out, high = R.plan.outputs, R.plan.highest
    @inbounds for i in axes(out, 2)
        u[i] = TruncatedTaylorSeries((ntuple(r -> R.tape[out[r, i]], Val(K))..., R.tape[high[K + 1, i]]))
    end
    return u
end
@inline function _read_highest!(u::AbstractArray, K::Int, R::_RowTape)
    high = R.plan.highest
    @inbounds for i in axes(high, 2)
        u[i] = R.tape[high[K + 1, i]]
    end
    return u
end

@noinline function _check_taylor_dims(nu::Int, nx::Int, np::Int, seq::InstructionSequence)
    nv = length(seq.variables_range)
    nv > 0 && nx < nv && throw(BoundsError("variables", 1:nv))
    if np < 0
        isempty(seq.parameters_range) || throw(ArgumentError("System/Homotopy requires parameters"))
    else
        npr = length(seq.parameters_range)
        npr > 0 && np < npr && throw(BoundsError("parameters", 1:npr))
    end
    seq.output_dim > 0 && nu < seq.output_dim && throw(BoundsError("output", 1:seq.output_dim))
    return nothing
end
@inline function _check_taylor_bounds(u, seq::InstructionSequence, x, p)
    return _check_taylor_dims(length(u), length(x), isnothing(p) ? -1 : length(p), seq)
end

"""
    execute_taylor!(u, ::Val{K}, I::TaylorTape, x, t, p; incremental = false,
                    assign_highest_order_only = u isa Vector)

Compute the Taylor series of order `K` for variables `x`, continuation parameter `t` and parameters `p`.
Here, `t` is `nothing` or a tuple. Coefficients of `x` which are not given are zero.

If `incremental = true`, the result of the previous call is used. In this case, the previous call must have been
of order `K-1` with the same coefficients `0:K-2` of `x`, `t` and `p`.
"""
function execute_taylor!(
        u::AbstractArray, V::Val{K}, I::TaylorTape, x::AbstractArray, t, p,
        incremental::Bool, assign_highest_order_only::Bool
    ) where {K}
    1 ≤ K ≤ TAYLOR_MAX_ORDER || throw(ArgumentError("Taylor order must be in 1:$TAYLOR_MAX_ORDER"))
    _check_taylor_bounds(u, I.sequence, x, p)
    R = _run_taylor!(
        I, K, _row_data(x), _row_count(x), t, _row_data(p), _row_count(p), incremental,
        !assign_highest_order_only
    )
    return _read_rows!(u, V, R, assign_highest_order_only)
end
@inline function execute_taylor!(
        u::AbstractArray, V::Val{K}, I::TaylorTape, x::AbstractArray, t, p;
        incremental::Bool = false, assign_highest_order_only::Bool = u isa Vector
    ) where {K}
    return execute_taylor!(u, V, I, x, t, p, incremental, assign_highest_order_only)
end

# Parameters on a chord: one value per lane, one slope for all lanes. The values are already
# in place if `p0` is the tape of the Jacobian.
function execute_linear_predictor!(
        u::Vector{T}, K::Int, I::TaylorTape{T}, x::Matrix{T}, p0::Vector{T},
        slopes::Vector{ComplexF64}, tag::Tuple{UInt, Int}, incremental::Bool
    ) where {T <: _BatchScalar}
    index = _row_tape_index(I, (0, 1, true, false))
    R = I.rows[index]
    seq = I.sequence
    first_pass = _resume_passes!(I, index, K, incremental)
    np = length(seq.parameters_range)
    if first_pass == 1 && np > 0
        if R.slope_tag[] != tag
            fused = !isempty(R.constants)
            @inbounds for i in 1:np
                s = R.plan.slope_offset + i
                fused && (R.constants[s] = slopes[i])
                R.tape[R.offset + s] = T(slopes[i])
            end
            R.slope_tag[] = tag
        end
        p0 === R.tape || copyto!(R.tape, Int(R.plan.inputs[1, first(seq.parameters_range)]), p0, 1, np)
    end
    _run_row_passes!(R, seq, x, K, first_pass:K)
    if has_zero_base(R)
        p = T[R.tape[R.plan.inputs[r, j]] for r in 1:2, j in seq.parameters_range]
        R = @cold run_zero_base!(I, R, K, x, K, nothing, p, 2, false)::_RowTape{T}
    end
    return _read_highest!(u, K, R)
end
