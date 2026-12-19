const _FastPolynomialScalar = Union{ComplexF64,ComplexVec{2},ComplexVec4,ComplexVec8}

# A private program for polynomial values and Jacobians. An input may be a single-use
# instruction instead of a tape read. Preserve the order of every operand.
struct _FusedInstruction
    input::NTuple{8,Int32}
    output::Int32
end
struct _FusedRun
    op::UInt8
    stop::Int32
end
struct _FusedProgram
    instructions::Vector{_FusedInstruction}
    runs::Vector{_FusedRun}
    slots::Int
end

# The first entry is the outer operation. OP_STOP means a direct tape input.
# Prefer combinations that eliminate two or more intermediate writes.
const _FUSED_OPS = let
    x = OP_STOP
    ops = NTuple{5,OpType}[(op, x, x, x, x) for op in HOT_OPS]
    push!(ops,
        (OP_ADD, OP_MULMULADD, OP_MULMULADD, x, x),
        (OP_SUB, OP_MULMULADD, OP_MULMULADD, x, x),
        (OP_MULMULADD, x, OP_MUL, x, OP_MUL),
        (OP_MULMULADD, x, x, x, OP_MUL),
        (OP_MULMULADD, x, OP_MUL, x, x),
        (OP_ADD3, OP_SQR, OP_SQR, OP_SQR, x),
        (OP_MULADD, x, x, OP_MULMULADD, x),
        (OP_MULADD, x, x, OP_MULADD, x),
        (OP_MULADD, x, x, OP_MUL, x),
        (OP_SUBMUL, x, x, OP_MULADD, x),
    )
    for op in (OP_MUL3, OP_MUL4, OP_MUL, OP_MULMULADD)
        push!(ops, (OP_NEG, op, x, x, x))
    end
    for op in (OP_ADD, OP_ADD3)
        push!(ops, (OP_SUB, op, x, x, x))
    end
    push!(ops, (OP_ADD, OP_MUL, x, x, x))
    for op in (OP_ADD, OP_ADD3, OP_ADD4), child in (OP_MULADD, OP_MULMULADD)
        push!(ops, (op, child, x, x, x))
    end
    push!(ops, (OP_MULADD, x, OP_ADD, x, x), (OP_MULMULADD, x, OP_ADD, x, x),
        (OP_MULMULADD, x, x, x, OP_ADD))
    ops
end

function _fused_code(i, src, uses)
    ins = src[i]
    for code = (length(HOT_OPS) + 1):length(_FUSED_OPS)
        pattern = _FUSED_OPS[code]
        pattern[1] === ins.op || continue
        match = true
        for k = 1:arity(ins.op)
            sub = pattern[k + 1]
            sub === OP_STOP && continue
            j = ins.input[k]
            if j <= 0 || uses[j] != 1 || src[j].op !== sub
                match = false
                break
            end
        end
        match && return code
    end
    findfirst(==(ins.op), HOT_OPS)::Int
end

function _fused_program(seq::InstructionSequence)
    seq.is_poly_ops || return nothing
    v = seq.has_stages ? seq.x_instrs : seq.instructions
    n = length(v) - 1
    n >= 48 || return nothing
    # Positive references identify instructions. Negative references point
    # to pinned input slots, including the outputs of the parameter stage.
    refs = -Int32.(1:seq.tape_space_needed)
    src = Vector{Instruction}(undef, n)
    uses = zeros(Int, n)
    slots = zeros(Int32, n)
    for i = 1:n
        ins = v[i]
        ins.op === OP_POW_INT && return nothing
        inputs = ntuple(k -> k <= arity(ins.op) ? refs[ins.input[k]] : Int32(0), Val(4))
        for a in inputs
            a > 0 && (uses[a] += 1)
        end
        src[i] = Instruction(inputs, ins.op, ins.output)
        refs[ins.output] = i
    end
    for (_, slot) in seq.assignments
        j = refs[slot]
        if j > 0
            uses[j] += 1
            slots[j] = slot
        end
    end
    codes = zeros(UInt8, n)
    skip = falses(n)
    for i = n:-1:1
        skip[i] && continue
        code = _fused_code(i, src, uses)
        codes[i] = code
        pattern = _FUSED_OPS[code]
        for k = 1:arity(src[i].op)
            pattern[k + 1] === OP_STOP || (skip[src[i].input[k]] = true)
        end
    end
    removed = count(skip)
    removed >= 16 && 10 * removed >= n || return nothing

    # An operand can be live longer after fusion. Allocate temporary slots
    # independently and leave every original output in its assigned slot.
    prog = _FusedInstruction[]
    runs = _FusedRun[]
    sizehint!(prog, n - removed)
    free = Int32[s for s in eachindex(refs) if refs[s] > 0 && slots[refs[s]] == 0]
    args = zeros(Int32, 8)
    next = seq.tape_space_needed
    for i = 1:n
        skip[i] && continue
        ins = src[i]
        pattern = _FUSED_OPS[codes[i]]
        m = 0
        for k = 1:arity(ins.op)
            a = ins.input[k]
            child = pattern[k + 1]
            for j = 1:(child === OP_STOP ? 1 : arity(child))
                b = child === OP_STOP ? a : src[a].input[j]
                args[m += 1] = b < 0 ? -b : slots[b]
                b > 0 && (uses[b] -= 1) == 0 && push!(free, slots[b])
            end
        end
        if slots[i] == 0
            slots[i] = isempty(free) ? (next += 1) : pop!(free)
        end
        push!(prog, _FusedInstruction(ntuple(k -> args[k], Val(8)), slots[i]))
        if !isempty(runs) && runs[end].op == codes[i]
            runs[end] = _FusedRun(codes[i], length(prog))
        else
            push!(runs, _FusedRun(codes[i], length(prog)))
        end
    end
    _FusedProgram(prog, runs, next)
end

mutable struct Interpreter{V<:AbstractVector}
    sequence::InstructionSequence
    fused::Union{Nothing,_FusedProgram}
    tape::V
    variables::Vector{Symbol}
    parameters::Vector{Symbol}
    p_cache::V
    p_valid::Bool
    t_cache::V
    t_valid::Bool
    acb_scratch::Union{Nothing,Tuple{Arblib.Acb,Arblib.Acb}}
end

Base.show(io::IO, I::Interpreter{T}) where {T} =
    print(io, "Interpreter{$T} for $(length(I.sequence)) instructions")

interpreter(::Type{T}, F::Union{System,Homotopy}; kwargs...) where {T} =
    interpreter(Vector{T}, F; kwargs...)

function interpreter(
    ::Type{V},
    F::Union{System,Homotopy};
    output_dim::Integer = length(F),
) where {V<:AbstractVector}
    seq = instruction_sequence(F; output_dim = output_dim)
    interpreter(V, seq; variables = Symbol.(variables(F)), parameters = Symbol.(parameters(F)))
end

function interpreter(
    ::Type{V},
    ir::IntermediateRepresentation;
    variables::Vector{Symbol},
    parameters::Vector{Symbol} = Symbol[],
    continuation_parameter::Union{Symbol,Nothing} = nothing,
) where {V<:AbstractVector}
    seq = instruction_sequence(ir; variables, parameters, continuation_parameter)
    interpreter(V, seq; variables, parameters)
end

@inline function _to_mf(::Type{M}, x::Real) where {M}
    if x isa Union{Float64,Int64,Int32,Int16,Int8}
        M(x)
    elseif x isa Union{Rational,BigInt,BigFloat,Irrational}
        M(BigFloat(x; precision = 256))
    else
        M(x)
    end
end
@inline function _convert_tape_const(::Type{Complex{M}}, c) where {M<:Union{Float64x2,Float64x4}}
    c isa Complex ? Complex(_to_mf(M, real(c)), _to_mf(M, imag(c))) :
        Complex(_to_mf(M, c), zero(M))
end
@inline _convert_tape_const(::Type{ComplexF64}, c) = ComplexF64(c)
@inline _convert_tape_const(::Type{ComplexVec{W}}, c) where {W} = ComplexVec{W}(ComplexF64(c))
@inline _convert_tape_const(::Type{T}, c) where {T} = convert(T, c)

function _fill_tape_constants!(tape::AbstractVector{T}, seq::InstructionSequence) where {T}
    @inbounds for (k, c) in zip(seq.constants_range, seq.constants)
        tape[k] = _convert_tape_const(T, c)
    end
    tape
end

@noinline function _set_acb_real_const!(dst, c::Real)
    if c isa Float64x2 || c isa Float64x4
        prec_ex = max(precision(dst), 2100)
        acc = Arblib.Arb(prec = prec_ex)
        tmp = Arblib.Arb(prec = prec_ex)
        Arblib.zero!(acc)
        for limb in c._limbs
            Arblib.set!(tmp, limb)
            Arblib.add!(acc, acc, tmp)
        end
        Arblib.set!(dst, acc)
    elseif c isa Rational
        n, d = numerator(c), denominator(c)
        Arblib.set!(dst, n)
        if d isa Integer && typemin(Clong) <= d <= typemax(Clong)
            Arblib.div!(dst, dst, Clong(d))
        else
            tmp = Arblib.Arb(prec = precision(dst))
            Arblib.set!(tmp, d)
            Arblib.div!(dst, dst, tmp)
        end
    elseif c isa Irrational{:π}
        Arblib.const_pi!(dst)
    elseif c isa Irrational{:ℯ}
        Arblib.const_e!(dst)
    elseif c isa Irrational{:γ}
        Arblib.const_euler!(dst)
    elseif c isa Irrational{:catalan}
        Arblib.const_catalan!(dst)
    else
        Arblib.set!(dst, c)
    end
    dst
end

@noinline function _fill_tape_constants!(tape::Arblib.AcbRefVector, seq::InstructionSequence)
    for (k, c) in zip(seq.constants_range, seq.constants)
        tk = tape[k]
        if c isa Complex
            _set_acb_real_const!(Arblib.realref(tk), real(c))
            _set_acb_real_const!(Arblib.imagref(tk), imag(c))
        elseif c isa Real
            _set_acb_real_const!(Arblib.realref(tk), c)
            Arblib.zero!(Arblib.imagref(tk))
        else
            tape[k] = c
        end
    end
    tape
end

_create_stage_cache(::Type{V}, len::Int) where {V<:AbstractVector} = create_tape(V, len)
@noinline _create_stage_cache(::Type{Arblib.AcbRefVector}, len::Int) =
    Arblib.AcbRefVector(max(len, 1))
_create_acb_scratch(::Type{V}, tape) where {V} = nothing
@noinline _create_acb_scratch(::Type{Arblib.AcbRefVector}, tape::Arblib.AcbRefVector) =
    (Arblib.Acb(prec = precision(tape)), Arblib.Acb(prec = precision(tape)))

function interpreter(
    ::Type{V},
    sequence::InstructionSequence;
    variables::Vector{Symbol},
    parameters::Vector{Symbol} = Symbol[],
) where {V<:AbstractVector}
    fused = !WASM_BUILD && V <: Vector{<:_FastPolynomialScalar} ?
        _fused_program(sequence) : nothing
    _interpreter(V, sequence, variables, parameters, fused)
end

function _interpreter(::Type{V}, sequence, variables, parameters, fused) where {V<:AbstractVector}
    tape = create_tape(V, fused === nothing ? sequence.tape_space_needed : fused.slots)
    _fill_tape_constants!(tape, sequence)
    need_pcache = (sequence.has_param_stage || sequence.has_t_stage) && !isempty(sequence.parameters_range)
    p_cache = _create_stage_cache(V, need_pcache ? length(sequence.parameters_range) : 0)
    t_cache = _create_stage_cache(V, sequence.has_t_stage ? 1 : 0)
    scratch = _create_acb_scratch(V, tape)
    I = Interpreter(sequence, fused, tape, variables, parameters, p_cache, false, t_cache, false, scratch)
    _exec_stage!(I, sequence.const_instrs, sequence.const_runs)
    I
end

interpreter(::Type{T}, sequence::InstructionSequence; variables::Vector{Symbol},
            parameters::Vector{Symbol} = Symbol[]) where {T} =
    interpreter(Vector{T}, sequence; variables, parameters)

# Scalar and SIMD polynomial interpreters use identical instructions and
# slot numbers. Share this read-only program across widths and workers.
# Every interpreter still owns its tape, caches and precision scratch.
function interpreter(::Type{V}, i::Interpreter) where {V<:AbstractVector}
    if !WASM_BUILD && V <: Vector{<:_FastPolynomialScalar} &&
            i.tape isa Vector{<:_FastPolynomialScalar}
        return _interpreter(V, i.sequence, i.variables, i.parameters, i.fused)
    end
    interpreter(V, i.sequence; variables = i.variables, parameters = i.parameters)
end
interpreter(::Type{T}, i::Interpreter) where {T} = interpreter(Vector{T}, i)

jacobian_interpreter(::Type{T}, F::Union{System,Homotopy}) where {T} =
    interpreter(T, jacobian_instruction_sequence(F);
        variables = Symbol.(variables(F)), parameters = Symbol.(parameters(F)))

@noinline function setprecision!(i::Interpreter{<:AcbRefVector}, prec::Int)
    precision(i.tape) == prec && return i
    i.tape = Arblib.setprecision(i.tape, prec)
    i.p_cache = Arblib.setprecision(i.p_cache, prec)
    i.t_cache = Arblib.setprecision(i.t_cache, prec)
    i.acb_scratch = (Arblib.Acb(prec = prec), Arblib.Acb(prec = prec))
    i.p_valid = false
    i.t_valid = false
    _fill_tape_constants!(i.tape, i.sequence)
    _exec_stage!(i, i.sequence.const_instrs, i.sequence.const_runs)
    i
end

Base.@propagate_inbounds zero!(v::AbstractArray) = fill!(v, 0)
zero!(v::Arblib.AcbVectorLike) = Arblib.zero!(v)
zero!(v::Arblib.AcbMatrixLike) = Arblib.zero!(v)
create_tape(::Type{V}, len) where {V<:AbstractVector} = zero!(similar(V, len))
create_tape(::Type{Arblib.AcbRefVector}, len) = Arblib.AcbRefVector(len)

function nested_ifs(cond_body, elsebranch = nothing)
    orig_expr = Expr(:if, cond_body[1][1], cond_body[1][2])
    expr = orig_expr
    for i = 2:length(cond_body)
        push!(expr.args, Expr(:elseif, cond_body[i][1], cond_body[i][2]))
        expr = expr.args[end]
    end
    elsebranch !== nothing && push!(expr.args, elsebranch)
    orig_expr
end

# Generate one loop per operation pattern at package load.
let
    branches = Tuple{Expr,Expr}[]
    for (i, pattern) in enumerate(_FUSED_OPS)
        op = pattern[1]
        op === OP_POW_INT && continue
        args = Expr[]
        j = 0
        for k = 1:arity(op)
            sub = pattern[k + 1]
            if sub === OP_STOP
                j += 1
                push!(args, :(tape[Int(ins.input[$j])]))
            else
                operands = [:(tape[Int(ins.input[$(j + l)])]) for l = 1:arity(sub)]
                push!(args, Expr(:call, op_call(sub), operands...))
                j += arity(sub)
            end
        end
        @assert j <= 8
        push!(branches, (:(code == $(UInt8(i))), quote
            for k = lo:hi
                ins = instructions[k]
                tape[Int(ins.output)] = $(Expr(:call, op_call(op), args...))
            end
        end))
    end
    @eval @noinline function _exec_fused!(tape, program::_FusedProgram)
        instructions = program.instructions
        lo = 1
        @inbounds for run in program.runs
            hi = Int(run.stop)
            code = run.op
            $(nested_ifs(branches))
            lo = hi + 1
        end
        nothing
    end
end

function ordered_ops()
    ops = OpType[HOT_OPS...]
    for op in instances(OpType)
        op === OP_STOP || op in HOT_OPS || push!(ops, op)
    end
    ops
end

# Build an `op_call(op)` expression reading operands via `arg_fn(k)` (and raw `a2_sym` for OP_POW_INT).
function _op_call_expr(op::OpType, arg_fn, a2_sym::Symbol)
    f = op_call(op)
    op === OP_POW_INT ? :($f($(arg_fn(1)), $a2_sym)) :
        :($f($([arg_fn(k) for k = 1:arity(op)]...)))
end

# Compile the instruction interpreter loop once per tape type via `@eval` (not `@generated`)
# so Julia does not retain uncompressed per-specialization `Core.CodeInfo` ASTs in the pkgimage.
# Pure-polynomial loops (`execute_instructions_poly!`) omit rational/transcendental ops so
# polynomial workloads never pull `extended_transcendental.jl` or transcendental `acb_op_*!`
# into the pkgimage; non-polynomial systems dispatch to `execute_instructions!` behind
# `Base.inferencebarrier` with 0 B heap allocations (both arguments are heap references).
let
    arg_syms = (:arg₁, :arg₂, :arg₃, :arg₄)
    mk_rle_branches(ops) = map(ops) do op
        na = arity(op)
        unpack = [:( $(arg_syms[k]) = Int(instr.input[$k]) ) for k = 1:na]
        call = _op_call_expr(op, k -> :(tape[$(arg_syms[k])]), :arg₂)
        body = quote
            for k = i1:i2
                instr = instructions[k]
                $(unpack...)
                tape[Int(instr.output)] = $call
            end
        end
        (:(op == $op), body)
    end
    mk_acb_rle_branches(ops) = map(ops) do op
        na = arity(op)
        f = acb_op_call(op)
        unpack = [:( $(arg_syms[k]) = instr.input[$k] ) for k = 1:na]
        call = if op === OP_POW_INT
            :($f(tape[o], tape[arg₁], arg₂, m))
        else
            :($f(tape[o], $([:(tape[$(arg_syms[k])]) for k = 1:na]...), m))
        end
        body = quote
            for k = i1:i2
                instr = instructions[k]
                $(unpack...)
                o = instr.output
                $call
            end
        end
        (:(op == $op), body)
    end
    for (fname, ops) in ((:execute_instructions_poly!, collect(HOT_OPS)),
                         (:execute_instructions!, ordered_ops()))
        @eval @noinline function $fname(tape, instructions::Vector{Instruction}, runs::Vector{OpRun})
            @inbounds for r = 1:length(runs)
                run = runs[r]
                op = run.op
                i1 = Int(run.start)
                i2 = Int(run.stop)
                $(nested_ifs(mk_rle_branches(ops)))
            end
            tape
        end
        @eval @noinline function $fname(tape::Arblib.AcbRefVector, instructions::Vector{Instruction},
                runs::Vector{OpRun}, m::Tuple{Arblib.Acb,Arblib.Acb})
            @inbounds begin
                (isempty(tape) || isempty(runs)) && return tape
                for r = 1:length(runs)
                    run = runs[r]
                    op = run.op
                    i1 = Int(run.start)
                    i2 = Int(run.stop)
                    $(nested_ifs(mk_acb_rle_branches(ops)))
                end
            end
            tape
        end
    end
end

@inline function _exec_stage!(I::Interpreter, instrs::Vector{Instruction}, runs::Vector{OpRun})
    isempty(runs) && return nothing
    if I.sequence.is_poly_ops
        @inbounds execute_instructions_poly!(I.tape, instrs, runs)
    else
        Base.inferencebarrier(execute_instructions!)(I.tape, instrs, runs)
    end
    nothing
end
@inline function _exec_stage!(I::Interpreter{Arblib.AcbRefVector}, instrs::Vector{Instruction}, runs::Vector{OpRun})
    isempty(runs) && return nothing
    m = I.acb_scratch::Tuple{Arblib.Acb,Arblib.Acb}
    if I.sequence.is_poly_ops
        @inbounds execute_instructions_poly!(I.tape, instrs, runs, m)
    else
        Base.inferencebarrier(execute_instructions!)(I.tape, instrs, runs, m)
    end
    nothing
end

@inline _val_egal(a::T, b::T) where {T} = isbitstype(T) ? (a === b) : false
@noinline _val_egal(a::Union{Acb,AcbRef}, b::Union{Acb,AcbRef}) = Bool(Arblib.equal(a, b))

# Native polynomial tapes can compare parameters bitwise. Stop at
# the first change, then use a contiguous copy even for wide SIMD values.
@inline function _load_parameters!(I::Interpreter{Vector{T}}, parameters::Vector{T},
        inputs) where {T<:_FastPolynomialScalar}
    changed = !I.p_valid
    if !changed
        @inbounds for i in 1:length(inputs)
            if parameters[i] !== I.p_cache[i]
                changed = true
                break
            end
        end
    end
    _copy_tape_range!(I.tape, inputs, parameters)
    changed && copyto!(I.p_cache, 1, parameters, 1, length(inputs))
    changed
end

@inline function _load_parameters!(I::Interpreter, parameters::AbstractArray, inputs)
    tape = I.tape
    pc = I.p_cache
    changed = !I.p_valid
    @inbounds for (i, k) in enumerate(inputs)
        tape[k] = parameters[i]
        if !changed && !_val_egal(pc[i], tape[k])
            changed = true
        end
    end
    if changed
        @inbounds for (i, k) in enumerate(inputs)
            pc[i] = tape[k]
        end
    end
    changed
end

@inline function _sync_param_stage!(I::Interpreter, parameters::AbstractArray)
    seq = I.sequence
    changed = _load_parameters!(I, parameters, seq.parameters_range)
    if changed
        seq.has_param_stage && _exec_stage!(I, seq.param_instrs, seq.param_runs)
        I.p_valid = true
        I.t_valid = false
    end
    changed
end

@inline function _sync_t_stage!(I::Interpreter, continuation_parameter, p_changed::Bool)
    seq = I.sequence
    ti = seq.continuation_parameter_index
    ti === nothing && return false
    tape = I.tape
    @inbounds tape[ti] = continuation_parameter
    seq.has_t_stage || return false
    tc = I.t_cache
    changed = p_changed || !I.t_valid || !_val_egal(@inbounds(tc[1]), @inbounds(tape[ti]))
    if changed
        @inbounds tc[1] = tape[ti]
        _exec_stage!(I, seq.t_instrs, seq.t_runs)
        I.t_valid = true
    end
    changed
end

@inline function _copy_tape_range!(tape::Vector{T}, r::UnitRange{Int}, src::Vector{T}) where {T}
    n = length(r)
    n > 0 && @inbounds copyto!(tape, first(r), src, 1, n)
    nothing
end
@inline function _copy_tape_range!(tape::AbstractVector, r::UnitRange{Int}, src::AbstractArray)
    @inbounds for (i, k) in enumerate(r)
        tape[k] = src[i]
    end
    nothing
end

# Load parameters, continuation parameter `t`, and variables `x` into `I.tape` (synchronizing
# cached Stage 2/3a invariant sub-stages when `seq.has_stages`). Caller validates bounds.
@inline function _load_tape_inputs!(I::Interpreter, x::AbstractArray, t_val, parameters)
    seq = I.sequence
    params_range = seq.parameters_range
    if !seq.has_stages
        if parameters !== nothing
            _copy_tape_range!(I.tape, params_range, parameters)
        end
        if t_val !== nothing && !isnothing(seq.continuation_parameter_index)
            @inbounds I.tape[seq.continuation_parameter_index] = t_val
        end
    else
        p_changed = if parameters !== nothing
            if (seq.has_param_stage || seq.has_t_stage) && !isempty(params_range)
                _sync_param_stage!(I, parameters)
            else
                _copy_tape_range!(I.tape, params_range, parameters)
                false
            end
        else
            false
        end
        t_val !== nothing && _sync_t_stage!(I, t_val, p_changed)
    end
    _copy_tape_range!(I.tape, seq.variables_range, x)
    nothing
end

@inline function _extract_jacobian!(U::Matrix, seq::InstructionSequence, tape)
    if size(U, 1) == seq.output_dim
        @inbounds for (j, k) in seq.U_assignments
            U[j] = tape[k]
        end
    else
        @inbounds for (r, c, k) in seq.U_rc_assignments
            U[r, c] = tape[k]
        end
    end
    nothing
end
@inline function _extract_jacobian!(U::AbstractMatrix, seq::InstructionSequence, tape)
    @inbounds for (r, c, k) in seq.U_rc_assignments
        U[r, c] = tape[k]
    end
    nothing
end

for has_parameters in (true, false),
    has_continuation_parameter in (true, false),
    has_second_output in (true, false)

    @eval @noinline function execute!(
        u::Union{Nothing,AbstractArray},
        $((has_second_output ? (:(U::AbstractArray),) : ())...),
        I::Interpreter,
        x::AbstractArray,
        $((has_continuation_parameter ? (:continuation_parameter,) : ())...),
        $(has_parameters ? :(parameters::AbstractArray) : :(parameters::Nothing));
        structural_zeros_clean::Bool = false,
    )
        seq = I.sequence
        checkbounds(x, 1:length(seq.variables_range))
        isnothing(parameters) || checkbounds(parameters, 1:length(seq.parameters_range))
        isnothing(u) || checkbounds(u, 1:seq.output_dim)
        $(has_second_output ?
          :(checkbounds(U, 1:seq.output_dim, 1:length(seq.variables_range))) : :())

        _load_tape_inputs!(I, x, $(has_continuation_parameter ? :continuation_parameter : :nothing), parameters)
        if !WASM_BUILD && I.tape isa Vector{<:_FastPolynomialScalar} && I.fused !== nothing
            _exec_fused!(I.tape, I.fused)
        elseif !seq.has_stages
            _exec_stage!(I, seq.instructions, seq.all_runs)
        else
            _exec_stage!(I, seq.x_instrs, seq.x_runs)
        end
        $(
            has_second_output ? quote
                seq.all_U_assigned || structural_zeros_clean || zero!(U)
                _extract_jacobian!(U, seq, I.tape)
                if !isnothing(u)
                    seq.all_u_assigned || zero!(u)
                    @inbounds for (i, k) in seq.u_assignments
                        u[i] = I.tape[k]
                    end
                end
            end : quote
                seq.all_u_assigned || zero!(u)
                @inbounds for (i, k) in seq.u_assignments
                    u[i] = I.tape[k]
                end
            end
        )
        u
    end
end

# TAYLOR
#
# Taylor coefficients are evaluated on an SSA copy of the instruction sequence: every
# instruction writes its own column of `tape`, with `tape[k+1, j]` the k-th coefficient of
# node j. Linear-parameter predictor passes k = 1, 2, 3 use compile-time generated single-
# switch specialized polynomial loops (`execute_linear_k1!/k2!/k3!`) with out-of-line
# `_exec_lin_fallback!` for non-polynomial ops.

const TAYLOR_MAX_ORDER = 4

struct LinTaylorInstr
    input::NTuple{4,Int32}
    op::OpType
    code::UInt8
    output::Int32
end

mutable struct TaylorTape{T}
    const sequence::InstructionSequence
    const instructions::Vector{Instruction}
    const outputs::Vector{Int}
    const tape::Matrix{T}
    const lin_k1_scalar::Vector{Instruction}
    const lin_k1_mixed::Vector{LinTaylorInstr}
    const lin_k2::Vector{LinTaylorInstr}
    const lin_k3::Vector{LinTaylorInstr}
    const dirty_high::Base.RefValue{Bool}
end

function _to_ssa_instructions(seq::InstructionSequence)
    ninputs = last(seq.variables_range)
    column = zeros(Int32, max(seq.tape_space_needed, ninputs))
    column[1:ninputs] .= 1:ninputs
    instructions = Instruction[]
    sizehint!(instructions, length(seq.instructions))
    n = Int32(ninputs)
    for instr in seq.instructions
        instr.op === OP_STOP && break
        input = ntuple(Val(4)) do j
            a = instr.input[j]
            j > arity(instr.op) || should_use_index_not_reference(instr.op, j) ? a : column[a]
        end
        column[instr.output] = (n += Int32(1))
        push!(instructions, Instruction(input, instr.op, n))
    end
    push!(instructions, Instruction((n, n, n, n), OP_STOP, n))
    (instructions, column, n)
end

@inline function _lin_op_deg(op::OpType, ds::NTuple{4,Int}, pow_exp::Int32, cap::Int)
    d = _op_degree(op, ds, pow_exp)
    d < 0 ? cap : min(cap, d)
end

# Frequency-ordered `(op, degree_bounds)` specs for the three linear-parameter passes
# (K = 1: rows 1:2, K = 2: rows 2:3, K = 3: rows 3:4). Both the encoder `_encode_lin`
# and the single-switch loops `execute_linear_k1!/k2!/k3!` are generated from this table.
const LIN_SPECIALIZED_OPS = (
    OP_MULMULADD, OP_MUL, OP_MULADD, OP_ADD4, OP_ADD, OP_SUB, OP_SUBMUL,
    OP_MULSUB, OP_MULMULSUB, OP_SQR, OP_ADD3, OP_NEG, OP_IDENTITY,
)

const _LIN_STOP = 0xff
const _LIN_FALLBACK = 0xfe

const _LIN_PASS_SPECS = (
    # K = 1
    [
        (OP_MULMULADD, (0, 1, 0, 1)), (OP_MUL, (0, 1)), (OP_MULADD, (0, 1, 1)),
        (OP_ADD4, (1, 1, 1, 1)), (OP_ADD, (1, 1)), (OP_ADD, (0, 1)),
        (OP_SUBMUL, (0, 1, 1)), (OP_SUBMUL, (0, 1, 0)), (OP_SUBMUL, (0, 0, 1)),
        (OP_MULADD, (0, 1, 0)), (OP_MULADD, (0, 0, 1)), (OP_MUL, (1, 1)),
        (OP_MULMULADD, (0, 1, 0, 0)), (OP_MULMULADD, (0, 0, 0, 1)), (OP_MULMULADD, (1, 1, 1, 1)),
        (OP_SUB, (1, 1)), (OP_ADD3, (1, 1, 1)), (OP_SQR, (1,)), (OP_NEG, (1,)),
        (OP_MULADD, (1, 1, 0)), (OP_MULADD, (1, 1, 1)), (OP_SUBMUL, (1, 1, 1)),
        (OP_MULSUB, (0, 1, 1)), (OP_MULSUB, (1, 1, 1)),
        (OP_MULMULSUB, (0, 1, 0, 1)), (OP_MULMULSUB, (1, 1, 1, 1)), (OP_IDENTITY, (1,)),
    ],
    # K = 2
    [
        (OP_MULMULADD, (1, 2, 1, 2)), (OP_MUL, (1, 2)), (OP_MUL, (1, 1)),
        (OP_MULADD, (1, 2, 2)), (OP_ADD4, (2, 2, 2, 2)), (OP_ADD, (2, 2)),
        (OP_MUL, (2, 2)), (OP_SUBMUL, (1, 1, 2)), (OP_SUBMUL, (1, 2, 2)),
        (OP_MULADD, (1, 1, 2)), (OP_MULMULADD, (1, 1, 1, 1)),
        (OP_SQR, (1,)), (OP_SQR, (2,)), (OP_SUB, (2, 2)), (OP_ADD3, (2, 2, 2)),
        (OP_MUL, (0, 2)), (OP_MULADD, (0, 2, 2)), (OP_MULADD, (2, 2, 2)),
        (OP_MULMULADD, (2, 2, 2, 2)), (OP_SUBMUL, (0, 2, 2)), (OP_SUBMUL, (2, 2, 2)),
        (OP_NEG, (2,)), (OP_MULSUB, (1, 2, 2)), (OP_MULSUB, (2, 2, 2)),
        (OP_MULMULSUB, (1, 2, 1, 2)), (OP_MULMULSUB, (2, 2, 2, 2)), (OP_IDENTITY, (2,)),
    ],
    # K = 3
    [
        (OP_MULMULADD, (1, 3, 1, 3)), (OP_MUL, (1, 3)), (OP_MUL, (2, 3)),
        (OP_MULADD, (2, 3, 3)), (OP_MULADD, (1, 3, 3)), (OP_ADD4, (3, 3, 3, 3)),
        (OP_ADD, (3, 3)), (OP_MUL, (2, 2)), (OP_MUL, (1, 2)), (OP_MUL, (3, 3)),
        (OP_MULADD, (2, 2, 3)), (OP_MULADD, (1, 2, 3)),
        (OP_SUBMUL, (1, 3, 3)), (OP_SUBMUL, (2, 3, 3)),
        (OP_SQR, (2,)), (OP_SQR, (3,)), (OP_SUB, (3, 3)), (OP_ADD3, (3, 3, 3)),
        (OP_MUL, (0, 3)), (OP_MULADD, (0, 3, 3)), (OP_MULADD, (3, 3, 3)),
        (OP_MULMULADD, (3, 3, 3, 3)), (OP_SUBMUL, (3, 3, 3)), (OP_NEG, (3,)),
        (OP_MULSUB, (1, 3, 3)), (OP_MULSUB, (2, 3, 3)), (OP_MULSUB, (3, 3, 3)),
        (OP_MULMULSUB, (1, 3, 1, 3)), (OP_MULMULSUB, (3, 3, 3, 3)), (OP_IDENTITY, (3,)),
    ],
)

# Encode `(op, d1..d4)` to its tightest matching pass-K opcode (`UInt8`).
const _LIN_ENCODERS = ntuple(Val(3)) do K
    specs = _LIN_PASS_SPECS[K]
    by_op = Dict{OpType,Vector{Tuple{Tuple,UInt8}}}()
    for (idx, (op, b)) in enumerate(specs)
        push!(get!(by_op, op, Tuple{Tuple,UInt8}[]), (b, UInt8(idx)))
    end
    for v in values(by_op)
        sort!(v; by = x -> (sum(x[1]), x[1]))
    end
    by_op
end

function _encode_lin(K::Int, op::OpType, d1::Int, d2::Int, d3::Int, d4::Int)::UInt8
    cands = get(_LIN_ENCODERS[K], op, nothing)
    cands === nothing && return _LIN_FALLBACK
    ds = (d1, d2, d3, d4)
    for (b, code) in cands
        ok = true
        for j in eachindex(b)
            ds[j] <= b[j] || (ok = false; break)
        end
        ok && return code
    end
    _LIN_FALLBACK
end

function _canon_lin_instr(K::Int, op::OpType, a::NTuple{4,Int32}, d::NTuple{4,Int}, out::Int32)
    i1, i2, i3, i4 = a
    t1, t2, t3, t4 = d
    if (op === OP_ADD || op === OP_MUL || op === OP_MULADD || op === OP_MULSUB ||
        op === OP_SUBMUL || op === OP_MULMULADD || op === OP_MULMULSUB) && t1 > t2
        i1, i2 = i2, i1; t1, t2 = t2, t1
    end
    if (op === OP_MULMULADD || op === OP_MULMULSUB) && t3 > t4
        i3, i4 = i4, i3; t3, t4 = t4, t3
    end
    LinTaylorInstr((i1, i2, i3, i4), op, _encode_lin(K, op, t1, t2, t3, t4), out)
end

function _build_linear_passes(
    seq::InstructionSequence, instructions::Vector{Instruction}, ncols::Int, lower = nothing,
)
    dep_x = _analyze_ssa(seq, instructions, ncols).dep_x
    degs = (zeros(Int, ncols), zeros(Int, ncols), zeros(Int, ncols))
    for d in degs
        for j in seq.parameters_range; d[j] = 1; end
        isnothing(seq.continuation_parameter_index) || (d[seq.continuation_parameter_index] = 1)
    end
    for j in seq.variables_range
        degs[1][j] = 0; degs[2][j] = 1; degs[3][j] = 2
    end

    k1_scalar = Instruction[]
    k1_mixed = LinTaylorInstr[]
    k2 = LinTaylorInstr[]
    k3 = LinTaylorInstr[]

    for instr in instructions
        op = instr.op
        op === OP_STOP && break
        o = Int(instr.output)
        na = arity(op)
        a = instr.input
        r2 = na >= 2 && !should_use_index_not_reference(op, 2)
        r3 = na >= 3
        r4 = na >= 4

        d1 = (degs[1][a[1]], r2 ? degs[1][a[2]] : 0, r3 ? degs[1][a[3]] : 0, r4 ? degs[1][a[4]] : 0)
        # A predictor reads only coefficient K of an output used in sums.
        # Leave it zero if the polynomial has degree below K. Only omit
        # operations with a high-only kernel in every pass. A fallback can
        # write the preceding row on the next pass.
        high = lower !== nothing && !lower[o] && op in LIN_SPECIALIZED_OPS
        do1 = _lin_op_deg(op, d1, a[2], 1)
        degs[1][o] = do1
        if do1 == 0
            high || push!(k1_scalar, instr)
        else
            push!(k1_mixed, _canon_lin_instr(1, op, a, d1, instr.output))
        end

        d2 = (degs[2][a[1]], r2 ? degs[2][a[2]] : 0, r3 ? degs[2][a[3]] : 0, r4 ? degs[2][a[4]] : 0)
        do2 = _lin_op_deg(op, d2, a[2], 2)
        degs[2][o] = do2
        ((!high && dep_x[o]) || do2 >= 2) && push!(k2, _canon_lin_instr(2, op, a, d2, instr.output))

        d3 = (degs[3][a[1]], r2 ? degs[3][a[2]] : 0, r3 ? degs[3][a[3]] : 0, r4 ? degs[3][a[4]] : 0)
        do3 = _lin_op_deg(op, d3, a[2], 3)
        degs[3][o] = do3
        ((!high && dep_x[o]) || do3 >= 3) && push!(k3, _canon_lin_instr(3, op, a, d3, instr.output))
    end
    stop1 = Instruction((Int32(1), Int32(1), Int32(1), Int32(1)), OP_STOP, Int32(1))
    stopl = LinTaylorInstr((Int32(1), Int32(1), Int32(1), Int32(1)), OP_STOP, _LIN_STOP, Int32(1))
    push!(k1_scalar, stop1)
    push!(k1_mixed, stopl); push!(k2, stopl); push!(k3, stopl)
    (k1_scalar, k1_mixed, k2, k3)
end

TaylorTape{T}(seq::InstructionSequence) where {T} = _build_taylor_tape(T, seq, false)

function _build_taylor_tape(::Type{T}, seq::InstructionSequence, predictor::Bool) where {T}
    instructions, column, n = _to_ssa_instructions(seq)
    outputs = zeros(Int, seq.output_dim)
    for (i, k) in seq.u_assignments
        outputs[i] = column[k]
    end
    tape = zeros(T, TAYLOR_MAX_ORDER + 1, n)
    for (j, c) in zip(seq.constants_range, seq.constants)
        tape[1, j] = _convert_tape_const(T, c)
    end
    lower = predictor && seq.is_poly_ops ? _predictor_dependencies(instructions, n) : nothing
    k1s, k1m, k2, k3 = _build_linear_passes(seq, instructions, Int(n), lower)
    result = TaylorTape{T}(seq, instructions, outputs, tape, k1s, k1m, k2, k3, Ref(false))
    lower === nothing || _mark_predictor_outputs!(result, lower)
    result
end

# On a curved path the predictor needs only row K+1 of each output.
# Keep both rows for products and their dependencies. Since the tape
# uses SSA, instructions with no lower-row consumers can run last.
struct ArcPredictor{T}
    sequence::InstructionSequence
    outputs::Vector{Int}
    tape::Matrix{T}
    full::Vector{Instruction}
    high::Vector{Instruction}
end

function ArcPredictor{T}(seq::InstructionSequence) where {T}
    instructions, column, n = _to_ssa_instructions(seq)
    outputs = zeros(Int, seq.output_dim)
    for (i, k) in seq.u_assignments
        outputs[i] = column[k]
    end
    tape = zeros(T, 4, n)
    for (j, c) in zip(seq.constants_range, seq.constants)
        tape[1, j] = _convert_tape_const(T, c)
    end
    needs_lower = _predictor_dependencies(instructions, n)
    full, high = Instruction[], Instruction[]
    for ins in instructions
        ins.op === OP_STOP && break
        push!(needs_lower[ins.output] ? full : high, ins)
    end
    push!(full, last(instructions))
    push!(high, last(instructions))
    ArcPredictor{T}(seq, outputs, tape, full, high)
end

function _predictor_dependencies(instructions, n)
    needs_lower = falses(n)
    for ins in Iterators.reverse(instructions)
        op = ins.op
        op === OP_STOP && continue
        for k = 1:arity(op)
            should_use_index_not_reference(op, k) && continue
            additive = op in (OP_IDENTITY, OP_NEG, OP_ADD, OP_SUB, OP_ADD3, OP_ADD4) ||
                (k == 3 && op in (OP_MULADD, OP_SUBMUL, OP_MULSUB))
            if !additive || needs_lower[ins.output]
                needs_lower[ins.input[k]] = true
            end
        end
    end
    needs_lower
end

# The linear batch predictor reads only coefficient K of each output.
# A sum uses lower rows only if its result feeds a product. Trace the
# required rows back through the SSA graph and keep all product factors.
# This tape is private to the predictor. Other callers can request full series.
_predictor_tape(seq::InstructionSequence) = _build_taylor_tape(ComplexVec8, seq, true)

function _mark_predictor_outputs!(tape::TaylorTape{ComplexVec8}, needs_lower)
    for (K, pass) in enumerate((tape.lin_k1_mixed, tape.lin_k2, tape.lin_k3))
        n = length(_LIN_PASS_SPECS[K])
        for i in eachindex(pass)
            ins = pass[i]
            (ins.code > n || needs_lower[ins.output]) && continue
            pass[i] = LinTaylorInstr(ins.input, ins.op, ins.code + n, ins.output)
        end
    end
    tape
end

taylor_coefficient(v::Number, k) = k == 0 ? v : zero(v)
taylor_coefficient(v::ComplexVec, k) = k == 0 ? v : zero(v)
taylor_coefficient(v::Tuple, k) = k < length(v) ? v[k + 1] : zero(v[1])
taylor_coefficient(v::TruncatedTaylorSeries, k) = taylor_coefficient(v.val, k)

for K = 1:TAYLOR_MAX_ORDER
    elems = [:(tape[$k, a]) for k = 1:(K + 1)]
    @eval @inline _tape_series(tape, a::Int, ::Val{$K}) =
        @inbounds TruncatedTaylorSeries(($(elems...),))
end
@inline _tape_series(tape, a::Int, ::Val{K}) where {K} =
    TruncatedTaylorSeries(ntuple(k -> @inbounds(tape[k, a]), Val(K + 1)))

for K = 1:TAYLOR_MAX_ORDER
    writes = [k < K ? :(L <= $k && (tape[$(k + 1), o] = v[$(k + 1)])) : :(tape[$(K + 1), o] = v[$(K + 1)]) for k = 0:K]
    @eval @inline function _store_taylor!(tape, o::Int, v::Tuple, L::Int, ::Val{$K})
        @inbounds begin $(writes...) end
        nothing
    end
end
@inline function _store_taylor!(tape, o::Int, v::Tuple, L::Int, ::Val{K}) where {K}
    @inbounds for k = L:K
        tape[k + 1, o] = v[k + 1]
    end
    nothing
end

# Pure scalar pass for all degree-0 (x-only / const) ops in linear pass k = 1.
# Polynomial systems use `execute_scalar_k1_poly!` so transcendental ops stay cold.
let
    arg_syms = (:a₁, :a₂, :a₃, :a₄)
    mk_branches(ops) = map(ops) do sop
        call = _op_call_expr(sop, k -> :(tape[1, $(arg_syms[k])]), :a₂)
        (:(op == $sop), quote tape[1, o] = $call; tape[2, o] = z end)
    end
    for (fname, ops) in ((:execute_scalar_k1_poly!, collect(HOT_OPS)),
                         (:execute_scalar_k1!, ordered_ops()))
        @eval @noinline function $fname(tape::Matrix{T}, instructions::Vector{Instruction}) where {T}
            k = 0
            z = zero(T)
            @inbounds while true
                instr = instructions[k += 1]
                op = instr.op
                a₁ = Int(instr.input[1]); a₂ = Int(instr.input[2])
                a₃ = Int(instr.input[3]); a₄ = Int(instr.input[4])
                o = Int(instr.output)
                $(nested_ifs(mk_branches(ops), :(break)))
            end
            tape
        end
    end
end

# Keep the products in the linear Taylor kernel so intermediate series stay local.
# Match the grouping of taylor_op_cb, taylor_op_mul3 and taylor_op_mul4 exactly.
@noinline function _exec_lin_poly_fallback!(tape, op, a₁, a₂, a₃, a₄, o, V::Val{K}, L::Int) where {K}
    x = _tape_series(tape, a₁, V)
    r = if op === OP_CB
        taylor_op_mul(V, taylor_op_sqr(V, x), x)
    elseif op === OP_MUL3
        xy = taylor_op_mul(V, x, _tape_series(tape, a₂, V))
        taylor_op_mul(V, xy, _tape_series(tape, a₃, V))
    elseif op === OP_MUL4
        xy = taylor_op_mul(V, x, _tape_series(tape, a₂, V))
        zw = taylor_op_mul(V, _tape_series(tape, a₃, V), _tape_series(tape, a₄, V))
        taylor_op_mul(V, xy, zw)
    elseif op === OP_POW_INT
        taylor_op_pow_int(V, x, a₂)
    else
        return nothing
    end
    _store_taylor!(tape, o, r.val, L, V)
end

# Compile-time AST generator for `execute_linear_k1!`, `execute_linear_k2!`, `execute_linear_k3!`.
# Emits exact single-switch specialized polynomial loops with fused `op_muladd`/`op_mulmuladd`
# and zero-degree pruning — identical machine code to hand-unrolled loops.
let
    arg_syms = (:a₁, :a₂, :a₃, :a₄)

    # Combine a list of product pairs `(x_i, y_i)` into fused op_mul/op_mulmuladd/op_muladd expr.
    function emit_prod(pairs::Vector{Tuple{Any,Any}})
        n = length(pairs)
        n == 0 && return nothing
        n == 1 && return :(op_mul($(pairs[1][1]), $(pairs[1][2])))
        n == 2 && return :(op_mulmuladd($(pairs[1][1]), $(pairs[1][2]), $(pairs[2][1]), $(pairs[2][2])))
        n == 3 && return :(op_muladd($(pairs[1][1]), $(pairs[1][2]),
            op_mulmuladd($(pairs[2][1]), $(pairs[2][2]), $(pairs[3][1]), $(pairs[3][2]))))
        :(op_add(
            op_mulmuladd($(pairs[1][1]), $(pairs[1][2]), $(pairs[2][1]), $(pairs[2][2])),
            op_mulmuladd($(pairs[3][1]), $(pairs[3][2]), $(pairs[4][1]), $(pairs[4][2]))))
    end

    # Fuse `p ± q` or `p ± c` when `p`/`q` are single-term products.
    function emit_lin_comb(p_pairs, q_pairs, c_expr, op::OpType)
        if op === OP_MUL
            return emit_prod(p_pairs)
        elseif op === OP_MULADD
            c_expr === nothing && return emit_prod(p_pairs)
            isempty(p_pairs) && return c_expr
            length(p_pairs) == 1 && return :(op_muladd($(p_pairs[1][1]), $(p_pairs[1][2]), $c_expr))
            return :(op_add($(emit_prod(p_pairs)), $c_expr))
        elseif op === OP_MULSUB
            c_expr === nothing && return emit_prod(p_pairs)
            isempty(p_pairs) && return :(op_neg($c_expr))
            length(p_pairs) == 1 && return :(op_mulsub($(p_pairs[1][1]), $(p_pairs[1][2]), $c_expr))
            return :(op_sub($(emit_prod(p_pairs)), $c_expr))
        elseif op === OP_SUBMUL # c - a*b
            c_expr === nothing && return isempty(p_pairs) ? nothing : :(op_neg($(emit_prod(p_pairs))))
            isempty(p_pairs) && return c_expr
            length(p_pairs) == 1 && return :(op_submul($(p_pairs[1][1]), $(p_pairs[1][2]), $c_expr))
            return :(op_sub($c_expr, $(emit_prod(p_pairs))))
        elseif op === OP_MULMULADD
            isempty(q_pairs) && return emit_prod(p_pairs)
            isempty(p_pairs) && return emit_prod(q_pairs)
            (length(p_pairs) == 1 && length(q_pairs) == 1) &&
                return :(op_mulmuladd($(p_pairs[1][1]), $(p_pairs[1][2]), $(q_pairs[1][1]), $(q_pairs[1][2])))
            return :(op_add($(emit_prod(p_pairs)), $(emit_prod(q_pairs))))
        else # OP_MULMULSUB
            isempty(q_pairs) && return emit_prod(p_pairs)
            isempty(p_pairs) && return :(op_neg($(emit_prod(q_pairs))))
            (length(p_pairs) == 1 && length(q_pairs) == 1) &&
                return :(op_mulmulsub($(p_pairs[1][1]), $(p_pairs[1][2]), $(q_pairs[1][1]), $(q_pairs[1][2])))
            return :(op_sub($(emit_prod(p_pairs)), $(emit_prod(q_pairs))))
        end
    end

    # Generate a two-row update or only the highest coefficient for the predictor.
    function emit_case(K::Int, op::OpType, bounds::Tuple, high_only::Bool)
        reads = Dict{Tuple{Int,Int},Int}()
        function use(slot::Int, deg::Int)
            reads[(slot, deg)] = get(reads, (slot, deg), 0) + 1
            Symbol(:_t_, slot, :_, deg)
        end
        function row_rhs(m::Int)
            if op === OP_IDENTITY
                return use(1, m)
            elseif op === OP_NEG
                return :(op_neg($(use(1, m))))
            elseif op === OP_ADD
                m > bounds[1] && return use(2, m)
                m > bounds[2] && return use(1, m)
                return :(op_add($(use(1, m)), $(use(2, m))))
            elseif op === OP_SUB
                return :(op_sub($(use(1, m)), $(use(2, m))))
            elseif op === OP_ADD3
                return :(op_add3($(use(1, m)), $(use(2, m)), $(use(3, m))))
            elseif op === OP_ADD4
                return :(op_add4($(use(1, m)), $(use(2, m)), $(use(3, m)), $(use(4, m))))
            elseif op === OP_SQR
                da = bounds[1]
                off = Tuple{Any,Any}[]
                diag = nothing
                for i = 0:(m ÷ 2)
                    j = m - i
                    (i <= da && j <= da) || continue
                    if i == j
                        diag = :(op_sqr($(use(1, i))))
                    else
                        xi = use(1, i)
                        push!(off, (:(op_add($xi, $xi)), use(1, j)))
                    end
                end
                if diag === nothing
                    return emit_prod(off)
                elseif isempty(off)
                    return diag
                else
                    return :(op_muladd($(off[1][1]), $(off[1][2]), $diag))
                end
            else
                da, db = bounds[1], bounds[2]
                p_pairs = Tuple{Any,Any}[(use(1, i), use(2, m - i)) for i = 0:m if i <= da && (m - i) <= db]
                q_pairs = Tuple{Any,Any}[]
                c_expr = nothing
                if op === OP_MULMULADD || op === OP_MULMULSUB
                    dc, dd = bounds[3], bounds[4]
                    q_pairs = Tuple{Any,Any}[(use(3, i), use(4, m - i)) for i = 0:m if i <= dc && (m - i) <= dd]
                elseif op === OP_MULADD || op === OP_MULSUB || op === OP_SUBMUL
                    m <= bounds[3] && (c_expr = use(3, m))
                end
                return emit_lin_comb(p_pairs, q_pairs, c_expr, op)
            end
        end

        e_lo = high_only ? nothing : row_rhs(K - 1)
        e_hi = row_rhs(K)

        # TaylorTape always has TAYLOR_MAX_ORDER + 1 rows. Use its fixed stride
        # for the larger passes so each operand needs no dynamic stride load.
        tape_ref(row, col) = K == 1 ? :(tape[$row, $col]) :
            :(tape[$row + $(TAYLOR_MAX_ORDER + 1) * ($col - 1)])

        # Inline single-use tape reads directly; hoist multi-use reads into local vars.
        inlines = Dict{Symbol,Any}()
        preludes = Expr[]
        for ((slot, deg), cnt) in sort!(collect(reads))
            sym = Symbol(:_t_, slot, :_, deg)
            texpr = tape_ref(deg + 1, arg_syms[slot])
            if cnt == 1
                inlines[sym] = texpr
            else
                push!(preludes, :($sym = $texpr))
            end
        end
        subst(x) = x isa Symbol ? get(inlines, x, x) :
            x isa Expr ? Expr(x.head, map(subst, x.args)...) : x
        quote
            $(preludes...)
            $(high_only ? nothing : :($(tape_ref(K, :o)) = $(subst(e_lo))))
            $(tape_ref(K + 1, :o)) = $(subst(e_hi))
        end
    end

    # Dispatch once per run of identical updates. The stop instruction
    # terminates the last run without a separate length check.
    function emit_run(rhs, code)
        quote
            while true
                instr = instructions[k += 1]
                a₁ = Int(instr.input[1]); a₂ = Int(instr.input[2])
                a₃ = Int(instr.input[3]); a₄ = Int(instr.input[4])
                o = Int(instr.output)
                $rhs
                instructions[k + 1].code == $code || break
            end
        end
    end

    for (K, fname) in ((1, :execute_linear_k1!), (2, :execute_linear_k2!), (3, :execute_linear_k3!))
        specs = _LIN_PASS_SPECS[K]
        n = length(specs)
        @assert 2n < _LIN_FALLBACK
        branches = [(:(c == $(UInt8(i))), emit_run(emit_case(K, op, b, false), UInt8(i)))
                    for (i, (op, b)) in enumerate(specs)]
        high = [(:(c == $(UInt8(i + n))), emit_run(emit_case(K, op, b, true), UInt8(i + n)))
                for (i, (op, b)) in enumerate(specs)]
        fb = emit_run(:(_exec_lin_poly_fallback!(tape, instr.op, a₁, a₂, a₃, a₄, o, Val($K), $(K - 1))), _LIN_FALLBACK)
        fallback = :(T === ComplexVec8 ? $(nested_ifs(high, fb)) : $fb)
        @eval @noinline function $fname(tape::Matrix{T}, instructions::Vector{LinTaylorInstr}) where {T}
            size(tape, 1) == TAYLOR_MAX_ORDER + 1 || throw(DimensionMismatch("invalid Taylor tape stride"))
            k = 0
            @inbounds while true
                c = instructions[k + 1].code
                c == $_LIN_STOP && break
                $(nested_ifs(branches, fallback))
            end
            tape
        end
    end
end

# Only inline compact 1/2-arg polynomial ops into `execute_taylor_tape!`; route 3/4-arg
# ops, divisions, and transcendentals through `_taylor_op_invoke` (0 B alloc, compact IR).
const _FAST_TAYLOR_OPS = (OP_IDENTITY, OP_NEG, OP_ADD, OP_SUB, OP_MUL, OP_SQR)

let
    series(a) = :(_tape_series(tape, $a, V))
    scalar(a) = :(tape[1, $a])
    args = (:a₁, :a₂, :a₃, :a₄)
    function mk_call(f, n, scalar_mask, do_inline)
        cargs = ((scalar_mask & (1 << (j - 1))) != 0 ? scalar(args[j]) : series(args[j]) for j = 1:n)
        do_inline ? :(@inline $f(V, $(cargs...))) : :(_taylor_op_invoke($f, V, $(cargs...)))
    end
    function mk_branches(ops, specialize_f64::Bool)
        map(ops) do op
            f = taylor_op_call(op)
            n = arity(op)
            do_inline = specialize_f64 && (op in _FAST_TAYLOR_OPS)
            r = if op === OP_POW_INT
                :(_taylor_op_invoke($f, V, $(series(:a₁)), a₂))
            elseif !do_inline || n == 1
                mk_call(f, n, 0, do_inline)
            else
                nested_ifs([(:($(args[j]) ≤ scalar_end), mk_call(f, n, 1 << (j - 1), true)) for j = 1:n],
                           mk_call(f, n, 0, true))
            end
            (:(op == $op), quote r = $r; _store_taylor!(tape, o, r.val, L, V) end)
        end
    end
    # A curved parameter path uses full series for both factors. Keep the
    # operand order of the generic Taylor methods. During an incremental
    # pass only coefficients K-1 and K can change. Inlining the arithmetic
    # lets the compiler omit the lower coefficients of the result.
    pair_branches = map(collect(HOT_OPS)) do op
        n = arity(op)
        rhs = if op in (OP_CB, OP_MUL3, OP_MUL4, OP_POW_INT)
            :(_exec_lin_poly_fallback!(tape, $op, a₁, a₂, a₃, a₄, o, V, HIGH ? K : K - 1))
        else
            f = taylor_op_call(op)
            call = mk_call(f, n, 0, true)
            if op in (OP_MULMULADD, OP_MULMULSUB)
                # Constant multipliers have no higher coefficients. Keep
                # the same summation order for the two products.
                scaled = mk_call(f, n, 5, true)
                call = :(T <: ComplexVec && a₁ <= scalar_end && a₃ <= scalar_end ?
                         $scaled : $call)
            elseif op in (OP_MULADD, OP_MULSUB, OP_SUBMUL)
                scaled = mk_call(f, n, 1, true)
                call = :(T <: ComplexVec && a₁ <= scalar_end ? $scaled : $call)
            elseif n == 2 && op in _FAST_TAYLOR_OPS
                scalar_call = nested_ifs([(:($(args[j]) ≤ scalar_end),
                    mk_call(f, n, 1 << (j - 1), true)) for j = 1:n], call)
                call = op === OP_MUL ? scalar_call : :(T === ComplexF64 ? $scalar_call : $call)
            end
            quote
                r = $call
                HIGH || (tape[K, o] = r.val[K])
                tape[K + 1, o] = r.val[K + 1]
            end
        end
        (:(op == $op), quote
            while true
                instr = instructions[k += 1]
                a₁ = Int(instr.input[1]); a₂ = Int(instr.input[2])
                a₃ = Int(instr.input[3]); a₄ = Int(instr.input[4])
                o = Int(instr.output)
                $rhs
                instructions[k + 1].op == $op || break
            end
        end)
    end
    @eval @noinline function _execute_taylor_pair!(
        tape::Matrix{T}, instructions::Vector{Instruction}, V::Val{K}, scalar_end,
        ::Val{HIGH} = Val(false),
    ) where {T,K,HIGH}
        k = 0
        @inbounds while true
            op = instructions[k + 1].op
            $(nested_ifs(pair_branches, :(break)))
        end
        tape
    end

    for (fname, ops) in ((:execute_taylor_tape_poly!, collect(HOT_OPS)),
                         (:execute_taylor_tape!, ordered_ops()))
        for (sig, br) in ((:(tape::Matrix{ComplexF64}), mk_branches(ops, true)),
                          (:tape, mk_branches(ops, false)))
            @eval @noinline function $fname($sig, instructions, V::Val{K}, L::Int, scalar_end) where {K}
                k = 0
                @inbounds while true
                    instr = instructions[k += 1]
                    op = instr.op
                    a₁ = Int(instr.input[1]); a₂ = Int(instr.input[2])
                    a₃ = Int(instr.input[3]); a₄ = Int(instr.input[4])
                    o = Int(instr.output)
                    $(nested_ifs(br, :(break)))
                end
                tape
            end
        end
    end
end

@noinline function _exec_taylor_tape_full!(
    I::TaylorTape{T},
    ::Val{K},
    is_inc::Bool,
    p_or_t_taylor::Bool,
) where {T,K}
    seq = I.sequence
    scalar_end = p_or_t_taylor ? last(seq.constants_range) : last(seq.parameters_range)
    L = is_inc ? (K - 1) : 0
    execute_taylor_tape!(I.tape, I.instructions, Val(K), L, scalar_end)
    nothing
end

@inline function _run_linear_taylor!(
    ::Val{K},
    I::TaylorTape{T},
    x::TaylorVector{K},
    t,
    p,
    incremental::Bool,
) where {K,T}
    seq = I.sequence
    tape = I.tape
    vars = seq.variables_range
    ti = seq.continuation_parameter_index
    z = zero(T)
    xd = x.data
    if !seq.is_poly_ops
        p_or_t_taylor = (p isa TaylorVector{2} || !isnothing(t))
        if K == 1 || !incremental || I.dirty_high[]
            if I.dirty_high[]
                @inbounds for j in axes(tape, 2)
                    tape[2, j] = z; tape[3, j] = z; tape[4, j] = z; tape[5, j] = z
                end
                I.dirty_high[] = false
            end
            @inbounds for (i, j) in enumerate(vars)
                for k = 1:K
                    tape[k, j] = xd[k, i]
                end
                tape[K + 1, j] = z
            end
            if p isa TaylorVector{2}
                pd = p.data
                @inbounds for (i, j) in enumerate(seq.parameters_range)
                    tape[1, j] = pd[1, i]; tape[2, j] = pd[2, i]
                    K >= 2 && (tape[3, j] = z)
                    K >= 3 && (tape[4, j] = z)
                end
            elseif !isnothing(p)
                @inbounds for (i, j) in enumerate(seq.parameters_range)
                    tape[1, j] = p[i]; tape[2, j] = z
                    K >= 2 && (tape[3, j] = z)
                    K >= 3 && (tape[4, j] = z)
                end
            end
            if !isnothing(ti) && !isnothing(t)
                @inbounds begin
                    tape[1, ti] = t[1]; tape[2, ti] = t[2]
                    K >= 2 && (tape[3, ti] = z)
                    K >= 3 && (tape[4, ti] = z)
                end
            end
            Base.inferencebarrier(_exec_taylor_tape_full!)(I, Val(K), false, p_or_t_taylor)
        else
            @inbounds for (i, j) in enumerate(vars)
                tape[K, j] = xd[K, i]; tape[K + 1, j] = z
            end
            @inbounds for j in seq.parameters_range
                tape[K + 1, j] = z
            end
            !isnothing(ti) && (@inbounds tape[K + 1, ti] = z)
            Base.inferencebarrier(_exec_taylor_tape_full!)(I, Val(K), true, p_or_t_taylor)
        end
        return nothing
    end
    if K == 1 || !incremental || I.dirty_high[]
        if I.dirty_high[]
            @inbounds for j in axes(tape, 2)
                tape[2, j] = z; tape[3, j] = z; tape[4, j] = z; tape[5, j] = z
            end
            I.dirty_high[] = false
        end
        @inbounds for (i, j) in enumerate(vars)
            tape[1, j] = xd[1, i]; tape[2, j] = z
        end
        if p isa TaylorVector{2}
            pd = p.data
            @inbounds for (i, j) in enumerate(seq.parameters_range)
                tape[1, j] = pd[1, i]; tape[2, j] = pd[2, i]
            end
        elseif !isnothing(p)
            @inbounds for (i, j) in enumerate(seq.parameters_range)
                tape[1, j] = p[i]; tape[2, j] = z
            end
        end
        if !isnothing(ti) && !isnothing(t)
            @inbounds begin tape[1, ti] = t[1]; tape[2, ti] = t[2] end
        end
        execute_scalar_k1_poly!(tape, I.lin_k1_scalar)
        execute_linear_k1!(tape, I.lin_k1_mixed)
        if K >= 2
            @inbounds for (i, j) in enumerate(vars)
                tape[2, j] = xd[2, i]; tape[3, j] = z
            end
            execute_linear_k2!(tape, I.lin_k2)
        end
        if K >= 3
            @inbounds for (i, j) in enumerate(vars)
                tape[3, j] = xd[3, i]; tape[4, j] = z
            end
            execute_linear_k3!(tape, I.lin_k3)
        end
    elseif K == 2
        @inbounds for (i, j) in enumerate(vars)
            tape[2, j] = xd[2, i]; tape[3, j] = z
        end
        execute_linear_k2!(tape, I.lin_k2)
    else # K == 3
        @inbounds for (i, j) in enumerate(vars)
            tape[3, j] = xd[3, i]; tape[4, j] = z
        end
        execute_linear_k3!(tape, I.lin_k3)
    end
    nothing
end

@inline function _check_taylor_bounds(u, seq::InstructionSequence, x, p)
    checkbounds(x, 1:length(seq.variables_range))
    if isnothing(p)
        isempty(seq.parameters_range) || throw(ArgumentError("System/Homotopy requires parameters"))
    else
        checkbounds(p, 1:length(seq.parameters_range))
    end
    checkbounds(u, 1:seq.output_dim)
end

"""
    execute_taylor!(u, ::Val{K}, I::TaylorTape, x, t, p; incremental = false,
                    assign_highest_order_only = u isa Vector)

Compute the Taylor series of order `K` of the outputs at `x` (coefficients of `x` beyond
those given are zero), continuation parameter `t` (`nothing` or a tuple) and parameters
`p`. With `incremental = true`, the previous call must have been order `K-1` at the same
base point with the same coefficients 0:K-2 of `x`, `t` and `p`; only coefficients `K-1`
and `K` of `x` are read.
"""
@noinline function _execute_taylor_simd_high!(
    ::Val{K},
    I::TaylorTape{T},
    xd::Matrix{T},
    t::Union{Nothing,Tuple{T,T}},
    p::Union{Nothing,TaylorVector{2,T},AbstractVector{T}},
) where {K,T<:ComplexVec}
    seq = I.sequence
    tape = I.tape
    z = zero(T)
    I.dirty_high[] = true
    p_or_t_taylor = (p isa TaylorVector{2,T} || !isnothing(t))
    scalar_end = p_or_t_taylor ?
        last(seq.constants_range) : last(seq.parameters_range)
    ti = seq.continuation_parameter_index
    @inbounds for k = 0:K
        for (i, j) in enumerate(seq.variables_range)
            tape[k + 1, j] = k < size(xd, 1) ? xd[k + 1, i] : z
        end
        if !isnothing(p)
            for (i, j) in enumerate(seq.parameters_range)
                tape[k + 1, j] = p isa TaylorVector{2,T} ? (k <= 1 ? p.data[k + 1, i] : z) : (k == 0 ? p[i] : z)
            end
        end
        if !isnothing(ti) && !isnothing(t)
            tape[k + 1, ti] = k == 0 ? t[1] : (k == 1 ? t[2] : z)
        end
    end
    if seq.is_poly_ops
        execute_taylor_tape_poly!(tape, I.instructions, Val(K), 0, scalar_end)
    else
        Base.inferencebarrier(_exec_taylor_tape_full!)(I, Val(K), false, p_or_t_taylor)
    end
    nothing
end

# Dedicated SIMD linear-parameter / linear-t fast path for `ComplexVec`: avoids compiling
# the 6 generic `execute_taylor_tape!` specializations (never reached by the batch tracker).
function execute_taylor!(
    u::Union{Vector{T},TaylorVector{4,T}},
    ::Val{K},
    I::TaylorTape{T},
    x::TaylorVector{K,T},
    t::Union{Nothing,Tuple{T,T}},
    p::Union{Nothing,TaylorVector{2,T},AbstractVector{T}};
    incremental::Bool = false,
    assign_highest_order_only::Bool = u isa Vector,
) where {K,T<:ComplexVec}
    seq = I.sequence
    tape = I.tape
    _check_taylor_bounds(u, seq, x, p)
    z = zero(T)
    if K > 3
        Base.inferencebarrier(_execute_taylor_simd_high!)(Val(K), I, x.data, t, p)
    else
        _run_linear_taylor!(Val(K), I, x, t, p, incremental)
    end
    if u isa TaylorVector{4,T}
        ud = u.data
        if assign_highest_order_only
            @inbounds for (i, j) in enumerate(I.outputs)
                ud[K + 1, i] = j == 0 ? z : tape[K + 1, j]
            end
        else
            @inbounds for (i, j) in enumerate(I.outputs)
                for r = 1:(K + 1)
                    ud[r, i] = j == 0 ? z : tape[r, j]
                end
            end
        end
    else
        @inbounds for (i, j) in enumerate(I.outputs)
            u[i] = j == 0 ? z : tape[K + 1, j]
        end
    end
    u
end

@noinline function _execute_taylor_general!(
    ::Val{K},
    I::TaylorTape{T},
    x::AbstractArray,
    t,
    p,
    incremental::Bool,
) where {K,T}
    seq = I.sequence
    tape = I.tape
    vars = seq.variables_range
    ti = seq.continuation_parameter_index
    I.dirty_high[] = true
    p_is_taylor = !(isnothing(p) || p isa AbstractVector{<:Number} || p isa AbstractVector{<:ComplexVec})
    t_is_taylor = !(isnothing(t) || t isa Number || t isa ComplexVec)
    p_or_t_taylor = p_is_taylor || t_is_taylor
    scalar_end = p_or_t_taylor ? last(seq.constants_range) : last(seq.parameters_range)
    if incremental && K > 1
        @inbounds for (i, j) in enumerate(vars)
            tape[K, j] = taylor_coefficient(x[i], K - 1)
            tape[K + 1, j] = taylor_coefficient(x[i], K)
        end
        if p_is_taylor
            @inbounds for (i, j) in enumerate(seq.parameters_range)
                tape[K + 1, j] = taylor_coefficient(p[i], K)
            end
        elseif !isnothing(p)
            @inbounds for j in seq.parameters_range
                tape[K + 1, j] = zero(T)
            end
        end
        if !isnothing(ti)
            @inbounds tape[K + 1, ti] = t_is_taylor ? taylor_coefficient(t, K) :
                                        !isnothing(t) ? zero(T) : tape[K + 1, ti]
        end
        if seq.is_poly_ops && K <= 3 && T <: _FastPolynomialScalar
            _execute_taylor_pair!(tape, I.instructions, Val(K), scalar_end)
        elseif seq.is_poly_ops
            execute_taylor_tape_poly!(tape, I.instructions, Val(K), K - 1, scalar_end)
        else
            Base.inferencebarrier(_exec_taylor_tape_full!)(I, Val(K), true, p_or_t_taylor)
        end
    else
        @inbounds for k = 0:K
            for (i, j) in enumerate(vars)
                tape[k + 1, j] = taylor_coefficient(x[i], k)
            end
            if !isnothing(p)
                for (i, j) in enumerate(seq.parameters_range)
                    tape[k + 1, j] = taylor_coefficient(p[i], k)
                end
            end
            if !isnothing(t) && !isnothing(ti)
                tape[k + 1, ti] = taylor_coefficient(t, k)
            end
        end
        if seq.is_poly_ops && K == 1 && T <: _FastPolynomialScalar
            _execute_taylor_pair!(tape, I.instructions, Val(K), scalar_end)
        elseif seq.is_poly_ops
            execute_taylor_tape_poly!(tape, I.instructions, Val(K), 0, scalar_end)
        else
            Base.inferencebarrier(_exec_taylor_tape_full!)(I, Val(K), false, p_or_t_taylor)
        end
    end
    nothing
end

function execute_taylor!(
    u::AbstractArray,
    ::Val{K},
    I::TaylorTape{T},
    x::AbstractArray,
    t,
    p;
    incremental::Bool = false,
    assign_highest_order_only::Bool = u isa Vector,
) where {K,T}
    1 ≤ K ≤ TAYLOR_MAX_ORDER || throw(ArgumentError("Taylor order must be in 1:$TAYLOR_MAX_ORDER"))
    _check_taylor_bounds(u, I.sequence, x, p)
    t_lin_type = isnothing(t) || (t isa Tuple{Any,Any})
    p_lin_type = (p isa TaylorVector{2}) || isnothing(p) || (p isa AbstractVector{<:Number})
    if T === ComplexF64 && t_lin_type && p_lin_type &&
            (x isa TaylorVector{K}) && (1 ≤ K ≤ 3)
        _run_linear_taylor!(Val(K), I, x, t, p, incremental)
    else
        _execute_taylor_general!(Val(K), I, x, t, p, incremental)
    end
    tape = I.tape
    @inbounds for (i, j) in enumerate(I.outputs)
        if assign_highest_order_only
            u[i] = j == 0 ? zero(T) : tape[K + 1, j]
        else
            u[i] = TruncatedTaylorSeries(ntuple(k -> j == 0 ? zero(T) : tape[k, j], Val(K + 1)))
        end
    end
    u
end
