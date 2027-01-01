# A linear blend `b F(x) + a G(x)` as a parameter system. Its programs come from the finished
# programs of `F`, so nothing is lowered a second time, and it tracks as a `ParameterHomotopy`
# on the straight line of its blend parameters.

const NO_REF = Int32(0)

# A tape under construction. A value is its slot: the constants come first, then the
# parameters, the variables and one slot for each instruction.
struct TapeBuilder
    instructions::Vector{Instruction}
    constants::Vector{Number}
    powers::Vector{NTuple{3, Int32}} # base, exponent, value
    products::Dict{Int32, Int32}
    max_constants::Int
    nparameters::Int
    nvariables::Int
end
TapeBuilder(max_constants::Int, nparameters::Int, nvariables::Int) = TapeBuilder(
    Instruction[], Number[], NTuple{3, Int32}[], Dict{Int32, Int32}(),
    max_constants, nparameters, nvariables
)

parameter_ref(B::TapeBuilder, i::Int) = Int32(B.max_constants + i)
variable_ref(B::TapeBuilder, i::Int) = Int32(B.max_constants + B.nparameters + i)
ninputs(B::TapeBuilder) = B.max_constants + B.nparameters + B.nvariables
function constant_ref!(B::TapeBuilder, c::Float64)
    length(B.constants) < B.max_constants || throw(ArgumentError("too many constants"))
    push!(B.constants, c)
    return Int32(length(B.constants))
end
function emit!(B::TapeBuilder, op::OpType, a::Int32, b::Int32, c::Int32, d::Int32)
    output = Int32(ninputs(B) + length(B.instructions) + 1)
    push!(B.instructions, Instruction((a, b, c, d), op, output))
    return output
end

function power_ref!(B::TapeBuilder, x::Int32, d::Int)::Int32
    d == 1 && return x
    for p in B.powers
        p[1] == x && p[2] == d && return p[3]
    end
    r = if d == 2
        emit!(B, OP_SQR, x, x, x, x)
    elseif d == 3
        emit!(B, OP_CB, x, x, x, x)
    elseif iseven(d)
        h = power_ref!(B, x, d ÷ 2)
        emit!(B, OP_SQR, h, h, h, h)
    else
        emit!(B, OP_MUL, power_ref!(B, x, d - 1), x, x, x)
    end
    push!(B.powers, (x, Int32(d), r))
    return r
end

# `b f + a g`, where `NO_REF` stands for a term that is zero.
function blend_ref!(B::TapeBuilder, b::Int32, f::Int32, a::Int32, g::Int32)::Int32
    if g == NO_REF
        f == NO_REF && return f
        r = get(B.products, f, NO_REF)
        r == NO_REF || return r
        return B.products[f] = emit!(B, OP_MUL, b, f, f, f)
    end
    f == NO_REF && return emit!(B, OP_MUL, a, g, g, g)
    return emit!(B, OP_MULMULADD, b, f, a, g)
end

@inline function operand(refs::Vector{Int32}, ins::Instruction, k::Int)
    a = ins.input[k]
    k > arity(ins.op) && return Int32(1)
    return should_use_index_not_reference(ins.op, k) ? a : refs[a]
end

# Copy a parameter-free program. The result maps its tape slots to the new values.
function append_program!(B::TapeBuilder, seq::InstructionSequence)
    isempty(seq.parameters_range) && seq.continuation_parameter_index === nothing ||
        throw(ArgumentError("expected a system without parameters"))
    ssa, column, n = _to_ssa_instructions(seq)
    refs = fill(NO_REF, Int(n))
    offset = length(B.constants)
    append!(B.constants, seq.constants)
    for i in seq.constants_range
        refs[i] = offset + i
    end
    for i in seq.variables_range
        refs[i] = variable_ref(B, i - first(seq.variables_range) + 1)
    end
    for ins in ssa
        ins.op === OP_STOP && break
        refs[ins.output] = emit!(
            B, ins.op, operand(refs, ins, 1), operand(refs, ins, 2), operand(refs, ins, 3), operand(refs, ins, 4)
        )
    end
    for i in eachindex(column)
        c = column[i]
        column[i] = c == 0 ? NO_REF : refs[c]
    end
    return column
end

# Column 1 holds the values and column `j + 1` the derivatives with respect to variable `j`.
function output_refs(seq::InstructionSequence, refs::Vector{Int32})
    outputs = fill(NO_REF, seq.output_dim, length(seq.variables_range) + 1)
    for (i, k) in seq.assignments
        outputs[i] = refs[k]
    end
    return outputs
end

# Every operation goes to the stage of the variables. A separate parameter stage would run at
# each evaluation as well, because the blend parameters change with the time.
function finish_program(B::TapeBuilder, outputs::Matrix{Int32})
    instructions = B.instructions
    nc, inputs = B.max_constants, ninputs(B)
    slots = inputs + length(instructions)
    while length(B.constants) < nc
        push!(B.constants, 0.0)
    end
    assigned = falses(slots)
    for r in outputs
        r == NO_REF || (assigned[r] = true)
    end
    is_poly_ops = is_rat_ops = true
    for ins in instructions
        is_poly_ops &= _is_poly_op(ins.op)
        is_rat_ops &= _is_rat_op(ins.op)
    end
    is_rat_ops &= !is_poly_ops
    ordered, const_end, param_end, t_end = _partition_and_order_stages(
        instructions, 1:nc, 1:0, nothing, (nc + 1):inputs, slots, assigned, is_poly_ops || is_rat_ops
    )
    compact, space, index_map = reduce_space(
        ordered, inputs, assigned; max_raw_slot = slots, const_end, param_end, t_end
    )
    assignments = Tuple{Int, Int}[]
    for i in eachindex(outputs)
        r = outputs[i]
        r == NO_REF || push!(assignments, (i, Int(index_map[r])))
    end
    return _finish_instruction_sequence!(
        compact, WASM_BUILD ? ComplexF64.(B.constants) : B.constants,
        1:nc, (nc + 1):(nc + B.nparameters), (nc + B.nparameters + 1):inputs, nothing,
        assignments, size(outputs, 1), max(space, inputs);
        is_poly_ops, is_rat_ops, const_end, param_end, t_end
    )
end

# The programs become those of `InterpretedSystem(S)`.
function attach_programs!(S::System, eval_seq::InstructionSequence, jac_seq::InstructionSequence)
    S.solver_cache[:_interpreted_program_opt] = _InterpretedProgram(
        eval_seq, WASM_BUILD ? nothing : _fused_program(eval_seq),
        jac_seq, WASM_BUILD ? nothing : _fused_program(jac_seq),
        Symbol.(variables(S)), Symbol.(parameters(S))
    )
    return S
end

blend_variable(k::Int) = Variable("#blend", k)
