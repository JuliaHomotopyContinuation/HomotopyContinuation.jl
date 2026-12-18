# Hot polynomial ops dispatched first so the common path avoids comparing against
# rare rational/transcendental ops, and pure-polynomial systems never trigger compilation
# of transcendental evaluators or Taylor recurrences.
const HOT_OPS = (
    OP_MULMULADD, OP_MUL, OP_ADD4, OP_MULADD, OP_ADD, OP_SUBMUL, OP_SQR, OP_SUB,
    OP_ADD3, OP_NEG, OP_MULSUB, OP_MULMULSUB, OP_CB, OP_MUL3, OP_MUL4, OP_POW_INT,
    OP_IDENTITY,
)
@inline _is_poly_op(op::OpType) = op === OP_STOP || op in HOT_OPS

struct Instruction
    input::NTuple{4,Int32}
    op::OpType
    output::Int32
end

struct InstructionSequence
    instructions::Vector{Instruction}
    @static if WASM_BUILD
        constants::Vector{Float64}
    else
        constants::Vector{Number}
    end
    constants_range::UnitRange{Int}
    parameters_range::UnitRange{Int}
    variables_range::UnitRange{Int}
    continuation_parameter_index::Union{Nothing,Int}
    assignments::Vector{Tuple{Int,Int}}
    output_dim::Int
    tape_space_needed::Int
    u_assignments::Vector{Tuple{Int,Int}}
    U_assignments::Vector{Tuple{Int,Int}}
    all_u_assigned::Bool
    all_U_assigned::Bool
    is_poly_ops::Bool
    has_stages::Bool
    has_param_stage::Bool
    has_t_stage::Bool
    const_instrs::Vector{Instruction}
    param_instrs::Vector{Instruction}
    t_instrs::Vector{Instruction}
    x_instrs::Vector{Instruction}
end

function Base.show(io::IO, instr::Instruction)
    print(io, "t[$(instr.output)] = ", string(Symbol(instr.op)), "(")
    args = [should_use_index_not_reference(instr.op, k) ? "$a" : "t[$a]"
            for (k, a) in enumerate(instr.input[1:arity(instr.op)])]
    join(io, args, ",")
    print(io, ")")
end

Base.show(io::IO, seq::InstructionSequence) =
    print(io, "InstructionSequence(", length(seq.instructions), " instructions, ", seq.output_dim, " outputs)")
Base.length(seq::InstructionSequence) = length(seq.instructions)
Base.iterate(seq::InstructionSequence, st...) = iterate(seq.instructions, st...)

function _seq_from_ir(F::Union{System,Homotopy}, ir::IntermediateRepresentation; compact::Bool = true)
    instruction_sequence(
        ir;
        variables = Symbol.(variables(F)),
        parameters = Symbol.(parameters(F)),
        continuation_parameter = F isa Homotopy ? Symbol(F.t) : nothing,
        compact = compact,
    )
end

instruction_sequence(F::Union{System,Homotopy}; output_dim::Integer = length(F), compact::Bool = true) =
    _seq_from_ir(F, _best_ir(expressions(F), variables(F); defs = definitions(F), output_dim); compact)

jacobian_instruction_sequence(F::Union{System,Homotopy}) =
    _seq_from_ir(F, _best_jacobian_ir(expressions(F), variables(F); defs = definitions(F)))

@inline function _slice_stage(instrs::Vector{Instruction}, lo::Int, hi::Int, stop::Instruction)
    lo <= hi || return Instruction[]
    v = instrs[lo:hi]
    push!(v, stop)
    v
end

function instruction_sequence(
    ir::IntermediateRepresentation;
    variables::Vector{Symbol},
    parameters::Vector{Symbol} = Symbol[],
    continuation_parameter::Union{Symbol,Nothing} = nothing,
    compact::Bool = true,
)
    arg_index_map = Dict{IRStatementArg,Int32}()
    tape_index = 0
    constants = Number[]
    for stmt in ir
        for k = 1:4
            arg = stmt.args[k]
            (arg isa Number && !should_use_index_not_reference(stmt.op, k) && !haskey(arg_index_map, arg)) || continue
            push!(constants, arg)
            arg_index_map[arg] = Int32(tape_index += 1)
        end
    end
    constants_range = 1:length(constants)

    for v in parameters; arg_index_map[v] = Int32(tape_index += 1); end
    parameters_range = range(length(constants) + 1, length = length(parameters))

    continuation_parameter_index = nothing
    if !isnothing(continuation_parameter)
        arg_index_map[continuation_parameter] = Int32(tape_index += 1)
        continuation_parameter_index = tape_index
    end

    for v in variables; arg_index_map[v] = Int32(tape_index += 1); end
    variables_range = range(tape_index - length(variables) + 1, length = length(variables))

    input_block_size = tape_index
    initial_space = length(ir)
    for (k, (_, ref)) in enumerate(ir.assignments)
        arg_index_map[ref] = Int32(input_block_size + initial_space + k)
    end

    instructions = map(ir) do stmt
        prev = Int32(1)
        op = stmt.op
        args = ntuple(Val(4)) do i
            arg = stmt.args[i]
            prev = isnothing(arg) ? prev :
                   should_use_index_not_reference(op, i) ? Int32(arg) :
                   arg isa IRStatementRef ? get(arg_index_map, arg, Int32(arg.i + input_block_size)) :
                   arg_index_map[arg]
        end
        Instruction(args, op, get(arg_index_map, stmt.target, Int32(stmt.target.i + input_block_size)))
    end

    assignments_range = range(input_block_size + initial_space + 1; length = length(ir.assignments))
    max_raw_slot = input_block_size + initial_space + length(ir.assignments)
    instructions, const_end, param_end, t_end = _partition_and_order_stages(
        instructions, constants_range, parameters_range, continuation_parameter_index,
        variables_range, max_raw_slot,
    )

    if !compact
        tape_space_needed = max_raw_slot
        updated_assignments_range = assignments_range
    else
        instructions, tape_space_needed, updated_assignments_range =
            reduce_space(instructions, input_block_size, assignments_range; const_end, param_end, t_end)
    end
    updated_assignments = [(k, idx) for ((k, _), idx) in zip(ir.assignments, updated_assignments_range)]

    n = Int32(max(tape_space_needed, 1))
    stop_instr = Instruction((n, n, n, n), OP_STOP, n)
    n_instrs = length(instructions)
    has_param_stage = param_end > const_end
    has_t_stage = t_end > param_end
    has_stages = (const_end > 0) || has_param_stage || has_t_stage

    const_instrs = _slice_stage(instructions, 1, const_end, stop_instr)
    param_instrs = _slice_stage(instructions, const_end + 1, param_end, stop_instr)
    t_instrs = _slice_stage(instructions, param_end + 1, t_end, stop_instr)
    x_instrs = has_stages ? _slice_stage(instructions, t_end + 1, n_instrs, stop_instr) : Instruction[]
    push!(instructions, stop_instr)

    odim = ir.output_dim
    u_assignments = Tuple{Int,Int}[(i, k) for (i, k) in updated_assignments if i <= odim]
    U_assignments = Tuple{Int,Int}[(i - odim, k) for (i, k) in updated_assignments if i > odim]
    is_poly_ops = all(instr -> _is_poly_op(instr.op), instructions)

    InstructionSequence(
        instructions, constants, constants_range, parameters_range, variables_range,
        continuation_parameter_index, updated_assignments, odim,
        max(tape_space_needed, input_block_size), u_assignments, U_assignments,
        length(u_assignments) == odim, length(U_assignments) == odim * length(variables_range),
        is_poly_ops, has_stages, has_param_stage, has_t_stage,
        const_instrs, param_instrs, t_instrs, x_instrs,
    )
end

# Pure-Julia O(|V| + |E|) LIFO Kahn topological scheduler for tight register lifetimes.
function optimize_instruction_order(instructions::Vector{Instruction})
    n = length(instructions)
    n <= 1 && return instructions
    out_to_idx = Dict{Int32,Int}()
    sizehint!(out_to_idx, n)
    for (idx, instr) in enumerate(instructions); out_to_idx[instr.output] = idx; end

    children = [Int[] for _ = 1:n]
    in_deg = zeros(Int, n)
    for (u, instr) in enumerate(instructions)
        cu = children[u]
        for k = 1:arity(instr.op)
            should_use_index_not_reference(instr.op, k) && continue
            v = get(out_to_idx, instr.input[k], 0)
            if v != 0 && !(v in cu)
                push!(cu, v); in_deg[v] += 1
            end
        end
    end

    ready = Int[u for u = 1:n if in_deg[u] == 0]
    listing = Int[]; sizehint!(listing, n)
    while !isempty(ready)
        u = pop!(ready)
        push!(listing, u)
        for v in children[u]
            (in_deg[v] -= 1) == 0 && push!(ready, v)
        end
    end
    reverse!(listing)
    Instruction[instructions[i] for i in listing]
end

# Partition SSA instructions into 4 topological stages: const (1) / param (2) / t (3) / x (4).
function _partition_and_order_stages(
    instructions::Vector{Instruction}, constants_range::UnitRange{Int},
    parameters_range::UnitRange{Int}, continuation_parameter_index::Union{Nothing,Int},
    variables_range::UnitRange{Int}, max_slot::Int,
)
    slot_stage = ones(Int8, max(max_slot, 1))
    for s in parameters_range; slot_stage[s] = Int8(2); end
    continuation_parameter_index !== nothing && (slot_stage[continuation_parameter_index] = Int8(3))
    for s in variables_range; slot_stage[s] = Int8(4); end

    stages = (Instruction[], Instruction[], Instruction[], Instruction[])
    @inbounds for instr in instructions
        st = Int8(1)
        for k = 1:arity(instr.op)
            should_use_index_not_reference(instr.op, k) && continue
            s = slot_stage[instr.input[k]]
            s > st && (st = s)
        end
        slot_stage[instr.output] = st
        push!(stages[st], instr)
    end

    s1, s2, s3a, s3b = map(s -> length(s) > 1 ? optimize_instruction_order(s) : s, stages)
    c_end = length(s1)
    p_end = c_end + length(s2)
    t_end = p_end + length(s3a)
    ordered = Vector{Instruction}(undef, length(instructions))
    pos = 0
    for st in (s1, s2, s3a, s3b), ins in st
        ordered[pos += 1] = ins
    end
    ordered, c_end, p_end, t_end
end

function reduce_space(
    instructions::Vector{Instruction}, input_block_size::Int, assignments;
    const_end::Int = 0, param_end::Int = 0, t_end::Int = 0,
)
    index_map, space_needed, updated_assignments =
        index_compactification_mapping(instructions, input_block_size, assignments; const_end, param_end, t_end)
    instructions = map(instructions) do instr
        Instruction(
            ntuple(Val(4)) do k
                should_use_index_not_reference(instr.op, k) ? instr.input[k] :
                    get(index_map, instr.input[k], instr.input[k])
            end,
            instr.op,
            index_map[instr.output],
        )
    end
    instructions, space_needed, updated_assignments
end

function index_compactification_mapping(
    instructions::Vector{Instruction}, input_block_size::Int, assignments;
    const_end::Int = 0, param_end::Int = 0, t_end::Int = 0,
)
    used_indices = Set{Int32}()
    unused_indices = Vector{Int32}()
    index_map = Dict{Int32,Int32}(Int32(i) => Int32(i) for i = 1:input_block_size)

    output_lifetime_end = Dict{Int32,Int32}()
    for instr_idx = length(instructions):-1:1
        instr = instructions[instr_idx]
        for i = 1:arity(instr.op)
            should_use_index_not_reference(instr.op, i) && continue
            idx = instr.input[i]
            haskey(output_lifetime_end, idx) || (output_lifetime_end[idx] = Int32(instr_idx))
        end
    end

    n_instr = length(instructions)
    if const_end > 0 || param_end > const_end || t_end > param_end
        for (instr_idx, instr) in enumerate(instructions)
            instr.output ∈ assignments && continue
            stage_end = instr_idx <= const_end ? const_end :
                        instr_idx <= param_end ? param_end :
                        instr_idx <= t_end ? t_end : n_instr
            if stage_end < n_instr && get(output_lifetime_end, instr.output, Int32(0)) > stage_end
                output_lifetime_end[instr.output] = typemax(Int32)
            end
        end
    end

    for (instr_idx, instr) in enumerate(instructions)
        if instr.output ∉ assignments
            r = isempty(unused_indices) ? Int32(input_block_size + length(used_indices) + 1) : pop!(unused_indices)
            push!(used_indices, r)
            index_map[instr.output] = r
        end
        for i = 1:arity(instr.op)
            should_use_index_not_reference(instr.op, i) && continue
            input_idx = instr.input[i]
            if input_idx > input_block_size && instr_idx == get(output_lifetime_end, input_idx, Int32(0))
                mapped_idx = get(index_map, input_idx, input_idx)
                if mapped_idx ∈ used_indices
                    pop!(used_indices, mapped_idx)
                    push!(unused_indices, mapped_idx)
                end
            end
        end
    end

    max_indices_used = length(used_indices) + length(unused_indices)
    updated_assignments = range(input_block_size + max_indices_used + 1; length = length(assignments))
    for (k, idx) in enumerate(assignments)
        index_map[Int32(idx)] = Int32(input_block_size + max_indices_used + k)
    end
    space_needed = isempty(updated_assignments) ? (input_block_size + max_indices_used) : last(updated_assignments)
    index_map, space_needed, updated_assignments
end
