# Hot polynomial ops dispatched first so the common path avoids comparing against
# rare rational/transcendental ops, and pure-polynomial systems never trigger compilation
# of transcendental evaluators or Taylor recurrences.
const HOT_OPS = (
    OP_MULMULADD, OP_MUL, OP_ADD4, OP_MULADD, OP_ADD, OP_SUBMUL, OP_SQR, OP_SUB,
    OP_ADD3, OP_NEG, OP_MULSUB, OP_MULMULSUB, OP_CB, OP_MUL3, OP_MUL4, OP_POW_INT,
    OP_IDENTITY,
)
@inline _is_poly_op(op::OpType) = op === OP_STOP || op in HOT_OPS
@inline _is_rat_op(op::OpType) = _is_poly_op(op) || op === OP_DIV || op === OP_INV || op === OP_INVSQR

struct Instruction
    input::NTuple{4, Int32}
    op::OpType
    output::Int32
end

struct OpRun
    op::OpType
    start::Int32
    stop::Int32
end

function _build_op_runs(instrs::Vector{Instruction})
    n = length(instrs)
    runs = OpRun[]
    i = 1
    @inbounds while i <= n
        op = instrs[i].op
        op === OP_STOP && break
        j = i
        while j < n && instrs[j + 1].op === op
            j += 1
        end
        push!(runs, OpRun(op, Int32(i), Int32(j)))
        i = j + 1
    end
    return runs
end

# The Taylor programs of a sequence. Solves of one system share the sequence, so they build
# each program once. A plan (`_RowPlan`) is read-only.
const TaylorPlanKey = Tuple{Tuple{Int, Int, Bool, Bool}, Bool, Int, Int}
struct TaylorPlans
    lock::ReentrantLock
    keys::Vector{TaylorPlanKey}
    plans::Vector{Any}
end
TaylorPlans() = TaylorPlans(ReentrantLock(), TaylorPlanKey[], Any[])

struct InstructionSequence
    instructions::Vector{Instruction}
    @static if WASM_BUILD
        constants::Vector{ComplexF64}
    else
        constants::Vector{Number}
    end
    constants_range::UnitRange{Int}
    parameters_range::UnitRange{Int}
    variables_range::UnitRange{Int}
    continuation_parameter_index::Union{Nothing, Int}
    assignments::Vector{Tuple{Int, Int}}
    output_dim::Int
    tape_space_needed::Int
    u_assignments::Vector{Tuple{Int, Int}}
    U_assignments::Vector{Tuple{Int, Int}}
    U_rc_assignments::Vector{Tuple{Int32, Int32, Int32}}
    all_u_assigned::Bool
    all_U_assigned::Bool
    is_poly_ops::Bool
    is_rat_ops::Bool
    has_stages::Bool
    has_param_stage::Bool
    has_t_stage::Bool
    const_instrs::Vector{Instruction}
    param_instrs::Vector{Instruction}
    t_instrs::Vector{Instruction}
    x_instrs::Vector{Instruction}
    all_runs::Vector{OpRun}
    const_runs::Vector{OpRun}
    param_runs::Vector{OpRun}
    t_runs::Vector{OpRun}
    x_runs::Vector{OpRun}
    taylor_plans::TaylorPlans
end

function Base.show(io::IO, instr::Instruction)
    print(io, "t[$(instr.output)] = ", string(Symbol(instr.op)), "(")
    args = [
        should_use_index_not_reference(instr.op, k) ? "$a" : "t[$a]"
            for (k, a) in enumerate(instr.input[1:arity(instr.op)])
    ]
    join(io, args, ",")
    return print(io, ")")
end

Base.show(io::IO, seq::InstructionSequence) =
    print(io, "InstructionSequence(", length(seq.instructions), " instructions, ", seq.output_dim, " outputs)")
Base.length(seq::InstructionSequence) = length(seq.instructions)
Base.iterate(seq::InstructionSequence, st...) = iterate(seq.instructions, st...)

function _seq_from_ir(F::Union{System, Homotopy}, ir::IntermediateRepresentation; compact::Bool = true)
    return instruction_sequence(
        ir;
        variables = Symbol.(variables(F)),
        parameters = Symbol.(parameters(F)),
        continuation_parameter = F isa Homotopy ? Symbol(F.t) : nothing,
        compact = compact,
    )
end

instruction_sequence(F::Union{System, Homotopy}; output_dim::Integer = length(F), compact::Bool = true) =
    with_arena() do
    _seq_from_ir(
        F, _best_ir_in_arena(
            expressions(F), variables(F); defs = definitions(F),
            output_dim, optimize_products = true
        ); compact
    )
end

jacobian_instruction_sequence(F::Union{System, Homotopy}; optimize::Bool = true) =
    with_arena() do
    _seq_from_ir(
        F, _best_jacobian_ir_in_arena(expressions(F), variables(F); defs = definitions(F), optimize)
    )
end

@inline function _slice_stage(instrs::Vector{Instruction}, lo::Int, hi::Int, stop::Instruction)
    lo <= hi || return Instruction[]
    v = Vector{Instruction}(undef, hi - lo + 2)
    copyto!(v, 1, instrs, lo, hi - lo + 1)
    v[end] = stop
    return v
end

function instruction_sequence(
        ir::IntermediateRepresentation;
        variables::Vector{Symbol},
        parameters::Vector{Symbol} = Symbol[],
        continuation_parameter::Union{Symbol, Nothing} = nothing,
        compact::Bool = true,
    )
    arg_index_map = Dict{IRArg, Int32}()
    tape_index = 0
    constants = Number[]
    for stmt in ir
        for k in 1:4
            arg = stmt.args[k]
            ((arg.kind === IR_LIT || arg.kind === IR_CONST) && !should_use_index_not_reference(stmt.op, k) && !haskey(arg_index_map, arg)) || continue
            push!(constants, arg.kind === IR_LIT ? lit_to_num(arg.lit) : _math_const_val(arg.sym))
            arg_index_map[arg] = Int32(tape_index += 1)
        end
    end
    for (_, arg) in ir.assignments
        ((arg.kind === IR_LIT || arg.kind === IR_CONST) && !haskey(arg_index_map, arg)) || continue
        push!(constants, arg.kind === IR_LIT ? lit_to_num(arg.lit) : _math_const_val(arg.sym))
        arg_index_map[arg] = Int32(tape_index += 1)
    end
    constants_range = 1:length(constants)

    for v in parameters
        arg_index_map[_ir_sym(v)] = Int32(tape_index += 1)
    end
    parameters_range = range(length(constants) + 1, length = length(parameters))

    continuation_parameter_index = nothing
    if !isnothing(continuation_parameter)
        arg_index_map[_ir_sym(continuation_parameter)] = Int32(tape_index += 1)
        continuation_parameter_index = tape_index
    end

    for v in variables
        arg_index_map[_ir_sym(v)] = Int32(tape_index += 1)
    end
    variables_range = range(tape_index - length(variables) + 1, length = length(variables))

    input_block_size = tape_index
    initial_space = length(ir)

    # A missing argument repeats the one before it.
    function input_index(op::OpType, args::NTuple{4, IRArg}, i::Int, previous::Int32)
        arg = args[i]
        arg.kind === IR_NONE && return previous
        should_use_index_not_reference(op, i) && return Int32(_lit_as_int(arg.lit))
        arg.kind === IR_REF && return Int32(arg.ref + Int32(input_block_size))
        return arg_index_map[arg]
    end
    instructions = Instruction[]
    sizehint!(instructions, initial_space)
    for stmt in ir
        i1 = input_index(stmt.op, stmt.args, 1, Int32(1))
        i2 = input_index(stmt.op, stmt.args, 2, i1)
        i3 = input_index(stmt.op, stmt.args, 3, i2)
        i4 = input_index(stmt.op, stmt.args, 4, i3)
        push!(instructions, Instruction((i1, i2, i3, i4), stmt.op, Int32(stmt.target.i + input_block_size)))
    end

    max_raw_slot = max(input_block_size + initial_space, 1)
    raw_assigned_slots = Vector{Int32}(undef, length(ir.assignments))
    is_assigned_raw = falses(max_raw_slot)
    @inbounds for (m, (_, arg)) in enumerate(ir.assignments)
        rs = arg.kind === IR_REF ? Int32(arg.ref + Int32(input_block_size)) : arg_index_map[arg]
        raw_assigned_slots[m] = rs
        is_assigned_raw[rs] = true
    end

    is_poly_ops = all(instr -> _is_poly_op(instr.op), instructions)
    is_rat_ops = !is_poly_ops && all(instr -> _is_rat_op(instr.op), instructions)
    instructions, const_end, param_end, t_end = _partition_and_order_stages(
        instructions, constants_range, parameters_range, continuation_parameter_index,
        variables_range, max_raw_slot, is_assigned_raw, compact && (is_poly_ops || is_rat_ops),
    )

    if !compact
        tape_space_needed = input_block_size + initial_space
        updated_assignments = Tuple{Int, Int}[
            (first(ir.assignments[m]), Int(rs)) for (m, rs) in enumerate(raw_assigned_slots)
        ]
    else
        instructions, tape_space_needed, index_map =
            reduce_space(
            instructions, input_block_size, is_assigned_raw;
            max_raw_slot, const_end, param_end, t_end
        )
        updated_assignments = Tuple{Int, Int}[
            (first(ir.assignments[m]), Int(index_map[rs])) for (m, rs) in enumerate(raw_assigned_slots)
        ]
    end

    return _finish_instruction_sequence!(
        instructions, constants, constants_range, parameters_range, variables_range,
        continuation_parameter_index, updated_assignments, ir.output_dim,
        max(tape_space_needed, input_block_size);
        is_poly_ops, is_rat_ops, const_end, param_end, t_end,
    )
end

# Both the symbolic compiler and the runtime polynomial builder supply indexed
# instructions. Add the stop marker and derive all interpreter metadata here.
function _finish_instruction_sequence!(
        instructions::Vector{Instruction}, constants, constants_range, parameters_range,
        variables_range, continuation_parameter_index, updated_assignments, odim,
        tape_space_needed; is_poly_ops, is_rat_ops, const_end = 0, param_end = 0, t_end = 0,
    )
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

    all_runs = _build_op_runs(instructions)
    const_runs = _build_op_runs(const_instrs)
    param_runs = _build_op_runs(param_instrs)
    t_runs = _build_op_runs(t_instrs)
    x_runs = _build_op_runs(x_instrs)

    u_assignments, U_assignments = Tuple{Int, Int}[], Tuple{Int, Int}[]
    for (i, k) in updated_assignments
        i <= odim ? push!(u_assignments, (i, k)) : push!(U_assignments, (i - odim, k))
    end
    U_rc_assignments = Vector{Tuple{Int32, Int32, Int32}}(undef, length(U_assignments))
    @inbounds for (m, (j, k)) in enumerate(U_assignments)
        col_m1, row_m1 = divrem(j - 1, odim)
        U_rc_assignments[m] = (Int32(row_m1 + 1), Int32(col_m1 + 1), Int32(k))
    end

    return InstructionSequence(
        instructions, constants, constants_range, parameters_range, variables_range,
        continuation_parameter_index, updated_assignments, odim,
        tape_space_needed, u_assignments, U_assignments, U_rc_assignments,
        length(u_assignments) == odim, length(U_assignments) == odim * length(variables_range),
        is_poly_ops, is_rat_ops, has_stages, has_param_stage, has_t_stage,
        const_instrs, param_instrs, t_instrs, x_instrs,
        all_runs, const_runs, param_runs, t_runs, x_runs, TaylorPlans(),
    )
end

const _GH_NOPS = length(_OP_SPEC)
const _GH_DEFAULT_REG_CAP = 48

@inline function _gh_bucket(creates::Bool, freed::Int8)::Int
    delta = Int(creates) - Int(freed)
    b = delta + 4
    return b < 1 ? 1 : (b > 5 ? 5 : b)
end

# O(n) Goodman-Hsu register-capped opcode-run scheduler using `unemitted_xor`
# last-use tracking and 5 register-delta buckets x per-opcode bitmask stacks.
function optimize_instruction_order(
        instructions::Vector{Instruction};
        live_out_slots::Union{Nothing, BitVector} = nothing,
        max_slot::Int = 0,
        reg_cap::Int = _GH_DEFAULT_REG_CAP,
    )
    return first(_schedule_stage(instructions, live_out_slots, max_slot, reg_cap))
end

function _schedule_stage(instructions, live_out_slots, max_slot, reg_cap)
    n = length(instructions)
    n <= 1 && return instructions, n, n

    ms = max_slot
    if ms <= 0
        @inbounds for i in 1:n
            o = Int(instructions[i].output)
            o > ms && (ms = o)
        end
    end
    use_dense = ms <= max(4 * n + 64, 1024)
    out_dense = use_dense ? zeros(Int, ms) : Int[]
    out_dict = use_dense ? nothing : Dict{Int32, Int}()
    if use_dense
        @inbounds for i in 1:n
            out_dense[Int(instructions[i].output)] = i
        end
    else
        sizehint!(out_dict, n)
        @inbounds for i in 1:n
            out_dict[instructions[i].output] = i
        end
    end

    # Build deduplicated intra-stage dependency table (<= 4 preds/instr) and CSR user list.
    deps_v = Matrix{Int}(undef, 4, n)
    deps_len = Vector{Int8}(undef, n)
    pred_rem = Vector{Int8}(undef, n)
    uses_rem = zeros(Int, n)
    unemitted_xor = zeros(Int, n)
    total_edges = 0

    @inbounds for u in 1:n
        instr = instructions[u]
        op = instr.op
        na = arity(op)
        cnt = 0
        for k in 1:na
            should_use_index_not_reference(op, k) && continue
            slot = instr.input[k]
            v = if use_dense
                si = Int(slot)
                (1 <= si <= ms) ? out_dense[si] : 0
            else
                get(out_dict, slot, 0)
            end
            v == 0 && continue
            dup = false
            for j in 1:cnt
                if deps_v[j, u] == v
                    dup = true
                    break
                end
            end
            dup && continue
            cnt += 1
            deps_v[cnt, u] = v
            uses_rem[v] += 1
            unemitted_xor[v] ⊻= u
            total_edges += 1
        end
        deps_len[u] = Int8(cnt)
        pred_rem[u] = Int8(cnt)
    end

    user_ptr = Vector{Int}(undef, n + 1)
    user_ptr[1] = 1
    @inbounds for v in 1:n
        user_ptr[v + 1] = user_ptr[v] + uses_rem[v]
    end
    user_idx = Vector{Int}(undef, total_edges)
    user_fill = copy(user_ptr)
    @inbounds for u in 1:n
        for j in 1:Int(deps_len[u])
            v = deps_v[j, u]
            p = user_fill[v]
            user_idx[p] = u
            user_fill[v] = p + 1
        end
    end

    live_out = falses(n)
    if live_out_slots !== nothing
        nlo = length(live_out_slots)
        @inbounds for u in 1:n
            o = Int(instructions[u].output)
            1 <= o <= nlo && live_out_slots[o] && (live_out[u] = true)
        end
    end
    creates_live = BitVector(undef, n)
    @inbounds for u in 1:n
        creates_live[u] = live_out[u] || uses_rem[u] > 0
    end

    freed_count = zeros(Int8, n)
    @inbounds for u in 1:n
        f = Int8(0)
        for j in 1:Int(deps_len[u])
            v = deps_v[j, u]
            (!live_out[v] && uses_rem[v] == 1) && (f += Int8(1))
        end
        freed_count[u] = f
    end

    op_ids = Vector{Int}(undef, n)
    @inbounds for u in 1:n
        op_ids[u] = Int(instructions[u].op) + 1
    end

    stacks = Matrix{Vector{Int}}(undef, 5, _GH_NOPS) # most stay unused
    bucket_cnt = zeros(Int, 5, _GH_NOPS)
    op_cnt = zeros(Int, _GH_NOPS)
    op_mask = zeros(UInt8, _GH_NOPS)
    bkt_mask = zeros(UInt64, 5)
    cur_bucket = zeros(Int8, n)

    @inline function push_ready!(u::Int, b::Int, oid::Int)
        return @inbounds begin
            cur_bucket[u] = Int8(b)
            isassigned(stacks, b, oid) || (stacks[b, oid] = Int[])
            push!(stacks[b, oid], u)
            bucket_cnt[b, oid] += 1
            op_cnt[oid] += 1
            op_mask[oid] |= UInt8(1) << (b - 1)
            bkt_mask[b] |= UInt64(1) << (oid - 1)
        end
    end

    @inline function promote_ready!(u::Int, new_b::Int, oid::Int)
        return @inbounds begin
            old_b = Int(cur_bucket[u])
            new_b == old_b && return
            cur_bucket[u] = Int8(new_b)
            c = (bucket_cnt[old_b, oid] -= 1)
            if c == 0
                op_mask[oid] &= ~(UInt8(1) << (old_b - 1))
                bkt_mask[old_b] &= ~(UInt64(1) << (oid - 1))
                empty!(stacks[old_b, oid])
            end
            isassigned(stacks, new_b, oid) || (stacks[new_b, oid] = Int[])
            push!(stacks[new_b, oid], u)
            bucket_cnt[new_b, oid] += 1
            op_mask[oid] |= UInt8(1) << (new_b - 1)
            bkt_mask[new_b] |= UInt64(1) << (oid - 1)
        end
    end

    @inline function pop_from!(b::Int, oid::Int)::Int
        return @inbounds begin
            st = stacks[b, oid]
            u = pop!(st)
            while cur_bucket[u] != Int8(b)
                u = pop!(st)
            end
            cur_bucket[u] = Int8(-1)
            op_cnt[oid] -= 1
            c = (bucket_cnt[b, oid] -= 1)
            if c == 0
                op_mask[oid] &= ~(UInt8(1) << (b - 1))
                bkt_mask[b] &= ~(UInt64(1) << (oid - 1))
                empty!(st)
            end
            u
        end
    end

    # Push in reverse index order so LIFO pops visit lower original indices first on ties.
    @inbounds for u in n:-1:1
        pred_rem[u] == Int8(0) && push_ready!(u, _gh_bucket(creates_live[u], freed_count[u]), op_ids[u])
    end

    ordered = Vector{Instruction}(undef, n)
    live = 0
    cur_op = 0
    runs = peak = 0

    @inbounds for step in 1:n
        chosen_b = 0
        chosen_op = 0

        if cur_op != 0
            om = op_mask[cur_op]
            if live < reg_cap
                if om != 0x00
                    chosen_op = cur_op
                    chosen_b = trailing_zeros(om) + 1
                end
            else
                om_le0 = om & 0x0f
                if om_le0 != 0x00
                    chosen_op = cur_op
                    chosen_b = trailing_zeros(om_le0) + 1
                end
            end
        end

        if chosen_op == 0
            if live < reg_cap
                all_m = bkt_mask[1] | bkt_mask[2] | bkt_mask[3] | bkt_mask[4] | bkt_mask[5]
                best_cnt = -1
                best_b = 6
                m = all_m
                while m != UInt64(0)
                    oid = trailing_zeros(m) + 1
                    m &= m - UInt64(1)
                    cnt = op_cnt[oid]
                    b = trailing_zeros(op_mask[oid]) + 1
                    if cnt > best_cnt || (cnt == best_cnt && b < best_b)
                        best_cnt = cnt
                        best_b = b
                        chosen_op = oid
                        chosen_b = b
                    end
                end
            else
                for b in 1:5
                    bm = bkt_mask[b]
                    bm == UInt64(0) && continue
                    chosen_b = b
                    best_cnt = -1
                    m = bm
                    while m != UInt64(0)
                        oid = trailing_zeros(m) + 1
                        m &= m - UInt64(1)
                        cnt = op_cnt[oid]
                        if cnt > best_cnt
                            best_cnt = cnt
                            chosen_op = oid
                        end
                    end
                    break
                end
            end
        end

        u = pop_from!(chosen_b, chosen_op)
        runs += chosen_op != cur_op
        # Compaction assigns the output slot before releasing the last inputs.
        peak = max(peak, live + 1)
        cur_op = chosen_op
        ordered[step] = instructions[u]
        live += Int(creates_live[u]) - Int(freed_count[u])

        for j in 1:Int(deps_len[u])
            v = deps_v[j, u]
            ur = (uses_rem[v] -= 1)
            unemitted_xor[v] ⊻= u
            if !live_out[v] && ur == 1
                last_u = unemitted_xor[v]
                freed_count[last_u] += Int8(1)
                if cur_bucket[last_u] > Int8(0)
                    new_b = _gh_bucket(creates_live[last_u], freed_count[last_u])
                    promote_ready!(last_u, new_b, op_ids[last_u])
                end
            end
        end

        for p in user_ptr[u]:(user_ptr[u + 1] - 1)
            w = user_idx[p]
            if (pred_rem[w] -= Int8(1)) == Int8(0)
                push_ready!(w, _gh_bucket(creates_live[w], freed_count[w]), op_ids[w])
            end
        end
    end

    return ordered, runs, peak
end

# A tight live-value limit can split long runs of the same operation. Retry
# only the variable stage, which runs at every evaluation. Accept at least
# 25% fewer dispatches with at most one third more storage. The peak omits
# pinned values from earlier stages, so the storage test is conservative.
function _order_variable_stage(stage, live_out, max_slot, n, inputs, compact_poly)
    baseline, runs, peak = _schedule_stage(stage, live_out, max_slot, _GH_DEFAULT_REG_CAP)
    if compact_poly && peak > _GH_DEFAULT_REG_CAP && 5 * runs >= 2 * n
        budget = (inputs + peak) ÷ 3
        cap = min(384, peak + budget - 1) # one slot for the next output
        candidate, groups, slots = _schedule_stage(stage, live_out, max_slot, cap)
        if 4 * groups <= 3 * runs && slots <= peak + budget
            return candidate
        end
    end
    return baseline
end

# Partition SSA instructions into 4 topological stages: const (1) / param (2) / t (3) / x (4).
function _partition_and_order_stages(
        instructions::Vector{Instruction}, constants_range::UnitRange{Int},
        parameters_range::UnitRange{Int}, continuation_parameter_index::Union{Nothing, Int},
        variables_range::UnitRange{Int}, max_slot::Int, is_assigned_raw::BitVector,
        compact_poly::Bool,
    )
    slot_stage = ones(Int8, max(max_slot, 1))
    for s in parameters_range
        slot_stage[s] = Int8(2)
    end
    continuation_parameter_index !== nothing && (slot_stage[continuation_parameter_index] = Int8(3))
    for s in variables_range
        slot_stage[s] = Int8(4)
    end

    stages = (Instruction[], Instruction[], Instruction[], Instruction[])
    live_out_slots = copy(is_assigned_raw)
    @inbounds for instr in instructions
        st = Int8(1)
        na = arity(instr.op)
        for k in 1:na
            should_use_index_not_reference(instr.op, k) && continue
            s = slot_stage[instr.input[k]]
            s > st && (st = s)
        end
        slot_stage[instr.output] = st
        for k in 1:na
            should_use_index_not_reference(instr.op, k) && continue
            inp = instr.input[k]
            slot_stage[inp] < st && (live_out_slots[inp] = true)
        end
        push!(stages[st], instr)
    end

    s1, s2, s3a = map(s -> optimize_instruction_order(s; live_out_slots, max_slot), stages[1:3])
    s3b = _order_variable_stage(
        stages[4], live_out_slots, max_slot, length(instructions),
        last(variables_range), compact_poly
    )
    c_end = length(s1)
    p_end = c_end + length(s2)
    t_end = p_end + length(s3a)
    ordered = Vector{Instruction}(undef, length(instructions))
    pos = 0
    for st in (s1, s2, s3a, s3b), ins in st
        ordered[pos += 1] = ins
    end
    return ordered, c_end, p_end, t_end
end

function reduce_space(
        instructions::Vector{Instruction}, input_block_size::Int, is_assigned_raw::BitVector;
        max_raw_slot::Int = length(is_assigned_raw),
        const_end::Int = 0, param_end::Int = 0, t_end::Int = 0,
    )
    index_map, space_needed = index_compactification_mapping(
        instructions, input_block_size, is_assigned_raw;
        max_raw_slot, const_end, param_end, t_end,
    )
    compacted = Vector{Instruction}(undef, length(instructions))
    @inbounds for (idx, instr) in enumerate(instructions)
        op = instr.op
        na = arity(op)
        args = ntuple(Val(4)) do k
            (k > na || should_use_index_not_reference(op, k)) ? instr.input[k] : index_map[instr.input[k]]
        end
        compacted[idx] = Instruction(args, op, index_map[instr.output])
    end
    return compacted, space_needed, index_map
end

function index_compactification_mapping(
        instructions::Vector{Instruction}, input_block_size::Int, is_assigned_raw::BitVector;
        max_raw_slot::Int = length(is_assigned_raw),
        const_end::Int = 0, param_end::Int = 0, t_end::Int = 0,
    )
    ms = max(max_raw_slot, input_block_size, 1)
    index_map = zeros(Int32, ms)
    @inbounds for i in 1:input_block_size
        index_map[i] = Int32(i)
    end

    lifetime_end = zeros(Int32, ms)
    n_instr = length(instructions)
    @inbounds for instr_idx in n_instr:-1:1
        instr = instructions[instr_idx]
        op = instr.op
        for i in 1:arity(op)
            should_use_index_not_reference(op, i) && continue
            idx = instr.input[i]
            lifetime_end[idx] == Int32(0) && (lifetime_end[idx] = Int32(instr_idx))
        end
    end

    # Assigned outputs survive until after all stages execute.
    @inbounds for s in (input_block_size + 1):length(is_assigned_raw)
        is_assigned_raw[s] && (lifetime_end[s] = typemax(Int32))
    end

    # Stage-boundary live values (written in an earlier stage, read in a later stage)
    # must stay pinned so cached stage outputs are never overwritten by later stages.
    if const_end > 0 || param_end > const_end || t_end > param_end
        @inbounds for instr_idx in 1:n_instr
            out = instructions[instr_idx].output
            stage_end = instr_idx <= const_end ? const_end :
                instr_idx <= param_end ? param_end :
                instr_idx <= t_end ? t_end : n_instr
            if stage_end < n_instr && lifetime_end[out] > Int32(stage_end)
                lifetime_end[out] = typemax(Int32)
            end
        end
    end

    used_mask = falses(ms)
    unused_indices = Int32[]
    n_alloc = 0

    @inbounds for instr_idx in 1:n_instr
        instr = instructions[instr_idx]
        out = instr.output
        r = isempty(unused_indices) ? Int32(input_block_size + (n_alloc += 1)) : pop!(unused_indices)
        used_mask[r] = true
        index_map[out] = r

        op = instr.op
        for i in 1:arity(op)
            should_use_index_not_reference(op, i) && continue
            input_idx = instr.input[i]
            if input_idx > input_block_size && Int32(instr_idx) == lifetime_end[input_idx]
                mapped_idx = index_map[input_idx]
                if mapped_idx > 0 && used_mask[mapped_idx]
                    used_mask[mapped_idx] = false
                    push!(unused_indices, mapped_idx)
                end
            end
        end

        if lifetime_end[out] == Int32(0)
            used_mask[r] = false
            push!(unused_indices, r)
        end
    end

    space_needed = input_block_size + n_alloc
    return index_map, space_needed
end
