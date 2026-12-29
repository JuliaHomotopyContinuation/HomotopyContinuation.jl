const _BatchScalar = Union{ComplexVec2, ComplexVec4, ComplexVec8}
const _FastPolynomialScalar = Union{ComplexF64, _BatchScalar}

# A private program for polynomial values and Jacobians. An input may be a single-use
# instruction instead of a tape read. Preserve the order of every operand.
struct _FusedInstruction
    input::NTuple{8, Int32}
    output::Int32
end
struct _FusedRun
    op::UInt8
    stop::Int32
end
struct _FusedProgram
    instructions::Vector{_FusedInstruction}
    runs::Vector{_FusedRun}
    dot_args::Vector{Int32}
    consts::Vector{ComplexF64}
    slots::Int
end

# The first entry is the outer operation. OP_STOP means a direct tape input.
# Prefer combinations that eliminate two or more intermediate writes.
const _FUSED_OPS = (
    (OP_MULMULADD, OP_STOP, OP_STOP, OP_STOP, OP_STOP),
    (OP_MUL, OP_STOP, OP_STOP, OP_STOP, OP_STOP),
    (OP_ADD4, OP_STOP, OP_STOP, OP_STOP, OP_STOP),
    (OP_MULADD, OP_STOP, OP_STOP, OP_STOP, OP_STOP),
    (OP_ADD, OP_STOP, OP_STOP, OP_STOP, OP_STOP),
    (OP_SUBMUL, OP_STOP, OP_STOP, OP_STOP, OP_STOP),
    (OP_SQR, OP_STOP, OP_STOP, OP_STOP, OP_STOP),
    (OP_SUB, OP_STOP, OP_STOP, OP_STOP, OP_STOP),
    (OP_ADD3, OP_STOP, OP_STOP, OP_STOP, OP_STOP),
    (OP_NEG, OP_STOP, OP_STOP, OP_STOP, OP_STOP),
    (OP_MULSUB, OP_STOP, OP_STOP, OP_STOP, OP_STOP),
    (OP_MULMULSUB, OP_STOP, OP_STOP, OP_STOP, OP_STOP),
    (OP_CB, OP_STOP, OP_STOP, OP_STOP, OP_STOP),
    (OP_MUL3, OP_STOP, OP_STOP, OP_STOP, OP_STOP),
    (OP_MUL4, OP_STOP, OP_STOP, OP_STOP, OP_STOP),
    (OP_POW_INT, OP_STOP, OP_STOP, OP_STOP, OP_STOP),
    (OP_IDENTITY, OP_STOP, OP_STOP, OP_STOP, OP_STOP),
    (OP_ADD, OP_MULMULADD, OP_MULMULADD, OP_STOP, OP_STOP),
    (OP_SUB, OP_MULMULADD, OP_MULMULADD, OP_STOP, OP_STOP),
    (OP_MULMULADD, OP_STOP, OP_MUL, OP_STOP, OP_MUL),
    (OP_MULMULADD, OP_STOP, OP_STOP, OP_STOP, OP_MUL),
    (OP_MULMULADD, OP_STOP, OP_MUL, OP_STOP, OP_STOP),
    (OP_MULMULADD, OP_STOP, OP_MULMULADD, OP_STOP, OP_STOP),
    (OP_MULMULADD, OP_STOP, OP_STOP, OP_STOP, OP_MULMULADD),
    (OP_MULMULADD, OP_STOP, OP_STOP, OP_MULMULADD, OP_STOP),
    (OP_ADD3, OP_SQR, OP_SQR, OP_SQR, OP_STOP),
    (OP_MULADD, OP_STOP, OP_STOP, OP_MULMULADD, OP_STOP),
    (OP_MULADD, OP_STOP, OP_STOP, OP_MULADD, OP_STOP),
    (OP_MULADD, OP_STOP, OP_STOP, OP_MUL, OP_STOP),
    (OP_SUBMUL, OP_STOP, OP_STOP, OP_MULADD, OP_STOP),
    (OP_NEG, OP_MUL3, OP_STOP, OP_STOP, OP_STOP),
    (OP_NEG, OP_MUL4, OP_STOP, OP_STOP, OP_STOP),
    (OP_NEG, OP_MUL, OP_STOP, OP_STOP, OP_STOP),
    (OP_NEG, OP_MULMULADD, OP_STOP, OP_STOP, OP_STOP),
    (OP_SUB, OP_ADD, OP_STOP, OP_STOP, OP_STOP),
    (OP_SUB, OP_ADD3, OP_STOP, OP_STOP, OP_STOP),
    (OP_ADD, OP_MUL, OP_STOP, OP_STOP, OP_STOP),
    (OP_ADD, OP_MULADD, OP_STOP, OP_STOP, OP_STOP),
    (OP_ADD, OP_MULMULADD, OP_STOP, OP_STOP, OP_STOP),
    (OP_ADD3, OP_MULADD, OP_STOP, OP_STOP, OP_STOP),
    (OP_ADD3, OP_MULMULADD, OP_STOP, OP_STOP, OP_STOP),
    (OP_ADD4, OP_MULADD, OP_STOP, OP_STOP, OP_STOP),
    (OP_ADD4, OP_MULMULADD, OP_STOP, OP_STOP, OP_STOP),
    (OP_MULADD, OP_STOP, OP_ADD, OP_STOP, OP_STOP),
    (OP_MULMULADD, OP_STOP, OP_ADD, OP_STOP, OP_STOP),
    (OP_MULMULADD, OP_STOP, OP_STOP, OP_STOP, OP_ADD),
)
const _CODE_DOT = UInt8(length(_FUSED_OPS) + 1)
const _CODE_DOT_C = UInt8(length(_FUSED_OPS) + 2) # dot product with scalar-constant pairs
const _CODE_C2 = UInt8(length(_FUSED_OPS) + 3) # const*v + const*v
const _CODE_C3 = UInt8(length(_FUSED_OPS) + 4) # const*v + (const*v + const*v)
const _CODE_C4 = UInt8(length(_FUSED_OPS) + 5) # (const*v + const*v) + (const*v + const*v)
const _CODE_C2A = UInt8(length(_FUSED_OPS) + 6) # (const*v + const*v) + v
const _CODE_INV = UInt8(length(_FUSED_OPS) + 7) # 1 / v (Montgomery batch-inverted)
const _MAX_FUSED_CODE = Int(_CODE_INV)

const _IDX_MMA = UInt8(1)
const _IDX_MA_MMA = UInt8(27)
const _IDX_ADD_MMA_MMA = UInt8(18)
const _IDX_ADD_MMA = UInt8(39)

@inline function _fused_base_code(c::UInt8)::UInt8
    c == _CODE_C2  && return _IDX_MMA
    c == _CODE_C3  && return _IDX_MA_MMA
    c == _CODE_C4  && return _IDX_ADD_MMA_MMA
    c == _CODE_C2A && return _IDX_ADD_MMA
    return c
end

@inline function _is_dot_root_op(op::OpType)
    return op === OP_ADD || op === OP_ADD3 || op === OP_ADD4 || op === OP_SUB ||
        op === OP_MULADD || op === OP_MULSUB || op === OP_SUBMUL ||
        op === OP_MULMULADD || op === OP_MULMULSUB
end

function _collect_dot_tree!(
        node::Int, sgn::Int, src::Vector{Instruction}, uses::Vector{Int},
        pp::Vector{Int32}, np::Vector{Int32}, pt::Vector{Int32}, nt::Vector{Int32},
        absorbed::Vector{Int}, is_root::Bool,
    )
    if !is_root && (node <= 0 || uses[node] != 1)
        push!(sgn > 0 ? pt : nt, Int32(node))
        return
    end
    ins = src[node]
    op = ins.op
    if !is_root
        if !(_is_dot_root_op(op) || op === OP_NEG || op === OP_MUL)
            push!(sgn > 0 ? pt : nt, Int32(node))
            return
        end
        push!(absorbed, node)
    end
    a1, a2, a3, a4 = ins.input
    if op === OP_ADD
        _collect_dot_tree!(Int(a1), sgn, src, uses, pp, np, pt, nt, absorbed, false)
        _collect_dot_tree!(Int(a2), sgn, src, uses, pp, np, pt, nt, absorbed, false)
    elseif op === OP_ADD3
        _collect_dot_tree!(Int(a1), sgn, src, uses, pp, np, pt, nt, absorbed, false)
        _collect_dot_tree!(Int(a2), sgn, src, uses, pp, np, pt, nt, absorbed, false)
        _collect_dot_tree!(Int(a3), sgn, src, uses, pp, np, pt, nt, absorbed, false)
    elseif op === OP_ADD4
        _collect_dot_tree!(Int(a1), sgn, src, uses, pp, np, pt, nt, absorbed, false)
        _collect_dot_tree!(Int(a2), sgn, src, uses, pp, np, pt, nt, absorbed, false)
        _collect_dot_tree!(Int(a3), sgn, src, uses, pp, np, pt, nt, absorbed, false)
        _collect_dot_tree!(Int(a4), sgn, src, uses, pp, np, pt, nt, absorbed, false)
    elseif op === OP_SUB
        _collect_dot_tree!(Int(a1), sgn, src, uses, pp, np, pt, nt, absorbed, false)
        _collect_dot_tree!(Int(a2), -sgn, src, uses, pp, np, pt, nt, absorbed, false)
    elseif op === OP_NEG
        _collect_dot_tree!(Int(a1), -sgn, src, uses, pp, np, pt, nt, absorbed, false)
    elseif op === OP_MUL
        dst = sgn > 0 ? pp : np
        push!(dst, a1, a2)
    elseif op === OP_MULADD
        dst = sgn > 0 ? pp : np
        push!(dst, a1, a2)
        _collect_dot_tree!(Int(a3), sgn, src, uses, pp, np, pt, nt, absorbed, false)
    elseif op === OP_MULSUB
        dst = sgn > 0 ? pp : np
        push!(dst, a1, a2)
        _collect_dot_tree!(Int(a3), -sgn, src, uses, pp, np, pt, nt, absorbed, false)
    elseif op === OP_SUBMUL
        dst = sgn > 0 ? np : pp
        push!(dst, a1, a2)
        _collect_dot_tree!(Int(a3), sgn, src, uses, pp, np, pt, nt, absorbed, false)
    elseif op === OP_MULMULADD
        dst = sgn > 0 ? pp : np
        push!(dst, a1, a2, a3, a4)
    else # OP_MULMULSUB
        push!(sgn > 0 ? pp : np, a1, a2)
        push!(sgn > 0 ? np : pp, a3, a4)
    end
    return nothing
end

function _fused_code(i, src, uses)
    ins = src[i]
    for code in (length(HOT_OPS) + 1):length(_FUSED_OPS)
        pattern = _FUSED_OPS[code]
        pattern[1] === ins.op || continue
        match = true
        for k in 1:arity(ins.op)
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
    return findfirst(==(ins.op), HOT_OPS)::Int
end

function _fused_program(seq::InstructionSequence)
    (seq.is_poly_ops || seq.is_rat_ops) || return nothing
    v = seq.has_stages ? seq.x_instrs : seq.instructions
    n_v = length(v) - 1
    (n_v >= 48 || (seq.is_rat_ops && n_v >= 16)) || return nothing
    # Positive references identify instructions. Negative references point
    # to pinned input slots, including the outputs of the parameter stage.
    refs = -Int32.(1:seq.tape_space_needed)
    if seq.is_poly_ops
        n = n_v
        src = Vector{Instruction}(undef, n)
        uses = zeros(Int, n)
        slots = zeros(Int32, n)
        for i in 1:n
            ins = v[i]
            ins.op === OP_POW_INT && return nothing
            inputs = ntuple(k -> k <= arity(ins.op) ? refs[ins.input[k]] : Int32(0), Val(4))
            for a in inputs
                a > 0 && (uses[a] += 1)
            end
            src[i] = Instruction(inputs, ins.op, ins.output)
            refs[ins.output] = i
        end
    else
        # Rational lowering: deduplicate denominators via `OP_INV` CSE and rewrite
        # `1 / sqr(b)` -> `sqr(inv(b))` whenever `b` itself is inverted anywhere in `v`.
        pre_refs = -Int32.(1:seq.tape_space_needed)
        pre_div_denoms = Set{Int32}()
        for i in 1:n_v
            ins = v[i]
            ins.op === OP_POW_INT && return nothing
            if ins.op === OP_DIV
                push!(pre_div_denoms, pre_refs[ins.input[2]])
            elseif ins.op === OP_INV || ins.op === OP_INVSQR
                push!(pre_div_denoms, pre_refs[ins.input[1]])
            end
            pre_refs[ins.output] = Int32(i)
        end
        rsrc = Instruction[]; sizehint!(rsrc, n_v + length(pre_div_denoms))
        ruses = Int[]; sizehint!(ruses, n_v + length(pre_div_denoms))
        inv_of = Dict{Int32, Int32}()
        sqr_of = Dict{Int32, Int32}()
        want_inv_src = Set{Int32}()
        for d in pre_div_denoms
            d < 0 && push!(want_inv_src, d)
        end
        z0 = Int32(0)
        function emit_src!(inputs::NTuple{4, Int32}, op::OpType, out::Int32)::Int32
            for k in 1:arity(op)
                a = inputs[k]
                a > 0 && (ruses[Int(a)] += 1)
            end
            push!(rsrc, Instruction(inputs, op, out))
            push!(ruses, 0)
            return Int32(length(rsrc))
        end
        function get_or_emit_inv!(b::Int32)::Int32
            iv = get(inv_of, b, z0)
            iv != z0 && return iv
            base = get(sqr_of, b, z0)
            if base != z0 && (base in want_inv_src || haskey(inv_of, base))
                inv_base = get_or_emit_inv!(base)
                iv = emit_src!((inv_base, z0, z0, z0), OP_SQR, z0)
            else
                iv = emit_src!((b, z0, z0, z0), OP_INV, z0)
            end
            inv_of[b] = iv
            return iv
        end
        for i in 1:n_v
            ins = v[i]
            op = ins.op
            out_idx = if op === OP_DIV
                a1 = refs[ins.input[1]]; a2 = refs[ins.input[2]]
                inv_b = get_or_emit_inv!(a2)
                emit_src!((a1, inv_b, z0, z0), OP_MUL, ins.output)
            elseif op === OP_INV
                a1 = refs[ins.input[1]]
                get_or_emit_inv!(a1)
            elseif op === OP_INVSQR
                a1 = refs[ins.input[1]]
                inv_a = get_or_emit_inv!(a1)
                emit_src!((inv_a, z0, z0, z0), OP_SQR, ins.output)
            else
                inputs = ntuple(k -> k <= arity(op) ? refs[ins.input[k]] : z0, Val(4))
                idx = emit_src!(inputs, op, ins.output)
                if op === OP_SQR
                    sqr_of[idx] = inputs[1]
                end
                idx
            end
            refs[ins.output] = out_idx
            Int32(i) in pre_div_denoms && push!(want_inv_src, out_idx)
        end
        src, uses, slots = rsrc, ruses, zeros(Int32, length(rsrc))
    end
    return _fuse_instructions(seq, refs, src, uses, slots)
end

# A separate function, so that the closures below capture variables that are assigned once.
function _fuse_instructions(
        seq::InstructionSequence, refs::Vector{Int32}, src::Vector{Instruction},
        uses::Vector{Int}, slots::Vector{Int32}
    )
    n = length(src)
    for (_, slot) in seq.assignments
        j = refs[slot]
        if j > 0
            uses[j] += 1
            slots[j] = slot
        end
    end
    cr = seq.constants_range
    cr_lo = isempty(cr) ? 1 : first(cr)
    cr_hi = isempty(cr) ? 0 : last(cr)
    has_consts = cr_lo <= cr_hi
    @inline is_cref(b::Int32) = has_consts && b < 0 && cr_lo <= -Int(b) <= cr_hi
    @inline is_cpair(a::Int32, b::Int32) = is_cref(a) ⊻ is_cref(b)
    consts = has_consts ? ComplexF64[ComplexF64(cv) for cv in seq.constants] : ComplexF64[]
    codes = zeros(UInt8, n)
    skip = falses(n)
    dot_specs = Dict{Int, NTuple{4, Vector{Int32}}}()
    pp_tmp = Int32[]; np_tmp = Int32[]; pt_tmp = Int32[]; nt_tmp = Int32[]
    abs_tmp = Int[]
    for i in n:-1:1
        skip[i] && continue
        if uses[i] == 0
            skip[i] = true
            ins_d = src[i]
            for k in 1:arity(ins_d.op)
                a = ins_d.input[k]
                a > 0 && (uses[Int(a)] -= 1)
            end
            continue
        end
        if src[i].op === OP_INV
            codes[i] = _CODE_INV
            continue
        end
        code = _fused_code(i, src, uses)
        pattern = _FUSED_OPS[code]
        fixed_rem = 0
        for k in 1:arity(src[i].op)
            pattern[k + 1] === OP_STOP || (fixed_rem += 1)
        end
        use_dot = false
        if _is_dot_root_op(src[i].op)
            empty!(pp_tmp); empty!(np_tmp); empty!(pt_tmp); empty!(nt_tmp); empty!(abs_tmp)
            _collect_dot_tree!(i, 1, src, uses, pp_tmp, np_tmp, pt_tmp, nt_tmp, abs_tmp, true)
            n_abs = length(abs_tmp)
            if n_abs >= 3 || (n_abs >= 2 && fixed_rem < n_abs)
                use_dot = true
                has_c = false
                if has_consts
                    for src_p in (pp_tmp, np_tmp)
                        j = 1
                        while j <= length(src_p)
                            if is_cpair(src_p[j], src_p[j + 1])
                                has_c = true
                                break
                            end
                            j += 2
                        end
                        has_c && break
                    end
                end
                codes[i] = has_c ? _CODE_DOT_C : _CODE_DOT
                for c in abs_tmp
                    skip[c] = true
                end
                dot_specs[i] = (copy(pp_tmp), copy(np_tmp), copy(pt_tmp), copy(nt_tmp))
            end
        end
        if !use_dot
            uc = UInt8(code)
            if has_consts
                ins_i = src[i]
                if uc == _IDX_MMA
                    a1, a2, a3, a4 = ins_i.input
                    if is_cpair(a1, a2) && is_cpair(a3, a4)
                        uc = _CODE_C2
                    end
                elseif uc == _IDX_MA_MMA
                    a1, a2, c3, _ = ins_i.input
                    b1, b2, b3, b4 = src[Int(c3)].input
                    if is_cpair(a1, a2) && is_cpair(b1, b2) && is_cpair(b3, b4)
                        uc = _CODE_C3
                    end
                elseif uc == _IDX_ADD_MMA_MMA
                    c1, c2, _, _ = ins_i.input
                    a1, a2, a3, a4 = src[Int(c1)].input
                    b1, b2, b3, b4 = src[Int(c2)].input
                    if is_cpair(a1, a2) && is_cpair(a3, a4) && is_cpair(b1, b2) && is_cpair(b3, b4)
                        uc = _CODE_C4
                    end
                elseif uc == _IDX_ADD_MMA
                    c1, _, _, _ = ins_i.input
                    a1, a2, a3, a4 = src[Int(c1)].input
                    if is_cpair(a1, a2) && is_cpair(a3, a4)
                        uc = _CODE_C2A
                    end
                end
            end
            codes[i] = uc
            for k in 1:arity(src[i].op)
                pattern[k + 1] === OP_STOP || (skip[src[i].input[k]] = true)
            end
        end
    end
    removed = count(skip)
    (seq.is_rat_ops || (removed >= 16 && 10 * removed >= n)) || return nothing

    # Build kept-node dependency graph and schedule into maximal opcode runs.
    m_kept = n - removed
    kept_orig = Vector{Int}(undef, m_kept)
    kept_id = zeros(Int, n)
    u_idx = 0
    for i in 1:n
        skip[i] && continue
        u_idx += 1
        kept_orig[u_idx] = i
        kept_id[i] = u_idx
    end

    kept_uses = zeros(Int, m_kept)
    pred_rem = zeros(Int, m_kept)
    dep_head = Vector{Int}(undef, m_kept + 1)
    dep_nodes = Int[]
    sizehint!(dep_nodes, 4 * m_kept)
    seen = zeros(Int, m_kept)
    @inbounds for u in 1:m_kept
        i = kept_orig[u]
        slots[i] != 0 && (kept_uses[u] += 1)
        dep_head[u] = length(dep_nodes) + 1
        c = codes[i]
        if c == _CODE_DOT || c == _CODE_DOT_C
            pp, np, pt, nt = dot_specs[i]
            for vec in (pp, np, pt, nt)
                for b in vec
                    b > 0 || continue
                    v_id = kept_id[Int(b)]
                    kept_uses[v_id] += 1
                    if seen[v_id] != u
                        seen[v_id] = u
                        push!(dep_nodes, v_id)
                        pred_rem[u] += 1
                    end
                end
            end
        elseif c == _CODE_INV
            b = src[i].input[1]
            if b > 0
                v_id = kept_id[Int(b)]
                kept_uses[v_id] += 1
                if seen[v_id] != u
                    seen[v_id] = u
                    push!(dep_nodes, v_id)
                    pred_rem[u] += 1
                end
            end
        else
            ins = src[i]
            pattern = _FUSED_OPS[_fused_base_code(c)]
            for k in 1:arity(ins.op)
                a = ins.input[k]
                child = pattern[k + 1]
                for j in 1:(child === OP_STOP ? 1 : arity(child))
                    b = child === OP_STOP ? a : src[a].input[j]
                    b > 0 || continue
                    v_id = kept_id[Int(b)]
                    kept_uses[v_id] += 1
                    if seen[v_id] != u
                        seen[v_id] = u
                        push!(dep_nodes, v_id)
                        pred_rem[u] += 1
                    end
                end
            end
        end
    end
    dep_head[m_kept + 1] = length(dep_nodes) + 1

    # Invert edges to CSR user list (v -> u).
    user_cnt = zeros(Int, m_kept)
    @inbounds for v_id in dep_nodes
        user_cnt[v_id] += 1
    end
    user_ptr = Vector{Int}(undef, m_kept + 1)
    user_ptr[1] = 1
    @inbounds for v_id in 1:m_kept
        user_ptr[v_id + 1] = user_ptr[v_id] + user_cnt[v_id]
    end
    user_idx = Vector{Int}(undef, length(dep_nodes))
    user_fill = copy(user_ptr)
    @inbounds for u in 1:m_kept
        for e in dep_head[u]:(dep_head[u + 1] - 1)
            v_id = dep_nodes[e]
            p = user_fill[v_id]
            user_idx[p] = u
            user_fill[v_id] = p + 1
        end
    end

    # Sticky-code topological scheduling (LIFO within each opcode bucket).
    ncodes = _MAX_FUSED_CODE
    ready = [Int[] for _ in 1:ncodes]
    @inbounds for u in m_kept:-1:1
        pred_rem[u] == 0 && push!(ready[codes[kept_orig[u]]], u)
    end
    order = Vector{Int}(undef, m_kept)
    cur_code = 0
    @inbounds for step in 1:m_kept
        if cur_code == 0 || isempty(ready[cur_code])
            best_c = 0
            best_len = 0
            for c in 1:ncodes
                lc = length(ready[c])
                if lc > best_len
                    best_len = lc
                    best_c = c
                end
            end
            cur_code = best_c
        end
        u = pop!(ready[cur_code])
        order[step] = u
        for e in user_ptr[u]:(user_ptr[u + 1] - 1)
            w = user_idx[e]
            rem = pred_rem[w] - 1
            pred_rem[w] = rem
            rem == 0 && push!(ready[codes[kept_orig[w]]], w)
        end
    end

    # An operand can be live longer after fusion/reordering. Allocate temporary slots
    # independently and leave every original output in its assigned slot.
    prog = Vector{_FusedInstruction}(undef, m_kept)
    runs = _FusedRun[]
    dot_args = Int32[]
    free = Int32[s for s in eachindex(refs) if refs[s] > 0 && slots[refs[s]] == 0]
    args = zeros(Int32, 8)
    next = seq.tape_space_needed
    pp_vv = Int32[]; pp_cv = Int32[]
    np_vv = Int32[]; np_cv = Int32[]
    @inline is_cslot(s::Int32) = has_consts && cr_lo <= Int(s) <= cr_hi
    @inbounds for step in 1:m_kept
        u = order[step]
        i = kept_orig[u]
        c = codes[i]
        if c == _CODE_DOT
            pp, np, pt, nt = dot_specs[i]
            pp1 = Int32(length(dot_args) + 1)
            for b in pp
                push!(dot_args, b < 0 ? -b : slots[Int(b)])
                if b > 0
                    v_id = kept_id[Int(b)]
                    (kept_uses[v_id] -= 1) == 0 && push!(free, slots[Int(b)])
                end
            end
            pp2 = Int32(length(dot_args))
            np1 = Int32(length(dot_args) + 1)
            for b in np
                push!(dot_args, b < 0 ? -b : slots[Int(b)])
                if b > 0
                    v_id = kept_id[Int(b)]
                    (kept_uses[v_id] -= 1) == 0 && push!(free, slots[Int(b)])
                end
            end
            np2 = Int32(length(dot_args))
            pt1 = Int32(length(dot_args) + 1)
            for b in pt
                push!(dot_args, b < 0 ? -b : slots[Int(b)])
                if b > 0
                    v_id = kept_id[Int(b)]
                    (kept_uses[v_id] -= 1) == 0 && push!(free, slots[Int(b)])
                end
            end
            pt2 = Int32(length(dot_args))
            nt1 = Int32(length(dot_args) + 1)
            for b in nt
                push!(dot_args, b < 0 ? -b : slots[Int(b)])
                if b > 0
                    v_id = kept_id[Int(b)]
                    (kept_uses[v_id] -= 1) == 0 && push!(free, slots[Int(b)])
                end
            end
            nt2 = Int32(length(dot_args))
            if slots[i] == 0
                slots[i] = isempty(free) ? (next += 1) : pop!(free)
            end
            prog[step] = _FusedInstruction((pp1, pp2, np1, np2, pt1, pt2, nt1, nt2), slots[i])
        elseif c == _CODE_DOT_C
            pp, np, pt, nt = dot_specs[i]
            empty!(pp_vv); empty!(pp_cv); empty!(np_vv); empty!(np_cv)
            for (src_p, dvv, dcv) in ((pp, pp_vv, pp_cv), (np, np_vv, np_cv))
                j = 1
                while j <= length(src_p)
                    ba, bb = src_p[j], src_p[j + 1]
                    sa = ba < 0 ? -ba : slots[Int(ba)]
                    sb = bb < 0 ? -bb : slots[Int(bb)]
                    if ba > 0
                        v_id = kept_id[Int(ba)]
                        (kept_uses[v_id] -= 1) == 0 && push!(free, sa)
                    end
                    if bb > 0
                        v_id = kept_id[Int(bb)]
                        (kept_uses[v_id] -= 1) == 0 && push!(free, sb)
                    end
                    ca = ba < 0 && is_cslot(sa)
                    cb = bb < 0 && is_cslot(sb)
                    if ca && !cb
                        push!(dcv, Int32(Int(sa) - cr_lo + 1), sb)
                    elseif cb && !ca
                        push!(dcv, Int32(Int(sb) - cr_lo + 1), sa)
                    else
                        push!(dvv, sa, sb)
                    end
                    j += 2
                end
            end
            i0 = Int32(length(dot_args) + 1); append!(dot_args, pp_vv)
            i1 = Int32(length(dot_args) + 1); append!(dot_args, pp_cv)
            i2 = Int32(length(dot_args) + 1); append!(dot_args, np_vv)
            i3 = Int32(length(dot_args) + 1); append!(dot_args, np_cv)
            i4 = Int32(length(dot_args) + 1)
            for b in pt
                push!(dot_args, b < 0 ? -b : slots[Int(b)])
                if b > 0
                    v_id = kept_id[Int(b)]
                    (kept_uses[v_id] -= 1) == 0 && push!(free, slots[Int(b)])
                end
            end
            i5 = Int32(length(dot_args) + 1)
            for b in nt
                push!(dot_args, b < 0 ? -b : slots[Int(b)])
                if b > 0
                    v_id = kept_id[Int(b)]
                    (kept_uses[v_id] -= 1) == 0 && push!(free, slots[Int(b)])
                end
            end
            i6 = Int32(length(dot_args) + 1)
            if slots[i] == 0
                slots[i] = isempty(free) ? (next += 1) : pop!(free)
            end
            prog[step] = _FusedInstruction((i0, i1, i2, i3, i4, i5, i6, Int32(0)), slots[i])
        elseif c == _CODE_INV
            b = src[i].input[1]
            s1 = b < 0 ? -b : slots[Int(b)]
            if b > 0
                v_id = kept_id[Int(b)]
                (kept_uses[v_id] -= 1) == 0 && push!(free, s1)
            end
            if slots[i] == 0
                slots[i] = isempty(free) ? (next += 1) : pop!(free)
            end
            prog[step] = _FusedInstruction((s1, Int32(0), Int32(0), Int32(0), Int32(0), Int32(0), Int32(0), Int32(0)), slots[i])
        else
            ins = src[i]
            pattern = _FUSED_OPS[_fused_base_code(c)]
            m_args = 0
            for k in 1:arity(ins.op)
                a = ins.input[k]
                child = pattern[k + 1]
                for j in 1:(child === OP_STOP ? 1 : arity(child))
                    b = child === OP_STOP ? a : src[a].input[j]
                    args[m_args += 1] = b < 0 ? -b : slots[Int(b)]
                    if b > 0
                        v_id = kept_id[Int(b)]
                        (kept_uses[v_id] -= 1) == 0 && push!(free, slots[Int(b)])
                    end
                end
            end
            if c == _CODE_C2 || c == _CODE_C3 || c == _CODE_C4 || c == _CODE_C2A
                npairs = c == _CODE_C3 ? 3 : (c == _CODE_C4 ? 4 : 2)
                for p in 1:npairs
                    s1 = args[2p - 1]; s2 = args[2p]
                    if is_cslot(s1)
                        args[2p - 1] = Int32(Int(s1) - cr_lo + 1)
                    else
                        args[2p - 1] = Int32(Int(s2) - cr_lo + 1)
                        args[2p] = s1
                    end
                end
            end
            if slots[i] == 0
                slots[i] = isempty(free) ? (next += 1) : pop!(free)
            end
            prog[step] = _FusedInstruction(ntuple(k -> args[k], Val(8)), slots[i])
        end
        if !isempty(runs) && runs[end].op == c
            runs[end] = _FusedRun(c, Int32(step))
        else
            push!(runs, _FusedRun(c, Int32(step)))
        end
    end
    return _FusedProgram(prog, runs, dot_args, consts, next)
end

"""
    Interpreter

An instruction sequence and its numerical workspace. Use [`interpreter`](@ref)
to prepare an interpreter for a specific arithmetic type.
"""
mutable struct Interpreter{V <: AbstractVector}
    sequence::InstructionSequence
    fused::Union{Nothing, _FusedProgram}
    tape::V
    variables::Vector{Symbol}
    parameters::Vector{Symbol}
    p_cache::V
    p_valid::Bool
    t_cache::V
    t_valid::Bool
    acb_scratch::Union{Nothing, Tuple{Arblib.Acb, Arblib.Acb}}
end

Base.show(io::IO, I::Interpreter{T}) where {T} =
    print(io, "Interpreter{$T} for $(length(I.sequence)) instructions")

"""
    interpreter(T, F)

Construct an [`Interpreter`](@ref) with a workspace of element type `T`
for the system or homotopy `F`.
"""
interpreter(::Type{T}, F::Union{System, Homotopy}; kwargs...) where {T} =
    interpreter(Vector{T}, F; kwargs...)

function interpreter(
        ::Type{V},
        F::Union{System, Homotopy};
        output_dim::Integer = length(F),
    ) where {V <: AbstractVector}
    seq = instruction_sequence(F; output_dim = output_dim)
    return interpreter(V, seq; variables = Symbol.(variables(F)), parameters = Symbol.(parameters(F)))
end

function interpreter(
        ::Type{V},
        ir::IntermediateRepresentation;
        variables::Vector{Symbol},
        parameters::Vector{Symbol} = Symbol[],
        continuation_parameter::Union{Symbol, Nothing} = nothing,
    ) where {V <: AbstractVector}
    seq = instruction_sequence(ir; variables, parameters, continuation_parameter)
    return interpreter(V, seq; variables, parameters)
end

@inline function _to_mf(::Type{M}, x::Real) where {M}
    return if x isa Union{Float64, Int64, Int32, Int16, Int8}
        M(x)
    elseif x isa Union{Rational, BigInt, BigFloat, Irrational}
        M(BigFloat(x; precision = 256))
    else
        M(x)
    end
end
@inline function _convert_tape_const(::Type{Complex{M}}, c) where {M <: Union{Float64x2, Float64x4}}
    return c isa Complex ? Complex(_to_mf(M, real(c)), _to_mf(M, imag(c))) :
        Complex(_to_mf(M, c), zero(M))
end
@inline _convert_tape_const(::Type{ComplexF64}, c) = ComplexF64(c)
@inline _convert_tape_const(::Type{ComplexVec{W}}, c) where {W} = ComplexVec{W}(ComplexF64(c))
@inline _convert_tape_const(::Type{T}, c) where {T} = convert(T, c)

function _fill_tape_constants!(tape::AbstractVector{T}, seq::InstructionSequence) where {T}
    @inbounds for (k, c) in zip(seq.constants_range, seq.constants)
        tape[k] = _convert_tape_const(T, c)
    end
    return tape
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
    return dst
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
    return tape
end

_create_stage_cache(::Type{V}, len::Int) where {V <: AbstractVector} = create_tape(V, len)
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
    ) where {V <: AbstractVector}
    fused = !WASM_BUILD && V <: Vector{<:_FastPolynomialScalar} ?
        _fused_program(sequence) : nothing
    return _interpreter(V, sequence, variables, parameters, fused)
end

function _interpreter(::Type{V}, sequence, variables, parameters, fused) where {V <: AbstractVector}
    tape = create_tape(V, fused === nothing ? sequence.tape_space_needed : fused.slots)
    _fill_tape_constants!(tape, sequence)
    need_pcache = (sequence.has_param_stage || sequence.has_t_stage) && !isempty(sequence.parameters_range)
    p_cache = _create_stage_cache(V, need_pcache ? length(sequence.parameters_range) : 0)
    t_cache = _create_stage_cache(V, sequence.has_t_stage ? 1 : 0)
    scratch = _create_acb_scratch(V, tape)
    I = Interpreter(sequence, fused, tape, variables, parameters, p_cache, false, t_cache, false, scratch)
    _exec_stage!(I, sequence.const_instrs, sequence.const_runs)
    return I
end

interpreter(
    ::Type{T}, sequence::InstructionSequence; variables::Vector{Symbol},
    parameters::Vector{Symbol} = Symbol[]
) where {T} =
    interpreter(Vector{T}, sequence; variables, parameters)

# Scalar and SIMD polynomial interpreters use identical instructions and
# slot numbers. Share this read-only program across widths and workers.
# Every interpreter still owns its tape, caches and precision scratch.
function interpreter(::Type{V}, i::Interpreter) where {V <: AbstractVector}
    if !WASM_BUILD && V <: Vector{<:_FastPolynomialScalar} &&
            i.tape isa Vector{<:_FastPolynomialScalar}
        return _interpreter(V, i.sequence, i.variables, i.parameters, i.fused)
    end
    return interpreter(V, i.sequence; variables = i.variables, parameters = i.parameters)
end
interpreter(::Type{T}, i::Interpreter) where {T} = interpreter(Vector{T}, i)

jacobian_interpreter(::Type{T}, F::Union{System, Homotopy}; optimize::Bool = true) where {T} =
    interpreter(
    T, jacobian_instruction_sequence(F; optimize);
    variables = Symbol.(variables(F)), parameters = Symbol.(parameters(F))
)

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
    return i
end

Base.@propagate_inbounds zero!(v::AbstractArray) = fill!(v, 0)
@static if !WASM_BUILD
    @inline function zero!(v::Array{ComplexVec{W}}) where {W}
        isempty(v) && return v
        GC.@preserve v ccall(
            :memset, Ptr{Cvoid}, (Ptr{Cvoid}, Cint, Csize_t),
            pointer(v), Cint(0), Csize_t(sizeof(v))
        )
        v
    end
end
zero!(v::Arblib.AcbVectorLike) = Arblib.zero!(v)
zero!(v::Arblib.AcbMatrixLike) = Arblib.zero!(v)
create_tape(::Type{V}, len) where {V <: AbstractVector} = zero!(similar(V, len))
create_tape(::Type{Arblib.AcbRefVector}, len) = Arblib.AcbRefVector(len)

function nested_ifs(cond_body, elsebranch = nothing)
    orig_expr = Expr(:if, cond_body[1][1], cond_body[1][2])
    expr = orig_expr
    for i in 2:length(cond_body)
        push!(expr.args, Expr(:elseif, cond_body[i][1], cond_body[i][2]))
        expr = expr.args[end]
    end
    elsebranch !== nothing && push!(expr.args, elsebranch)
    return orig_expr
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
    input::NTuple{4, Int32}
    op::OpType
    code::UInt8
    output::Int32
end

struct _LinDotSpec
    # Back-to-back slices in `lin_dot_args` (each slice is `a:(b-1)`):
    # [i0:i1)=+vv, [i1:i2)=+pv, [i2:i3)=+sv,
    # [i3:i4)=-vv, [i4:i5)=-pv, [i5:i6)=-sv,
    # [i6:i7)=+v,  [i7:i8)=+p,  [i8:i9)=+s,
    # [i9:i10)=-v, [i10:i11)=-p, [i11:i12)=-s
    i0::Int32; i1::Int32; i2::Int32; i3::Int32
    i4::Int32; i5::Int32; i6::Int32; i7::Int32
    i8::Int32; i9::Int32; i10::Int32; i11::Int32; i12::Int32
end

mutable struct TaylorTape{T}
    const sequence::InstructionSequence
    const instructions::Vector{Instruction}
    const outputs::Vector{Int}
    const tape::Matrix{T}
    const lin_k1_scalar::Vector{Instruction}
    const lin_k1s_fast::Vector{LinTaylorInstr}
    const lin_k1s_runs::Vector{Tuple{Int32, UInt8}}
    const lin_k1_zero_cols::Vector{Int32}
    const lin_k1_mixed::Vector{LinTaylorInstr}
    const lin_k2::Vector{LinTaylorInstr}
    const lin_k3::Vector{LinTaylorInstr}
    const lin_runs::NTuple{3, Vector{Tuple{Int32, UInt8}}}
    const lin_dot_specs::Vector{_LinDotSpec}
    const lin_dot_args::Vector{Int32}
    const pred_scalars::Vector{ComplexF64}
    const pred_live_params::Vector{Tuple{Int32, Int32}}
    const dirty_high::Base.RefValue{Bool}
    const slope_tag::Base.RefValue{Tuple{UInt, Int}}
end

@inline function _to_ssa_emit_inv!(
        instructions::Vector{Instruction},
        n_ref::Base.RefValue{Int32},
        im::Dict{Int32, Int32},
        sm::Dict{Int32, Int32},
        b::Int32,
    )::Int32
    z0 = Int32(0)
    iv = get(im, b, z0)
    iv != z0 && return iv
    base = get(sm, b, z0)
    if base != z0 && haskey(im, base)
        iv = (n_ref[] += Int32(1))
        push!(instructions, Instruction((im[base], z0, z0, z0), OP_SQR, iv))
    else
        iv = (n_ref[] += Int32(1))
        push!(instructions, Instruction((b, z0, z0, z0), OP_INV, iv))
    end
    im[b] = iv
    return iv
end

function _to_ssa_instructions(
        seq::InstructionSequence;
        lower_mul::Bool = false, lower_rat::Bool = false
    )
    ninputs = last(seq.variables_range)
    column = zeros(Int32, max(seq.tape_space_needed, ninputs))
    column[1:ninputs] .= 1:ninputs
    instructions = Instruction[]
    sizehint!(instructions, length(seq.instructions))
    n_ref = Ref(Int32(ninputs))
    z0 = Int32(0)
    inv_of = lower_rat ? Dict{Int32, Int32}() : nothing
    sqr_of = lower_rat ? Dict{Int32, Int32}() : nothing
    # Each nonempty stage ends with OP_STOP. Keep quotients that depend
    # only on the parameters or time in the same form as the scalar tape.
    # Differentiating a * inv(b) can cancel two large terms in every row.
    stage_length(v) = max(0, length(v) - 1)
    first_param = 1 + stage_length(seq.const_instrs)
    last_param = first_param - 1 + stage_length(seq.param_instrs) + stage_length(seq.t_instrs)
    for (index, instr) in enumerate(seq.instructions)
        op = instr.op
        op === OP_STOP && break
        input = ntuple(Val(4)) do j
            a = instr.input[j]
            j > arity(op) || should_use_index_not_reference(op, j) ? a : column[a]
        end
        if lower_mul && op === OP_CB
            a1 = input[1]
            t1 = (n_ref[] += Int32(1))
            push!(instructions, Instruction((a1, z0, z0, z0), OP_SQR, t1))
            out = (n_ref[] += Int32(1))
            push!(instructions, Instruction((t1, a1, z0, z0), OP_MUL, out))
            column[instr.output] = out
        elseif lower_mul && op === OP_MUL3
            a1, a2, a3 = input[1], input[2], input[3]
            t1 = (n_ref[] += Int32(1))
            push!(instructions, Instruction((a1, a2, z0, z0), OP_MUL, t1))
            out = (n_ref[] += Int32(1))
            push!(instructions, Instruction((t1, a3, z0, z0), OP_MUL, out))
            column[instr.output] = out
        elseif lower_mul && op === OP_MUL4
            a1, a2, a3, a4 = input[1], input[2], input[3], input[4]
            t1 = (n_ref[] += Int32(1))
            push!(instructions, Instruction((a1, a2, z0, z0), OP_MUL, t1))
            t2 = (n_ref[] += Int32(1))
            push!(instructions, Instruction((a3, a4, z0, z0), OP_MUL, t2))
            out = (n_ref[] += Int32(1))
            push!(instructions, Instruction((t1, t2, z0, z0), OP_MUL, out))
            column[instr.output] = out
        elseif lower_rat && op === OP_DIV && !(first_param <= index <= last_param)
            inv_b = _to_ssa_emit_inv!(instructions, n_ref, inv_of::Dict{Int32, Int32}, sqr_of::Dict{Int32, Int32}, input[2])
            out = (n_ref[] += Int32(1))
            push!(instructions, Instruction((input[1], inv_b, z0, z0), OP_MUL, out))
            column[instr.output] = out
        elseif lower_rat && op === OP_INV
            column[instr.output] = _to_ssa_emit_inv!(instructions, n_ref, inv_of::Dict{Int32, Int32}, sqr_of::Dict{Int32, Int32}, input[1])
        elseif lower_rat && op === OP_INVSQR
            inv_a = _to_ssa_emit_inv!(instructions, n_ref, inv_of::Dict{Int32, Int32}, sqr_of::Dict{Int32, Int32}, input[1])
            out = (n_ref[] += Int32(1))
            push!(instructions, Instruction((inv_a, z0, z0, z0), OP_SQR, out))
            column[instr.output] = out
        else
            n_cur = (n_ref[] += Int32(1))
            column[instr.output] = n_cur
            push!(instructions, Instruction(input, op, n_cur))
            if lower_rat && op === OP_SQR
                (sqr_of::Dict{Int32, Int32})[n_cur] = input[1]
            end
        end
    end
    n = n_ref[]
    push!(instructions, Instruction((n, n, n, n), OP_STOP, n))
    return (instructions, column, n)
end

@inline function _lin_op_deg(op::OpType, ds::NTuple{4, Int}, pow_exp::Int32, cap::Int)
    d = _op_degree(op, ds, pow_exp)
    return d < 0 ? cap : min(cap, d)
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
const _LIN_DOT = 0xfd
const _LIN_DOT2 = 0xfc
const _LIN_DOT2_ACC = 0xfb
const _LIN_DOT2_PPAIR = 0xfa
const _LIN_DOT2_PPAIR_ACC = 0xf9
const _LIN_INV = 0xf8
const _LIN_INV_D1 = 0xf7
const _LIN_INV_D2 = 0xf6

const _LIN_PASS_SPECS = (
    # K = 1
    (
        (OP_MULMULADD, (Int8(0), Int8(1), Int8(0), Int8(1))),
        (OP_MUL, (Int8(0), Int8(1), Int8(127), Int8(127))),
        (OP_MULADD, (Int8(0), Int8(1), Int8(1), Int8(127))),
        (OP_ADD4, (Int8(1), Int8(1), Int8(1), Int8(1))),
        (OP_ADD, (Int8(1), Int8(1), Int8(127), Int8(127))),
        (OP_ADD, (Int8(0), Int8(1), Int8(127), Int8(127))),
        (OP_SUBMUL, (Int8(0), Int8(1), Int8(1), Int8(127))),
        (OP_SUBMUL, (Int8(0), Int8(1), Int8(0), Int8(127))),
        (OP_SUBMUL, (Int8(0), Int8(0), Int8(1), Int8(127))),
        (OP_MULADD, (Int8(0), Int8(1), Int8(0), Int8(127))),
        (OP_MULADD, (Int8(0), Int8(0), Int8(1), Int8(127))),
        (OP_MUL, (Int8(1), Int8(1), Int8(127), Int8(127))),
        (OP_MULMULADD, (Int8(0), Int8(1), Int8(0), Int8(0))),
        (OP_MULMULADD, (Int8(0), Int8(0), Int8(0), Int8(1))),
        (OP_MULMULADD, (Int8(1), Int8(1), Int8(1), Int8(1))),
        (OP_SUB, (Int8(1), Int8(1), Int8(127), Int8(127))),
        (OP_ADD3, (Int8(1), Int8(1), Int8(1), Int8(127))),
        (OP_SQR, (Int8(1), Int8(127), Int8(127), Int8(127))),
        (OP_NEG, (Int8(1), Int8(127), Int8(127), Int8(127))),
        (OP_MULADD, (Int8(1), Int8(1), Int8(0), Int8(127))),
        (OP_MULADD, (Int8(1), Int8(1), Int8(1), Int8(127))),
        (OP_SUBMUL, (Int8(1), Int8(1), Int8(1), Int8(127))),
        (OP_MULSUB, (Int8(0), Int8(1), Int8(1), Int8(127))),
        (OP_MULSUB, (Int8(1), Int8(1), Int8(1), Int8(127))),
        (OP_MULMULSUB, (Int8(0), Int8(1), Int8(0), Int8(1))),
        (OP_MULMULSUB, (Int8(1), Int8(1), Int8(1), Int8(1))),
        (OP_IDENTITY, (Int8(1), Int8(127), Int8(127), Int8(127))),
    ),
    # K = 2
    (
        (OP_MULMULADD, (Int8(1), Int8(2), Int8(1), Int8(2))),
        (OP_MUL, (Int8(1), Int8(2), Int8(127), Int8(127))),
        (OP_MUL, (Int8(1), Int8(1), Int8(127), Int8(127))),
        (OP_MULADD, (Int8(1), Int8(2), Int8(2), Int8(127))),
        (OP_ADD4, (Int8(2), Int8(2), Int8(2), Int8(2))),
        (OP_ADD, (Int8(2), Int8(2), Int8(127), Int8(127))),
        (OP_MUL, (Int8(2), Int8(2), Int8(127), Int8(127))),
        (OP_SUBMUL, (Int8(1), Int8(1), Int8(2), Int8(127))),
        (OP_SUBMUL, (Int8(1), Int8(2), Int8(2), Int8(127))),
        (OP_MULADD, (Int8(1), Int8(1), Int8(2), Int8(127))),
        (OP_MULMULADD, (Int8(1), Int8(1), Int8(1), Int8(1))),
        (OP_SQR, (Int8(1), Int8(127), Int8(127), Int8(127))),
        (OP_SQR, (Int8(2), Int8(127), Int8(127), Int8(127))),
        (OP_SUB, (Int8(2), Int8(2), Int8(127), Int8(127))),
        (OP_ADD3, (Int8(2), Int8(2), Int8(2), Int8(127))),
        (OP_MUL, (Int8(0), Int8(2), Int8(127), Int8(127))),
        (OP_MULADD, (Int8(0), Int8(2), Int8(2), Int8(127))),
        (OP_MULADD, (Int8(2), Int8(2), Int8(2), Int8(127))),
        (OP_MULMULADD, (Int8(2), Int8(2), Int8(2), Int8(2))),
        (OP_SUBMUL, (Int8(0), Int8(2), Int8(2), Int8(127))),
        (OP_SUBMUL, (Int8(2), Int8(2), Int8(2), Int8(127))),
        (OP_NEG, (Int8(2), Int8(127), Int8(127), Int8(127))),
        (OP_MULSUB, (Int8(1), Int8(2), Int8(2), Int8(127))),
        (OP_MULSUB, (Int8(2), Int8(2), Int8(2), Int8(127))),
        (OP_MULMULSUB, (Int8(1), Int8(2), Int8(1), Int8(2))),
        (OP_MULMULSUB, (Int8(2), Int8(2), Int8(2), Int8(2))),
        (OP_IDENTITY, (Int8(2), Int8(127), Int8(127), Int8(127))),
    ),
    # K = 3
    (
        (OP_MULMULADD, (Int8(1), Int8(3), Int8(1), Int8(3))),
        (OP_MUL, (Int8(1), Int8(3), Int8(127), Int8(127))),
        (OP_MUL, (Int8(2), Int8(3), Int8(127), Int8(127))),
        (OP_MULADD, (Int8(2), Int8(3), Int8(3), Int8(127))),
        (OP_MULADD, (Int8(1), Int8(3), Int8(3), Int8(127))),
        (OP_ADD4, (Int8(3), Int8(3), Int8(3), Int8(3))),
        (OP_ADD, (Int8(3), Int8(3), Int8(127), Int8(127))),
        (OP_MUL, (Int8(2), Int8(2), Int8(127), Int8(127))),
        (OP_MUL, (Int8(1), Int8(2), Int8(127), Int8(127))),
        (OP_MUL, (Int8(3), Int8(3), Int8(127), Int8(127))),
        (OP_MULADD, (Int8(2), Int8(2), Int8(3), Int8(127))),
        (OP_MULADD, (Int8(1), Int8(2), Int8(3), Int8(127))),
        (OP_SUBMUL, (Int8(1), Int8(3), Int8(3), Int8(127))),
        (OP_SUBMUL, (Int8(2), Int8(3), Int8(3), Int8(127))),
        (OP_SQR, (Int8(2), Int8(127), Int8(127), Int8(127))),
        (OP_SQR, (Int8(3), Int8(127), Int8(127), Int8(127))),
        (OP_SUB, (Int8(3), Int8(3), Int8(127), Int8(127))),
        (OP_ADD3, (Int8(3), Int8(3), Int8(3), Int8(127))),
        (OP_MUL, (Int8(0), Int8(3), Int8(127), Int8(127))),
        (OP_MULADD, (Int8(0), Int8(3), Int8(3), Int8(127))),
        (OP_MULADD, (Int8(3), Int8(3), Int8(3), Int8(127))),
        (OP_MULMULADD, (Int8(3), Int8(3), Int8(3), Int8(3))),
        (OP_SUBMUL, (Int8(3), Int8(3), Int8(3), Int8(127))),
        (OP_NEG, (Int8(3), Int8(127), Int8(127), Int8(127))),
        (OP_MULSUB, (Int8(1), Int8(3), Int8(3), Int8(127))),
        (OP_MULSUB, (Int8(2), Int8(3), Int8(3), Int8(127))),
        (OP_MULSUB, (Int8(3), Int8(3), Int8(3), Int8(127))),
        (OP_MULMULSUB, (Int8(1), Int8(3), Int8(1), Int8(3))),
        (OP_MULMULSUB, (Int8(3), Int8(3), Int8(3), Int8(3))),
        (OP_IDENTITY, (Int8(3), Int8(127), Int8(127), Int8(127))),
    ),
)

# Encode `(op, d1..d4)` to its tightest matching pass-K opcode (`UInt8`) by linear scan
# over the compile-time tuple `_LIN_PASS_SPECS[K]` (zero top-level Dict/sort! JIT cost).
function _encode_lin_scan(
        specs::NTuple{N, Tuple{OpType, NTuple{4, Int8}}},
        op::OpType, d1::Int, d2::Int, d3::Int, d4::Int
    )::UInt8 where {N}
    best_code = _LIN_FALLBACK
    best_sum = typemax(Int)
    best_b = (Int8(127), Int8(127), Int8(127), Int8(127))
    @inbounds for idx in 1:N
        sop, b = specs[idx]
        sop === op || continue
        (d1 <= Int(b[1]) && d2 <= Int(b[2]) && d3 <= Int(b[3]) && d4 <= Int(b[4])) || continue
        s = (b[1] == Int8(127) ? 0 : Int(b[1])) +
            (b[2] == Int8(127) ? 0 : Int(b[2])) +
            (b[3] == Int8(127) ? 0 : Int(b[3])) +
            (b[4] == Int8(127) ? 0 : Int(b[4]))
        if s < best_sum || (s == best_sum && b < best_b)
            best_sum = s
            best_b = b
            best_code = UInt8(idx)
        end
    end
    return best_code
end

function _encode_lin(K::Int, op::OpType, d1::Int, d2::Int, d3::Int, d4::Int)::UInt8
    if op === OP_INV
        K == 1 && return _LIN_INV
        d1 <= 1 && return _LIN_INV_D1
        (K == 3 && d1 == 2) && return _LIN_INV_D2
        return _LIN_INV
    end
    K == 1 && return _encode_lin_scan(_LIN_PASS_SPECS[1], op, d1, d2, d3, d4)
    K == 2 && return _encode_lin_scan(_LIN_PASS_SPECS[2], op, d1, d2, d3, d4)
    return _encode_lin_scan(_LIN_PASS_SPECS[3], op, d1, d2, d3, d4)
end

function _canon_lin_instr(K::Int, op::OpType, a::NTuple{4, Int32}, d::NTuple{4, Int}, out::Int32)
    i1, i2, i3, i4 = a
    t1, t2, t3, t4 = d
    if (
            op === OP_ADD || op === OP_MUL || op === OP_MULADD || op === OP_MULSUB ||
                op === OP_SUBMUL || op === OP_MULMULADD || op === OP_MULMULSUB
        ) && t1 > t2
        i1, i2 = i2, i1; t1, t2 = t2, t1
    end
    if (op === OP_MULMULADD || op === OP_MULMULSUB) && t3 > t4
        i3, i4 = i4, i3; t3, t4 = t4, t3
    end
    return LinTaylorInstr((i1, i2, i3, i4), op, _encode_lin(K, op, t1, t2, t3, t4), out)
end

function _build_linear_passes(
        seq::InstructionSequence, instructions::Vector{Instruction}, ncols::Int,
        lower::Union{Nothing, BitVector} = nothing,
    )
    dep_x = _analyze_ssa(seq, instructions, ncols).dep_x
    degs = (zeros(Int, ncols), zeros(Int, ncols), zeros(Int, ncols))
    for d in degs
        for j in seq.parameters_range
            d[j] = 1
        end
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
    return (k1_scalar, k1_mixed, k2, k3, degs, dep_x)
end

function _schedule_lin_pass!(
        pass::Vector{LinTaylorInstr}, ncols::Int,
        dot_specs::Union{Nothing, Vector{NTuple{8, Int32}}} = nothing,
        dot_args::Union{Nothing, Vector{Int32}} = nothing
    )
    m = length(pass) - 1 # exclude trailing _LIN_STOP
    m <= 2 && return pass
    out_to_idx = zeros(Int, ncols)
    max_code = 0
    @inbounds for u in 1:m
        out_to_idx[Int(pass[u].output)] = u
        c = Int(pass[u].code)
        c > max_code && (max_code = c)
    end
    pred_rem = zeros(Int, m)
    dep_head = Vector{Int}(undef, m + 1)
    dep_nodes = Int[]
    sizehint!(dep_nodes, 4 * m)
    seen = zeros(Int, m)
    @inbounds for u in 1:m
        ins = pass[u]
        dep_head[u] = length(dep_nodes) + 1
        if (ins.code == _LIN_DOT || ins.code == _LIN_DOT2) && dot_specs !== nothing && dot_args !== nothing
            nspec = ins.code == _LIN_DOT2 ? 2 : 1
            for si in 1:nspec
                sp = dot_specs[Int(ins.input[si])]
                for (rlo, rhi) in (
                        (Int(sp[1]), Int(sp[2])), (Int(sp[3]), Int(sp[4])),
                        (Int(sp[5]), Int(sp[6])), (Int(sp[7]), Int(sp[8])),
                    )
                    for p in rlo:rhi
                        col = ((Int(dot_args[p]) - 1) >> 2) + 1
                        v = (1 <= col <= ncols) ? out_to_idx[col] : 0
                        if v != 0 && seen[v] != u
                            seen[v] = u
                            push!(dep_nodes, v)
                            pred_rem[u] += 1
                        end
                    end
                end
            end
        else
            op = ins.op
            na = arity(op)
            for k in 1:na
                should_use_index_not_reference(op, k) && continue
                col = Int(ins.input[k])
                v = (1 <= col <= ncols) ? out_to_idx[col] : 0
                if v != 0 && seen[v] != u
                    seen[v] = u
                    push!(dep_nodes, v)
                    pred_rem[u] += 1
                end
            end
        end
    end
    dep_head[m + 1] = length(dep_nodes) + 1

    user_cnt = zeros(Int, m)
    @inbounds for v in dep_nodes
        user_cnt[v] += 1
    end
    user_ptr = Vector{Int}(undef, m + 1)
    user_ptr[1] = 1
    @inbounds for v in 1:m
        user_ptr[v + 1] = user_ptr[v] + user_cnt[v]
    end
    user_idx = Vector{Int}(undef, length(dep_nodes))
    user_fill = copy(user_ptr)
    @inbounds for u in 1:m
        for e in dep_head[u]:(dep_head[u + 1] - 1)
            v = dep_nodes[e]
            p = user_fill[v]
            user_idx[p] = u
            user_fill[v] = p + 1
        end
    end

    ready = [Int[] for _ in 1:max_code]
    @inbounds for u in m:-1:1
        pred_rem[u] == 0 && push!(ready[Int(pass[u].code)], u)
    end
    scheduled = Vector{LinTaylorInstr}(undef, m + 1)
    cur_code = 0
    @inbounds for step in 1:m
        if cur_code == 0 || isempty(ready[cur_code])
            best_c = 0; best_len = 0
            for c in 1:max_code
                lc = length(ready[c])
                if lc > best_len
                    best_len = lc
                    best_c = c
                end
            end
            cur_code = best_c
        end
        u = pop!(ready[cur_code])
        scheduled[step] = pass[u]
        for e in user_ptr[u]:(user_ptr[u + 1] - 1)
            w = user_idx[e]
            rem = pred_rem[w] - 1
            pred_rem[w] = rem
            rem == 0 && push!(ready[Int(pass[w].code)], w)
        end
    end
    scheduled[m + 1] = pass[m + 1]
    copyto!(pass, scheduled)
    return pass
end

function _build_lin_runs(pass::Vector{LinTaylorInstr})
    runs = Tuple{Int32, UInt8}[]
    m = length(pass) - 1 # exclude trailing _LIN_STOP
    m <= 0 && return runs
    cur = pass[1].code
    @inbounds for k in 2:m
        c = pass[k].code
        if c != cur
            push!(runs, (Int32(k - 1), cur))
            cur = c
        end
    end
    push!(runs, (Int32(m), cur))
    return runs
end

# Plan the instructions independently of the scalar type. A batch predictor
# needs storage only for the columns that survive the compaction pass.
function _taylor_plan(seq::InstructionSequence; predictor::Bool = false, full_outputs::Bool = false)
    instructions, column, n = _to_ssa_instructions(
        seq;
        lower_mul = predictor, lower_rat = predictor && seq.is_rat_ops
    )
    outputs = zeros(Int, seq.output_dim)
    for (i, k) in seq.u_assignments
        outputs[i] = column[k]
    end
    lower = predictor ? _predictor_dependencies(instructions, n, outputs, full_outputs) : nothing
    k1s, k1m, k2, k3, degs, dep_x = _build_linear_passes(seq, instructions, Int(n), lower)
    _schedule_lin_pass!(k1m, Int(n))
    _schedule_lin_pass!(k2, Int(n))
    _schedule_lin_pass!(k3, Int(n))
    runs = (_build_lin_runs(k1m), _build_lin_runs(k2), _build_lin_runs(k3))
    plan = (;
        sequence = seq, instructions, outputs, ncols = Int(n),
        lin_k1_scalar = k1s, lin_k1_mixed = k1m, lin_k2 = k2, lin_k3 = k3, lin_runs = runs,
    )
    return (plan, degs, dep_x, lower)
end

function TaylorTape{T}(seq::InstructionSequence; nrows::Int = TAYLOR_MAX_ORDER + 1) where {T}
    plan = first(_taylor_plan(seq))
    tape = zeros(T, nrows, plan.ncols)
    for (j, c) in zip(seq.constants_range, seq.constants)
        tape[1, j] = _convert_tape_const(T, c)
    end
    return TaylorTape{T}(
        seq, plan.instructions, plan.outputs, tape, plan.lin_k1_scalar,
        LinTaylorInstr[], Tuple{Int32, UInt8}[], Int32[],
        plan.lin_k1_mixed, plan.lin_k2, plan.lin_k3, plan.lin_runs,
        _LinDotSpec[], Int32[], ComplexF64[], Tuple{Int32, Int32}[],
        Ref(false), Ref((UInt(0), 0))
    )
end

function Base.show(io::IO, A::TaylorTape{T}) where {T}
    return print(
        io, "TaylorTape{", T, "} through order ", size(A.tape, 1) - 1, " for ",
        _count_noun(length(A.outputs), "output")
    )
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

function Base.show(io::IO, A::ArcPredictor{T}) where {T}
    return print(
        io, "ArcPredictor{", T, "} for ", _count_noun(length(A.outputs), "output"),
        " with ", _count_noun(length(A.full) + length(A.high), "instruction")
    )
end

function ArcPredictor{T}(seq::InstructionSequence) where {T}
    instructions, column, n = _to_ssa_instructions(seq; lower_mul = false)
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
    return ArcPredictor{T}(seq, outputs, tape, full, high)
end

function _predictor_dependencies(instructions, n, outputs = Int[], full_outputs::Bool = false)
    needs_lower = falses(n)
    if full_outputs
        for o in outputs
            o > 0 && (needs_lower[o] = true)
        end
    end
    for ins in Iterators.reverse(instructions)
        op = ins.op
        op === OP_STOP && continue
        op === OP_INV && (needs_lower[ins.output] = true)
        for k in 1:arity(op)
            should_use_index_not_reference(op, k) && continue
            additive = op in (OP_IDENTITY, OP_NEG, OP_ADD, OP_SUB, OP_ADD3, OP_ADD4) ||
                (k == 3 && op in (OP_MULADD, OP_SUBMUL, OP_MULSUB))
            if !additive || needs_lower[ins.output]
                needs_lower[ins.input[k]] = true
            end
        end
    end
    return needs_lower
end

function _collect_lin_dot!(
        col::Int, sgn::Int, K::Int, pass::Vector{LinTaylorInstr},
        col_to_idx::Vector{Int}, uses::Vector{Int}, deg::Vector{Int},
        needs_lower::BitVector, n_specs::Int,
        pp::Vector{Int32}, np::Vector{Int32}, pt::Vector{Int32}, nt::Vector{Int32},
        absorbed::Vector{Int}, is_root::Bool,
    )
    u = col_to_idx[col]
    if !is_root
        if u == 0 || needs_lower[col] || uses[u] != 1 || pass[u].code > n_specs
            if deg[col] >= K
                push!(sgn > 0 ? pt : nt, Int32((K + 1) + 4 * (col - 1)))
            end
            return
        end
        op = pass[u].op
        if !(_is_dot_root_op(op) || op === OP_NEG || op === OP_MUL || op === OP_IDENTITY || op === OP_SQR)
            if deg[col] >= K
                push!(sgn > 0 ? pt : nt, Int32((K + 1) + 4 * (col - 1)))
            end
            return
        end
        push!(absorbed, u)
    end
    ins = pass[u]
    op = ins.op
    a1, a2, a3, a4 = Int(ins.input[1]), Int(ins.input[2]), Int(ins.input[3]), Int(ins.input[4])
    if op === OP_IDENTITY
        _collect_lin_dot!(a1, sgn, K, pass, col_to_idx, uses, deg, needs_lower, n_specs, pp, np, pt, nt, absorbed, false)
    elseif op === OP_NEG
        _collect_lin_dot!(a1, -sgn, K, pass, col_to_idx, uses, deg, needs_lower, n_specs, pp, np, pt, nt, absorbed, false)
    elseif op === OP_SQR
        dst = sgn > 0 ? pp : np
        da = deg[a1]
        for i in 0:K
            j = K - i
            if i <= da && j <= da
                push!(dst, Int32((i + 1) + 4 * (a1 - 1)), Int32((j + 1) + 4 * (a1 - 1)))
            end
        end
    elseif op === OP_ADD
        _collect_lin_dot!(a1, sgn, K, pass, col_to_idx, uses, deg, needs_lower, n_specs, pp, np, pt, nt, absorbed, false)
        _collect_lin_dot!(a2, sgn, K, pass, col_to_idx, uses, deg, needs_lower, n_specs, pp, np, pt, nt, absorbed, false)
    elseif op === OP_ADD3
        _collect_lin_dot!(a1, sgn, K, pass, col_to_idx, uses, deg, needs_lower, n_specs, pp, np, pt, nt, absorbed, false)
        _collect_lin_dot!(a2, sgn, K, pass, col_to_idx, uses, deg, needs_lower, n_specs, pp, np, pt, nt, absorbed, false)
        _collect_lin_dot!(a3, sgn, K, pass, col_to_idx, uses, deg, needs_lower, n_specs, pp, np, pt, nt, absorbed, false)
    elseif op === OP_ADD4
        _collect_lin_dot!(a1, sgn, K, pass, col_to_idx, uses, deg, needs_lower, n_specs, pp, np, pt, nt, absorbed, false)
        _collect_lin_dot!(a2, sgn, K, pass, col_to_idx, uses, deg, needs_lower, n_specs, pp, np, pt, nt, absorbed, false)
        _collect_lin_dot!(a3, sgn, K, pass, col_to_idx, uses, deg, needs_lower, n_specs, pp, np, pt, nt, absorbed, false)
        _collect_lin_dot!(a4, sgn, K, pass, col_to_idx, uses, deg, needs_lower, n_specs, pp, np, pt, nt, absorbed, false)
    elseif op === OP_SUB
        _collect_lin_dot!(a1, sgn, K, pass, col_to_idx, uses, deg, needs_lower, n_specs, pp, np, pt, nt, absorbed, false)
        _collect_lin_dot!(a2, -sgn, K, pass, col_to_idx, uses, deg, needs_lower, n_specs, pp, np, pt, nt, absorbed, false)
    elseif op === OP_MUL
        dst = sgn > 0 ? pp : np
        da, db = deg[a1], deg[a2]
        for i in 0:K
            j = K - i
            if i <= da && j <= db
                push!(dst, Int32((i + 1) + 4 * (a1 - 1)), Int32((j + 1) + 4 * (a2 - 1)))
            end
        end
    elseif op === OP_MULADD
        dst = sgn > 0 ? pp : np
        da, db = deg[a1], deg[a2]
        for i in 0:K
            j = K - i
            if i <= da && j <= db
                push!(dst, Int32((i + 1) + 4 * (a1 - 1)), Int32((j + 1) + 4 * (a2 - 1)))
            end
        end
        _collect_lin_dot!(a3, sgn, K, pass, col_to_idx, uses, deg, needs_lower, n_specs, pp, np, pt, nt, absorbed, false)
    elseif op === OP_MULSUB
        dst = sgn > 0 ? pp : np
        da, db = deg[a1], deg[a2]
        for i in 0:K
            j = K - i
            if i <= da && j <= db
                push!(dst, Int32((i + 1) + 4 * (a1 - 1)), Int32((j + 1) + 4 * (a2 - 1)))
            end
        end
        _collect_lin_dot!(a3, -sgn, K, pass, col_to_idx, uses, deg, needs_lower, n_specs, pp, np, pt, nt, absorbed, false)
    elseif op === OP_SUBMUL
        dst = sgn > 0 ? np : pp
        da, db = deg[a1], deg[a2]
        for i in 0:K
            j = K - i
            if i <= da && j <= db
                push!(dst, Int32((i + 1) + 4 * (a1 - 1)), Int32((j + 1) + 4 * (a2 - 1)))
            end
        end
        _collect_lin_dot!(a3, sgn, K, pass, col_to_idx, uses, deg, needs_lower, n_specs, pp, np, pt, nt, absorbed, false)
    elseif op === OP_MULMULADD
        dst = sgn > 0 ? pp : np
        da, db = deg[a1], deg[a2]
        for i in 0:K
            j = K - i
            if i <= da && j <= db
                push!(dst, Int32((i + 1) + 4 * (a1 - 1)), Int32((j + 1) + 4 * (a2 - 1)))
            end
        end
        dc, dd = deg[a3], deg[a4]
        for i in 0:K
            j = K - i
            if i <= dc && j <= dd
                push!(dst, Int32((i + 1) + 4 * (a3 - 1)), Int32((j + 1) + 4 * (a4 - 1)))
            end
        end
    else # OP_MULMULSUB
        dst1 = sgn > 0 ? pp : np
        dst2 = sgn > 0 ? np : pp
        da, db = deg[a1], deg[a2]
        for i in 0:K
            j = K - i
            if i <= da && j <= db
                push!(dst1, Int32((i + 1) + 4 * (a1 - 1)), Int32((j + 1) + 4 * (a2 - 1)))
            end
        end
        dc, dd = deg[a3], deg[a4]
        for i in 0:K
            j = K - i
            if i <= dc && j <= dd
                push!(dst2, Int32((i + 1) + 4 * (a3 - 1)), Int32((j + 1) + 4 * (a4 - 1)))
            end
        end
    end
    return nothing
end

function _flatten_high_dot_pass!(
        pass::Vector{LinTaylorInstr}, deg::Vector{Int}, K::Int,
        needs_lower::BitVector, is_output::BitVector, ncols::Int,
        dot_specs::Vector{NTuple{8, Int32}}, dot_args::Vector{Int32},
    )
    m = length(pass) - 1 # exclude trailing _LIN_STOP
    m <= 0 && return pass
    n_specs = length(_LIN_PASS_SPECS[K])
    col_to_idx = zeros(Int, ncols)
    @inbounds for u in 1:m
        col_to_idx[Int(pass[u].output)] = u
    end
    uses = zeros(Int, m)
    @inbounds for u in 1:m
        ins = pass[u]
        is_output[Int(ins.output)] && (uses[u] += 1)
        op = ins.op
        for k in 1:arity(op)
            should_use_index_not_reference(op, k) && continue
            col = Int(ins.input[k])
            v = (1 <= col <= ncols) ? col_to_idx[col] : 0
            v != 0 && (uses[v] += 1)
        end
    end
    skip = falses(m)
    pp = Int32[]; np = Int32[]; pt = Int32[]; nt = Int32[]
    absorbed = Int[]
    @inbounds for u in m:-1:1
        skip[u] && continue
        ins = pass[u]
        o = Int(ins.output)
        (needs_lower[o] || ins.code > n_specs) && continue
        empty!(pp); empty!(np); empty!(pt); empty!(nt); empty!(absorbed)
        _collect_lin_dot!(o, 1, K, pass, col_to_idx, uses, deg, needs_lower, n_specs, pp, np, pt, nt, absorbed, true)
        for c in absorbed
            skip[c] = true
        end
        pp1 = Int32(length(dot_args) + 1); append!(dot_args, pp); pp2 = Int32(length(dot_args))
        np1 = Int32(length(dot_args) + 1); append!(dot_args, np); np2 = Int32(length(dot_args))
        pt1 = Int32(length(dot_args) + 1); append!(dot_args, pt); pt2 = Int32(length(dot_args))
        nt1 = Int32(length(dot_args) + 1); append!(dot_args, nt); nt2 = Int32(length(dot_args))
        push!(dot_specs, (pp1, pp2, np1, np2, pt1, pt2, nt1, nt2))
        sidx = Int32(length(dot_specs))
        pass[u] = LinTaylorInstr((sidx, Int32(0), Int32(0), Int32(0)), OP_ADD, _LIN_DOT, ins.output)
    end
    if any(skip)
        w = 0
        @inbounds for u in 1:m
            skip[u] && continue
            w += 1
            pass[w] = pass[u]
        end
        pass[w + 1] = pass[m + 1] # trailing _LIN_STOP
        resize!(pass, w + 1)
    end
    return pass
end

function _collect_lin_dot2!(
        col::Int, sgn::Int, K::Int, pass::Vector{LinTaylorInstr},
        col_to_idx::Vector{Int}, deg::Vector{Int},
        can_absorb::BitVector, n_specs::Int,
        pp_lo::Vector{Int32}, np_lo::Vector{Int32}, pt_lo::Vector{Int32}, nt_lo::Vector{Int32},
        pp_hi::Vector{Int32}, np_hi::Vector{Int32}, pt_hi::Vector{Int32}, nt_hi::Vector{Int32},
        absorbed::Vector{Int}, is_root::Bool,
    )
    u = col_to_idx[col]
    K_lo = K - 1
    if !is_root
        if u == 0 || !can_absorb[col] || pass[u].code > n_specs
            if deg[col] >= K_lo
                push!(sgn > 0 ? pt_lo : nt_lo, Int32((K_lo + 1) + 4 * (col - 1)))
            end
            if deg[col] >= K
                push!(sgn > 0 ? pt_hi : nt_hi, Int32((K + 1) + 4 * (col - 1)))
            end
            return
        end
        op = pass[u].op
        if !(_is_dot_root_op(op) || op === OP_NEG || op === OP_MUL || op === OP_IDENTITY)
            if deg[col] >= K_lo
                push!(sgn > 0 ? pt_lo : nt_lo, Int32((K_lo + 1) + 4 * (col - 1)))
            end
            if deg[col] >= K
                push!(sgn > 0 ? pt_hi : nt_hi, Int32((K + 1) + 4 * (col - 1)))
            end
            return
        end
        push!(absorbed, u)
    end
    ins = pass[u]
    op = ins.op
    a1, a2, a3, a4 = Int(ins.input[1]), Int(ins.input[2]), Int(ins.input[3]), Int(ins.input[4])
    if op === OP_IDENTITY
        _collect_lin_dot2!(
            a1, sgn, K, pass, col_to_idx, deg, can_absorb, n_specs,
            pp_lo, np_lo, pt_lo, nt_lo, pp_hi, np_hi, pt_hi, nt_hi, absorbed, false
        )
    elseif op === OP_NEG
        _collect_lin_dot2!(
            a1, -sgn, K, pass, col_to_idx, deg, can_absorb, n_specs,
            pp_lo, np_lo, pt_lo, nt_lo, pp_hi, np_hi, pt_hi, nt_hi, absorbed, false
        )
    elseif op === OP_ADD
        _collect_lin_dot2!(
            a1, sgn, K, pass, col_to_idx, deg, can_absorb, n_specs,
            pp_lo, np_lo, pt_lo, nt_lo, pp_hi, np_hi, pt_hi, nt_hi, absorbed, false
        )
        _collect_lin_dot2!(
            a2, sgn, K, pass, col_to_idx, deg, can_absorb, n_specs,
            pp_lo, np_lo, pt_lo, nt_lo, pp_hi, np_hi, pt_hi, nt_hi, absorbed, false
        )
    elseif op === OP_ADD3
        _collect_lin_dot2!(
            a1, sgn, K, pass, col_to_idx, deg, can_absorb, n_specs,
            pp_lo, np_lo, pt_lo, nt_lo, pp_hi, np_hi, pt_hi, nt_hi, absorbed, false
        )
        _collect_lin_dot2!(
            a2, sgn, K, pass, col_to_idx, deg, can_absorb, n_specs,
            pp_lo, np_lo, pt_lo, nt_lo, pp_hi, np_hi, pt_hi, nt_hi, absorbed, false
        )
        _collect_lin_dot2!(
            a3, sgn, K, pass, col_to_idx, deg, can_absorb, n_specs,
            pp_lo, np_lo, pt_lo, nt_lo, pp_hi, np_hi, pt_hi, nt_hi, absorbed, false
        )
    elseif op === OP_ADD4
        _collect_lin_dot2!(
            a1, sgn, K, pass, col_to_idx, deg, can_absorb, n_specs,
            pp_lo, np_lo, pt_lo, nt_lo, pp_hi, np_hi, pt_hi, nt_hi, absorbed, false
        )
        _collect_lin_dot2!(
            a2, sgn, K, pass, col_to_idx, deg, can_absorb, n_specs,
            pp_lo, np_lo, pt_lo, nt_lo, pp_hi, np_hi, pt_hi, nt_hi, absorbed, false
        )
        _collect_lin_dot2!(
            a3, sgn, K, pass, col_to_idx, deg, can_absorb, n_specs,
            pp_lo, np_lo, pt_lo, nt_lo, pp_hi, np_hi, pt_hi, nt_hi, absorbed, false
        )
        _collect_lin_dot2!(
            a4, sgn, K, pass, col_to_idx, deg, can_absorb, n_specs,
            pp_lo, np_lo, pt_lo, nt_lo, pp_hi, np_hi, pt_hi, nt_hi, absorbed, false
        )
    elseif op === OP_SUB
        _collect_lin_dot2!(
            a1, sgn, K, pass, col_to_idx, deg, can_absorb, n_specs,
            pp_lo, np_lo, pt_lo, nt_lo, pp_hi, np_hi, pt_hi, nt_hi, absorbed, false
        )
        _collect_lin_dot2!(
            a2, -sgn, K, pass, col_to_idx, deg, can_absorb, n_specs,
            pp_lo, np_lo, pt_lo, nt_lo, pp_hi, np_hi, pt_hi, nt_hi, absorbed, false
        )
    else
        function emit_pair!(x::Int, y::Int, ps::Int)
            dx, dy = deg[x], deg[y]
            dlo = ps > 0 ? pp_lo : np_lo
            for i in 0:K_lo
                j = K_lo - i
                if i <= dx && j <= dy
                    push!(dlo, Int32((i + 1) + 4 * (x - 1)), Int32((j + 1) + 4 * (y - 1)))
                end
            end
            dhi = ps > 0 ? pp_hi : np_hi
            for i in 0:K
                j = K - i
                if i <= dx && j <= dy
                    push!(dhi, Int32((i + 1) + 4 * (x - 1)), Int32((j + 1) + 4 * (y - 1)))
                end
            end
            return
        end
        if op === OP_MUL
            emit_pair!(a1, a2, sgn)
        elseif op === OP_MULADD
            emit_pair!(a1, a2, sgn)
            _collect_lin_dot2!(
                a3, sgn, K, pass, col_to_idx, deg, can_absorb, n_specs,
                pp_lo, np_lo, pt_lo, nt_lo, pp_hi, np_hi, pt_hi, nt_hi, absorbed, false
            )
        elseif op === OP_MULSUB
            emit_pair!(a1, a2, sgn)
            _collect_lin_dot2!(
                a3, -sgn, K, pass, col_to_idx, deg, can_absorb, n_specs,
                pp_lo, np_lo, pt_lo, nt_lo, pp_hi, np_hi, pt_hi, nt_hi, absorbed, false
            )
        elseif op === OP_SUBMUL
            emit_pair!(a1, a2, -sgn)
            _collect_lin_dot2!(
                a3, sgn, K, pass, col_to_idx, deg, can_absorb, n_specs,
                pp_lo, np_lo, pt_lo, nt_lo, pp_hi, np_hi, pt_hi, nt_hi, absorbed, false
            )
        elseif op === OP_MULMULADD
            emit_pair!(a1, a2, sgn)
            emit_pair!(a3, a4, sgn)
        else # OP_MULMULSUB
            emit_pair!(a1, a2, sgn)
            emit_pair!(a3, a4, -sgn)
        end
    end
    return nothing
end

function _flatten_nl_dot2_pass!(
        pass::Vector{LinTaylorInstr}, deg::Vector{Int}, K::Int,
        needs_lower::BitVector, ssa_add_u1::BitVector, dep_x::BitVector, ncols::Int,
        dot_specs::Vector{NTuple{8, Int32}}, dot_args::Vector{Int32},
    )
    m = length(pass) - 1 # exclude trailing _LIN_STOP
    m <= 2 && return pass
    n_specs = length(_LIN_PASS_SPECS[K])
    col_to_idx = zeros(Int, ncols)
    @inbounds for u in 1:m
        col_to_idx[Int(pass[u].output)] = u
    end
    # At K < 3, only absorb dep_x nodes so the same node is guaranteed present and absorbed
    # by the same root in every subsequent pass (never leaving stale rows for K+1).
    can_absorb = BitVector(undef, ncols)
    @inbounds for col in 1:ncols
        can_absorb[col] = needs_lower[col] && ssa_add_u1[col] && (K == 3 || dep_x[col])
    end
    skip = falses(m)
    pp_lo = Int32[]; np_lo = Int32[]; pt_lo = Int32[]; nt_lo = Int32[]
    pp_hi = Int32[]; np_hi = Int32[]; pt_hi = Int32[]; nt_hi = Int32[]
    absorbed = Int[]
    @inbounds for u in m:-1:1
        skip[u] && continue
        ins = pass[u]
        o = Int(ins.output)
        (!needs_lower[o] || ins.code > n_specs || !_is_dot_root_op(ins.op)) && continue
        empty!(pp_lo); empty!(np_lo); empty!(pt_lo); empty!(nt_lo)
        empty!(pp_hi); empty!(np_hi); empty!(pt_hi); empty!(nt_hi)
        empty!(absorbed)
        _collect_lin_dot2!(
            o, 1, K, pass, col_to_idx, deg, can_absorb, n_specs,
            pp_lo, np_lo, pt_lo, nt_lo, pp_hi, np_hi, pt_hi, nt_hi, absorbed, true
        )
        if length(absorbed) >= 2
            for c in absorbed
                skip[c] = true
            end
            pp1 = Int32(length(dot_args) + 1); append!(dot_args, pp_lo); pp2 = Int32(length(dot_args))
            np1 = Int32(length(dot_args) + 1); append!(dot_args, np_lo); np2 = Int32(length(dot_args))
            pt1 = Int32(length(dot_args) + 1); append!(dot_args, pt_lo); pt2 = Int32(length(dot_args))
            nt1 = Int32(length(dot_args) + 1); append!(dot_args, nt_lo); nt2 = Int32(length(dot_args))
            push!(dot_specs, (pp1, pp2, np1, np2, pt1, pt2, nt1, nt2))
            s_lo = Int32(length(dot_specs))
            pp1 = Int32(length(dot_args) + 1); append!(dot_args, pp_hi); pp2 = Int32(length(dot_args))
            np1 = Int32(length(dot_args) + 1); append!(dot_args, np_hi); np2 = Int32(length(dot_args))
            pt1 = Int32(length(dot_args) + 1); append!(dot_args, pt_hi); pt2 = Int32(length(dot_args))
            nt1 = Int32(length(dot_args) + 1); append!(dot_args, nt_hi); nt2 = Int32(length(dot_args))
            push!(dot_specs, (pp1, pp2, np1, np2, pt1, pt2, nt1, nt2))
            s_hi = Int32(length(dot_specs))
            pass[u] = LinTaylorInstr((s_lo, s_hi, Int32(0), Int32(0)), OP_ADD, _LIN_DOT2, ins.output)
        end
    end
    if any(skip)
        w = 0
        @inbounds for u in 1:m
            skip[u] && continue
            w += 1
            pass[w] = pass[u]
        end
        pass[w + 1] = pass[m + 1]
        resize!(pass, w + 1)
    end
    return pass
end

# The linear batch predictor reads only coefficient K of each output.
# A sum uses lower rows only if its result feeds a product. Trace the
# required rows back through the SSA graph and keep all product factors.
# High-only sum-of-products trees are flattened into `_LIN_DOT`, and single-use
# additive-only lower-row sum-of-products trees into two-row `_LIN_DOT2`.
# This tape is private to the predictor. Other callers can request full series.
const _K1S_INV = UInt8(length(HOT_OPS) + 1)
@inline function _k1s_hot_code(op::OpType)::UInt8
    op === OP_INV && return _K1S_INV
    @inbounds for i in 1:length(HOT_OPS)
        HOT_OPS[i] === op && return UInt8(i)
    end
    throw(KeyError(op))
end

function _collect_k1s_dot!(
        col::Int, sgn::Int, k1s::Vector{Instruction}, col_to_idx::Vector{Int},
        can_absorb::BitVector, pp::Vector{Int32}, np::Vector{Int32},
        pt::Vector{Int32}, nt::Vector{Int32}, absorbed::Vector{Int}, is_root::Bool,
    )
    u = col_to_idx[col]
    if !is_root
        if u == 0 || !can_absorb[u]
            push!(sgn > 0 ? pt : nt, Int32(1 + 4 * (col - 1)))
            return
        end
        push!(absorbed, u)
    end
    ins = k1s[u]
    op = ins.op
    a1, a2, a3, a4 = Int(ins.input[1]), Int(ins.input[2]), Int(ins.input[3]), Int(ins.input[4])
    @inline ref1(c) = Int32(1 + 4 * (c - 1))
    if op === OP_IDENTITY
        _collect_k1s_dot!(a1, sgn, k1s, col_to_idx, can_absorb, pp, np, pt, nt, absorbed, false)
    elseif op === OP_NEG
        _collect_k1s_dot!(a1, -sgn, k1s, col_to_idx, can_absorb, pp, np, pt, nt, absorbed, false)
    elseif op === OP_ADD
        _collect_k1s_dot!(a1, sgn, k1s, col_to_idx, can_absorb, pp, np, pt, nt, absorbed, false)
        _collect_k1s_dot!(a2, sgn, k1s, col_to_idx, can_absorb, pp, np, pt, nt, absorbed, false)
    elseif op === OP_ADD3
        _collect_k1s_dot!(a1, sgn, k1s, col_to_idx, can_absorb, pp, np, pt, nt, absorbed, false)
        _collect_k1s_dot!(a2, sgn, k1s, col_to_idx, can_absorb, pp, np, pt, nt, absorbed, false)
        _collect_k1s_dot!(a3, sgn, k1s, col_to_idx, can_absorb, pp, np, pt, nt, absorbed, false)
    elseif op === OP_ADD4
        _collect_k1s_dot!(a1, sgn, k1s, col_to_idx, can_absorb, pp, np, pt, nt, absorbed, false)
        _collect_k1s_dot!(a2, sgn, k1s, col_to_idx, can_absorb, pp, np, pt, nt, absorbed, false)
        _collect_k1s_dot!(a3, sgn, k1s, col_to_idx, can_absorb, pp, np, pt, nt, absorbed, false)
        _collect_k1s_dot!(a4, sgn, k1s, col_to_idx, can_absorb, pp, np, pt, nt, absorbed, false)
    elseif op === OP_SUB
        _collect_k1s_dot!(a1, sgn, k1s, col_to_idx, can_absorb, pp, np, pt, nt, absorbed, false)
        _collect_k1s_dot!(a2, -sgn, k1s, col_to_idx, can_absorb, pp, np, pt, nt, absorbed, false)
    elseif op === OP_MUL
        push!(sgn > 0 ? pp : np, ref1(a1), ref1(a2))
    elseif op === OP_MULADD
        push!(sgn > 0 ? pp : np, ref1(a1), ref1(a2))
        _collect_k1s_dot!(a3, sgn, k1s, col_to_idx, can_absorb, pp, np, pt, nt, absorbed, false)
    elseif op === OP_MULSUB
        push!(sgn > 0 ? pp : np, ref1(a1), ref1(a2))
        _collect_k1s_dot!(a3, -sgn, k1s, col_to_idx, can_absorb, pp, np, pt, nt, absorbed, false)
    elseif op === OP_SUBMUL
        push!(sgn > 0 ? np : pp, ref1(a1), ref1(a2))
        _collect_k1s_dot!(a3, sgn, k1s, col_to_idx, can_absorb, pp, np, pt, nt, absorbed, false)
    elseif op === OP_MULMULADD
        dst = sgn > 0 ? pp : np
        push!(dst, ref1(a1), ref1(a2), ref1(a3), ref1(a4))
    else # OP_MULMULSUB
        push!(sgn > 0 ? pp : np, ref1(a1), ref1(a2))
        push!(sgn > 0 ? np : pp, ref1(a3), ref1(a4))
    end
    return nothing
end

function _build_k1s_fast(
        tt,
        raw_specs::Vector{NTuple{8, Int32}},
        raw_args::Vector{Int32},
    )
    ncols = tt.ncols
    k1s = tt.lin_k1_scalar
    m = length(k1s) - 1 # exclude trailing OP_STOP
    stop_ins = LinTaylorInstr((Int32(0), Int32(0), Int32(0), Int32(0)), OP_STOP, _LIN_STOP, Int32(0))
    if m <= 0
        return (LinTaylorInstr[stop_ins], Tuple{Int32, UInt8}[], Int32[])
    end
    cr = tt.sequence.constants_range
    cr_lo = isempty(cr) ? 1 : first(cr)
    cr_hi = isempty(cr) ? 0 : last(cr)

    # Identify columns externally referenced by outputs, k1m, k2, k3 (including dot specs),
    # and columns whose row 2 (`tape[2, col]`) must be zeroed at K=1.
    ext_ref = falses(ncols)
    needs_z2 = falses(ncols)
    @inbounds for o in tt.outputs
        if o > 0
            ext_ref[o] = true
            needs_z2[o] = true
        end
    end
    n1 = length(_LIN_PASS_SPECS[1])
    @inbounds for (pi, pass) in enumerate((tt.lin_k1_mixed, tt.lin_k2, tt.lin_k3))
        for ins in pass
            ins.code == _LIN_STOP && break
            if ins.code == _LIN_DOT || ins.code == _LIN_DOT2
                nspec = ins.code == _LIN_DOT2 ? 2 : 1
                for si in 1:nspec
                    sp = raw_specs[Int(ins.input[si])]
                    for (a, b) in (
                            (Int(sp[1]), Int(sp[2])), (Int(sp[3]), Int(sp[4])),
                            (Int(sp[5]), Int(sp[6])), (Int(sp[7]), Int(sp[8])),
                        )
                        for j in a:b
                            idx = Int(raw_args[j])
                            col = ((idx - 1) >> 2) + 1
                            if 1 <= col <= ncols
                                ext_ref[col] = true
                                if pi == 1 && (((idx - 1) & 3) + 1) == 2
                                    needs_z2[col] = true
                                end
                            end
                        end
                    end
                end
            else
                op = ins.op
                na = arity(op)
                c = Int(ins.code)
                for k in 1:na
                    should_use_index_not_reference(op, k) && continue
                    col = Int(ins.input[k])
                    (1 <= col <= ncols) || continue
                    ext_ref[col] = true
                    if pi == 1
                        if c == 0 || c == _LIN_FALLBACK
                            needs_z2[col] = true
                        elseif c < _LIN_INV_D2
                            bnds = _LIN_PASS_SPECS[1][c][2]
                            bnds[k] >= Int8(1) && (needs_z2[col] = true)
                        end
                    end
                end
            end
        end
    end

    col_to_idx = zeros(Int, ncols)
    @inbounds for u in 1:m
        col_to_idx[Int(k1s[u].output)] = u
    end
    uses = zeros(Int, m)
    add_only = trues(m)
    @inbounds for u in 1:m
        ins = k1s[u]
        op = ins.op
        for k in 1:arity(op)
            should_use_index_not_reference(op, k) && continue
            col = Int(ins.input[k])
            v = (1 <= col <= ncols) ? col_to_idx[col] : 0
            if v != 0
                uses[v] += 1
                is_add = op in (OP_IDENTITY, OP_NEG, OP_ADD, OP_SUB, OP_ADD3, OP_ADD4) ||
                    (k == 3 && op in (OP_MULADD, OP_SUBMUL, OP_MULSUB))
                is_add || (add_only[v] = false)
            end
        end
    end
    can_absorb = falses(m)
    @inbounds for u in 1:m
        ins = k1s[u]
        op = ins.op
        o = Int(ins.output)
        if !ext_ref[o] && uses[u] == 1 && add_only[u] &&
                (_is_dot_root_op(op) || op === OP_NEG || op === OP_MUL || op === OP_IDENTITY)
            can_absorb[u] = true
        end
    end

    fast = Vector{LinTaylorInstr}(undef, m + 1)
    @inbounds for u in 1:m
        ins = k1s[u]
        fast[u] = LinTaylorInstr(ins.input, ins.op, _k1s_hot_code(ins.op), ins.output)
    end
    fast[m + 1] = stop_ins

    skip = falses(m)
    pp = Int32[]; np = Int32[]; pt = Int32[]; nt = Int32[]
    absorbed = Int[]
    @inbounds for u in m:-1:1
        skip[u] && continue
        ins = k1s[u]
        op = ins.op
        _is_dot_root_op(op) || continue
        empty!(pp); empty!(np); empty!(pt); empty!(nt); empty!(absorbed)
        _collect_k1s_dot!(Int(ins.output), 1, k1s, col_to_idx, can_absorb, pp, np, pt, nt, absorbed, true)
        has_const_mul = false
        if isempty(absorbed) && (
                op === OP_MULMULADD || op === OP_MULMULSUB ||
                    op === OP_MULADD || op === OP_MULSUB || op === OP_SUBMUL
            )
            for j in pp
                col = ((Int(j) - 1) >> 2) + 1
                cr_lo <= col <= cr_hi && (has_const_mul = true; break)
            end
            if !has_const_mul
                for j in np
                    col = ((Int(j) - 1) >> 2) + 1
                    cr_lo <= col <= cr_hi && (has_const_mul = true; break)
                end
            end
        end
        if length(absorbed) >= 1 || has_const_mul
            for c in absorbed
                skip[c] = true
            end
            pp1 = Int32(length(raw_args) + 1); append!(raw_args, pp); pp2 = Int32(length(raw_args))
            np1 = Int32(length(raw_args) + 1); append!(raw_args, np); np2 = Int32(length(raw_args))
            pt1 = Int32(length(raw_args) + 1); append!(raw_args, pt); pt2 = Int32(length(raw_args))
            nt1 = Int32(length(raw_args) + 1); append!(raw_args, nt); nt2 = Int32(length(raw_args))
            push!(raw_specs, (pp1, pp2, np1, np2, pt1, pt2, nt1, nt2))
            sidx = Int32(length(raw_specs))
            fast[u] = LinTaylorInstr((sidx, Int32(0), Int32(0), Int32(0)), OP_ADD, _LIN_DOT, ins.output)
        end
    end
    if any(skip)
        w = 0
        @inbounds for u in 1:m
            skip[u] && continue
            w += 1
            fast[w] = fast[u]
        end
        fast[w + 1] = stop_ins
        resize!(fast, w + 1)
    end
    _schedule_lin_pass!(fast, ncols, raw_specs, raw_args)
    runs = _build_lin_runs(fast)
    zero_cols = Int32[]
    @inbounds for u in 1:(length(fast) - 1)
        o = Int(fast[u].output)
        needs_z2[o] && push!(zero_cols, Int32(o))
    end
    return (fast, runs, zero_cols)
end

# The completed schedule is read-only and independent of the SIMD width.
# Keep only the columns needed to initialize constants, not the full remap.
struct _PredictorPlan
    instructions::Vector{Instruction}
    outputs::Vector{Int}
    ncols::Int
    constant_cols::Vector{Int32}
    k1s_fast::Vector{LinTaylorInstr}
    k1s_runs::Vector{Tuple{Int32, UInt8}}
    k1_zero_cols::Vector{Int32}
    k1_mixed::Vector{LinTaylorInstr}
    k2::Vector{LinTaylorInstr}
    k3::Vector{LinTaylorInstr}
    runs::NTuple{3, Vector{Tuple{Int32, UInt8}}}
    dot_specs::Vector{_LinDotSpec}
    dot_args::Vector{Int32}
    live_params::Vector{Tuple{Int32, Int32}}
end

function _compact_predictor_plan(
        tt,
        raw_specs::Vector{NTuple{8, Int32}},
        raw_args::Vector{Int32},
        k1s_fast::Vector{LinTaylorInstr},
        k1s_runs::Vector{Tuple{Int32, UInt8}},
        k1_zero_cols::Vector{Int32},
    )
    seq = tt.sequence
    ncols = tt.ncols
    vr = seq.variables_range
    pr = seq.parameters_range
    cr = seq.constants_range
    nv = length(vr)
    nc = length(cr)
    pr_lo = isempty(pr) ? 1 : first(pr)
    pr_hi = isempty(pr) ? 0 : last(pr)
    cr_lo = isempty(cr) ? 1 : first(cr)
    cr_hi = isempty(cr) ? 0 : last(cr)

    # Classify raw 4-row linear tape index `idx`:
    #   kind 1 = uniform scalar (constant row 1 or parameter slope row 2) -> index in `pred_scalars`
    #   kind 2 = parameter value `p0` (parameter row 1) -> index in `p0`
    #   kind 0 = compact 4-row tape entry -> `(row, col)`
    @inline function classify(idx::Int)
        row = ((idx - 1) & 3) + 1
        col = ((idx - 1) >> 2) + 1
        if cr_lo <= col <= cr_hi && row == 1
            return (1, col - cr_lo + 1, row, col)
        elseif pr_lo <= col <= pr_hi
            if row == 1
                return (2, col - pr_lo + 1, row, col)
            elseif row == 2
                return (1, nc + (col - pr_lo + 1), row, col)
            end
        end
        return (0, 0, row, col)
    end

    keep = falses(ncols)
    for c in vr
        keep[c] = true
    end
    for o in tt.outputs
        o > 0 && (keep[o] = true)
    end
    for pass in (k1s_fast, tt.lin_k1_mixed, tt.lin_k2, tt.lin_k3)
        for ins in pass
            ins.code == _LIN_STOP && break
            keep[Int(ins.output)] = true
            (ins.code == _LIN_DOT || ins.code == _LIN_DOT2) && continue
            for k in 1:arity(ins.op)
                should_use_index_not_reference(ins.op, k) && continue
                c = Int(ins.input[k])
                (1 <= c <= ncols) && (keep[c] = true)
            end
        end
    end
    for sp in raw_specs
        for (a, b) in ((Int(sp[1]), Int(sp[2])), (Int(sp[3]), Int(sp[4])))
            j = a
            while j <= b
                ka, _, _, ca = classify(Int(raw_args[j]))
                kb, _, _, cb = classify(Int(raw_args[j + 1]))
                ka == 0 && (keep[ca] = true)
                kb == 0 && (keep[cb] = true)
                if ka != 0 && kb != 0
                    if ka == 1 && kb == 2
                        keep[cb] = true
                    else
                        keep[ca] = true
                    end
                end
                j += 2
            end
        end
        for (a, b) in ((Int(sp[5]), Int(sp[6])), (Int(sp[7]), Int(sp[8])))
            for j in a:b
                ka, _, _, ca = classify(Int(raw_args[j]))
                ka == 0 && (keep[ca] = true)
            end
        end
    end

    remap = zeros(Int32, ncols)
    for (i, c) in enumerate(vr)
        remap[c] = Int32(i)
    end
    new_ncols = nv
    for c in 1:ncols
        if keep[c] && remap[c] == 0
            new_ncols += 1
            remap[c] = Int32(new_ncols)
        end
    end

    pred_live_params = Tuple{Int32, Int32}[]
    for (i, p_col) in enumerate(pr)
        rc = remap[p_col]
        rc != 0 && push!(pred_live_params, (Int32(i), rc))
    end

    new_outputs = [o > 0 ? Int(remap[o]) : 0 for o in tt.outputs]
    new_k1_zero_cols = Int32[remap[Int(c)] for c in k1_zero_cols if remap[Int(c)] != 0]
    for pass in (k1s_fast, tt.lin_k1_mixed, tt.lin_k2, tt.lin_k3)
        for idx in 1:(length(pass) - 1)
            ins = pass[idx]
            out = remap[Int(ins.output)]
            if ins.code == _LIN_DOT || ins.code == _LIN_DOT2
                pass[idx] = LinTaylorInstr(ins.input, ins.op, ins.code, out)
            else
                op = ins.op
                na = arity(op)
                inp = ntuple(Val(4)) do k
                    a = ins.input[k]
                    (k <= na && !should_use_index_not_reference(op, k) && 1 <= a <= ncols) ? remap[Int(a)] : a
                end
                pass[idx] = LinTaylorInstr(inp, op, ins.code, out)
            end
        end
    end

    dot_specs = Vector{_LinDotSpec}(undef, length(raw_specs))
    dot_args = Int32[]
    sizehint!(dot_args, length(raw_args))
    pp_vv = Int32[]; pp_pv = Int32[]; pp_sv = Int32[]
    np_vv = Int32[]; np_pv = Int32[]; np_sv = Int32[]
    pt_v = Int32[]; pt_p = Int32[]; pt_s = Int32[]
    nt_v = Int32[]; nt_p = Int32[]; nt_s = Int32[]
    @inline remap_idx(row::Int, col::Int) = Int32(row + 4 * (Int(remap[col]) - 1))
    @inbounds for (si, sp) in enumerate(raw_specs)
        empty!(pp_vv); empty!(pp_pv); empty!(pp_sv)
        empty!(np_vv); empty!(np_pv); empty!(np_sv)
        empty!(pt_v); empty!(pt_p); empty!(pt_s)
        empty!(nt_v); empty!(nt_p); empty!(nt_s)
        for (a, b, dvv, dpv, dsv) in (
                (Int(sp[1]), Int(sp[2]), pp_vv, pp_pv, pp_sv),
                (Int(sp[3]), Int(sp[4]), np_vv, np_pv, np_sv),
            )
            j = a
            while j <= b
                ka, ia, ra, ca = classify(Int(raw_args[j]))
                kb, ib, rb, cb = classify(Int(raw_args[j + 1]))
                if ka == 0 && kb == 0
                    push!(dvv, remap_idx(ra, ca), remap_idx(rb, cb))
                elseif ka == 1 && kb == 0
                    push!(dsv, Int32(ia), remap_idx(rb, cb))
                elseif kb == 1 && ka == 0
                    push!(dsv, Int32(ib), remap_idx(ra, ca))
                elseif ka == 2 && kb == 0
                    push!(dpv, Int32(ia), remap_idx(rb, cb))
                elseif kb == 2 && ka == 0
                    push!(dpv, Int32(ib), remap_idx(ra, ca))
                elseif ka == 1 && kb == 2
                    push!(dsv, Int32(ia), remap_idx(rb, cb))
                elseif kb == 1 && ka == 2
                    push!(dsv, Int32(ib), remap_idx(ra, ca))
                elseif ka == 1 && kb == 1
                    push!(dsv, Int32(ib), remap_idx(ra, ca))
                else # ka == 2 && kb == 2
                    push!(dpv, Int32(ib), remap_idx(ra, ca))
                end
                j += 2
            end
        end
        for (a, b, dv, dp, ds) in (
                (Int(sp[5]), Int(sp[6]), pt_v, pt_p, pt_s),
                (Int(sp[7]), Int(sp[8]), nt_v, nt_p, nt_s),
            )
            for j in a:b
                ka, ia, ra, ca = classify(Int(raw_args[j]))
                if ka == 0
                    push!(dv, remap_idx(ra, ca))
                elseif ka == 2
                    push!(dp, Int32(ia))
                else
                    push!(ds, Int32(ia))
                end
            end
        end
        i0 = Int32(length(dot_args) + 1); append!(dot_args, pp_vv)
        i1 = Int32(length(dot_args) + 1); append!(dot_args, pp_pv)
        i2 = Int32(length(dot_args) + 1); append!(dot_args, pp_sv)
        i3 = Int32(length(dot_args) + 1); append!(dot_args, np_vv)
        i4 = Int32(length(dot_args) + 1); append!(dot_args, np_pv)
        i5 = Int32(length(dot_args) + 1); append!(dot_args, np_sv)
        i6 = Int32(length(dot_args) + 1); append!(dot_args, pt_v)
        i7 = Int32(length(dot_args) + 1); append!(dot_args, pt_p)
        i8 = Int32(length(dot_args) + 1); append!(dot_args, pt_s)
        i9 = Int32(length(dot_args) + 1); append!(dot_args, nt_v)
        i10 = Int32(length(dot_args) + 1); append!(dot_args, nt_p)
        i11 = Int32(length(dot_args) + 1); append!(dot_args, nt_s)
        i12 = Int32(length(dot_args) + 1)
        dot_specs[si] = _LinDotSpec(i0, i1, i2, i3, i4, i5, i6, i7, i8, i9, i10, i11, i12)
    end

    _optimize_predictor_dot2!(
        tt.lin_k1_mixed, tt.lin_k2, tt.lin_k3, tt.lin_runs,
        dot_specs, dot_args, nc
    )

    return _PredictorPlan(
        tt.instructions, new_outputs, new_ncols, remap[cr],
        k1s_fast, k1s_runs, new_k1_zero_cols, tt.lin_k1_mixed, tt.lin_k2, tt.lin_k3,
        tt.lin_runs, dot_specs, dot_args, pred_live_params
    )
end

function _spec_all_rows_lt(sp::_LinDotSpec, dot_args::Vector{Int32}, K::Int)::Bool
    @inbounds begin
        for j in Int(sp.i0):(Int(sp.i1) - 1)
            (((Int(dot_args[j]) - 1) & 3) + 1) < K || return false
        end
        j = Int(sp.i1)
        while j < Int(sp.i2)
            (((Int(dot_args[j + 1]) - 1) & 3) + 1) < K || return false
            j += 2
        end
        j = Int(sp.i2)
        while j < Int(sp.i3)
            (((Int(dot_args[j + 1]) - 1) & 3) + 1) < K || return false
            j += 2
        end
        for j in Int(sp.i3):(Int(sp.i4) - 1)
            (((Int(dot_args[j]) - 1) & 3) + 1) < K || return false
        end
        j = Int(sp.i4)
        while j < Int(sp.i5)
            (((Int(dot_args[j + 1]) - 1) & 3) + 1) < K || return false
            j += 2
        end
        j = Int(sp.i5)
        while j < Int(sp.i6)
            (((Int(dot_args[j + 1]) - 1) & 3) + 1) < K || return false
            j += 2
        end
        for j in Int(sp.i6):(Int(sp.i7) - 1)
            (((Int(dot_args[j]) - 1) & 3) + 1) < K || return false
        end
        for j in Int(sp.i9):(Int(sp.i10) - 1)
            (((Int(dot_args[j]) - 1) & 3) + 1) < K || return false
        end
    end
    return true
end

function _subtract_lin_dot_spec!(
        dot_specs::Vector{_LinDotSpec},
        dot_args::Vector{Int32},
        s_lo::Int,
        s_prev::Int,
    )::Int
    sp_lo = dot_specs[s_lo]
    sp_pr = dot_specs[s_prev]
    pr_lo_bounds = (
        sp_pr.i0, sp_pr.i1, sp_pr.i2, sp_pr.i3, sp_pr.i4, sp_pr.i5,
        sp_pr.i6, sp_pr.i7, sp_pr.i8, sp_pr.i9, sp_pr.i10, sp_pr.i11, sp_pr.i12,
    )
    lo_bounds = (
        sp_lo.i0, sp_lo.i1, sp_lo.i2, sp_lo.i3, sp_lo.i4, sp_lo.i5,
        sp_lo.i6, sp_lo.i7, sp_lo.i8, sp_lo.i9, sp_lo.i10, sp_lo.i11, sp_lo.i12,
    )
    # Require sp_prev to be non-empty.
    pr_lo_bounds[13] == pr_lo_bounds[1] && return 0
    # Quick length check across all 12 buckets.
    @inbounds for b in 1:12
        (pr_lo_bounds[b + 1] - pr_lo_bounds[b]) <= (lo_bounds[b + 1] - lo_bounds[b]) || return 0
    end
    rem_buckets = [Int32[] for _ in 1:12]
    @inbounds for b in 1:6
        pa, pb = Int(pr_lo_bounds[b]), Int(pr_lo_bounds[b + 1]) - 1
        la, lb = Int(lo_bounds[b]), Int(lo_bounds[b + 1]) - 1
        if pa > pb
            for j in la:lb
                push!(rem_buckets[b], dot_args[j])
            end
            continue
        end
        counts = Dict{Tuple{Int32, Int32}, Int}()
        j = pa
        while j <= pb
            key = (dot_args[j], dot_args[j + 1])
            counts[key] = get(counts, key, 0) + 1
            j += 2
        end
        matched = 0
        need = (pb - pa + 1) >> 1
        j = la
        while j <= lb
            key = (dot_args[j], dot_args[j + 1])
            c = get(counts, key, 0)
            if c > 0
                counts[key] = c - 1
                matched += 1
            else
                push!(rem_buckets[b], key[1], key[2])
            end
            j += 2
        end
        matched == need || return 0
    end
    @inbounds for b in 7:12
        pa, pb = Int(pr_lo_bounds[b]), Int(pr_lo_bounds[b + 1]) - 1
        la, lb = Int(lo_bounds[b]), Int(lo_bounds[b + 1]) - 1
        if pa > pb
            for j in la:lb
                push!(rem_buckets[b], dot_args[j])
            end
            continue
        end
        counts = Dict{Int32, Int}()
        for j in pa:pb
            key = dot_args[j]
            counts[key] = get(counts, key, 0) + 1
        end
        matched = 0
        need = pb - pa + 1
        for j in la:lb
            key = dot_args[j]
            c = get(counts, key, 0)
            if c > 0
                counts[key] = c - 1
                matched += 1
            else
                push!(rem_buckets[b], key)
            end
        end
        matched == need || return 0
    end
    idx = ntuple(Val(13)) do b
        if b == 1
            Int32(length(dot_args) + 1)
        else
            append!(dot_args, rem_buckets[b - 1])
            Int32(length(dot_args) + 1)
        end
    end
    push!(dot_specs, _LinDotSpec(idx...))
    return length(dot_specs)
end

function _match_lin_dot_ppair!(
        dot_specs::Vector{_LinDotSpec},
        dot_args::Vector{Int32},
        s_lo::Int,
        s_hi::Int,
        nc::Int,
    )::Union{Nothing, NTuple{4, Int32}}
    sp_lo = dot_specs[s_lo]
    sp_hi = dot_specs[s_hi]
    # sp_lo may only have pp_pv (i1..i2), np_pv (i4..i5), and at most one pt_p/nt_p matching
    # sp_hi's pp_sv (i2..i3), np_sv (i5..i6), and optional matching pt_s/nt_s.
    (
        sp_lo.i0 == sp_lo.i1 && sp_lo.i2 == sp_lo.i3 && sp_lo.i3 == sp_lo.i4 &&
            sp_lo.i5 == sp_lo.i7 && sp_lo.i8 == sp_lo.i10 && sp_lo.i11 == sp_lo.i12
    ) || return nothing
    (
        sp_hi.i0 == sp_hi.i2 && sp_hi.i3 == sp_hi.i5 && sp_hi.i6 == sp_hi.i8 &&
            sp_hi.i9 == sp_hi.i11
    ) || return nothing
    nc32 = Int32(nc)
    n_ptp = Int(sp_lo.i8 - sp_lo.i7)
    n_ntp = Int(sp_lo.i11 - sp_lo.i10)
    n_pts = Int(sp_hi.i9 - sp_hi.i8)
    n_nts = Int(sp_hi.i12 - sp_hi.i11)
    init_pi = Int32(0)
    if n_ptp == 0 && n_ntp == 0 && n_pts == 0 && n_nts == 0
        init_pi = Int32(0)
    elseif n_ptp == 1 && n_pts == 1 && n_ntp == 0 && n_nts == 0
        pi0 = dot_args[Int(sp_lo.i7)]
        dot_args[Int(sp_hi.i8)] == pi0 + nc32 || return nothing
        init_pi = pi0
    elseif n_ntp == 1 && n_nts == 1 && n_ptp == 0 && n_pts == 0
        pi0 = dot_args[Int(sp_lo.i10)]
        dot_args[Int(sp_hi.i11)] == pi0 + nc32 || return nothing
        init_pi = -pi0
    else
        return nothing
    end
    npos = Int(sp_lo.i2 - sp_lo.i1)
    nneg = Int(sp_lo.i5 - sp_lo.i4)
    (npos + nneg >= 2) || return nothing
    (Int(sp_hi.i3 - sp_hi.i2) == npos && Int(sp_hi.i6 - sp_hi.i5) == nneg) || return nothing
    @inbounds for off in 0:2:(npos - 1)
        (
            dot_args[Int(sp_lo.i1) + off] + nc32 == dot_args[Int(sp_hi.i2) + off] &&
                dot_args[Int(sp_lo.i1) + off + 1] == dot_args[Int(sp_hi.i2) + off + 1]
        ) || return nothing
    end
    @inbounds for off in 0:2:(nneg - 1)
        (
            dot_args[Int(sp_lo.i4) + off] + nc32 == dot_args[Int(sp_hi.i5) + off] &&
                dot_args[Int(sp_lo.i4) + off + 1] == dot_args[Int(sp_hi.i5) + off + 1]
        ) || return nothing
    end
    if nneg == 0
        return (sp_lo.i1, sp_lo.i2, sp_lo.i2, init_pi)
    elseif npos == 0
        return (sp_lo.i4, sp_lo.i4, sp_lo.i5, init_pi)
    end
    p_lo = Int32(length(dot_args) + 1)
    @inbounds for j in Int(sp_lo.i1):(Int(sp_lo.i2) - 1)
        push!(dot_args, dot_args[j])
    end
    p_mid = Int32(length(dot_args) + 1)
    @inbounds for j in Int(sp_lo.i4):(Int(sp_lo.i5) - 1)
        push!(dot_args, dot_args[j])
    end
    p_hi = Int32(length(dot_args) + 1)
    return (p_lo, p_mid, p_hi, init_pi)
end

# Optimize compacted `_LIN_DOT2` instructions across K=1,2,3:
# 1. Subtract terms already stored in `tape[row_lo, o]` by the preceding pass (`_LIN_DOT2_ACC`)
#    whenever every tape entry read by the preceding pass has row < K (invariant in pass K).
# 2. Fuse matching `(p0[pi] * v, scalars[nc+pi] * v)` pairs into one shared-load pass (`_LIN_DOT2_PPAIR[_ACC]`).
function _optimize_predictor_dot2!(
        k1m::Vector{LinTaylorInstr},
        k2::Vector{LinTaylorInstr},
        k3::Vector{LinTaylorInstr},
        lin_runs::NTuple{3, Vector{Tuple{Int32, UInt8}}},
        dot_specs::Vector{_LinDotSpec},
        dot_args::Vector{Int32},
        nc::Int,
    )
    prev_hi = Dict{Int32, Int}()
    next_hi = Dict{Int32, Int}()
    passes = (k1m, k2, k3)
    for (K, pass) in enumerate(passes)
        empty!(next_hi)
        changed = false
        @inbounds for idx in 1:(length(pass) - 1)
            ins = pass[idx]
            if ins.code == _LIN_DOT
                next_hi[ins.output] = Int(ins.input[1])
                continue
            end
            ins.code == _LIN_DOT2 || continue
            s_lo = Int(ins.input[1])
            s_hi = Int(ins.input[2])
            next_hi[ins.output] = s_hi
            acc_mode = false
            if K >= 2
                s_prev = get(prev_hi, ins.output, 0)
                if s_prev > 0 && _spec_all_rows_lt(dot_specs[s_prev], dot_args, K)
                    s_delta = _subtract_lin_dot_spec!(dot_specs, dot_args, s_lo, s_prev)
                    if s_delta > 0
                        s_lo = s_delta
                        acc_mode = true
                    end
                end
            end
            pp = _match_lin_dot_ppair!(dot_specs, dot_args, s_lo, s_hi, nc)
            if pp !== nothing
                code = acc_mode ? _LIN_DOT2_PPAIR_ACC : _LIN_DOT2_PPAIR
                pass[idx] = LinTaylorInstr(pp, OP_ADD, code, ins.output)
                changed = true
            elseif acc_mode
                pass[idx] = LinTaylorInstr((Int32(s_lo), Int32(s_hi), Int32(0), Int32(0)), OP_ADD, _LIN_DOT2_ACC, ins.output)
                changed = true
            end
        end
        if changed
            append!(empty!(lin_runs[K]), _build_lin_runs(pass))
        end
        prev_hi, next_hi = next_hi, prev_hi
    end
    return nothing
end

function _predictor_tape(seq::InstructionSequence, ::Type{T} = ComplexVec8) where {T <: _BatchScalar}
    (seq.is_poly_ops || seq.is_rat_ops) || return TaylorTape{T}(seq)
    return _predictor_tape(seq, T, _predictor_plan(seq))
end

function _predictor_tape(seq::InstructionSequence, ::Type{T}, plan::_PredictorPlan) where {T <: _BatchScalar}
    tape = zeros(T, 4, plan.ncols)
    scalars = zeros(ComplexF64, length(seq.constants_range) + length(seq.parameters_range))
    for (i, c) in enumerate(seq.constants)
        cv = ComplexF64(c)
        scalars[i] = cv
        rc = plan.constant_cols[i]
        rc != 0 && (tape[1, rc] = T(cv))
    end
    return TaylorTape{T}(
        seq, plan.instructions, plan.outputs, tape, Instruction[],
        plan.k1s_fast, plan.k1s_runs, plan.k1_zero_cols, plan.k1_mixed, plan.k2,
        plan.k3, plan.runs, plan.dot_specs, plan.dot_args, scalars, plan.live_params,
        Ref(false), Ref((UInt(0), 0))
    )
end

function _predictor_plan(seq::InstructionSequence; full_outputs::Bool = isempty(seq.parameters_range))
    tape, degs, dep_x, needs_lower = _taylor_plan(seq; predictor = true, full_outputs)
    ncols = tape.ncols
    is_output = falses(ncols)
    for o in tape.outputs
        o > 0 && (is_output[o] = true)
    end
    # Single-use, additive-slot-only nodes across the entire SSA graph (safe for `_LIN_DOT2`).
    ssa_uses = zeros(Int, ncols)
    ssa_add_only = trues(ncols)
    for o in tape.outputs
        o > 0 && (ssa_uses[o] += 1; ssa_add_only[o] = false)
    end
    @inbounds for ins in tape.instructions
        op = ins.op
        op === OP_STOP && break
        for k in 1:arity(op)
            should_use_index_not_reference(op, k) && continue
            c = Int(ins.input[k])
            (1 <= c <= ncols) || continue
            ssa_uses[c] += 1
            is_add_slot = op in (OP_IDENTITY, OP_NEG, OP_ADD, OP_SUB, OP_ADD3, OP_ADD4) ||
                (k == 3 && op in (OP_MULADD, OP_SUBMUL, OP_MULSUB))
            is_add_slot || (ssa_add_only[c] = false)
        end
    end
    ssa_add_u1 = BitVector(undef, ncols)
    @inbounds for col in 1:ncols
        ssa_add_u1[col] = ssa_uses[col] == 1 && ssa_add_only[col]
    end
    raw_specs = NTuple{8, Int32}[]
    raw_args = Int32[]
    for (K, pass) in enumerate((tape.lin_k1_mixed, tape.lin_k2, tape.lin_k3))
        _flatten_high_dot_pass!(
            pass, degs[K], K, needs_lower, is_output, ncols,
            raw_specs, raw_args
        )
        _flatten_nl_dot2_pass!(
            pass, degs[K], K, needs_lower, ssa_add_u1, dep_x, ncols,
            raw_specs, raw_args
        )
        _schedule_lin_pass!(pass, ncols, raw_specs, raw_args)
        append!(empty!(tape.lin_runs[K]), _build_lin_runs(pass))
    end
    # Prune dead `!needs_lower` instructions from `lin_k1_scalar`, but preserve any column
    # that is an output (so `tape[2, o]` is zeroed at K=1) or still referenced by a non-dot
    # instruction in `lin_k1_mixed` (whose matched spec may widen a deg-0 slot to deg-1 and
    # read `tape[2, col]`, which `lin_k2` overwrites on previous steps).
    keep_k1s = falses(ncols)
    @inbounds for col in 1:ncols
        keep_k1s[col] = needs_lower[col] || is_output[col]
    end
    @inbounds for ins in tape.lin_k1_mixed
        ins.code == _LIN_STOP && break
        (ins.code == _LIN_DOT || ins.code == _LIN_DOT2) && continue
        op = ins.op
        for k in 1:arity(op)
            should_use_index_not_reference(op, k) && continue
            c = Int(ins.input[k])
            (1 <= c <= ncols) && (keep_k1s[c] = true)
        end
    end
    k1s = tape.lin_k1_scalar
    @inbounds for i in (length(k1s) - 1):-1:1
        ins = k1s[i]
        keep_k1s[Int(ins.output)] || continue
        op = ins.op
        for k in 1:arity(op)
            should_use_index_not_reference(op, k) && continue
            c = Int(ins.input[k])
            (1 <= c <= ncols) && (keep_k1s[c] = true)
        end
    end
    w_s = 0
    @inbounds for i in 1:(length(k1s) - 1)
        ins = k1s[i]
        if keep_k1s[Int(ins.output)]
            w_s += 1
            k1s[w_s] = ins
        end
    end
    k1s[w_s + 1] = k1s[end] # trailing OP_STOP
    resize!(k1s, w_s + 1)
    k1s_fast, k1s_runs, k1_zero_cols = _build_k1s_fast(tape, raw_specs, raw_args)
    return _compact_predictor_plan(tape, raw_specs, raw_args, k1s_fast, k1s_runs, k1_zero_cols)
end

function ordered_ops()
    ops = OpType[HOT_OPS...]
    for op in instances(OpType)
        op === OP_STOP || op in HOT_OPS || push!(ops, op)
    end
    return ops
end

# Build an `op_call(op)` expression reading operands via `arg_fn(k)` (and raw `a2_sym` for OP_POW_INT).
function _op_call_expr(op::OpType, arg_fn, a2_sym::Symbol)
    f = op_call(op)
    return op === OP_POW_INT ? :($f($(arg_fn(1)), $a2_sym)) :
        :($f($([arg_fn(k) for k in 1:arity(op)]...)))
end

# Hot execution loops live in `ModelKit.Kernels`.
function _exec_stage! end
function execute_instructions! end
function execute_instructions_poly! end
function execute! end
function execute_preloaded_p! end
function _load_tape_inputs! end
function _extract_jacobian! end
function _sync_param_stage! end
function _val_egal end
function taylor_coefficient end
function _check_taylor_bounds end
function _execute_taylor_pair! end
function execute_taylor_tape_poly! end
function execute_linear_predictor_fast! end
function execute_taylor! end
