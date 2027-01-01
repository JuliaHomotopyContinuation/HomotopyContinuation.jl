const _BatchScalar = Union{ComplexVec2, ComplexVec4, ComplexVec8}
const _FastPolynomialScalar = Union{ComplexF64, _BatchScalar}
const _FusedDiskScalar = Union{CDisk, CDiskVec8}
const _FusedExecScalar = Union{_FastPolynomialScalar, _FusedDiskScalar}

@inline function _all_consts_exact_f64(seq::InstructionSequence)::Bool
    @inbounds for c in seq.constants
        iszero(CDisk(c).r) || return false
    end
    return true
end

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
    return _fuse_instructions(
        Int32[k for (_, k) in seq.assignments], ComplexF64[ComplexF64(c) for c in seq.constants], seq.constants_range,
        seq.tape_space_needed, refs, src, uses, slots, seq.is_rat_ops
    )
end

# A separate function, so that the closures below capture variables that are assigned once.
function _fuse_instructions(
        targets::Vector{Int32}, constants::Vector{ComplexF64}, cr::UnitRange{Int}, tape_space::Int,
        refs::Vector{Int32}, src::Vector{Instruction},
        uses::Vector{Int}, slots::Vector{Int32}, force::Bool
    )
    n = length(src)
    for slot in targets
        j = refs[slot]
        if j > 0
            uses[j] += 1
            slots[j] = slot
        end
    end
    cr_lo = isempty(cr) ? 1 : first(cr)
    cr_hi = isempty(cr) ? 0 : last(cr)
    has_consts = cr_lo <= cr_hi
    @inline is_cref(b::Int32) = has_consts && b < 0 && cr_lo <= -Int(b) <= cr_hi
    @inline is_cpair(a::Int32, b::Int32) = is_cref(a) ⊻ is_cref(b)
    consts = constants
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
    (force || (removed >= 16 && 10 * removed >= n)) || return nothing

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
    ready_count = zeros(Int, ncodes)
    ready_top = zeros(Int, ncodes)
    ready_below = zeros(Int, m_kept) # the next node in the same bucket
    @inline function push_ready!(u::Int)
        return @inbounds begin
            c = codes[kept_orig[u]]
            ready_below[u] = ready_top[c]
            ready_top[c] = u
            ready_count[c] += 1
        end
    end
    @inbounds for u in m_kept:-1:1
        pred_rem[u] == 0 && push_ready!(u)
    end
    order = Vector{Int}(undef, m_kept)
    cur_code = 0
    @inbounds for step in 1:m_kept
        if cur_code == 0 || ready_count[cur_code] == 0
            best_c = 0
            best_len = 0
            for c in 1:ncodes
                lc = ready_count[c]
                if lc > best_len
                    best_len = lc
                    best_c = c
                end
            end
            cur_code = best_c
        end
        u = ready_top[cur_code]
        ready_top[cur_code] = ready_below[u]
        ready_count[cur_code] -= 1
        order[step] = u
        for e in user_ptr[u]:(user_ptr[u + 1] - 1)
            w = user_idx[e]
            rem = pred_rem[w] - 1
            pred_rem[w] = rem
            rem == 0 && push_ready!(w)
        end
    end

    # An operand can be live longer after fusion/reordering. Allocate temporary slots
    # independently and leave every original output in its assigned slot.
    prog = Vector{_FusedInstruction}(undef, m_kept)
    runs = _FusedRun[]
    dot_args = Int32[]
    free = Int32[s for s in eachindex(refs) if refs[s] > 0 && slots[refs[s]] == 0]
    args = zeros(Int32, 8)
    next = tape_space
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
    if x isa Union{Float64, Int64, Int32, Int16, Int8}
        return M(x)
    elseif x isa Rational{Int64}
        n, d = numerator(x), denominator(x)
        if d > 0 && (d & (d - 1)) == 0
            return ldexp(M(n), -trailing_zeros(d))
        elseif d == 0
            return M(Float64(x))
        end
        return M(n) / M(d)
    elseif x isa Rational
        h = Float64(x)
        (isfinite(h) && h == x) && return M(h)
        return M(BigFloat(x; precision = 256))
    elseif x isa Union{BigInt, BigFloat, Irrational}
        return M(BigFloat(x; precision = 256))
    else
        return M(x)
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
    fused = if !WASM_BUILD && (
            V <: Vector{<:_FastPolynomialScalar} ||
                (V <: Vector{<:_FusedDiskScalar} && _all_consts_exact_f64(sequence))
        )
        _fused_program(sequence)
    else
        nothing
    end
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
    if !WASM_BUILD && V <: Vector{<:_FusedDiskScalar} && i.fused !== nothing &&
            _all_consts_exact_f64(i.sequence)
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

@noinline function _exec_fused_dot_run!(
        tape::Vector{T}, instructions::Vector{_FusedInstruction}, dot_args::Vector{Int32},
        lo::Int, hi::Int,
    ) where {T}
    @inbounds for k in lo:hi
        ins = instructions[k]
        pp1 = Int(ins.input[1]); pp2 = Int(ins.input[2])
        np1 = Int(ins.input[3]); np2 = Int(ins.input[4])
        pt1 = Int(ins.input[5]); pt2 = Int(ins.input[6])
        nt1 = Int(ins.input[7]); nt2 = Int(ins.input[8])
        acc = zero(T)
        p = pp1
        if T === ComplexF64 && p + 3 <= pp2
            acc1 = op_mul(tape[Int(dot_args[p])], tape[Int(dot_args[p + 1])])
            acc2 = op_mul(tape[Int(dot_args[p + 2])], tape[Int(dot_args[p + 3])])
            p += 4
            while p + 3 <= pp2
                acc1 = op_muladd(tape[Int(dot_args[p])], tape[Int(dot_args[p + 1])], acc1)
                acc2 = op_muladd(tape[Int(dot_args[p + 2])], tape[Int(dot_args[p + 3])], acc2)
                p += 4
            end
            acc = op_add(acc1, acc2)
        elseif p <= pp2
            acc = op_mul(tape[Int(dot_args[p])], tape[Int(dot_args[p + 1])])
            p += 2
        end
        while p <= pp2
            acc = op_muladd(tape[Int(dot_args[p])], tape[Int(dot_args[p + 1])], acc)
            p += 2
        end
        p = np1
        if T === ComplexF64 && p + 3 <= np2
            nacc1 = op_mul(tape[Int(dot_args[p])], tape[Int(dot_args[p + 1])])
            nacc2 = op_mul(tape[Int(dot_args[p + 2])], tape[Int(dot_args[p + 3])])
            p += 4
            while p + 3 <= np2
                nacc1 = op_muladd(tape[Int(dot_args[p])], tape[Int(dot_args[p + 1])], nacc1)
                nacc2 = op_muladd(tape[Int(dot_args[p + 2])], tape[Int(dot_args[p + 3])], nacc2)
                p += 4
            end
            acc = op_sub(acc, op_add(nacc1, nacc2))
        end
        while p <= np2
            acc = op_submul(tape[Int(dot_args[p])], tape[Int(dot_args[p + 1])], acc)
            p += 2
        end
        for q in pt1:pt2
            acc = op_add(acc, tape[Int(dot_args[q])])
        end
        for q in nt1:nt2
            acc = op_sub(acc, tape[Int(dot_args[q])])
        end
        tape[Int(ins.output)] = acc
    end
    return nothing
end

@noinline function _exec_fused_dot_c_run!(
        tape::Vector{T}, instructions::Vector{_FusedInstruction}, dot_args::Vector{Int32},
        consts::Vector{ComplexF64}, lo::Int, hi::Int,
    ) where {T}
    @inbounds for k in lo:hi
        ins = instructions[k]
        i0 = Int(ins.input[1]); i1 = Int(ins.input[2])
        i2 = Int(ins.input[3]); i3 = Int(ins.input[4])
        i4 = Int(ins.input[5]); i5 = Int(ins.input[6])
        i6 = Int(ins.input[7])
        acc = zero(T)
        p = i0
        if p < i1
            acc = op_mul(tape[Int(dot_args[p])], tape[Int(dot_args[p + 1])])
            p += 2
            while p < i1
                acc = op_muladd(tape[Int(dot_args[p])], tape[Int(dot_args[p + 1])], acc)
                p += 2
            end
        elseif p < i2
            acc = op_mul(consts[Int(dot_args[p])], tape[Int(dot_args[p + 1])])
            p += 2
        end
        while p < i2
            acc = op_muladd(consts[Int(dot_args[p])], tape[Int(dot_args[p + 1])], acc)
            p += 2
        end
        if p < i4
            while p < i3
                acc = op_submul(tape[Int(dot_args[p])], tape[Int(dot_args[p + 1])], acc)
                p += 2
            end
            while p < i4
                acc = op_submul(consts[Int(dot_args[p])], tape[Int(dot_args[p + 1])], acc)
                p += 2
            end
        end
        if p < i6
            while p < i5
                acc = op_add(acc, tape[Int(dot_args[p])])
                p += 1
            end
            while p < i6
                acc = op_sub(acc, tape[Int(dot_args[p])])
                p += 1
            end
        end
        tape[Int(ins.output)] = acc
    end
    return nothing
end

@noinline function _exec_fused_inv_run!(
        tape::Vector{T}, instructions::Vector{_FusedInstruction}, lo::Int, hi::Int,
    ) where {T}
    @inbounds begin
        k = lo
        while k + 3 <= hi
            ins1 = instructions[k];     i1 = Int(ins1.input[1]); o1 = Int(ins1.output)
            ins2 = instructions[k + 1]; i2 = Int(ins2.input[1]); o2 = Int(ins2.output)
            ins3 = instructions[k + 2]; i3 = Int(ins3.input[1]); o3 = Int(ins3.output)
            ins4 = instructions[k + 3]; i4 = Int(ins4.input[1]); o4 = Int(ins4.output)
            if (i2 != o1) & (i3 != o1) & (i3 != o2) & (i4 != o1) & (i4 != o2) & (i4 != o3)
                r1, r2, r3, r4 = _op_inv4(tape[i1], tape[i2], tape[i3], tape[i4])
                tape[o1] = r1; tape[o2] = r2; tape[o3] = r3; tape[o4] = r4
            else
                tape[o1] = op_inv(tape[i1])
                tape[o2] = op_inv(tape[i2])
                tape[o3] = op_inv(tape[i3])
                tape[o4] = op_inv(tape[i4])
            end
            k += 4
        end
        while k <= hi
            ins = instructions[k]
            tape[Int(ins.output)] = op_inv(tape[Int(ins.input[1])])
            k += 1
        end
    end
    return nothing
end

# Generate one loop per operation pattern at package load.
let
    branches = Tuple{Expr, Expr}[]
    push!(
        branches, (
            :(code == $_CODE_DOT), quote
                _exec_fused_dot_run!(tape, instructions, program.dot_args, lo, hi)
            end,
        )
    )
    push!(
        branches, (
            :(code == $_CODE_DOT_C), quote
                _exec_fused_dot_c_run!(tape, instructions, program.dot_args, program.consts, lo, hi)
            end,
        )
    )
    push!(
        branches, (
            :(code == $_CODE_INV), quote
                _exec_fused_inv_run!(tape, instructions, lo, hi)
            end,
        )
    )
    push!(
        branches, (
            :(code == $_CODE_C2), quote
                consts = program.consts
                for k in lo:hi
                    ins = instructions[k]
                    tape[Int(ins.output)] = op_muladd(
                        consts[Int(ins.input[3])], tape[Int(ins.input[4])],
                        op_mul(consts[Int(ins.input[1])], tape[Int(ins.input[2])]),
                    )
                end
            end,
        )
    )
    push!(
        branches, (
            :(code == $_CODE_C3), quote
                consts = program.consts
                for k in lo:hi
                    ins = instructions[k]
                    tape[Int(ins.output)] = op_muladd(
                        consts[Int(ins.input[1])], tape[Int(ins.input[2])],
                        op_muladd(
                            consts[Int(ins.input[5])], tape[Int(ins.input[6])],
                            op_mul(consts[Int(ins.input[3])], tape[Int(ins.input[4])]),
                        ),
                    )
                end
            end,
        )
    )
    push!(
        branches, (
            :(code == $_CODE_C4), quote
                consts = program.consts
                for k in lo:hi
                    ins = instructions[k]
                    tape[Int(ins.output)] = op_add(
                        op_muladd(
                            consts[Int(ins.input[3])], tape[Int(ins.input[4])],
                            op_mul(consts[Int(ins.input[1])], tape[Int(ins.input[2])])
                        ),
                        op_muladd(
                            consts[Int(ins.input[7])], tape[Int(ins.input[8])],
                            op_mul(consts[Int(ins.input[5])], tape[Int(ins.input[6])])
                        ),
                    )
                end
            end,
        )
    )
    push!(
        branches, (
            :(code == $_CODE_C2A), quote
                consts = program.consts
                for k in lo:hi
                    ins = instructions[k]
                    tape[Int(ins.output)] = op_add(
                        op_muladd(
                            consts[Int(ins.input[3])], tape[Int(ins.input[4])],
                            op_mul(consts[Int(ins.input[1])], tape[Int(ins.input[2])])
                        ),
                        tape[Int(ins.input[5])],
                    )
                end
            end,
        )
    )
    for (i, pattern) in enumerate(_FUSED_OPS)
        op = pattern[1]
        op === OP_POW_INT && continue
        args = Expr[]
        j = 0
        for k in 1:arity(op)
            sub = pattern[k + 1]
            if sub === OP_STOP
                j += 1
                push!(args, :(tape[Int(ins.input[$j])]))
            else
                operands = [:(tape[Int(ins.input[$(j + l)])]) for l in 1:arity(sub)]
                push!(args, Expr(:call, op_call(sub), operands...))
                j += arity(sub)
            end
        end
        @assert j <= 8
        push!(
            branches, (
                :(code == $(UInt8(i))), quote
                    for k in lo:hi
                        ins = instructions[k]
                        tape[Int(ins.output)] = $(Expr(:call, op_call(op), args...))
                    end
                end,
            )
        )
    end
    @eval @noinline function _exec_fused!(tape::Vector{T}, program::_FusedProgram) where {T <: _FusedExecScalar}
        instructions = program.instructions
        lo = 1
        @inbounds for run in program.runs
            hi = Int(run.stop)
            code = run.op
            $(nested_ifs(branches))
            lo = hi + 1
        end
        return nothing
    end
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
        unpack = [:($(arg_syms[k]) = Int(instr.input[$k])) for k in 1:na]
        call = _op_call_expr(op, k -> :(tape[$(arg_syms[k])]), :arg₂)
        body = quote
            for k in i1:i2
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
        unpack = [:($(arg_syms[k]) = instr.input[$k]) for k in 1:na]
        call = if op === OP_POW_INT
            :($f(tape[o], tape[arg₁], arg₂, m))
        else
            :($f(tape[o], $([:(tape[$(arg_syms[k])]) for k in 1:na]...), m))
        end
        body = quote
            for k in i1:i2
                instr = instructions[k]
                $(unpack...)
                o = instr.output
                $call
            end
        end
        (:(op == $op), body)
    end
    for (fname, ops) in (
            (:execute_instructions_poly!, collect(HOT_OPS)),
            (:execute_instructions!, ordered_ops()),
        )
        @eval @noinline function $fname(tape, instructions::Vector{Instruction}, runs::Vector{OpRun})
            @inbounds for r in 1:length(runs)
                run = runs[r]
                op = run.op
                i1 = Int(run.start)
                i2 = Int(run.stop)
                $(nested_ifs(mk_rle_branches(ops)))
            end
            return tape
        end
        @eval @noinline function $fname(
                tape::Arblib.AcbRefVector, instructions::Vector{Instruction},
                runs::Vector{OpRun}, m::Tuple{Arblib.Acb, Arblib.Acb}
            )
            @inbounds begin
                (isempty(tape) || isempty(runs)) && return tape
                for r in 1:length(runs)
                    run = runs[r]
                    op = run.op
                    i1 = Int(run.start)
                    i2 = Int(run.stop)
                    $(nested_ifs(mk_acb_rle_branches(ops)))
                end
            end
            return tape
        end
    end
end

@inline function _exec_stage!(I::Interpreter, instrs::Vector{Instruction}, runs::Vector{OpRun})
    isempty(runs) && return nothing
    if I.sequence.is_poly_ops
        @inbounds execute_instructions_poly!(I.tape, instrs, runs)
    else
        @cold execute_instructions!(I.tape, instrs, runs)
    end
    return nothing
end
@inline function _exec_stage!(I::Interpreter{Arblib.AcbRefVector}, instrs::Vector{Instruction}, runs::Vector{OpRun})
    isempty(runs) && return nothing
    m = I.acb_scratch::Tuple{Arblib.Acb, Arblib.Acb}
    if I.sequence.is_poly_ops
        @inbounds execute_instructions_poly!(I.tape, instrs, runs, m)
    else
        @cold execute_instructions!(I.tape, instrs, runs, m)
    end
    return nothing
end

@inline _val_egal(a::T, b::T) where {T} = isbitstype(T) ? (a === b) : false
@noinline _val_egal(a::Union{Acb, AcbRef}, b::Union{Acb, AcbRef}) = Bool(Arblib.equal(a, b))

# Native polynomial tapes can compare parameters bitwise. Stop at
# the first change, then use a contiguous copy even for wide SIMD values.
@inline function _load_parameters!(
        I::Interpreter{Vector{T}}, parameters::Vector{T},
        inputs
    ) where {T <: _FastPolynomialScalar}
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
    return changed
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
    return changed
end

@inline function _sync_param_stage!(I::Interpreter, parameters::AbstractArray)
    seq = I.sequence
    changed = _load_parameters!(I, parameters, seq.parameters_range)
    if changed
        seq.has_param_stage && _exec_stage!(I, seq.param_instrs, seq.param_runs)
        I.p_valid = true
        I.t_valid = false
    end
    return changed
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
    return changed
end

@inline function _copy_tape_range!(tape::Vector{T}, r::UnitRange{Int}, src::Vector{T}) where {T}
    n = length(r)
    n > 0 && @inbounds copyto!(tape, first(r), src, 1, n)
    return nothing
end
@noinline function _copy_tape_range!(tape::AbstractVector, r::UnitRange{Int}, src::AbstractArray)
    @inbounds for (i, k) in enumerate(r)
        tape[k] = src[i]
    end
    return nothing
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
    return nothing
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
    return nothing
end
@inline function _extract_jacobian!(U::AbstractMatrix, seq::InstructionSequence, tape)
    @inbounds for (r, c, k) in seq.U_rc_assignments
        U[r, c] = tape[k]
    end
    return nothing
end

# Fast-path execution when parameters have already been packed directly into `I.tape[params_range]`.
@noinline function execute_preloaded_p!(
        u::Vector{T},
        U::Union{Nothing, Matrix{T}},
        I::Interpreter{Vector{T}},
        x::Vector{T};
        structural_zeros_clean::Bool = false,
    ) where {T <: _BatchScalar}
    seq = I.sequence
    _copy_tape_range!(I.tape, seq.variables_range, x)
    _exec_fused!(I.tape, I.fused::_FusedProgram)
    if U !== nothing
        seq.all_U_assigned || structural_zeros_clean || zero!(U)
        _extract_jacobian!(U, seq, I.tape)
    end
    seq.all_u_assigned || zero!(u)
    @inbounds for (i, k) in seq.u_assignments
        u[i] = I.tape[k]
    end
    return nothing
end

@noinline function _execute_core!(
        u::Union{Nothing, AbstractArray},
        U::Union{Nothing, AbstractArray},
        I::Interpreter,
        x::AbstractArray,
        t_val,
        parameters::Union{Nothing, AbstractArray},
        structural_zeros_clean::Bool,
    )
    seq = I.sequence
    checkbounds(x, 1:length(seq.variables_range))
    isnothing(parameters) || checkbounds(parameters, 1:length(seq.parameters_range))
    isnothing(u) || checkbounds(u, 1:seq.output_dim)
    isnothing(U) || checkbounds(U, 1:seq.output_dim, 1:length(seq.variables_range))

    _load_tape_inputs!(I, x, t_val, parameters)
    if !WASM_BUILD && I.fused !== nothing && I.tape isa Vector{<:_FusedExecScalar}
        tape = I.tape
        if tape isa Vector{ComplexF64}
            _exec_fused!(tape, I.fused)
        elseif tape isa Vector{ComplexVec8}
            _exec_fused!(tape, I.fused)
        elseif tape isa Vector{ComplexVec2}
            _exec_fused!(tape, I.fused)
        elseif tape isa Vector{ComplexVec4}
            _exec_fused!(tape, I.fused)
        elseif tape isa Vector{CDisk}
            _exec_fused!(tape, I.fused)
        elseif tape isa Vector{CDiskVec8}
            @cold _exec_fused!(tape, I.fused)::Nothing
        end
    elseif !seq.has_stages
        _exec_stage!(I, seq.instructions, seq.all_runs)
    else
        _exec_stage!(I, seq.x_instrs, seq.x_runs)
    end
    if !isnothing(U)
        seq.all_U_assigned || structural_zeros_clean || zero!(U)
        _extract_jacobian!(U, seq, I.tape)
        if !isnothing(u)
            seq.all_u_assigned || zero!(u)
            @inbounds for (i, k) in seq.u_assignments
                u[i] = I.tape[k]
            end
        end
    else
        seq.all_u_assigned || zero!(u)
        @inbounds for (i, k) in seq.u_assignments
            u[i] = I.tape[k]
        end
    end
    return u
end

@inline function execute!(
        u::Union{Nothing, AbstractArray},
        I::Interpreter,
        x::AbstractArray,
        parameters::Union{Nothing, AbstractArray};
        structural_zeros_clean::Bool = false,
    )
    return _execute_core!(u, nothing, I, x, nothing, parameters, structural_zeros_clean)
end
@inline function execute!(
        u::Union{Nothing, AbstractArray},
        U::AbstractArray,
        I::Interpreter,
        x::AbstractArray,
        parameters::Union{Nothing, AbstractArray};
        structural_zeros_clean::Bool = false,
    )
    return _execute_core!(u, U, I, x, nothing, parameters, structural_zeros_clean)
end
@inline function execute!(
        u::Union{Nothing, AbstractArray},
        I::Interpreter,
        x::AbstractArray,
        continuation_parameter,
        parameters::Union{Nothing, AbstractArray};
        structural_zeros_clean::Bool = false,
    )
    return _execute_core!(u, nothing, I, x, continuation_parameter, parameters, structural_zeros_clean)
end
@inline function execute!(
        u::Union{Nothing, AbstractArray},
        U::AbstractArray,
        I::Interpreter,
        x::AbstractArray,
        continuation_parameter,
        parameters::Union{Nothing, AbstractArray};
        structural_zeros_clean::Bool = false,
    )
    return _execute_core!(u, U, I, x, continuation_parameter, parameters, structural_zeros_clean)
end

# Every instruction of the SSA copy of a sequence writes its own column. `column[k]` is the
# column of tape slot `k` at the end.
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
