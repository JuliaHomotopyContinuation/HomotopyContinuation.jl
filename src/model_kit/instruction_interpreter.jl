const _BatchScalar = Union{ComplexVec2, ComplexVec4, ComplexVec8}
const _FastPolynomialScalar = Union{ComplexF64, _BatchScalar}
const _FusedDiskScalar = Union{CDisk, CDiskVec4, CDiskVec8}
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
        elseif tape isa Vector{CDiskVec4}
            _exec_fused!(tape, I.fused)
        elseif tape isa Vector{CDiskVec8}
            _exec_fused!(tape, I.fused)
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
const _LIN_DOT2_ARC_PPAIR = 0xf5
const _LIN_DOT2_ARC_PPAIR_ACC = 0xf4
const _LIN_SPECIAL_MIN = _LIN_DOT2_ARC_PPAIR_ACC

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
        lower::Union{Nothing, BitVector} = nothing;
        param_deg::Int = 1,
    )
    dep_x = _analyze_ssa(seq, instructions, ncols).dep_x
    degs = (zeros(Int, ncols), zeros(Int, ncols), zeros(Int, ncols))
    for (K, d) in enumerate(degs)
        pd = min(K, param_deg)
        for j in seq.parameters_range
            d[j] = pd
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
function _taylor_plan(
        seq::InstructionSequence;
        predictor::Bool = false, full_outputs::Bool = false, param_deg::Int = 1,
    )
    instructions, column, n = _to_ssa_instructions(
        seq;
        lower_mul = predictor, lower_rat = predictor && seq.is_rat_ops
    )
    outputs = zeros(Int, seq.output_dim)
    for (i, k) in seq.u_assignments
        outputs[i] = column[k]
    end
    lower = predictor ? _predictor_dependencies(instructions, n, outputs, full_outputs) : nothing
    k1s, k1m, k2, k3, degs, dep_x = _build_linear_passes(seq, instructions, Int(n), lower; param_deg)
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
        needs_lower::BitVector, cp_var_mul::BitVector, n_specs::Int,
        pp::Vector{Int32}, np::Vector{Int32}, pt::Vector{Int32}, nt::Vector{Int32},
        absorbed::Vector{Int}, is_root::Bool,
    )
    u = col_to_idx[col]
    if !is_root
        if u == 0 || pass[u].code > n_specs || (!cp_var_mul[col] && (needs_lower[col] || uses[u] != 1))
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
        _collect_lin_dot!(a1, sgn, K, pass, col_to_idx, uses, deg, needs_lower, cp_var_mul, n_specs, pp, np, pt, nt, absorbed, false)
    elseif op === OP_NEG
        _collect_lin_dot!(a1, -sgn, K, pass, col_to_idx, uses, deg, needs_lower, cp_var_mul, n_specs, pp, np, pt, nt, absorbed, false)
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
        _collect_lin_dot!(a1, sgn, K, pass, col_to_idx, uses, deg, needs_lower, cp_var_mul, n_specs, pp, np, pt, nt, absorbed, false)
        _collect_lin_dot!(a2, sgn, K, pass, col_to_idx, uses, deg, needs_lower, cp_var_mul, n_specs, pp, np, pt, nt, absorbed, false)
    elseif op === OP_ADD3
        _collect_lin_dot!(a1, sgn, K, pass, col_to_idx, uses, deg, needs_lower, cp_var_mul, n_specs, pp, np, pt, nt, absorbed, false)
        _collect_lin_dot!(a2, sgn, K, pass, col_to_idx, uses, deg, needs_lower, cp_var_mul, n_specs, pp, np, pt, nt, absorbed, false)
        _collect_lin_dot!(a3, sgn, K, pass, col_to_idx, uses, deg, needs_lower, cp_var_mul, n_specs, pp, np, pt, nt, absorbed, false)
    elseif op === OP_ADD4
        _collect_lin_dot!(a1, sgn, K, pass, col_to_idx, uses, deg, needs_lower, cp_var_mul, n_specs, pp, np, pt, nt, absorbed, false)
        _collect_lin_dot!(a2, sgn, K, pass, col_to_idx, uses, deg, needs_lower, cp_var_mul, n_specs, pp, np, pt, nt, absorbed, false)
        _collect_lin_dot!(a3, sgn, K, pass, col_to_idx, uses, deg, needs_lower, cp_var_mul, n_specs, pp, np, pt, nt, absorbed, false)
        _collect_lin_dot!(a4, sgn, K, pass, col_to_idx, uses, deg, needs_lower, cp_var_mul, n_specs, pp, np, pt, nt, absorbed, false)
    elseif op === OP_SUB
        _collect_lin_dot!(a1, sgn, K, pass, col_to_idx, uses, deg, needs_lower, cp_var_mul, n_specs, pp, np, pt, nt, absorbed, false)
        _collect_lin_dot!(a2, -sgn, K, pass, col_to_idx, uses, deg, needs_lower, cp_var_mul, n_specs, pp, np, pt, nt, absorbed, false)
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
        _collect_lin_dot!(a3, sgn, K, pass, col_to_idx, uses, deg, needs_lower, cp_var_mul, n_specs, pp, np, pt, nt, absorbed, false)
    elseif op === OP_MULSUB
        dst = sgn > 0 ? pp : np
        da, db = deg[a1], deg[a2]
        for i in 0:K
            j = K - i
            if i <= da && j <= db
                push!(dst, Int32((i + 1) + 4 * (a1 - 1)), Int32((j + 1) + 4 * (a2 - 1)))
            end
        end
        _collect_lin_dot!(a3, -sgn, K, pass, col_to_idx, uses, deg, needs_lower, cp_var_mul, n_specs, pp, np, pt, nt, absorbed, false)
    elseif op === OP_SUBMUL
        dst = sgn > 0 ? np : pp
        da, db = deg[a1], deg[a2]
        for i in 0:K
            j = K - i
            if i <= da && j <= db
                push!(dst, Int32((i + 1) + 4 * (a1 - 1)), Int32((j + 1) + 4 * (a2 - 1)))
            end
        end
        _collect_lin_dot!(a3, sgn, K, pass, col_to_idx, uses, deg, needs_lower, cp_var_mul, n_specs, pp, np, pt, nt, absorbed, false)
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
        needs_lower::BitVector, is_output::BitVector, cp_var_mul::BitVector,
        col_uses::Vector{Int}, col_abs::Vector{Int}, ncols::Int,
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
    fill!(col_uses, 0)
    fill!(col_abs, 0)
    @inbounds for u in 1:m
        ins = pass[u]
        o = Int(ins.output)
        if is_output[o]
            uses[u] += 1
            col_uses[o] += 1
        end
        op = ins.op
        for k in 1:arity(op)
            should_use_index_not_reference(op, k) && continue
            col = Int(ins.input[k])
            v = (1 <= col <= ncols) ? col_to_idx[col] : 0
            if v != 0
                uses[v] += 1
                col_uses[col] += 1
            end
        end
    end
    skip = falses(m)
    pp = Int32[]; np = Int32[]; pt = Int32[]; nt = Int32[]
    absorbed = Int[]
    @inbounds for u in m:-1:1
        skip[u] && continue
        ins = pass[u]
        o = Int(ins.output)
        if cp_var_mul[o] && col_abs[o] == col_uses[o]
            skip[u] = true
            continue
        end
        (needs_lower[o] || ins.code > n_specs) && continue
        empty!(pp); empty!(np); empty!(pt); empty!(nt); empty!(absorbed)
        _collect_lin_dot!(o, 1, K, pass, col_to_idx, uses, deg, needs_lower, cp_var_mul, n_specs, pp, np, pt, nt, absorbed, true)
        for c in absorbed
            co = Int(pass[c].output)
            if cp_var_mul[co]
                col_abs[co] += 1
                col_abs[co] == col_uses[co] && (skip[c] = true)
            else
                skip[c] = true
            end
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
        needs_lower::BitVector, ssa_add_u1::BitVector, dep_x::BitVector,
        cp_var_mul::BitVector, col_uses::Vector{Int}, col_abs::Vector{Int},
        ncols::Int,
        dot_specs::Vector{NTuple{8, Int32}}, dot_args::Vector{Int32},
    )
    m = length(pass) - 1 # exclude trailing _LIN_STOP
    m <= 0 && return pass
    n_specs = length(_LIN_PASS_SPECS[K])
    col_to_idx = zeros(Int, ncols)
    @inbounds for u in 1:m
        col_to_idx[Int(pass[u].output)] = u
    end
    # At K < 3, only absorb dep_x nodes so the same node is guaranteed present and absorbed
    # by the same root in every subsequent pass (never leaving stale rows for K+1).
    can_absorb = BitVector(undef, ncols)
    @inbounds for col in 1:ncols
        can_absorb[col] = (needs_lower[col] && ssa_add_u1[col] && (K == 3 || dep_x[col])) || cp_var_mul[col]
    end
    skip = falses(m)
    pp_lo = Int32[]; np_lo = Int32[]; pt_lo = Int32[]; nt_lo = Int32[]
    pp_hi = Int32[]; np_hi = Int32[]; pt_hi = Int32[]; nt_hi = Int32[]
    absorbed = Int[]
    @inbounds for u in m:-1:1
        skip[u] && continue
        ins = pass[u]
        o = Int(ins.output)
        if cp_var_mul[o] && col_abs[o] == col_uses[o]
            skip[u] = true
            continue
        end
        (!needs_lower[o] || ins.code > n_specs || !_is_dot_root_op(ins.op)) && continue
        empty!(pp_lo); empty!(np_lo); empty!(pt_lo); empty!(nt_lo)
        empty!(pp_hi); empty!(np_hi); empty!(pt_hi); empty!(nt_hi)
        empty!(absorbed)
        _collect_lin_dot2!(
            o, 1, K, pass, col_to_idx, deg, can_absorb, n_specs,
            pp_lo, np_lo, pt_lo, nt_lo, pp_hi, np_hi, pt_hi, nt_hi, absorbed, true
        )
        abs_cp = false
        for c in absorbed
            cp_var_mul[Int(pass[c].output)] && (abs_cp = true; break)
        end
        if length(absorbed) >= 2 || abs_cp
            for c in absorbed
                co = Int(pass[c].output)
                if cp_var_mul[co]
                    col_abs[co] += 1
                    col_abs[co] == col_uses[co] && (skip[c] = true)
                else
                    skip[c] = true
                end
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
                        elseif c < _LIN_SPECIAL_MIN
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
        k1_zero_cols::Vector{Int32};
        param_deg::Int = 1,
    )
    seq = tt.sequence
    ncols = tt.ncols
    vr = seq.variables_range
    pr = seq.parameters_range
    cr = seq.constants_range
    nv = length(vr)
    np = length(pr)
    nc = length(cr)
    pr_lo = isempty(pr) ? 1 : first(pr)
    pr_hi = isempty(pr) ? 0 : last(pr)
    cr_lo = isempty(cr) ? 1 : first(cr)
    cr_hi = isempty(cr) ? 0 : last(cr)

    # Classify raw 4-row predictor tape index `idx`:
    #   kind 1 = uniform chord scalar in `pred_scalars`
    #            (constant row 1; linear param slope row 2; quadratic arc param row 3)
    #   kind 2 = per-lane parameter vector in `p0`
    #            (param row 1 at `1:np`; quadratic arc param slope row 2 at `(np+1):(2*np)`)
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
                return param_deg == 1 ? (1, nc + (col - pr_lo + 1), row, col) :
                    (2, np + (col - pr_lo + 1), row, col)
            elseif row == 3 && param_deg == 2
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
        dot_specs, dot_args, nc, np; param_deg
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

function _match_arc_dot_ppair!(
        dot_specs::Vector{_LinDotSpec},
        dot_args::Vector{Int32},
        s_lo::Int,
        s_hi::Int,
        nc::Int,
        np::Int,
        acc_mode::Bool,
    )::Union{Nothing, NTuple{4, Int32}}
    sp_lo = dot_specs[s_lo]
    sp_hi = dot_specs[s_hi]
    nc32 = Int32(nc)
    np32 = Int32(np)
    # `sp_lo` may only have `pp_pv` (`i1..i2`), `np_pv` (`i4..i5`), and (when `!acc_mode`)
    # at most one `pt_p` (`i7..i8`) or `nt_p` (`i10..i11`) referencing `p0` (`1..np`).
    (
        sp_lo.i0 == sp_lo.i1 && sp_lo.i2 == sp_lo.i3 && sp_lo.i3 == sp_lo.i4 &&
            sp_lo.i5 == sp_lo.i7 && sp_lo.i8 == sp_lo.i10 && sp_lo.i11 == sp_lo.i12
    ) || return nothing
    npos = Int(sp_lo.i2 - sp_lo.i1)
    nneg = Int(sp_lo.i5 - sp_lo.i4)
    (npos + nneg >= 2) || return nothing
    n_ptp_lo = Int(sp_lo.i8 - sp_lo.i7)
    n_ntp_lo = Int(sp_lo.i11 - sp_lo.i10)
    init_pi = Int32(0)
    if !acc_mode
        # K = 1: `sp_hi` has matching `p1[pi] * v` in `pp_pv`/`np_pv` and optional `p1[pi0]` in `pt_p`/`nt_p`.
        (
            sp_hi.i0 == sp_hi.i1 && sp_hi.i2 == sp_hi.i3 && sp_hi.i3 == sp_hi.i4 &&
                sp_hi.i5 == sp_hi.i7 && sp_hi.i8 == sp_hi.i10 && sp_hi.i11 == sp_hi.i12
        ) || return nothing
        n_ptp_hi = Int(sp_hi.i8 - sp_hi.i7)
        n_ntp_hi = Int(sp_hi.i11 - sp_hi.i10)
        if n_ptp_lo == 0 && n_ntp_lo == 0 && n_ptp_hi == 0 && n_ntp_hi == 0
            init_pi = Int32(0)
        elseif n_ptp_lo == 1 && n_ptp_hi == 1 && n_ntp_lo == 0 && n_ntp_hi == 0
            pi0 = dot_args[Int(sp_lo.i7)]
            (Int32(1) <= pi0 <= np32 && dot_args[Int(sp_hi.i7)] == pi0 + np32) || return nothing
            init_pi = pi0
        elseif n_ntp_lo == 1 && n_ntp_hi == 1 && n_ptp_lo == 0 && n_ptp_hi == 0
            pi0 = dot_args[Int(sp_lo.i10)]
            (Int32(1) <= pi0 <= np32 && dot_args[Int(sp_hi.i10)] == pi0 + np32) || return nothing
            init_pi = -pi0
        else
            return nothing
        end
        (Int(sp_hi.i2 - sp_hi.i1) == npos && Int(sp_hi.i5 - sp_hi.i4) == nneg) || return nothing
        @inbounds for off in 0:2:(npos - 1)
            pi = dot_args[Int(sp_lo.i1) + off]
            v = dot_args[Int(sp_lo.i1) + off + 1]
            (
                Int32(1) <= pi <= np32 &&
                    dot_args[Int(sp_hi.i1) + off] == pi + np32 &&
                    dot_args[Int(sp_hi.i1) + off + 1] == v
            ) || return nothing
        end
        @inbounds for off in 0:2:(nneg - 1)
            pi = dot_args[Int(sp_lo.i4) + off]
            v = dot_args[Int(sp_lo.i4) + off + 1]
            (
                Int32(1) <= pi <= np32 &&
                    dot_args[Int(sp_hi.i4) + off] == pi + np32 &&
                    dot_args[Int(sp_hi.i4) + off + 1] == v
            ) || return nothing
        end
    else
        # K = 2, 3: `sp_lo` has only `p0[pi] * v` (no additive terms); `sp_hi` has
        # `p1[pi] * v` in `pp_pv`/`np_pv`, `p2[pi] * v_prev` in `pp_sv`/`np_sv`, and
        # optional `p2[pi0]` in `pt_s`/`nt_s`.
        (n_ptp_lo == 0 && n_ntp_lo == 0) || return nothing
        (
            sp_hi.i0 == sp_hi.i1 && sp_hi.i3 == sp_hi.i4 &&
                sp_hi.i6 == sp_hi.i8 && sp_hi.i9 == sp_hi.i11
        ) || return nothing
        n_pts_hi = Int(sp_hi.i9 - sp_hi.i8)
        n_nts_hi = Int(sp_hi.i12 - sp_hi.i11)
        if n_pts_hi == 0 && n_nts_hi == 0
            init_pi = Int32(0)
        elseif n_pts_hi == 1 && n_nts_hi == 0
            pi0 = dot_args[Int(sp_hi.i8)] - nc32
            (Int32(1) <= pi0 <= np32) || return nothing
            init_pi = pi0
        elseif n_nts_hi == 1 && n_pts_hi == 0
            pi0 = dot_args[Int(sp_hi.i11)] - nc32
            (Int32(1) <= pi0 <= np32) || return nothing
            init_pi = -pi0
        else
            return nothing
        end
        (
            Int(sp_hi.i2 - sp_hi.i1) == npos && Int(sp_hi.i3 - sp_hi.i2) == npos &&
                Int(sp_hi.i5 - sp_hi.i4) == nneg && Int(sp_hi.i6 - sp_hi.i5) == nneg
        ) || return nothing
        @inbounds for off in 0:2:(npos - 1)
            pi = dot_args[Int(sp_lo.i1) + off]
            v = dot_args[Int(sp_lo.i1) + off + 1]
            (
                Int32(1) <= pi <= np32 && ((Int(v) - 1) & 3) >= 1 &&
                    dot_args[Int(sp_hi.i1) + off] == pi + np32 &&
                    dot_args[Int(sp_hi.i1) + off + 1] == v &&
                    dot_args[Int(sp_hi.i2) + off] == pi + nc32 &&
                    dot_args[Int(sp_hi.i2) + off + 1] == v - Int32(1)
            ) || return nothing
        end
        @inbounds for off in 0:2:(nneg - 1)
            pi = dot_args[Int(sp_lo.i4) + off]
            v = dot_args[Int(sp_lo.i4) + off + 1]
            (
                Int32(1) <= pi <= np32 && ((Int(v) - 1) & 3) >= 1 &&
                    dot_args[Int(sp_hi.i4) + off] == pi + np32 &&
                    dot_args[Int(sp_hi.i4) + off + 1] == v &&
                    dot_args[Int(sp_hi.i5) + off] == pi + nc32 &&
                    dot_args[Int(sp_hi.i5) + off + 1] == v - Int32(1)
            ) || return nothing
        end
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
# 2. Fuse matching `(p0[pi] * v, p1[pi] * v [, p2[pi] * v_prev])` pairs into one shared-load pass.
function _optimize_predictor_dot2!(
        k1m::Vector{LinTaylorInstr},
        k2::Vector{LinTaylorInstr},
        k3::Vector{LinTaylorInstr},
        lin_runs::NTuple{3, Vector{Tuple{Int32, UInt8}}},
        dot_specs::Vector{_LinDotSpec},
        dot_args::Vector{Int32},
        nc::Int,
        np::Int;
        param_deg::Int = 1,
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
            if param_deg == 1
                pp = _match_lin_dot_ppair!(dot_specs, dot_args, s_lo, s_hi, nc)
                if pp !== nothing
                    code = acc_mode ? _LIN_DOT2_PPAIR_ACC : _LIN_DOT2_PPAIR
                    pass[idx] = LinTaylorInstr(pp, OP_ADD, code, ins.output)
                    changed = true
                elseif acc_mode
                    pass[idx] = LinTaylorInstr((Int32(s_lo), Int32(s_hi), Int32(0), Int32(0)), OP_ADD, _LIN_DOT2_ACC, ins.output)
                    changed = true
                end
            else
                pp = _match_arc_dot_ppair!(dot_specs, dot_args, s_lo, s_hi, nc, np, acc_mode)
                if pp !== nothing
                    code = acc_mode ? _LIN_DOT2_ARC_PPAIR_ACC : _LIN_DOT2_ARC_PPAIR
                    pass[idx] = LinTaylorInstr(pp, OP_ADD, code, ins.output)
                    changed = true
                elseif acc_mode
                    pass[idx] = LinTaylorInstr((Int32(s_lo), Int32(s_hi), Int32(0), Int32(0)), OP_ADD, _LIN_DOT2_ACC, ins.output)
                    changed = true
                end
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

function _predictor_plan(
        seq::InstructionSequence;
        full_outputs::Bool = isempty(seq.parameters_range), param_deg::Int = 1,
    )
    tape, degs, dep_x, needs_lower = _taylor_plan(seq; predictor = true, full_outputs, param_deg)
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
    # Identify fanout-<=2 `OP_MUL(param, var)` nodes used only in additive slots:
    # inlining them directly into consumer `_LIN_DOT`/`_LIN_DOT2` eliminates their
    # tape columns and `live_p` parameter columns while turning leaf consumers into
    # single scalar-by-SIMD FMAs (`p_slope * x[K-1]`, zero `p0` load!).
    pr = seq.parameters_range
    vr = seq.variables_range
    pr_lo = isempty(pr) ? 1 : first(pr)
    pr_hi = isempty(pr) ? 0 : last(pr)
    vr_lo = isempty(vr) ? 1 : first(vr)
    vr_hi = isempty(vr) ? 0 : last(vr)
    cp_var_mul = falses(ncols)
    if pr_lo <= pr_hi && vr_lo <= vr_hi
        @inbounds for ins in tape.instructions
            ins.op === OP_STOP && break
            ins.op === OP_MUL || continue
            o = Int(ins.output)
            (ssa_add_only[o] && ssa_uses[o] <= 2 && !is_output[o]) || continue
            a1, a2 = Int(ins.input[1]), Int(ins.input[2])
            if (pr_lo <= a1 <= pr_hi && vr_lo <= a2 <= vr_hi) ||
                    (pr_lo <= a2 <= pr_hi && vr_lo <= a1 <= vr_hi)
                cp_var_mul[o] = true
            end
        end
    end
    col_uses = zeros(Int, ncols)
    col_abs = zeros(Int, ncols)
    raw_specs = NTuple{8, Int32}[]
    raw_args = Int32[]
    for (K, pass) in enumerate((tape.lin_k1_mixed, tape.lin_k2, tape.lin_k3))
        _flatten_high_dot_pass!(
            pass, degs[K], K, needs_lower, is_output, cp_var_mul,
            col_uses, col_abs, ncols, raw_specs, raw_args
        )
        _flatten_nl_dot2_pass!(
            pass, degs[K], K, needs_lower, ssa_add_u1, dep_x,
            cp_var_mul, col_uses, col_abs, ncols,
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
    return _compact_predictor_plan(tape, raw_specs, raw_args, k1s_fast, k1s_runs, k1_zero_cols; param_deg)
end

taylor_coefficient(v::Number, k) = k == 0 ? v : zero(v)
taylor_coefficient(v::ComplexVec, k) = k == 0 ? v : zero(v)
taylor_coefficient(v::Tuple, k) = k < length(v) ? v[k + 1] : zero(v[1])
taylor_coefficient(v::TruncatedTaylorSeries, k) = taylor_coefficient(v.val, k)

for K in 1:TAYLOR_MAX_ORDER
    elems = [:(tape[$k, a]) for k in 1:(K + 1)]
    @eval @inline _tape_series(tape, a::Int, ::Val{$K}) =
        @inbounds TruncatedTaylorSeries(($(elems...),))
end
@inline _tape_series(tape, a::Int, ::Val{K}) where {K} =
    TruncatedTaylorSeries(ntuple(k -> @inbounds(tape[k, a]), Val(K + 1)))

for K in 1:TAYLOR_MAX_ORDER
    writes = [k < K ? :(L <= $k && (tape[$(k + 1), o] = v[$(k + 1)])) : :(tape[$(K + 1), o] = v[$(K + 1)]) for k in 0:K]
    @eval @inline function _store_taylor!(tape, o::Int, v::Tuple, L::Int, ::Val{$K})
        @inbounds begin
            $(writes...)
        end
        return nothing
    end
end
@inline function _store_taylor!(tape, o::Int, v::Tuple, L::Int, ::Val{K}) where {K}
    @inbounds for k in L:K
        tape[k + 1, o] = v[k + 1]
    end
    return nothing
end

# Pure scalar pass for all degree-0 (x-only / const) ops in linear pass k = 1.
# Polynomial systems use `execute_scalar_k1_poly!` so transcendental ops stay cold.
let
    arg_syms = (:a₁, :a₂, :a₃, :a₄)
    mk_branches(ops) = map(ops) do sop
        call = _op_call_expr(sop, k -> :(tape[1, $(arg_syms[k])]), :a₂)
        (
            :(op == $sop), quote
                tape[1, o] = $call; tape[2, o] = z
            end,
        )
    end
    for (fname, ops) in (
            (:execute_scalar_k1_poly!, collect(HOT_OPS)),
            (:execute_scalar_k1!, ordered_ops()),
        )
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
            return tape
        end
    end
end

@noinline function _exec_taylor_pow_int!(tape::Matrix{T}, a₁::Int, a₂::Int, o::Int, V::Val{K}, L::Int) where {T, K}
    r = taylor_op_pow_int(V, _tape_series(tape, a₁, V), a₂)
    _store_taylor!(tape, o, r.val, L, V)
    return nothing
end

# Keep the products in the linear Taylor kernel so intermediate series stay local.
# Match the grouping of taylor_op_cb, taylor_op_mul3 and taylor_op_mul4 exactly.
@noinline function _exec_lin_poly_fallback!(tape, op, a₁, a₂, a₃, a₄, o, V::Val{K}, L::Int) where {K}
    # Only parameter and time quotients reach this kernel. Their lower
    # coefficients stay valid as the predictor adds rows for the variables.
    if op === OP_DIV
        @inbounds begin
            q = view(tape, :, o)
            y = _tape_series(tape, a₂, V).val
            inv_y0 = @inline op_inv(y[1])
            K == 1 && (q[1] = op_mul(tape[1, a₁], inv_y0))
            q[K + 1] = _quotient_coeff(tape[K + 1, a₁], y, q, inv_y0, K)
        end
        return nothing
    end
    if op === OP_POW_INT
        _exec_taylor_pow_int!(tape, a₁, a₂, o, V, L)
        return nothing
    end
    x = _tape_series(tape, a₁, V)
    r = if op === OP_CB
        taylor_op_cb(V, x)
    elseif op === OP_MUL3
        taylor_op_mul3(V, x, _tape_series(tape, a₂, V), _tape_series(tape, a₃, V))
    elseif op === OP_MUL4
        taylor_op_mul4(V, x, _tape_series(tape, a₂, V), _tape_series(tape, a₃, V), _tape_series(tape, a₄, V))
    else
        return nothing
    end
    return _store_taylor!(tape, o, r.val, L, V)
end

# ComplexVec stores W real parts followed by W imaginary parts. Load a
# pair from each half of a single element, with the stride fixed by W.
@inline function _load_cv2(p::Ptr{ComplexVec{W}}, idx::Int, hoff::Int) where {W}
    q = Ptr{UInt8}(p) + (idx - 1) * sizeof(ComplexVec{W}) + hoff
    return ComplexVec2(
        unsafe_load(Ptr{NTuple{2, Float64}}(q)),
        unsafe_load(Ptr{NTuple{2, Float64}}(q + W * sizeof(Float64))),
    )
end
@inline function _store_cv2(p::Ptr{ComplexVec{W}}, idx::Int, hoff::Int, v::ComplexVec2) where {W}
    q = Ptr{UInt8}(p) + (idx - 1) * sizeof(ComplexVec{W}) + hoff
    unsafe_store!(Ptr{NTuple{2, Float64}}(q), v.r)
    unsafe_store!(Ptr{NTuple{2, Float64}}(q + W * sizeof(Float64)), v.i)
    return nothing
end

@inline function _exec_lin_dot(
        tape::Matrix{T},
        p0::Vector{T},
        p0_off::Int,
        scalars::Vector{ComplexF64},
        args::Vector{Int32},
        sp::_LinDotSpec,
    ) where {T <: _BatchScalar}
    return @inbounds begin
        acc = zero(T)
        j = Int(sp.i0)
        if j < Int(sp.i3)
            e = Int(sp.i1)
            while j < e
                acc = op_muladd(tape[Int(args[j])], tape[Int(args[j + 1])], acc)
                j += 2
            end
            e = Int(sp.i2)
            while j < e
                acc = op_muladd(p0[p0_off + Int(args[j])], tape[Int(args[j + 1])], acc)
                j += 2
            end
            e = Int(sp.i3)
            while j < e
                acc = op_muladd(scalars[Int(args[j])], tape[Int(args[j + 1])], acc)
                j += 2
            end
        end
        if j < Int(sp.i6)
            e = Int(sp.i4)
            while j < e
                acc = op_submul(tape[Int(args[j])], tape[Int(args[j + 1])], acc)
                j += 2
            end
            e = Int(sp.i5)
            while j < e
                acc = op_submul(p0[p0_off + Int(args[j])], tape[Int(args[j + 1])], acc)
                j += 2
            end
            e = Int(sp.i6)
            while j < e
                acc = op_submul(scalars[Int(args[j])], tape[Int(args[j + 1])], acc)
                j += 2
            end
        end
        if j < Int(sp.i12)
            e = Int(sp.i7)
            while j < e
                acc = op_add(acc, tape[Int(args[j])])
                j += 1
            end
            e = Int(sp.i8)
            while j < e
                acc = op_add(acc, p0[p0_off + Int(args[j])])
                j += 1
            end
            e = Int(sp.i9)
            while j < e
                acc = op_add(acc, scalars[Int(args[j])])
                j += 1
            end
            e = Int(sp.i10)
            while j < e
                acc = op_sub(acc, tape[Int(args[j])])
                j += 1
            end
            e = Int(sp.i11)
            while j < e
                acc = op_sub(acc, p0[p0_off + Int(args[j])])
                j += 1
            end
            e = Int(sp.i12)
            while j < e
                acc = op_sub(acc, scalars[Int(args[j])])
                j += 1
            end
        end
        acc
    end
end

@noinline function _exec_lin_dot_run!(
        tape::Matrix{T}, instructions::Vector{LinTaylorInstr},
        p0::Vector{T}, p0_off::Int, scalars::Vector{ComplexF64},
        dot_specs::Vector{_LinDotSpec}, dot_args::Vector{Int32},
        lo::Int, hi::Int, row_hi::Int,
    ) where {T <: _BatchScalar}
    @inbounds for k in lo:hi
        instr = instructions[k]
        o = Int(instr.output)
        tape[row_hi + 4 * (o - 1)] = _exec_lin_dot(
            tape, p0, p0_off, scalars, dot_args,
            dot_specs[Int(instr.input[1])]
        )
    end
    return nothing
end

@noinline function _exec_lin_dot2_run!(
        tape::Matrix{T}, instructions::Vector{LinTaylorInstr},
        p0::Vector{T}, p0_off::Int, scalars::Vector{ComplexF64},
        dot_specs::Vector{_LinDotSpec}, dot_args::Vector{Int32},
        lo::Int, hi::Int, row_lo::Int,
    ) where {T <: _BatchScalar}
    @inbounds for k in lo:hi
        instr = instructions[k]
        o = Int(instr.output)
        base = row_lo + 4 * (o - 1)
        tape[base] = _exec_lin_dot(
            tape, p0, p0_off, scalars, dot_args,
            dot_specs[Int(instr.input[1])]
        )
        tape[base + 1] = _exec_lin_dot(
            tape, p0, p0_off, scalars, dot_args,
            dot_specs[Int(instr.input[2])]
        )
    end
    return nothing
end

@noinline function _exec_lin_dot2_acc_run!(
        tape::Matrix{T}, instructions::Vector{LinTaylorInstr},
        p0::Vector{T}, p0_off::Int, scalars::Vector{ComplexF64},
        dot_specs::Vector{_LinDotSpec}, dot_args::Vector{Int32},
        lo::Int, hi::Int, row_lo::Int,
    ) where {T <: _BatchScalar}
    @inbounds for k in lo:hi
        instr = instructions[k]
        o = Int(instr.output)
        base = row_lo + 4 * (o - 1)
        tape[base] = op_add(
            tape[base],
            _exec_lin_dot(tape, p0, p0_off, scalars, dot_args, dot_specs[Int(instr.input[1])])
        )
        tape[base + 1] = _exec_lin_dot(
            tape, p0, p0_off, scalars, dot_args,
            dot_specs[Int(instr.input[2])]
        )
    end
    return nothing
end

@noinline function _exec_lin_dot2_ppair_run!(
        tape::Matrix{T}, instructions::Vector{LinTaylorInstr},
        p0::Vector{T}, p0_off::Int, scalars::Vector{ComplexF64},
        args::Vector{Int32}, lo::Int, hi::Int, row_lo::Int, nc::Int, ::Val{ACC},
    ) where {T <: _BatchScalar, ACC}
    z = zero(T)
    @inbounds for k in lo:hi
        instr = instructions[k]
        o = Int(instr.output)
        base = row_lo + 4 * (o - 1)
        p_lo = Int(instr.input[1])
        p_mid = Int(instr.input[2])
        p_hi = Int(instr.input[3])
        init_pi = Int(instr.input[4])
        if init_pi > 0
            pinit = p0[p0_off + init_pi]
            acc_lo = ACC ? op_add(tape[base], pinit) : pinit
            acc_hi = T(scalars[nc + init_pi])
        elseif init_pi < 0
            pi0 = -init_pi
            pinit = p0[p0_off + pi0]
            acc_lo = ACC ? op_sub(tape[base], pinit) : op_neg(pinit)
            acc_hi = T(-scalars[nc + pi0])
        else
            acc_lo = ACC ? tape[base] : z
            acc_hi = z
        end
        j = p_lo
        while j < p_mid
            pi = Int(args[j])
            v = tape[Int(args[j + 1])]
            acc_lo = op_muladd(p0[p0_off + pi], v, acc_lo)
            acc_hi = op_muladd(scalars[nc + pi], v, acc_hi)
            j += 2
        end
        while j < p_hi
            pi = Int(args[j])
            v = tape[Int(args[j + 1])]
            acc_lo = op_submul(p0[p0_off + pi], v, acc_lo)
            acc_hi = op_submul(scalars[nc + pi], v, acc_hi)
            j += 2
        end
        tape[base] = acc_lo
        tape[base + 1] = acc_hi
    end
    return nothing
end

@noinline function _exec_lin_dot2_arc_ppair_run!(
        tape::Matrix{T}, instructions::Vector{LinTaylorInstr},
        p01::Vector{T}, scalars::Vector{ComplexF64},
        args::Vector{Int32}, lo::Int, hi::Int, row_lo::Int, nc::Int, ::Val{ACC},
    ) where {T <: _BatchScalar, ACC}
    z = zero(T)
    np = length(scalars) - nc
    @inbounds for k in lo:hi
        instr = instructions[k]
        o = Int(instr.output)
        base = row_lo + 4 * (o - 1)
        p_lo = Int(instr.input[1])
        p_mid = Int(instr.input[2])
        p_hi = Int(instr.input[3])
        init_pi = Int(instr.input[4])
        if ACC
            acc_lo = tape[base]
            acc_hi = if init_pi > 0
                T(scalars[nc + init_pi])
            elseif init_pi < 0
                T(-scalars[nc - init_pi])
            else
                z
            end
            j = p_lo
            while j < p_mid
                pi = Int(args[j])
                vi = Int(args[j + 1])
                v = tape[vi]
                vp = tape[vi - 1]
                acc_lo = op_muladd(p01[pi], v, acc_lo)
                acc_hi = op_muladd(p01[np + pi], v, acc_hi)
                acc_hi = op_muladd(scalars[nc + pi], vp, acc_hi)
                j += 2
            end
            while j < p_hi
                pi = Int(args[j])
                vi = Int(args[j + 1])
                v = tape[vi]
                vp = tape[vi - 1]
                acc_lo = op_submul(p01[pi], v, acc_lo)
                acc_hi = op_submul(p01[np + pi], v, acc_hi)
                acc_hi = op_submul(scalars[nc + pi], vp, acc_hi)
                j += 2
            end
        else
            if init_pi > 0
                acc_lo = p01[init_pi]
                acc_hi = p01[np + init_pi]
            elseif init_pi < 0
                pi0 = -init_pi
                acc_lo = op_neg(p01[pi0])
                acc_hi = op_neg(p01[np + pi0])
            else
                acc_lo = z
                acc_hi = z
            end
            j = p_lo
            while j < p_mid
                pi = Int(args[j])
                v = tape[Int(args[j + 1])]
                acc_lo = op_muladd(p01[pi], v, acc_lo)
                acc_hi = op_muladd(p01[np + pi], v, acc_hi)
                j += 2
            end
            while j < p_hi
                pi = Int(args[j])
                v = tape[Int(args[j + 1])]
                acc_lo = op_submul(p01[pi], v, acc_lo)
                acc_hi = op_submul(p01[np + pi], v, acc_hi)
                j += 2
            end
        end
        tape[base] = acc_lo
        tape[base + 1] = acc_hi
    end
    return nothing
end

@noinline function _exec_k1s_inv_run!(
        tape::Matrix{T}, instructions::Vector{LinTaylorInstr}, lo::Int, hi::Int,
    ) where {T <: _BatchScalar}
    @inbounds begin
        k = lo
        while k + 3 <= hi
            ins1 = instructions[k];     i1 = Int(ins1.input[1]); o1 = Int(ins1.output)
            ins2 = instructions[k + 1]; i2 = Int(ins2.input[1]); o2 = Int(ins2.output)
            ins3 = instructions[k + 2]; i3 = Int(ins3.input[1]); o3 = Int(ins3.output)
            ins4 = instructions[k + 3]; i4 = Int(ins4.input[1]); o4 = Int(ins4.output)
            p1 = 1 + 4 * (i1 - 1); q1 = 1 + 4 * (o1 - 1)
            p2 = 1 + 4 * (i2 - 1); q2 = 1 + 4 * (o2 - 1)
            p3 = 1 + 4 * (i3 - 1); q3 = 1 + 4 * (o3 - 1)
            p4 = 1 + 4 * (i4 - 1); q4 = 1 + 4 * (o4 - 1)
            if (i2 != o1) & (i3 != o1) & (i3 != o2) & (i4 != o1) & (i4 != o2) & (i4 != o3)
                r1, r2, r3, r4 = _op_inv4(tape[p1], tape[p2], tape[p3], tape[p4])
                tape[q1] = r1; tape[q2] = r2; tape[q3] = r3; tape[q4] = r4
            else
                tape[q1] = _op_inv_inline(tape[p1])
                tape[q2] = _op_inv_inline(tape[p2])
                tape[q3] = _op_inv_inline(tape[p3])
                tape[q4] = _op_inv_inline(tape[p4])
            end
            k += 4
        end
        while k <= hi
            ins = instructions[k]
            tape[1 + 4 * (Int(ins.output) - 1)] = _op_inv_inline(tape[1 + 4 * (Int(ins.input[1]) - 1)])
            k += 1
        end
    end
    return nothing
end

@noinline function _exec_lin_inv_k1_run!(
        tape::Matrix{T}, instructions::Vector{LinTaylorInstr}, lo::Int, hi::Int,
    ) where {T <: _BatchScalar}
    @inbounds begin
        k = lo
        while k + 3 <= hi
            ins1 = instructions[k];     i1 = Int(ins1.input[1]); o1 = Int(ins1.output)
            ins2 = instructions[k + 1]; i2 = Int(ins2.input[1]); o2 = Int(ins2.output)
            ins3 = instructions[k + 2]; i3 = Int(ins3.input[1]); o3 = Int(ins3.output)
            ins4 = instructions[k + 3]; i4 = Int(ins4.input[1]); o4 = Int(ins4.output)
            p1 = 1 + 4 * (i1 - 1); q1 = 1 + 4 * (o1 - 1)
            p2 = 1 + 4 * (i2 - 1); q2 = 1 + 4 * (o2 - 1)
            p3 = 1 + 4 * (i3 - 1); q3 = 1 + 4 * (o3 - 1)
            p4 = 1 + 4 * (i4 - 1); q4 = 1 + 4 * (o4 - 1)
            if (i2 != o1) & (i3 != o1) & (i3 != o2) & (i4 != o1) & (i4 != o2) & (i4 != o3)
                y1, y2, y3, y4 = _op_inv4(tape[p1], tape[p2], tape[p3], tape[p4])
                tape[q1] = y1; tape[q1 + 1] = op_mul(op_neg(op_mul(y1, tape[p1 + 1])), y1)
                tape[q2] = y2; tape[q2 + 1] = op_mul(op_neg(op_mul(y2, tape[p2 + 1])), y2)
                tape[q3] = y3; tape[q3 + 1] = op_mul(op_neg(op_mul(y3, tape[p3 + 1])), y3)
                tape[q4] = y4; tape[q4 + 1] = op_mul(op_neg(op_mul(y4, tape[p4 + 1])), y4)
            else
                for (p, q) in ((p1, q1), (p2, q2), (p3, q3), (p4, q4))
                    y0 = _op_inv_inline(tape[p])
                    tape[q] = y0
                    tape[q + 1] = op_mul(op_neg(op_mul(y0, tape[p + 1])), y0)
                end
            end
            k += 4
        end
        while k <= hi
            ins = instructions[k]
            p = 1 + 4 * (Int(ins.input[1]) - 1)
            q = 1 + 4 * (Int(ins.output) - 1)
            y0 = _op_inv_inline(tape[p])
            tape[q] = y0
            tape[q + 1] = op_mul(op_neg(op_mul(y0, tape[p + 1])), y0)
            k += 1
        end
    end
    return nothing
end

# Zero-division incremental `OP_INV` Taylor recurrence at K = 2 (`y0` already on tape[1, o]).
@noinline function _exec_lin_inv_k2_run!(
        tape::Matrix{T}, instructions::Vector{LinTaylorInstr}, lo::Int, hi::Int, ::Val{D1},
    ) where {T <: _BatchScalar, D1}
    @inbounds for k in lo:hi
        ins = instructions[k]
        p = 1 + 4 * (Int(ins.input[1]) - 1)
        q = 1 + 4 * (Int(ins.output) - 1)
        y0 = tape[q]
        x1 = tape[p + 1]
        y1 = op_mul(op_neg(op_mul(y0, x1)), y0)
        y2 = if D1 == 1
            op_mul(op_neg(op_mul(y1, x1)), y0)
        else
            op_mul(op_neg(op_mulmuladd(y0, tape[p + 2], y1, x1)), y0)
        end
        tape[q + 1] = y1
        tape[q + 2] = y2
    end
    return nothing
end

# Zero-division incremental `OP_INV` Taylor recurrence at K = 3 (`y0, y1` already on tape[1:2, o]).
@noinline function _exec_lin_inv_k3_run!(
        tape::Matrix{T}, instructions::Vector{LinTaylorInstr}, lo::Int, hi::Int, ::Val{D1},
    ) where {T <: _BatchScalar, D1}
    @inbounds for k in lo:hi
        ins = instructions[k]
        p = 1 + 4 * (Int(ins.input[1]) - 1)
        q = 1 + 4 * (Int(ins.output) - 1)
        y0 = tape[q]
        y1 = tape[q + 1]
        x1 = tape[p + 1]
        if D1 == 1
            y2 = op_mul(op_neg(op_mul(y1, x1)), y0)
            y3 = op_mul(op_neg(op_mul(y2, x1)), y0)
        elseif D1 == 2
            x2 = tape[p + 2]
            y2 = op_mul(op_neg(op_mulmuladd(y0, x2, y1, x1)), y0)
            y3 = op_mul(op_neg(op_mulmuladd(y1, x2, y2, x1)), y0)
        else
            x2 = tape[p + 2]
            x3 = tape[p + 3]
            y2 = op_mul(op_neg(op_mulmuladd(y0, x2, y1, x1)), y0)
            y3 = op_mul(op_neg(op_muladd(y0, x3, op_mulmuladd(y1, x2, y2, x1))), y0)
        end
        tape[q + 2] = y2
        tape[q + 3] = y3
    end
    return nothing
end

# Compile-time AST generator for `execute_linear_k1!`, `execute_linear_k2!`, `execute_linear_k3!`
# (5-row general `TaylorTape`) and `execute_linear_k1_4!`, `execute_linear_k2_4!`, `execute_linear_k3_4!`
# (4-row `ComplexVec` batch predictor tape). Uses fused `op_mulmuladd` product trees,
# 2-lane NEON (`ComplexVec{2}`) fused `lo + hi` updates for shared-read `!high_only` ops (zero
# stack spills + half the L1 loads), `_LIN_DOT`/`_LIN_DOT2` for flattened sum-of-products trees,
# and precomputed RLE `(stop, code)` runs for counted inner loops.
let
    arg_syms = (:a₁, :a₂, :a₃, :a₄)

    # Fused-tree product combiner: uses `op_mulmuladd` (which maps to fused 4-product
    # `_dd_dot4`/`_qdp_sum4` in DD/QD, higher ILP on SIMD, and bit-exact upstream rounding).
    function emit_prod_tree(pairs::Vector{Tuple{Any, Any}})
        n = length(pairs)
        n == 0 && return nothing
        n == 1 && return :(op_mul($(pairs[1][1]), $(pairs[1][2])))
        n == 2 && return :(op_mulmuladd($(pairs[1][1]), $(pairs[1][2]), $(pairs[2][1]), $(pairs[2][2])))
        n == 3 && return :(
            op_muladd(
                $(pairs[1][1]), $(pairs[1][2]),
                op_mulmuladd($(pairs[2][1]), $(pairs[2][2]), $(pairs[3][1]), $(pairs[3][2]))
            )
        )
        return :(
            op_add(
                op_mulmuladd($(pairs[1][1]), $(pairs[1][2]), $(pairs[2][1]), $(pairs[2][2])),
                op_mulmuladd($(pairs[3][1]), $(pairs[3][2]), $(pairs[4][1]), $(pairs[4][2]))
            )
        )
    end

    function emit_lin_comb_tree(p_pairs, q_pairs, c_expr, op::OpType)
        if op === OP_MUL
            return emit_prod_tree(p_pairs)
        elseif op === OP_MULADD
            c_expr === nothing && return emit_prod_tree(p_pairs)
            isempty(p_pairs) && return c_expr
            length(p_pairs) == 1 && return :(op_muladd($(p_pairs[1][1]), $(p_pairs[1][2]), $c_expr))
            return :(op_add($(emit_prod_tree(p_pairs)), $c_expr))
        elseif op === OP_MULSUB
            c_expr === nothing && return emit_prod_tree(p_pairs)
            isempty(p_pairs) && return :(op_neg($c_expr))
            length(p_pairs) == 1 && return :(op_mulsub($(p_pairs[1][1]), $(p_pairs[1][2]), $c_expr))
            return :(op_sub($(emit_prod_tree(p_pairs)), $c_expr))
        elseif op === OP_SUBMUL # c - a*b
            c_expr === nothing && return isempty(p_pairs) ? nothing : :(op_neg($(emit_prod_tree(p_pairs))))
            isempty(p_pairs) && return c_expr
            length(p_pairs) == 1 && return :(op_submul($(p_pairs[1][1]), $(p_pairs[1][2]), $c_expr))
            return :(op_sub($c_expr, $(emit_prod_tree(p_pairs))))
        elseif op === OP_MULMULADD
            isempty(q_pairs) && return emit_prod_tree(p_pairs)
            isempty(p_pairs) && return emit_prod_tree(q_pairs)
            (length(p_pairs) == 1 && length(q_pairs) == 1) &&
                return :(op_mulmuladd($(p_pairs[1][1]), $(p_pairs[1][2]), $(q_pairs[1][1]), $(q_pairs[1][2])))
            return :(op_add($(emit_prod_tree(p_pairs)), $(emit_prod_tree(q_pairs))))
        else # OP_MULMULSUB
            isempty(q_pairs) && return emit_prod_tree(p_pairs)
            isempty(p_pairs) && return :(op_neg($(emit_prod_tree(q_pairs))))
            (length(p_pairs) == 1 && length(q_pairs) == 1) &&
                return :(op_mulmulsub($(p_pairs[1][1]), $(p_pairs[1][2]), $(q_pairs[1][1]), $(q_pairs[1][2])))
            return :(op_sub($(emit_prod_tree(p_pairs)), $(emit_prod_tree(q_pairs))))
        end
    end

    # Generate a two-row update or only the highest coefficient for the predictor.
    function emit_case(
            K::Int, op::OpType, bounds::Tuple, high_only::Bool, stride::Int,
            hoist_reads::Bool, allow_2lane::Bool = false, prune_zero::Bool = false
        )
        reads = Dict{Tuple{Int, Int}, Int}()
        function use(slot::Int, deg::Int)
            reads[(slot, deg)] = get(reads, (slot, deg), 0) + 1
            return Symbol(:_t_, slot, :_, deg)
        end
        function row_rhs(m::Int)
            if op === OP_IDENTITY
                return use(1, m)
            elseif op === OP_NEG
                return :(op_neg($(use(1, m))))
            elseif op === OP_ADD
                (m > bounds[1] && m > bounds[2]) && return :_z_val
                m > bounds[1] && return use(2, m)
                m > bounds[2] && return use(1, m)
                return :(op_add($(use(1, m)), $(use(2, m))))
            elseif op === OP_SUB
                if prune_zero
                    (m > bounds[1] && m > bounds[2]) && return :_z_val
                    m > bounds[1] && return :(op_neg($(use(2, m))))
                    m > bounds[2] && return use(1, m)
                end
                return :(op_sub($(use(1, m)), $(use(2, m))))
            elseif op === OP_ADD3
                if prune_zero
                    terms = [use(j, m) for j in 1:3 if m <= bounds[j]]
                    isempty(terms) && return :_z_val
                    length(terms) == 1 && return terms[1]
                    length(terms) == 2 && return :(op_add($(terms[1]), $(terms[2])))
                end
                return :(op_add3($(use(1, m)), $(use(2, m)), $(use(3, m))))
            elseif op === OP_ADD4
                if prune_zero
                    terms = [use(j, m) for j in 1:4 if m <= bounds[j]]
                    isempty(terms) && return :_z_val
                    length(terms) == 1 && return terms[1]
                    length(terms) == 2 && return :(op_add($(terms[1]), $(terms[2])))
                    length(terms) == 3 && return :(op_add3($(terms[1]), $(terms[2]), $(terms[3])))
                end
                return :(op_add4($(use(1, m)), $(use(2, m)), $(use(3, m)), $(use(4, m))))
            elseif op === OP_SQR
                da = bounds[1]
                off = Tuple{Any, Any}[]
                diag = nothing
                for i in 0:(m ÷ 2)
                    j = m - i
                    (i <= da && j <= da) || continue
                    if i == j
                        diag = :(op_sqr($(use(1, i))))
                    else
                        xi = use(1, i)
                        push!(
                            off, (
                                :(
                                    let _s = $xi
                                        op_add(_s, _s)
                                    end
                                ), use(1, j),
                            )
                        )
                    end
                end
                if diag === nothing
                    return emit_prod_tree(off)
                elseif isempty(off)
                    return diag
                else
                    return :(op_muladd($(off[1][1]), $(off[1][2]), $diag))
                end
            else
                da, db = bounds[1], bounds[2]
                p_pairs = Tuple{Any, Any}[(use(1, i), use(2, m - i)) for i in 0:m if i <= da && (m - i) <= db]
                q_pairs = Tuple{Any, Any}[]
                c_expr = nothing
                if op === OP_MULMULADD || op === OP_MULMULSUB
                    dc, dd = bounds[3], bounds[4]
                    q_pairs = Tuple{Any, Any}[(use(3, i), use(4, m - i)) for i in 0:m if i <= dc && (m - i) <= dd]
                elseif op === OP_MULADD || op === OP_MULSUB || op === OP_SUBMUL
                    m <= bounds[3] && (c_expr = use(3, m))
                end
                return emit_lin_comb_tree(p_pairs, q_pairs, c_expr, op)
            end
        end

        e_lo = high_only ? nothing : row_rhs(K - 1)
        e_hi = row_rhs(K)

        # Process two lanes at a time so operands shared between rows K and K+1
        # can stay in registers for both updates.
        n_shared = count(>(1), values(reads))
        if allow_2lane && !WASM_BUILD && !high_only && e_lo !== nothing && 1 <= n_shared <= 10
            inlines2 = Dict{Symbol, Any}(:_z_val => :(zero(ComplexVec2)))
            preludes2 = Expr[]
            for ((slot, deg), cnt) in sort!(collect(reads))
                sym = Symbol(:_t_, slot, :_, deg)
                texpr = :(_load_cv2(p_tape, $(deg + 1) + $stride * ($(arg_syms[slot]) - 1), hoff))
                if cnt == 1
                    inlines2[sym] = texpr
                else
                    push!(preludes2, :($sym = $texpr))
                end
            end
            subst2(x) = x isa Symbol ? get(inlines2, x, x) :
                x isa Expr ? Expr(x.head, map(subst2, x.args)...) : x
            return quote
                for h in 0:(sizeof(T) ÷ sizeof(ComplexVec2) - 1)
                    hoff = h * 2 * sizeof(Float64)
                    $(preludes2...)
                    _store_cv2(p_tape, $K + $stride * (o - 1), hoff, $(subst2(e_lo)))
                    _store_cv2(p_tape, $(K + 1) + $stride * (o - 1), hoff, $(subst2(e_hi)))
                end
            end
        end

        tape_ref(row, col) = :(tape[$row + $stride * ($col - 1)])

        # For scalar tapes (`hoist_reads = true`), hoist multi-use reads into local vars.
        # Inline SIMD reads to reduce register pressure across both rows.
        inlines = Dict{Symbol, Any}(:_z_val => :(zero(T)))
        preludes = Expr[]
        for ((slot, deg), cnt) in sort!(collect(reads))
            sym = Symbol(:_t_, slot, :_, deg)
            texpr = tape_ref(deg + 1, arg_syms[slot])
            if !hoist_reads || cnt == 1
                inlines[sym] = texpr
            else
                push!(preludes, :($sym = $texpr))
            end
        end
        subst(x) = x isa Symbol ? get(inlines, x, x) :
            x isa Expr ? Expr(x.head, map(subst, x.args)...) : x
        return quote
            $(preludes...)
            $(high_only ? nothing : :($(tape_ref(K, :o)) = $(subst(e_lo))))
            $(tape_ref(K + 1, :o)) = $(subst(e_hi))
        end
    end

    function emit_run_loop(rhs)
        return quote
            for k in lo:hi
                instr = instructions[k]
                a₁ = Int(instr.input[1]); a₂ = Int(instr.input[2])
                a₃ = Int(instr.input[3]); a₄ = Int(instr.input[4])
                o = Int(instr.output)
                $rhs
            end
        end
    end

    # General 5-row TaylorTape kernels (scalar ComplexF64/DD/QD and 5-row ComplexVec).
    # Top 12 frequency-ordered specs stay inline in the hot loop; ranks 13..end are
    # outlined per run to break LLVM's superlinear cost on giant switches.
    const_hot_cut = 12
    for (K, fname, cold_fname) in (
            (1, :execute_linear_k1!, :_exec_lin_k1_cold!),
            (2, :execute_linear_k2!, :_exec_lin_k2_cold!),
            (3, :execute_linear_k3!, :_exec_lin_k3_cold!),
        )
        specs = _LIN_PASS_SPECS[K]
        n = length(specs)
        @assert n < _LIN_SPECIAL_MIN
        hot_branches = [
            (:(c == $(UInt8(i))), emit_run_loop(emit_case(K, op, b, false, TAYLOR_MAX_ORDER + 1, true)))
                for (i, (op, b)) in enumerate(specs) if i <= const_hot_cut
        ]
        cold_branches = [
            (:(c == $(UInt8(i))), emit_run_loop(emit_case(K, op, b, false, TAYLOR_MAX_ORDER + 1, true)))
                for (i, (op, b)) in enumerate(specs) if i > const_hot_cut
        ]
        fb = emit_run_loop(:(_exec_lin_poly_fallback!(tape, instr.op, a₁, a₂, a₃, a₄, o, Val($K), $(K - 1))))
        @eval @noinline function $cold_fname(
                tape::Matrix{T}, instructions::Vector{LinTaylorInstr},
                lo::Int, hi::Int, c::UInt8
            ) where {T}
            @inbounds $(nested_ifs(cold_branches, fb))
            return nothing
        end
        @eval @noinline function $fname(
                tape::Matrix{T}, instructions::Vector{LinTaylorInstr},
                runs::Vector{Tuple{Int32, UInt8}}
            ) where {T}
            size(tape, 1) == TAYLOR_MAX_ORDER + 1 || throw(DimensionMismatch("invalid Taylor tape stride"))
            lo = 1
            @inbounds for (stop, c) in runs
                hi = Int(stop)
                $(nested_ifs(hot_branches, :($cold_fname(tape, instructions, lo, hi, c))))
                lo = hi + 1
            end
            return tape
        end
    end

    # Dedicated 4-row stride-4 RLE kernel for `k1s_fast` (dot-flattened, zero dead row-2 writes!).
    let k1s_branches = Tuple{Expr, Expr}[]
        push!(
            k1s_branches, (
                :(c == $_LIN_DOT),
                :(_exec_lin_dot_run!(tape, instructions, p0, p0_off, scalars, dot_specs, dot_args, lo, hi, 1)),
            )
        )
        push!(
            k1s_branches, (
                :(c == $_K1S_INV),
                :(_exec_k1s_inv_run!(tape, instructions, lo, hi)),
            )
        )
        for (i, sop) in enumerate(HOT_OPS)
            call = _op_call_expr(sop, k -> :(tape[1 + 4 * ($(arg_syms[k]) - 1)]), :a₂)
            push!(k1s_branches, (:(c == $(UInt8(i))), emit_run_loop(:(tape[1 + 4 * (o - 1)] = $call))))
        end
        @eval @noinline function execute_k1_scalar_4!(
                tape::Matrix{T}, instructions::Vector{LinTaylorInstr},
                runs::Vector{Tuple{Int32, UInt8}},
                p0::Vector{T}, p0_off::Int, scalars::Vector{ComplexF64},
                dot_specs::Vector{_LinDotSpec}, dot_args::Vector{Int32},
                zero_cols::Vector{Int32},
            ) where {T <: _BatchScalar}
            size(tape, 1) == 4 || throw(DimensionMismatch("invalid 4-row Taylor tape stride"))
            lo = 1
            @inbounds for (stop, c) in runs
                hi = Int(stop)
                $(nested_ifs(k1s_branches))
                lo = hi + 1
            end
            if !isempty(zero_cols)
                z = zero(T)
                @inbounds for o in zero_cols
                    tape[2 + 4 * (Int(o) - 1)] = z
                end
            end
            return tape
        end
    end

    # Dedicated 4-row ComplexVec batch predictor kernels (stride 4 = `<< 2`, zero-spill!).
    # All `!needs_lower` polynomial ops are already lowered to `_LIN_DOT`, so no `high_only`
    # duplicate switch is needed; ranks 13..end are outlined per run.
    for (K, fname, cold_fname) in (
            (1, :execute_linear_k1_4!, :_exec_lin_k1_4_cold!),
            (2, :execute_linear_k2_4!, :_exec_lin_k2_4_cold!),
            (3, :execute_linear_k3_4!, :_exec_lin_k3_4_cold!),
        )
        specs = _LIN_PASS_SPECS[K]
        hot_branches = Tuple{Expr, Expr}[]
        dot_body = :(_exec_lin_dot_run!(tape, instructions, p0, p0_off, scalars, dot_specs, dot_args, lo, hi, $(K + 1)))
        dot2_body = :(_exec_lin_dot2_run!(tape, instructions, p0, p0_off, scalars, dot_specs, dot_args, lo, hi, $K))
        dot2_acc_body = :(_exec_lin_dot2_acc_run!(tape, instructions, p0, p0_off, scalars, dot_specs, dot_args, lo, hi, $K))
        dot2_pp_body = :(_exec_lin_dot2_ppair_run!(tape, instructions, p0, p0_off, scalars, dot_args, lo, hi, $K, nc, Val(false)))
        dot2_ppa_body = :(_exec_lin_dot2_ppair_run!(tape, instructions, p0, p0_off, scalars, dot_args, lo, hi, $K, nc, Val(true)))
        dot2_app_body = :(_exec_lin_dot2_arc_ppair_run!(tape, instructions, p0, scalars, dot_args, lo, hi, $K, nc, Val(false)))
        dot2_appa_body = :(_exec_lin_dot2_arc_ppair_run!(tape, instructions, p0, scalars, dot_args, lo, hi, $K, nc, Val(true)))
        push!(hot_branches, (:(c == $_LIN_DOT), dot_body))
        push!(hot_branches, (:(c == $_LIN_DOT2), dot2_body))
        push!(hot_branches, (:(c == $_LIN_DOT2_ACC), dot2_acc_body))
        push!(hot_branches, (:(c == $_LIN_DOT2_PPAIR), dot2_pp_body))
        push!(hot_branches, (:(c == $_LIN_DOT2_PPAIR_ACC), dot2_ppa_body))
        push!(hot_branches, (:(c == $_LIN_DOT2_ARC_PPAIR), dot2_app_body))
        push!(hot_branches, (:(c == $_LIN_DOT2_ARC_PPAIR_ACC), dot2_appa_body))
        if K == 1
            push!(hot_branches, (:(c == $_LIN_INV), :(_exec_lin_inv_k1_run!(tape, instructions, lo, hi))))
        elseif K == 2
            push!(hot_branches, (:(c == $_LIN_INV_D1), :(_exec_lin_inv_k2_run!(tape, instructions, lo, hi, Val(1)))))
            push!(hot_branches, (:(c == $_LIN_INV), :(_exec_lin_inv_k2_run!(tape, instructions, lo, hi, Val(2)))))
        else
            push!(hot_branches, (:(c == $_LIN_INV_D1), :(_exec_lin_inv_k3_run!(tape, instructions, lo, hi, Val(1)))))
            push!(hot_branches, (:(c == $_LIN_INV_D2), :(_exec_lin_inv_k3_run!(tape, instructions, lo, hi, Val(2)))))
            push!(hot_branches, (:(c == $_LIN_INV), :(_exec_lin_inv_k3_run!(tape, instructions, lo, hi, Val(3)))))
        end
        for (i, (op, b)) in enumerate(specs)
            i <= const_hot_cut || continue
            push!(hot_branches, (:(c == $(UInt8(i))), emit_run_loop(emit_case(K, op, b, false, 4, false, true, true))))
        end
        cold_branches = [
            (:(c == $(UInt8(i))), emit_run_loop(emit_case(K, op, b, false, 4, false, true, true)))
                for (i, (op, b)) in enumerate(specs) if i > const_hot_cut
        ]
        fb = emit_run_loop(:(_exec_lin_poly_fallback!(tape, instr.op, a₁, a₂, a₃, a₄, o, Val($K), $(K - 1))))
        @eval @noinline function $cold_fname(
                tape::Matrix{T}, instructions::Vector{LinTaylorInstr},
                lo::Int, hi::Int, c::UInt8
            ) where {T <: _BatchScalar}
            GC.@preserve tape begin
                p_tape = pointer(tape)
                @inbounds $(nested_ifs(cold_branches, fb))
            end
            return nothing
        end
        @eval @noinline function $fname(
                tape::Matrix{T}, instructions::Vector{LinTaylorInstr},
                runs::Vector{Tuple{Int32, UInt8}},
                p0::Vector{T}, p0_off::Int, scalars::Vector{ComplexF64},
                dot_specs::Vector{_LinDotSpec}, dot_args::Vector{Int32}, nc::Int
            ) where {T <: _BatchScalar}
            size(tape, 1) == 4 || throw(DimensionMismatch("invalid 4-row Taylor tape stride"))
            lo = 1
            GC.@preserve tape begin
                p_tape = pointer(tape)
                @inbounds for (stop, c) in runs
                    hi = Int(stop)
                    $(nested_ifs(hot_branches, :($cold_fname(tape, instructions, lo, hi, c))))
                    lo = hi + 1
                end
            end
            return tape
        end
    end

    function emit_cauchy_chain(p_pairs, acc, sub::Bool)
        for (a, b) in p_pairs
            if acc === nothing
                acc = sub ? :(op_neg(op_mul($a, $b))) : :(op_mul($a, $b))
            else
                acc = sub ? :(op_submul($a, $b, $acc)) : :(op_muladd($a, $b, $acc))
            end
        end
        return acc
    end

    # Direct 2-row `_execute_taylor_pair!` for curved-arc and incremental passes K = 1..3.
    # Emits only row `K` (when `!high_only`) and row `K+1` directly using the same Cauchy
    # `op_muladd`/`op_submul` chain as `taylor.jl` (bit-exact parity with
    # `execute_taylor_tape_poly!`, zero `TruncatedTaylorSeries` tuple construction), and
    # slices `_BatchScalar` tapes into 2-lane `ComplexVec2` updates to cut IR ~8x and
    # eliminate register spills.
    function emit_pair_update(K::Int, op::OpType, bounds::Tuple, is_batch::Bool)
        function build_rows(high_only::Bool)
            reads = Dict{Tuple{Int, Int}, Int}()
            function use(slot::Int, deg::Int)
                reads[(slot, deg)] = get(reads, (slot, deg), 0) + 1
                return Symbol(:_t_, slot, :_, deg)
            end
            function row_rhs(m::Int)
                if op === OP_IDENTITY
                    return use(1, m)
                elseif op === OP_NEG
                    return :(op_neg($(use(1, m))))
                elseif op === OP_ADD
                    return :(op_add($(use(1, m)), $(use(2, m))))
                elseif op === OP_SUB
                    return :(op_sub($(use(1, m)), $(use(2, m))))
                elseif op === OP_ADD3
                    return :(op_add3($(use(1, m)), $(use(2, m)), $(use(3, m))))
                elseif op === OP_ADD4
                    return :(op_add4($(use(1, m)), $(use(2, m)), $(use(3, m)), $(use(4, m))))
                elseif op === OP_SQR
                    if m == 0
                        return :(op_sqr($(use(1, 0))))
                    elseif m == 1
                        return :(
                            let _p = op_mul($(use(1, 0)), $(use(1, 1)))
                                op_add(_p, _p)
                            end
                        )
                    elseif m == 2
                        return :(op_muladd(2, op_mul($(use(1, 0)), $(use(1, 2))), op_sqr($(use(1, 1)))))
                    else
                        return :(
                            let _p = op_muladd($(use(1, 1)), $(use(1, 2)), op_mul($(use(1, 0)), $(use(1, 3))))
                                op_add(_p, _p)
                            end
                        )
                    end
                else
                    da, db = bounds[1], bounds[2]
                    p_pairs = Tuple{Any, Any}[(use(1, i), use(2, m - i)) for i in 0:m if i <= da && (m - i) <= db]
                    if op === OP_MUL
                        return emit_cauchy_chain(p_pairs, nothing, false)
                    elseif op === OP_MULADD
                        acc = m <= bounds[3] ? use(3, m) : nothing
                        return emit_cauchy_chain(p_pairs, acc, false)
                    elseif op === OP_MULSUB
                        acc = m <= bounds[3] ? :(op_neg($(use(3, m)))) : nothing
                        return emit_cauchy_chain(p_pairs, acc, false)
                    elseif op === OP_SUBMUL
                        acc = m <= bounds[3] ? use(3, m) : nothing
                        return emit_cauchy_chain(p_pairs, acc, true)
                    else # OP_MULMULADD || OP_MULMULSUB
                        dc, dd = bounds[3], bounds[4]
                        q_pairs = Tuple{Any, Any}[(use(3, i), use(4, m - i)) for i in 0:m if i <= dc && (m - i) <= dd]
                        acc = emit_cauchy_chain(p_pairs, nothing, false)
                        return emit_cauchy_chain(q_pairs, acc, op === OP_MULMULSUB)
                    end
                end
            end

            e_lo = high_only ? nothing : row_rhs(K - 1)
            e_hi = row_rhs(K)

            if is_batch && !WASM_BUILD && op !== OP_IDENTITY
                inlines2 = Dict{Symbol, Any}()
                preludes2 = Expr[]
                for ((slot, deg), cnt) in sort!(collect(reads))
                    sym = Symbol(:_t_, slot, :_, deg)
                    texpr = :(_load_cv2(p_tape, $(deg + 1) + stride * ($(arg_syms[slot]) - 1), hoff))
                    if cnt == 1
                        inlines2[sym] = texpr
                    else
                        push!(preludes2, :($sym = $texpr))
                    end
                end
                subst2(x) = x isa Symbol ? get(inlines2, x, x) :
                    x isa Expr ? Expr(x.head, map(subst2, x.args)...) : x
                return quote
                    for h in 0:(sizeof(T) ÷ sizeof(ComplexVec2) - 1)
                        hoff = h * 2 * sizeof(Float64)
                        $(preludes2...)
                        $(high_only ? nothing : :(_store_cv2(p_tape, $K + stride * (o - 1), hoff, $(subst2(e_lo)))))
                        _store_cv2(p_tape, $(K + 1) + stride * (o - 1), hoff, $(subst2(e_hi)))
                    end
                end
            end

            inlines = Dict{Symbol, Any}()
            preludes = Expr[]
            for ((slot, deg), cnt) in sort!(collect(reads))
                sym = Symbol(:_t_, slot, :_, deg)
                texpr = :(tape[$(deg + 1), $(arg_syms[slot])])
                if is_batch || cnt == 1
                    inlines[sym] = texpr
                else
                    push!(preludes, :($sym = $texpr))
                end
            end
            subst(x) = x isa Symbol ? get(inlines, x, x) :
                x isa Expr ? Expr(x.head, map(subst, x.args)...) : x
            return quote
                $(preludes...)
                $(high_only ? nothing : :(tape[$K, o] = $(subst(e_lo))))
                tape[$(K + 1), o] = $(subst(e_hi))
            end
        end

        return quote
            if high_only
                $(build_rows(true))
            else
                $(build_rows(false))
            end
        end
    end

    function emit_pair_branches(K::Int, is_batch::Bool)
        return map(collect(HOT_OPS)) do op
            rhs = if op === OP_POW_INT
                :(_exec_taylor_pow_int!(tape, a₁, a₂, o, Val($K), high_only ? $K : $(K - 1)))
            elseif op in (OP_CB, OP_MUL3, OP_MUL4)
                :(_exec_lin_poly_fallback!(tape, $op, a₁, a₂, a₃, a₄, o, Val($K), high_only ? $K : $(K - 1)))
            elseif op === OP_MUL
                quote
                    if a₁ <= scalar_end
                        $(emit_pair_update(K, OP_MUL, (0, K, 0, 0), is_batch))
                    elseif a₂ <= scalar_end
                        $(emit_pair_update(K, OP_MUL, (K, 0, 0, 0), is_batch))
                    else
                        $(emit_pair_update(K, OP_MUL, (K, K, 0, 0), is_batch))
                    end
                end
            elseif op in (OP_MULADD, OP_MULSUB, OP_SUBMUL)
                quote
                    if a₁ <= scalar_end
                        $(emit_pair_update(K, op, (0, K, K, 0), is_batch))
                    else
                        $(emit_pair_update(K, op, (K, K, K, 0), is_batch))
                    end
                end
            elseif op in (OP_MULMULADD, OP_MULMULSUB)
                quote
                    if a₁ <= scalar_end && a₃ <= scalar_end
                        $(emit_pair_update(K, op, (0, K, 0, K), is_batch))
                    else
                        $(emit_pair_update(K, op, (K, K, K, K), is_batch))
                    end
                end
            else
                emit_pair_update(K, op, (K, K, K, K), is_batch)
            end
            (
                :(op == $op), quote
                    while true
                        instr = instructions[k += 1]
                        a₁ = Int(instr.input[1]); a₂ = Int(instr.input[2])
                        a₃ = Int(instr.input[3]); a₄ = Int(instr.input[4])
                        o = Int(instr.output)
                        $rhs
                        instructions[k + 1].op == $op || break
                    end
                end,
            )
        end
    end

    for K in 1:3
        @eval @noinline function _execute_taylor_pair!(
                tape::Matrix{T}, instructions::Vector{Instruction}, ::Val{$K}, scalar_end::Int,
                high_only::Bool = false,
            ) where {T}
            k = 0
            @inbounds while true
                op = instructions[k + 1].op
                $(nested_ifs(emit_pair_branches(K, false), :(break)))
            end
            return tape
        end
        if !WASM_BUILD
            @eval @noinline function _execute_taylor_pair!(
                    tape::Matrix{T}, instructions::Vector{Instruction}, ::Val{$K}, scalar_end::Int,
                    high_only::Bool = false,
                ) where {T <: _BatchScalar}
                stride = size(tape, 1)
                k = 0
                GC.@preserve tape begin
                    p_tape = pointer(tape)
                    @inbounds while true
                        op = instructions[k + 1].op
                        $(nested_ifs(emit_pair_branches(K, true), :(break)))
                    end
                end
                return tape
            end
        end
    end
end

# Only inline compact 1/2-arg polynomial ops into `execute_taylor_tape!`; ops that are
# already `@noinline` (3/4-arg at K >= 2, cb/mul3/mul4, div/inv, transcendentals) are called
# directly without double-trampolining via `_taylor_op_invoke`.
const _FAST_TAYLOR_OPS = (OP_IDENTITY, OP_NEG, OP_ADD, OP_SUB, OP_MUL, OP_SQR)

let
    series(a) = :(_tape_series(tape, $a, V))
    scalar(a) = :(tape[1, $a])
    args = (:a₁, :a₂, :a₃, :a₄)
    function mk_call(f, op, n, scalar_mask, do_inline)
        cargs = ((scalar_mask & (1 << (j - 1))) != 0 ? scalar(args[j]) : series(args[j]) for j in 1:n)
        if do_inline
            return :(@inline $f(V, $(cargs...)))
        elseif op in _FAST_TAYLOR_OPS
            return :(_taylor_op_invoke($f, V, $(cargs...)))
        else
            return :($f(V, $(cargs...)))
        end
    end
    function mk_branches(ops, specialize_f64::Bool)
        return map(ops) do op
            if op === OP_POW_INT
                return (
                    :(op == $op),
                    :(_exec_taylor_pow_int!(tape, a₁, a₂, o, V, L)),
                )
            end
            f = taylor_op_call(op)
            n = arity(op)
            do_inline = specialize_f64 && (op in _FAST_TAYLOR_OPS)
            r = if !do_inline || n == 1
                mk_call(f, op, n, 0, do_inline)
            else
                nested_ifs(
                    [(:($(args[j]) ≤ scalar_end), mk_call(f, op, n, 1 << (j - 1), true)) for j in 1:n],
                    mk_call(f, op, n, 0, true)
                )
            end
            (
                :(op == $op), quote
                    r = $r; _store_taylor!(tape, o, r.val, L, V)
                end,
            )
        end
    end

    for (fname, ops) in (
            (:execute_taylor_tape_poly!, collect(HOT_OPS)),
            (:execute_taylor_tape!, ordered_ops()),
        )
        for (sig, br) in (
                (:(tape::Matrix{ComplexF64}), mk_branches(ops, true)),
                (:tape, mk_branches(ops, false)),
            )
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
                return tape
            end
        end
    end
end

@noinline function _exec_taylor_tape_full!(
        I::TaylorTape{T},
        ::Val{K},
        is_inc::Bool,
        p_or_t_taylor::Bool,
    ) where {T, K}
    seq = I.sequence
    scalar_end = p_or_t_taylor ? last(seq.constants_range) : last(seq.parameters_range)
    L = is_inc ? (K - 1) : 0
    execute_taylor_tape!(I.tape, I.instructions, Val(K), L, scalar_end)
    return nothing
end

@noinline function _run_linear_taylor!(
        ::Val{K},
        I::TaylorTape{T},
        x::TaylorVector{K},
        t,
        p,
        incremental::Bool,
    ) where {K, T}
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
                for k in 1:K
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
            @cold _exec_taylor_tape_full!(I, Val(K), false, p_or_t_taylor)
        else
            @inbounds for (i, j) in enumerate(vars)
                tape[K, j] = xd[K, i]; tape[K + 1, j] = z
            end
            @inbounds for j in seq.parameters_range
                tape[K + 1, j] = z
            end
            !isnothing(ti) && (@inbounds tape[K + 1, ti] = z)
            @cold _exec_taylor_tape_full!(I, Val(K), true, p_or_t_taylor)
        end
        return nothing
    end
    if K == 1 || !incremental || I.dirty_high[]
        I.slope_tag[] = (UInt(0), 0)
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
            @inbounds begin
                tape[1, ti] = t[1]; tape[2, ti] = t[2]
            end
        end
        execute_scalar_k1_poly!(tape, I.lin_k1_scalar)
        execute_linear_k1!(tape, I.lin_k1_mixed, I.lin_runs[1])
        if K >= 2
            @inbounds for (i, j) in enumerate(vars)
                tape[2, j] = xd[2, i]; tape[3, j] = z
            end
            execute_linear_k2!(tape, I.lin_k2, I.lin_runs[2])
        end
        if K >= 3
            @inbounds for (i, j) in enumerate(vars)
                tape[3, j] = xd[3, i]; tape[4, j] = z
            end
            execute_linear_k3!(tape, I.lin_k3, I.lin_runs[3])
        end
    elseif K == 2
        @inbounds for (i, j) in enumerate(vars)
            tape[2, j] = xd[2, i]; tape[3, j] = z
        end
        execute_linear_k2!(tape, I.lin_k2, I.lin_runs[2])
    else # K == 3
        @inbounds for (i, j) in enumerate(vars)
            tape[3, j] = xd[3, i]; tape[4, j] = z
        end
        execute_linear_k3!(tape, I.lin_k3, I.lin_runs[3])
    end
    return nothing
end

# Fast batch linear predictor entry point: operates on the compacted 4-row tape
# (variables in `1:nv`), reads `p0` directly from `W.p8`, and keeps uniform chord
# slopes + constants in the tiny L1d-resident `I.pred_scalars::Vector{ComplexF64}`.
function execute_linear_predictor_fast!(
        u::AbstractVector{T},
        ::Val{K},
        I::TaylorTape{T},
        x::TaylorVector{K, T},
        p0::Vector{T},
        p_slope_sc::Vector{ComplexF64},
        slope_tag::Tuple{UInt, Int},
        incremental::Bool,
        p0_off::Int = 0,
    ) where {T <: _BatchScalar, K}
    seq = I.sequence
    tape = I.tape
    nv = length(seq.variables_range)
    z = zero(T)
    xd = x.data
    r1, r2, r3 = I.lin_runs
    ds, da = I.lin_dot_specs, I.lin_dot_args
    sc = I.pred_scalars
    nc = length(seq.constants_range)
    if K == 1 || !incremental || I.dirty_high[]
        if I.dirty_high[]
            nrows = size(tape, 1)
            @inbounds for j in axes(tape, 2)
                tape[2, j] = z; tape[3, j] = z; tape[4, j] = z
                nrows >= 5 && (tape[5, j] = z)
            end
            I.dirty_high[] = false
            I.slope_tag[] = (UInt(0), 0)
        end
        @inbounds for i in 1:nv
            tape[1, i] = xd[1, i]; tape[2, i] = z
        end
        live_p = I.pred_live_params
        if I.slope_tag[] == slope_tag
            @inbounds for (pi, col) in live_p
                tape[1, Int(col)] = p0[p0_off + Int(pi)]
            end
        else
            np = length(seq.parameters_range)
            @inbounds for i in 1:np
                sc[nc + i] = p_slope_sc[i]
            end
            @inbounds for (pi, col) in live_p
                c = Int(col)
                pidx = Int(pi)
                tape[1, c] = p0[p0_off + pidx]
                tape[2, c] = T(p_slope_sc[pidx])
            end
            I.slope_tag[] = slope_tag
        end
        !isempty(I.lin_k1s_runs) && execute_k1_scalar_4!(
            tape, I.lin_k1s_fast, I.lin_k1s_runs,
            p0, p0_off, sc, ds, da, I.lin_k1_zero_cols
        )
        execute_linear_k1_4!(tape, I.lin_k1_mixed, r1, p0, p0_off, sc, ds, da, nc)
        if K >= 2
            @inbounds for i in 1:nv
                tape[2, i] = xd[2, i]; tape[3, i] = z
            end
            execute_linear_k2_4!(tape, I.lin_k2, r2, p0, p0_off, sc, ds, da, nc)
        end
        if K >= 3
            @inbounds for i in 1:nv
                tape[3, i] = xd[3, i]; tape[4, i] = z
            end
            execute_linear_k3_4!(tape, I.lin_k3, r3, p0, p0_off, sc, ds, da, nc)
        end
    elseif K == 2
        @inbounds for i in 1:nv
            tape[2, i] = xd[2, i]; tape[3, i] = z
        end
        execute_linear_k2_4!(tape, I.lin_k2, r2, p0, p0_off, sc, ds, da, nc)
    else # K == 3
        @inbounds for i in 1:nv
            tape[3, i] = xd[3, i]; tape[4, i] = z
        end
        execute_linear_k3_4!(tape, I.lin_k3, r3, p0, p0_off, sc, ds, da, nc)
    end
    outputs = I.outputs
    @inbounds for i in eachindex(outputs)
        o = outputs[i]
        u[i] = o == 0 ? z : tape[K + 1, o]
    end
    return u
end

# Compacted degree-2 quadratic-arc batch predictor (`p(s) = p0 + p1*s + p2*s^2`, `p3 ≡ 0`).
# Reuses the exact 4-row stride-4 kernels with `p01 = [p0; p1]` and chord-constant scalar `p2_sc`.
function execute_arc_predictor_fast!(
        u::AbstractVector{T},
        ::Val{K},
        I::TaylorTape{T},
        x::TaylorVector{K, T},
        p01::Vector{T},
        p2_sc::Vector{ComplexF64},
        slope_tag::Tuple{UInt, Int},
        incremental::Bool,
    ) where {T <: _BatchScalar, K}
    seq = I.sequence
    tape = I.tape
    nv = length(seq.variables_range)
    np = length(seq.parameters_range)
    z = zero(T)
    xd = x.data
    r1, r2, r3 = I.lin_runs
    ds, da = I.lin_dot_specs, I.lin_dot_args
    sc = I.pred_scalars
    nc = length(seq.constants_range)
    if K == 1 || !incremental || I.dirty_high[]
        if I.dirty_high[]
            nrows = size(tape, 1)
            @inbounds for j in axes(tape, 2)
                tape[2, j] = z; tape[3, j] = z; tape[4, j] = z
                nrows >= 5 && (tape[5, j] = z)
            end
            I.dirty_high[] = false
            I.slope_tag[] = (UInt(0), 0)
        end
        @inbounds for i in 1:nv
            tape[1, i] = xd[1, i]; tape[2, i] = z
        end
        live_p = I.pred_live_params
        if I.slope_tag[] != slope_tag
            @inbounds for i in 1:np
                sc[nc + i] = p2_sc[i]
            end
            @inbounds for (pi, col) in live_p
                c = Int(col)
                tape[3, c] = T(p2_sc[Int(pi)])
                tape[4, c] = z
            end
            I.slope_tag[] = slope_tag
        end
        @inbounds for (pi, col) in live_p
            c = Int(col)
            pidx = Int(pi)
            tape[1, c] = p01[pidx]
            tape[2, c] = p01[np + pidx]
        end
        !isempty(I.lin_k1s_runs) && execute_k1_scalar_4!(
            tape, I.lin_k1s_fast, I.lin_k1s_runs,
            p01, 0, sc, ds, da, I.lin_k1_zero_cols
        )
        execute_linear_k1_4!(tape, I.lin_k1_mixed, r1, p01, 0, sc, ds, da, nc)
        if K >= 2
            @inbounds for i in 1:nv
                tape[2, i] = xd[2, i]; tape[3, i] = z
            end
            execute_linear_k2_4!(tape, I.lin_k2, r2, p01, 0, sc, ds, da, nc)
        end
        if K >= 3
            @inbounds for i in 1:nv
                tape[3, i] = xd[3, i]; tape[4, i] = z
            end
            execute_linear_k3_4!(tape, I.lin_k3, r3, p01, 0, sc, ds, da, nc)
        end
    elseif K == 2
        @inbounds for i in 1:nv
            tape[2, i] = xd[2, i]; tape[3, i] = z
        end
        execute_linear_k2_4!(tape, I.lin_k2, r2, p01, 0, sc, ds, da, nc)
    else # K == 3
        @inbounds for i in 1:nv
            tape[3, i] = xd[3, i]; tape[4, i] = z
        end
        execute_linear_k3_4!(tape, I.lin_k3, r3, p01, 0, sc, ds, da, nc)
    end
    outputs = I.outputs
    @inbounds for i in eachindex(outputs)
        o = outputs[i]
        u[i] = o == 0 ? z : tape[K + 1, o]
    end
    return u
end

const _EMPTY_CV2 = ComplexVec2[]
const _EMPTY_CV4 = ComplexVec4[]
const _EMPTY_CV8 = ComplexVec8[]
@inline _empty_batch_vec(::Type{ComplexVec2}) = _EMPTY_CV2
@inline _empty_batch_vec(::Type{ComplexVec4}) = _EMPTY_CV4
@inline _empty_batch_vec(::Type{ComplexVec8}) = _EMPTY_CV8

# Zero-parameter batch linear predictor entry point for `AbstractLinearBlendHomotopy`
# (`TotalDegreeHomotopy`, `MultiHomogeneousHomotopy`, `CoefficientHomotopy`): routes
# `ComplexVec` `F(x)` Taylor passes through the compacted 4-row stride-4 kernels.
function execute_linear_predictor_fast!(
        u::Union{Vector{T}, TaylorVector{4, T}},
        ::Val{K},
        I::TaylorTape{T},
        x::TaylorVector{K, T},
        incremental::Bool,
    ) where {T <: _BatchScalar, K}
    seq = I.sequence
    _check_taylor_bounds(u, seq, x, nothing)
    tape = I.tape
    nv = length(seq.variables_range)
    z = zero(T)
    xd = x.data
    r1, r2, r3 = I.lin_runs
    ds, da = I.lin_dot_specs, I.lin_dot_args
    sc = I.pred_scalars
    nc = length(seq.constants_range)
    p0 = _empty_batch_vec(T)
    if K == 1 || !incremental || I.dirty_high[]
        if I.dirty_high[]
            nrows = size(tape, 1)
            @inbounds for j in axes(tape, 2)
                tape[2, j] = z; tape[3, j] = z; tape[4, j] = z
                nrows >= 5 && (tape[5, j] = z)
            end
            I.dirty_high[] = false
        end
        @inbounds for i in 1:nv
            tape[1, i] = xd[1, i]; tape[2, i] = z
        end
        !isempty(I.lin_k1s_runs) && execute_k1_scalar_4!(
            tape, I.lin_k1s_fast, I.lin_k1s_runs,
            p0, 0, sc, ds, da, I.lin_k1_zero_cols
        )
        !isempty(r1) && execute_linear_k1_4!(tape, I.lin_k1_mixed, r1, p0, 0, sc, ds, da, nc)
        if K >= 2
            @inbounds for i in 1:nv
                tape[2, i] = xd[2, i]; tape[3, i] = z
            end
            !isempty(r2) && execute_linear_k2_4!(tape, I.lin_k2, r2, p0, 0, sc, ds, da, nc)
        end
        if K >= 3
            @inbounds for i in 1:nv
                tape[3, i] = xd[3, i]; tape[4, i] = z
            end
            !isempty(r3) && execute_linear_k3_4!(tape, I.lin_k3, r3, p0, 0, sc, ds, da, nc)
        end
    elseif K == 2
        @inbounds for i in 1:nv
            tape[2, i] = xd[2, i]; tape[3, i] = z
        end
        !isempty(r2) && execute_linear_k2_4!(tape, I.lin_k2, r2, p0, 0, sc, ds, da, nc)
    else # K == 3
        @inbounds for i in 1:nv
            tape[3, i] = xd[3, i]; tape[4, i] = z
        end
        !isempty(r3) && execute_linear_k3_4!(tape, I.lin_k3, r3, p0, 0, sc, ds, da, nc)
    end
    outputs = I.outputs
    if u isa TaylorVector{4, T}
        ud = u.data
        @inbounds for i in eachindex(outputs)
            o = outputs[i]
            if o == 0
                for r in 1:(K + 1)
                    ud[r, i] = z
                end
            else
                for r in 1:(K + 1)
                    ud[r, i] = tape[r, o]
                end
            end
        end
    else
        @inbounds for i in eachindex(outputs)
            o = outputs[i]
            u[i] = o == 0 ? z : tape[K + 1, o]
        end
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
        t::Union{Nothing, Tuple{T, T}},
        p::Union{Nothing, TaylorVector{2, T}, AbstractVector{T}},
    ) where {K, T <: ComplexVec}
    seq = I.sequence
    tape = I.tape
    z = zero(T)
    I.dirty_high[] = true
    p_or_t_taylor = (p isa TaylorVector{2, T} || !isnothing(t))
    scalar_end = p_or_t_taylor ?
        last(seq.constants_range) : last(seq.parameters_range)
    ti = seq.continuation_parameter_index
    @inbounds for k in 0:K
        for (i, j) in enumerate(seq.variables_range)
            tape[k + 1, j] = k < size(xd, 1) ? xd[k + 1, i] : z
        end
        if !isnothing(p)
            for (i, j) in enumerate(seq.parameters_range)
                tape[k + 1, j] = p isa TaylorVector{2, T} ? (k <= 1 ? p.data[k + 1, i] : z) : (k == 0 ? p[i] : z)
            end
        end
        if !isnothing(ti) && !isnothing(t)
            tape[k + 1, ti] = k == 0 ? t[1] : (k == 1 ? t[2] : z)
        end
    end
    if seq.is_poly_ops
        execute_taylor_tape_poly!(tape, I.instructions, Val(K), 0, scalar_end)
    else
        @cold _exec_taylor_tape_full!(I, Val(K), false, p_or_t_taylor)
    end
    return nothing
end

# Dedicated SIMD linear-parameter / linear-t fast path for `ComplexVec`: avoids compiling
# the 6 generic `execute_taylor_tape!` specializations (never reached by the batch tracker).
function execute_taylor!(
        u::Union{Vector{T}, TaylorVector{4, T}},
        ::Val{K},
        I::TaylorTape{T},
        x::TaylorVector{K, T},
        t::Union{Nothing, Tuple{T, T}},
        p::Union{Nothing, TaylorVector{2, T}, AbstractVector{T}},
        incremental::Bool,
        assign_highest_order_only::Bool,
    ) where {K, T <: ComplexVec}
    seq = I.sequence
    tape = I.tape
    _check_taylor_bounds(u, seq, x, p)
    z = zero(T)
    if K > 3
        @cold _execute_taylor_simd_high!(Val(K), I, x.data, t, p)
    else
        _run_linear_taylor!(Val(K), I, x, t, p, incremental)
    end
    if u isa TaylorVector{4, T}
        ud = u.data
        if assign_highest_order_only
            @inbounds for (i, j) in enumerate(I.outputs)
                ud[K + 1, i] = j == 0 ? z : tape[K + 1, j]
            end
        else
            @inbounds for (i, j) in enumerate(I.outputs)
                for r in 1:(K + 1)
                    ud[r, i] = j == 0 ? z : tape[r, j]
                end
            end
        end
    else
        @inbounds for (i, j) in enumerate(I.outputs)
            u[i] = j == 0 ? z : tape[K + 1, j]
        end
    end
    return u
end

@noinline function _execute_taylor_general!(
        ::Val{K},
        I::TaylorTape{T},
        x::AbstractArray,
        t,
        p,
        incremental::Bool,
    ) where {K, T}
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
            _execute_taylor_pair!(tape, I.instructions, Val(K), scalar_end, false)
        elseif seq.is_poly_ops
            execute_taylor_tape_poly!(tape, I.instructions, Val(K), K - 1, scalar_end)
        else
            @cold _exec_taylor_tape_full!(I, Val(K), true, p_or_t_taylor)
        end
    else
        @inbounds for k in 0:K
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
            _execute_taylor_pair!(tape, I.instructions, Val(K), scalar_end, false)
        elseif seq.is_poly_ops
            execute_taylor_tape_poly!(tape, I.instructions, Val(K), 0, scalar_end)
        else
            @cold _exec_taylor_tape_full!(I, Val(K), false, p_or_t_taylor)
        end
    end
    return nothing
end

function execute_taylor!(
        u::AbstractArray,
        ::Val{K},
        I::TaylorTape{T},
        x::AbstractArray,
        t,
        p,
        incremental::Bool,
        assign_highest_order_only::Bool,
    ) where {K, T}
    1 ≤ K ≤ TAYLOR_MAX_ORDER || throw(ArgumentError("Taylor order must be in 1:$TAYLOR_MAX_ORDER"))
    _check_taylor_bounds(u, I.sequence, x, p)
    t_lin_type = isnothing(t) || (t isa Tuple{Any, Any})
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
    return u
end

@inline function execute_taylor!(
        u::AbstractArray,
        V::Val{K},
        I::TaylorTape,
        x::AbstractArray,
        t,
        p;
        incremental::Bool = false,
        assign_highest_order_only::Bool = u isa Vector,
    ) where {K}
    return execute_taylor!(u, V, I, x, t, p, incremental, assign_highest_order_only)
end
