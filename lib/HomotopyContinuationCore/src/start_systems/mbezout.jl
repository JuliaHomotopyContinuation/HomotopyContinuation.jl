# WP-SS3: Multi-Homogeneous Bézout Bound (Mixed-Radix DP Permanent), Automatic Variable
# Partition Discovery, Haar Bombieri-Weyl Linear-Product Start System (Zero-Safe
# Prefix-Suffix + 8-Wide SIMD + ∏ ℙ^{m_g} Charts), and Block-Factorized Start Iterator.

export MultiHomogeneousHomotopy, MultiHomogeneousStartSolutionsIterator,
    LinearProductStartSystem, multihomogeneous_bezout_number,
    multihomogeneous_start_system

##############################################################################
# 1. Exact Multidegree Matrix (Support-Based & Unexpanded DAG Fallback)
##############################################################################

# Prune coordinatewise-dominated interior columns once before partition search:
# if A[:, c1] <= A[:, c2] coordinatewise, c1 can never strictly win any group degree sum.
function prune_support_for_degrees(supports::Vector{Matrix{Int32}})
    n = length(supports)
    out = Vector{Matrix{Int32}}(undef, n)
    for i in 1:n
        A = supports[i]
        mc = size(A, 2)
        keep = trues(mc)
        @inbounds for c1 in 1:mc
            keep[c1] || continue
            for c2 in 1:mc
                c1 == c2 && continue
                keep[c2] || continue
                dom = true
                same = true
                for r in 1:n
                    a1, a2 = A[r, c1], A[r, c2]
                    if a1 > a2
                        dom = false
                        break
                    elseif a1 < a2
                        same = false
                    end
                end
                if dom && (!same || c1 > c2)
                    keep[c1] = false
                    break
                end
            end
        end
        out[i] = A[:, findall(keep)]
    end
    return out
end

function group_degree_matrix!(
        D::Matrix{Int},
        supports::Vector{Matrix{Int32}},
        groups::Vector{Vector{Int}},
    )
    n = length(supports)
    k = length(groups)
    @inbounds for i in 1:n
        A = supports[i]
        mc = size(A, 2)
        for g in 1:k
            grp = groups[g]
            dmax = 0
            for col in 1:mc
                s = 0
                for v in grp
                    s += Int(A[v, col])
                end
                s > dmax && (dmax = s)
            end
            D[i, g] = dmax
        end
    end
    return D
end

function group_degree_matrix(supports::Vector{Matrix{Int32}}, groups::Vector{Vector{Int}})
    D = Matrix{Int}(undef, length(supports), length(groups))
    return group_degree_matrix!(D, supports, groups)
end

# O(|DAG| * k) bottom-up multidegree traversal (zero polynomial expansion, preserves `defs`).
function dag_group_degree_matrix(sys::ModelKit.System, groups::Vector{Vector{Int}})
    vars = ModelKit.variables(sys)
    n = length(vars)
    m_eq = length(ModelKit.expressions(sys))
    k = length(groups)
    group_of_id = Dict{Int32, Int}()
    for (g, grp) in enumerate(groups)
        for j in grp
            group_of_id[vars[j].expr_id] = g
        end
    end
    memo = Dict{Int32, Vector{Int}}()
    zero_d = zeros(Int, k)

    function eval_deg(id::Int32)::Vector{Int}
        haskey(memo, id) && return memo[id]
        nd = ModelKit._node(id)
        d = if nd.kind === ModelKit.NK_VAR
            g = get(group_of_id, id, 0)
            v = copy(zero_d)
            g > 0 && (v[g] = 1)
            v
        elseif nd.kind === ModelKit.NK_NUM || nd.kind === ModelKit.NK_CONST
            copy(zero_d)
        elseif nd.kind === ModelKit.NK_ADD
            v = copy(zero_d)
            for (tid, _) in nd.add_terms
                dt = eval_deg(tid)
                for g in 1:k
                    dt[g] > v[g] && (v[g] = dt[g])
                end
            end
            v
        elseif nd.kind === ModelKit.NK_MUL
            v = copy(zero_d)
            for (bid, bexp) in nd.mul_factors
                db = eval_deg(bid)
                be = Int(bexp)
                for g in 1:k
                    v[g] += db[g] * be
                end
            end
            v
        else
            throw(ArgumentError("Non-polynomial node $(nd.kind) encountered in multidegree analysis."))
        end
        memo[id] = d
        return d
    end

    for (lhs, rhs) in ModelKit.definitions(sys)
        memo[lhs.expr_id] = eval_deg(rhs.id)
    end
    D = Matrix{Int}(undef, m_eq, k)
    eqs = ModelKit.expressions(sys)
    for i in 1:m_eq
        di = eval_deg(eqs[i].id)
        for g in 1:k
            D[i, g] = di[g]
        end
    end
    return D
end

##############################################################################
# 2. Mixed-Radix DP m-Bézout Permanent (Int128 + BigInt Overflow Fallback)
##############################################################################

@inline _dp_muladd(::Type{Int128}, acc::Int128, c::Int128, d::Int) =
    Base.checked_add(acc, Base.checked_mul(c, Int128(d)))
@inline _dp_muladd(::Type{BigInt}, acc::BigInt, c::BigInt, d::Int) = acc + c * BigInt(d)

function _mbezout_dp_sparse(
        ::Type{TK}, ::Type{TV}, D::AbstractMatrix{<:Integer},
        m::AbstractVector{<:Integer}, rem_pos::Matrix{Int},
        strides::AbstractVector{TK}, total_states::TK, e_digits::Vector{Int}
    ) where {TK <: Integer, TV <: Integer}
    n, k = size(D)
    cur = Dict{TK, TV}(zero(TK) => one(TV))
    nxt = Dict{TK, TV}()
    for i in 1:n
        empty!(nxt)
        for (idx, coeff) in cur
            rem = idx
            feasible = true
            @inbounds for g in 1:k
                rem, eg_t = fldmod(rem, TK(m[g] + 1))
                eg = Int(eg_t)
                e_digits[g] = eg
                if eg + rem_pos[i, g] < m[g]
                    feasible = false
                    break
                end
            end
            feasible || continue
            @inbounds for g in 1:k
                dig = Int(D[i, g])
                (dig == 0 || e_digits[g] >= m[g]) && continue
                nidx = idx + strides[g]
                nxt[nidx] = _dp_muladd(TV, get(nxt, nidx, zero(TV)), coeff, dig)
            end
        end
        isempty(nxt) && return zero(TV)
        cur, nxt = nxt, cur
    end
    return get(cur, total_states - one(TK), zero(TV))
end

function _mbezout_dp_bigint(
        D::AbstractMatrix{<:Integer}, m::AbstractVector{<:Integer},
        rem_pos::Union{Nothing, Matrix{Int}} = nothing, e_digits::Union{Nothing, Vector{Int}} = nothing
    )
    n, k = size(D)
    if rem_pos === nothing
        rem_pos = zeros(Int, n + 1, k)
        for i in n:-1:1
            any_pos = false
            for g in 1:k
                pos = D[i, g] > 0
                any_pos |= pos
                rem_pos[i, g] = rem_pos[i + 1, g] + (pos ? 1 : 0)
            end
            any_pos || return BigInt(0)
        end
        for g in 1:k
            rem_pos[1, g] < m[g] && return BigInt(0)
        end
    end
    strides = Vector{BigInt}(undef, k)
    total_states = BigInt(1)
    for g in 1:k
        strides[g] = total_states
        total_states *= BigInt(m[g] + 1)
    end
    return _mbezout_dp_sparse(
        BigInt, BigInt, D, m, rem_pos, strides, total_states,
        e_digits === nothing ? zeros(Int, k) : e_digits
    )
end

# Reusable workspace for ultra-fast flat-array DP during exact Bell-number partition search
mutable struct _MBezoutDPScratch
    rem_pos::Matrix{Int}
    strides::Vector{Int}
    e_digits::Vector{Int}
    cur::Vector{Int128}
    nxt::Vector{Int128}
    act_cur::Vector{Int}
    act_nxt::Vector{Int}
end

function _MBezoutDPScratch(n::Int)
    return _MBezoutDPScratch(
        zeros(Int, n + 1, n),
        zeros(Int, n),
        zeros(Int, n),
        zeros(Int128, 1024),
        zeros(Int128, 1024),
        sizehint!(Int[], 512),
        sizehint!(Int[], 512),
    )
end

"""
    mbezout_dp(D::AbstractMatrix{<:Integer}, m::AbstractVector{<:Integer}) -> Union{Int128,BigInt}

Exact coefficient of `∏ u_g^{m_g}` in `∏_{i=1}^n (∑_{g=1}^k D[i,g] u_g)` via mixed-radix
dynamic programming with suffix-capacity pruning. Automatically promotes to `BigInt` on
`Int128` overflow.
"""
function mbezout_dp(
        D::AbstractMatrix{<:Integer},
        m::AbstractVector{<:Integer},
        scratch::Union{Nothing, _MBezoutDPScratch} = nothing,
    )
    n, k = size(D)
    length(m) == k && sum(m) == n ||
        throw(ArgumentError("Group sizes m=$m must have length k=$k and sum to n=$n"))
    rem_pos = scratch !== nothing && size(scratch.rem_pos, 1) >= n + 1 && size(scratch.rem_pos, 2) >= k ?
        scratch.rem_pos : zeros(Int, n + 1, k)
    @inbounds for g in 1:k
        rem_pos[n + 1, g] = 0
    end
    @inbounds for i in n:-1:1
        any_pos = false
        for g in 1:k
            pos = D[i, g] > 0
            any_pos |= pos
            rem_pos[i, g] = rem_pos[i + 1, g] + (pos ? 1 : 0)
        end
        any_pos || return Int128(0)
    end
    @inbounds for g in 1:k
        rem_pos[1, g] < m[g] && return Int128(0)
    end

    # Single-group shortcut (total-degree Bézout)
    if k == 1
        p = Int128(1)
        try
            @inbounds for i in 1:n
                p = Base.checked_mul(p, Int128(D[i, 1]))
            end
            return p
        catch
            return Base.inferencebarrier(_mbezout_dp_bigint)(D, m, rem_pos)
        end
    end

    strides = scratch !== nothing && length(scratch.strides) >= k ? scratch.strides : Vector{Int}(undef, k)
    total_states = 1
    try
        @inbounds for g in 1:k
            strides[g] = total_states
            total_states = Base.checked_mul(total_states, Int(m[g]) + 1)
        end
    catch
        return Base.inferencebarrier(_mbezout_dp_bigint)(D, m, rem_pos)
    end

    e_digits = scratch !== nothing && length(scratch.e_digits) >= k ? scratch.e_digits : Vector{Int}(undef, k)

    # Fast dense flat-vector path for small state spaces (always hit for n <= 14!)
    if total_states <= 16_384
        if scratch !== nothing
            if length(scratch.cur) < total_states
                old_l = length(scratch.cur)
                resize!(scratch.cur, total_states)
                fill!(view(scratch.cur, (old_l + 1):total_states), Int128(0))
            end
            if length(scratch.nxt) < total_states
                old_l = length(scratch.nxt)
                resize!(scratch.nxt, total_states)
                fill!(view(scratch.nxt, (old_l + 1):total_states), Int128(0))
            end
            cur = scratch.cur
            nxt = scratch.nxt
            act_cur = scratch.act_cur
            act_nxt = scratch.act_nxt
            empty!(act_cur)
            empty!(act_nxt)
        else
            cur = zeros(Int128, total_states)
            nxt = zeros(Int128, total_states)
            act_cur = sizehint!(Int[], min(total_states, 256))
            act_nxt = sizehint!(Int[], min(total_states, 256))
        end
        @inbounds cur[1] = Int128(1)
        push!(act_cur, 0)
        try
            @inbounds for i in 1:n
                empty!(act_nxt)
                for idx in act_cur
                    coeff = cur[idx + 1]
                    cur[idx + 1] = Int128(0)
                    rem = idx
                    feasible = true
                    for g in 1:k
                        r_next, eg = fldmod(rem, Int(m[g]) + 1)
                        rem = r_next
                        e_digits[g] = eg
                        if eg + rem_pos[i, g] < m[g]
                            feasible = false
                            break
                        end
                    end
                    feasible || continue
                    for g in 1:k
                        dig = Int(D[i, g])
                        (dig == 0 || e_digits[g] >= m[g]) && continue
                        nidx = idx + strides[g]
                        prev = nxt[nidx + 1]
                        if prev == Int128(0)
                            push!(act_nxt, nidx)
                        end
                        nxt[nidx + 1] = Base.checked_add(prev, Base.checked_mul(coeff, Int128(dig)))
                    end
                end
                if isempty(act_nxt)
                    return Int128(0)
                end
                cur, nxt = nxt, cur
                act_cur, act_nxt = act_nxt, act_cur
            end
            ans = Int128(0)
            target_idx = total_states - 1
            @inbounds for idx in act_cur
                if idx == target_idx
                    ans = cur[idx + 1]
                end
                cur[idx + 1] = Int128(0)
            end
            return ans
        catch err
            if err isa OverflowError
                # Clear dirty scratch entries before falling back to BigInt
                @inbounds for idx in act_cur
                    cur[idx + 1] = Int128(0)
                end
                @inbounds for idx in act_nxt
                    nxt[idx + 1] = Int128(0)
                end
                return Base.inferencebarrier(_mbezout_dp_bigint)(D, m, rem_pos, e_digits)
            end
            rethrow()
        end
    end

    # Sparse Dict path for large state spaces (> 16,384)
    try
        return Base.inferencebarrier(_mbezout_dp_sparse)(Int, Int128, D, m, rem_pos, view(strides, 1:k), total_states, e_digits)
    catch err
        err isa OverflowError && return Base.inferencebarrier(_mbezout_dp_bigint)(D, m, rem_pos, e_digits)
        rethrow()
    end
end

##############################################################################
# 3. Variable Group Resolution & Automatic Partition Discovery
##############################################################################

function _resolve_variable_groups(
        sys::ModelKit.System,
        variable_groups::Union{Nothing, AbstractVector}
    )
    vars = ModelKit.variables(sys)
    n = length(vars)
    vg = variable_groups === nothing ? ModelKit.variable_groups(sys) : variable_groups
    vg === nothing && return nothing
    var_to_idx = Dict{ModelKit.Variable, Int}(v => j for (j, v) in enumerate(vars))
    groups = Vector{Vector{Int}}(undef, length(vg))
    seen = falses(n)
    total = 0
    for (g, grp) in enumerate(vg)
        isempty(grp) && throw(ArgumentError("variable_groups[$g] cannot be empty."))
        idx_g = Vector{Int}(undef, length(grp))
        for (r, item) in enumerate(grp)
            j = if item isa Integer
                Int(item)
            elseif item isa ModelKit.Variable
                get(var_to_idx, item, 0)
            else
                throw(ArgumentError("variable_groups entries must be Variables or Int indices, got $(typeof(item))."))
            end
            (1 <= j <= n) || throw(ArgumentError("Variable $item in variable_groups is not a system variable."))
            seen[j] && throw(ArgumentError("Variable index $j appears in multiple variable_groups."))
            seen[j] = true
            idx_g[r] = j
            total += 1
        end
        sort!(idx_g)
        groups[g] = idx_g
    end
    total == n || throw(ArgumentError("variable_groups must partition all $n variables (covered $total)."))
    sort!(groups; by = first)
    return groups
end

# Co-occurrence check on supports: whether variables j1 and j2 ever appear together in a monomial
function _vars_cooccur(supports::Vector{Matrix{Int32}}, j1::Int, j2::Int)
    for A in supports
        @inbounds for col in 1:size(A, 2)
            if A[j1, col] > 0 && A[j2, col] > 0
                return true
            end
        end
    end
    return false
end

function _seed_large_partition(pruned::Vector{Matrix{Int32}})
    n = length(pruned)
    # First cluster variables with identical per-equation single-variable degree vectors
    # that do not co-occur (additive variables in the same block never inflate group degree!)
    sigs = Dict{Vector{Int32}, Vector{Int}}()
    for j in 1:n
        sig = Vector{Int32}(undef, n)
        for i in 1:n
            A = pruned[i]
            dm = Int32(0)
            @inbounds for col in 1:size(A, 2)
                v = A[j, col]
                v > dm && (dm = v)
            end
            sig[i] = dm
        end
        push!(get!(sigs, sig, Int[]), j)
    end
    clusters = Vector{Int}[]
    for grp in values(sigs)
        # Partition `grp` greedily into non-co-occurring cliques
        sub = Vector{Int}[]
        for v in grp
            placed = false
            for c in sub
                if !any(u -> _vars_cooccur(pruned, u, v), c)
                    push!(c, v)
                    placed = true
                    break
                end
            end
            placed || push!(sub, Int[v])
        end
        append!(clusters, sub)
    end
    # If still > 8 groups, merge non-co-occurring clusters first (additive variables never
    # inflate group degree — recovers compact {v}, {λ} quickly even on sparse/banded n=41 QEPs!),
    # then identical degree-signature clusters, then smallest pairs so DP stays fast.
    if length(clusters) > 8
        merged_any = true
        while length(clusters) > 8 && merged_any
            merged_any = false
            kc = length(clusters)
            for a in 1:(kc - 1), b in (a + 1):kc
                co = false
                for u in clusters[a], v in clusters[b]
                    if _vars_cooccur(pruned, u, v)
                        co = true
                        break
                    end
                end
                if !co
                    append!(clusters[a], clusters[b])
                    deleteat!(clusters, b)
                    merged_any = true
                    break
                end
            end
        end
    end
    if length(clusters) > 12
        clusters = collect(values(sigs))
    end
    for c in clusters
        sort!(c)
    end
    while length(clusters) > 12
        sort!(clusters; by = c -> (length(c), first(c)))
        c1 = popfirst!(clusters)
        c2 = popfirst!(clusters)
        push!(clusters, sort!(vcat(c1, c2)))
    end
    sort!(clusters; by = first)
    return clusters
end

Base.@nospecializeinfer @noinline function _find_optimal_partition_large(
        n::Int,
        @nospecialize(eval_part),
        best_groups::Vector{Vector{Int}},
        best_bound,
        @nospecialize(initial_large_groups::Union{Nothing, Vector{Vector{Int}}}),
    )
    # Agglomerative pairwise-merge trajectory down to k = 1, tracking global best along the curve
    cur = if n <= 16
        [Int[j] for j in 1:n]
    elseif initial_large_groups !== nothing
        [copy(g) for g in initial_large_groups]
    else
        # Partition variables into <= 16 balanced chunks if no support metadata is available
        k0 = min(n, 16)
        gs = [Int[] for _ in 1:k0]
        for j in 1:n
            push!(gs[mod1(j, k0)], j)
        end
        gs
    end

    b_cur = eval_part(cur)
    if b_cur < best_bound || (b_cur == best_bound && length(cur) < length(best_groups))
        best_bound = b_cur
        best_groups = [copy(g) for g in cur]
    end

    while length(cur) > 1
        k = length(cur)
        best_pair = (1, 2)
        best_merge_b = nothing
        for a in 1:(k - 1), b in (a + 1):k
            merged = Vector{Int}[cur[g] for g in 1:k if g != a && g != b]
            push!(merged, sort!(vcat(cur[a], cur[b])))
            mb = eval_part(merged)
            if best_merge_b === nothing || mb < best_merge_b
                best_merge_b = mb
                best_pair = (a, b)
            end
        end
        a, b = best_pair
        next_cur = Vector{Int}[cur[g] for g in 1:k if g != a && g != b]
        push!(next_cur, sort!(vcat(cur[a], cur[b])))
        cur = next_cur
        if best_merge_b < best_bound || (best_merge_b == best_bound && length(cur) < length(best_groups))
            best_bound = best_merge_b
            best_groups = [copy(g) for g in cur]
        end
    end

    # 1-variable relocation + singleton-split local search until local optimality
    improved = true
    while improved
        improved = false
        for v in 1:n
            g_src = findfirst(g -> v in g, best_groups)::Int
            can_split = length(best_groups[g_src]) > 1 && length(best_groups) < 16
            max_dest = can_split ? length(best_groups) + 1 : length(best_groups)
            for g_dst in 1:max_dest
                g_dst == g_src && continue
                cand = [filter(!=(v), g) for g in best_groups]
                if g_dst <= length(cand)
                    push!(cand[g_dst], v)
                    sort!(cand[g_dst])
                else
                    push!(cand, Int[v])
                end
                filter!(!isempty, cand)
                cb = eval_part(cand)
                if cb < best_bound || (cb == best_bound && length(cand) < length(best_groups))
                    best_bound = cb
                    best_groups = cand
                    improved = true
                    break
                end
            end
            improved && break
        end
    end
    for g in best_groups
        sort!(g)
    end
    sort!(best_groups; by = first)
    return best_groups, best_bound
end

Base.@nospecializeinfer function _find_optimal_partition_core(
        n::Int,
        @nospecialize(eval_part);
        exact_max_n::Int = 9,
        @nospecialize(initial_large_groups::Union{Nothing, Vector{Vector{Int}}} = nothing),
    )
    if n == 1
        g1 = [Int[1]]
        return g1, eval_part(g1)
    end
    best_groups = [collect(1:n)]
    best_bound = eval_part(best_groups)

    if n <= exact_max_n
        cur_groups = Vector{Int}[Int[1]]
        function dfs(v::Int)
            if v > n
                b = eval_part(cur_groups)
                if b < best_bound || (b == best_bound && length(cur_groups) < length(best_groups))
                    best_bound = b
                    best_groups = [copy(g) for g in cur_groups]
                end
                return
            end
            for g in cur_groups
                push!(g, v)
                dfs(v + 1)
                pop!(g)
            end
            push!(cur_groups, Int[v])
            dfs(v + 1)
            pop!(cur_groups)
        end
        dfs(2)
        for g in best_groups
            sort!(g)
        end
        sort!(best_groups; by = first)
        return best_groups, best_bound
    end

    Base.inferencebarrier(_find_optimal_partition_large)(n, eval_part, best_groups, best_bound, initial_large_groups)
end

"""
    find_optimal_partition(supports::Vector{Matrix{Int32}}; exact_max_n = 9) -> (groups, bound)
    find_optimal_partition(sys::ModelKit.System; exact_max_n = 9) -> (groups, bound)

Discover the variable partition minimizing the multi-homogeneous Bézout bound:
- Exact set-partition DFS for `n ≤ exact_max_n` (default `9`, Bell number `B_9 = 21,147`),
- Agglomerative merge trajectory + 1-variable relocation/split local search for `n ≥ 10`.
"""
function find_optimal_partition(supports::Vector{Matrix{Int32}}; exact_max_n::Int = 9)
    n = length(supports)
    pruned = prune_support_for_degrees(supports)
    scratch = _MBezoutDPScratch(n)
    D_bufs = [Matrix{Int}(undef, n, k) for k in 1:n]
    m_bufs = [Vector{Int}(undef, k) for k in 1:n]
    function eval_part(groups::Vector{Vector{Int}})
        k = length(groups)
        D = D_bufs[k]
        m = m_bufs[k]
        group_degree_matrix!(D, pruned, groups)
        @inbounds for g in 1:k
            m[g] = length(groups[g])
        end
        return mbezout_dp(D, m, scratch)
    end
    init_large = n > 16 ? _seed_large_partition(pruned) : nothing
    return _find_optimal_partition_core(n, eval_part; exact_max_n, initial_large_groups = init_large)
end

function find_optimal_partition(sys::ModelKit.System; exact_max_n::Int = 9)
    n = ModelKit.nvariables(sys)
    scratch = _MBezoutDPScratch(n)
    function eval_part(groups::Vector{Vector{Int}})
        D = dag_group_degree_matrix(sys, groups)
        m = Int[length(g) for g in groups]
        return mbezout_dp(D, m, scratch)
    end
    # For large DAG systems, cluster by single-variable degree signatures
    init_large = if n > 16
        ana = ModelKit.analyze_system(sys)
        sigs = Dict{Vector{Int}, Vector{Int}}()
        for j in 1:n
            sig = Int[ana.var_degrees[i, j] for i in 1:n]
            push!(get!(sigs, sig, Int[]), j)
        end
        cl = collect(values(sigs))
        for c in cl
            sort!(c)
        end
        while length(cl) > 16
            sort!(cl; by = c -> (length(c), first(c)))
            c1 = popfirst!(cl); c2 = popfirst!(cl)
            push!(cl, sort!(vcat(c1, c2)))
        end
        sort!(cl; by = first)
        cl
    else
        nothing
    end
    return _find_optimal_partition_core(n, eval_part; exact_max_n, initial_large_groups = init_large)
end
