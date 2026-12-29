module PolyhedralSubdivision

Base.Experimental.@optlevel 1

import LinearAlgebra
import MixedSubdivisions
import Random

const MixedCellsRes = Tuple{Vector{MixedSubdivisions.MixedCell}, Vector{Vector{Int64}}}
const MixedCellsAnyRes = Tuple{Vector{MixedSubdivisions.MixedCell}, AbstractVector{<:AbstractVector{<:Integer}}}

function fine_lifting(rng, nterms, attempt)
    scale = Float64(1 << (11 + min(attempt, 8)))
    return [round(Int64, clamp(randn(rng) * scale, -1.0e9, 1.0e9)) for _ in 1:nterms]
end

function refinement_lifting(rng, nterms, attempt)
    scale = Float64(1 << (9 + min(attempt, 5)))
    return [round(Int64, clamp(randn(rng) * scale, -1.0e6, 1.0e6)) for _ in 1:nterms]
end

@noinline function compute_fine_mixed_cells_fallback(
        supp::Vector{Matrix{Int32}},
        rng::Random.AbstractRNG,
        use_threads::Bool,
        balance::Bool,
    )
    mv = MixedSubdivisions.mixed_volume(supp; show_progress = false, threads = use_threads)
    mv == 0 && return nothing, :zero_mv
    res2 = try
        MixedSubdivisions.fine_mixed_cells(
            supp;
            show_progress = false, threads = use_threads, rng, balance
        )
    catch err
        err isa Union{OverflowError, InexactError, LinearAlgebra.SingularException} ? nothing : rethrow()
    end
    if res2 !== nothing
        isempty(res2[1]) && return nothing, :zero_mv
        return res2, :ok
    end
    return nothing, :failed
end

function compute_fine_mixed_cells(
        supp::Vector{Matrix{Int32}},
        rng::Random.AbstractRNG;
        workers::Int = 1,
        balance::Bool = false,
    )
    use_threads = workers > 1 && Threads.nthreads(:default) > 1
    res = try
        MixedSubdivisions.fine_mixed_cells(
            supp, fine_lifting;
            show_progress = false, threads = use_threads, rng, balance
        )
    catch err
        err isa Union{OverflowError, InexactError, LinearAlgebra.SingularException} ? nothing : rethrow()
    end
    if res !== nothing
        isempty(res[1]) && return nothing, :zero_mv
        return res, :ok
    end
    return Base.inferencebarrier(compute_fine_mixed_cells_fallback)(
        supp, rng, use_threads, balance
    )::Tuple{Union{Nothing, MixedCellsAnyRes}, Symbol}
end

@noinline function run_fine_refinement(
        supp::Vector{Matrix{Int32}},
        w_arch::Vector{Vector{Int64}},
        use_threads::Bool,
        rng::Random.AbstractRNG,
        balance::Bool,
    )
    return try
        MixedSubdivisions.fine_refinement(
            supp, w_arch, refinement_lifting;
            max_tries = 10, threads = use_threads, rng, balance
        )
    catch err
        err isa Union{OverflowError, InexactError, LinearAlgebra.SingularException} ? nothing : rethrow()
    end
end

@noinline mixed_volume_fast_check(supp::Vector{Matrix{Int32}}, use_threads::Bool)::Int =
    Int(MixedSubdivisions.mixed_volume(supp; show_progress = false, threads = use_threads))

function count_mixed_volume(supports; workers::Int = 1)
    use_threads = workers > 1 && Threads.nthreads(:default) > 1
    return Int(MixedSubdivisions.mixed_volume(supports; show_progress = false, threads = use_threads))
end

function unified_archimedean_subdivision(
        supp::Vector{Matrix{Int32}},
        target_cfs::Vector{Vector{ComplexF64}},
        rng::Random.AbstractRNG;
        workers::Int = 1,
        abort_if_mv_ge::Int = typemax(Int),
        balance::Bool = false,
    )
    n = length(supp)
    lo = Inf
    hi = -Inf
    for cf in target_cfs
        for c in cf
            ac = abs(c)
            if ac > 0.0
                lg = log2(ac)
                lg < lo && (lo = lg)
                lg > hi && (hi = lg)
            end
        end
    end
    span = isfinite(lo) && isfinite(hi) ? (hi - lo) : 0.0

    max_eq_span = 0.0
    eq_min_lg = Vector{Float64}(undef, n)
    for i in 1:n
        cf = target_cfs[i]
        min_lg = Inf
        max_lg = -Inf
        for c in cf
            ac = abs(c)
            if ac > 0.0
                lg = log2(ac)
                lg < min_lg && (min_lg = lg)
                lg > max_lg && (max_lg = lg)
            end
        end
        if isfinite(min_lg) && isfinite(max_lg)
            sp_i = max_lg - min_lg
            sp_i > max_eq_span && (max_eq_span = sp_i)
            eq_min_lg[i] = min_lg
        else
            eq_min_lg[i] = 0.0
        end
    end

    zero_shift = max_eq_span >= 4.0 ? 4.0 : 0.0
    virtual_log2 = Vector{Vector{Float64}}(undef, n)
    for i in 1:n
        cf = target_cfs[i]
        z_lg = eq_min_lg[i] - zero_shift
        virtual_log2[i] = Float64[abs(c) > 0.0 ? log2(abs(c)) : z_lg for c in cf]
    end

    Δ_bits = max(4.0, span / 24.0)
    w_arch = Vector{Vector{Int64}}(undef, n)
    all_trivial = true
    for i in 1:n
        wi = Int64[round(Int64, clamp(-lg / Δ_bits, -1.0e6, 1.0e6)) for lg in virtual_log2[i]]
        wi .-= minimum(wi)
        any(!iszero, wi) && (all_trivial = false)
        w_arch[i] = wi
    end

    if !all_trivial
        use_threads = workers > 1 && Threads.nthreads(:default) > 1
        res = Base.inferencebarrier(run_fine_refinement)(
            supp, w_arch, use_threads, rng, balance
        )::Union{Nothing, MixedCellsRes}
        if res !== nothing
            cells_r, lifting_r = res
            isempty(cells_r) && return nothing, nothing, virtual_log2, :zero_mv
            if abort_if_mv_ge < typemax(Int)
                mv_fast = Int128(0)
                for c in cells_r
                    mv_fast += Int128(MixedSubdivisions.volume(c))
                    mv_fast >= Int128(abort_if_mv_ge) &&
                        return nothing, nothing, virtual_log2, :ge_mh
                end
            end
            return cells_r, lifting_r, virtual_log2, :ok
        end
    end

    mc_res, status = compute_fine_mixed_cells(supp, rng; workers, balance)
    status === :ok || return nothing, nothing, virtual_log2, status
    cells, lifting = mc_res
    if abort_if_mv_ge < typemax(Int)
        mv_fast = Int128(0)
        for c in cells
            mv_fast += Int128(MixedSubdivisions.volume(c))
            mv_fast >= Int128(abort_if_mv_ge) &&
                return nothing, nothing, virtual_log2, :ge_mh
        end
    end
    return cells, lifting, virtual_log2, :ok
end

end # module PolyhedralSubdivision
