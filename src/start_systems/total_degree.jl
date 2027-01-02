# Total-Degree Homotopy, Direct O(n) Start Kernel, SIMD,
# Unweighted ℙ^n Chart Compactification, and Memoryless Start Solutions Iterator.

##############################################################################
# 1. Exact 1D Power & Closed-Form 3-Jet (Division-Free, z₀ = 0 Safe)
##############################################################################

@inline function _td_pow(z::T, d::Int) where {T}
    d == 0 && return one(T)
    d == 1 && return z
    d == 2 && return z * z
    d == 3 && return (z * z) * z
    d == 4 && (z2 = z * z; return z2 * z2)
    res = one(T)
    base = z
    e = d
    while e > 0
        if isodd(e)
            res = res * base
        end
        e >>= 1
        e > 0 && (base = base * base)
    end
    return res
end

# Exact coefficients ([s^0], [s^1], [s^2], [s^3]) of (z0 + z1*s + z2*s^2)^d (mod s^4).
# Zero divisions, zero allocations, works for ComplexF64, ComplexVec, ComplexDF64, ComplexQD.
@noinline function _td_pow_jet(z0::T, z1::T, z2::T, d::Int, ::Val{K}) where {T, K}
    zT = zero(T)
    if d == 0
        return (one(T), zT, zT, zT)
    elseif d == 1
        return (z0, K >= 2 ? z1 : zT, K >= 3 ? z2 : zT, zT)
    elseif d == 2
        j0 = z0 * z0
        K == 1 && return (j0, zT, zT, zT)
        j1 = 2 * (z0 * z1)
        if K == 2
            j2 = z1 * z1
            return (j0, j1, j2, zT)
        else
            j2 = z1 * z1 + 2 * (z0 * z2)
            j3 = 2 * (z1 * z2)
            return (j0, j1, j2, j3)
        end
    elseif d == 3
        z02 = z0 * z0
        j0 = z02 * z0
        K == 1 && return (j0, zT, zT, zT)
        j1 = 3 * (z02 * z1)
        if K == 2
            j2 = 3 * (z0 * (z1 * z1))
            return (j0, j1, j2, zT)
        else
            j2 = 3 * (z0 * (z1 * z1) + z02 * z2)
            j3 = (z1 * z1) * z1 + 6 * ((z0 * z1) * z2)
            return (j0, j1, j2, j3)
        end
    else
        # General d >= 4: compute z0^(d-3) once and step up to z0^d
        if K == 1
            return (_td_pow(z0, d), zT, zT, zT)
        elseif K == 2
            pm2 = _td_pow(z0, d - 2)
            pm1 = pm2 * z0
            p0 = pm1 * z0
            c2 = (d * (d - 1)) ÷ 2
            j1 = d * (pm1 * z1)
            j2 = c2 * (pm2 * (z1 * z1))
            return (p0, j1, j2, zT)
        else
            pm3 = _td_pow(z0, d - 3)
            pm2 = pm3 * z0
            pm1 = pm2 * z0
            p0 = pm1 * z0
            c2 = (d * (d - 1)) ÷ 2
            c3 = (d * (d - 1) * (d - 2)) ÷ 6
            z12 = z1 * z1
            j1 = d * (pm1 * z1)
            j2 = d * (pm1 * z2) + c2 * (pm2 * z12)
            j3 = (d * (d - 1)) * (pm2 * (z1 * z2)) + c3 * (pm3 * (z12 * z1))
            return (p0, j1, j2, j3)
        end
    end
end

##############################################################################
# 2. Memoryless Total-Degree Start Solutions Iterator
##############################################################################

"""
    TotalDegreeStartSolutionsIterator <: AbstractVector{Vector{ComplexF64}}

An iterator providing the solutions of `x_i^{d_i} - 1 = 0` for `i = 1, ..., n`. Only the roots of unity are stored. The
start solution with a given index is computed when it is needed.
See also `total_degree_start_solutions`.
"""
struct TotalDegreeStartSolutionsIterator <: AbstractVector{Vector{ComplexF64}}
    degrees::Vector{Int}
    roots::Vector{Vector{ComplexF64}}
    total::Int
end

Base.show(io::IO, it::TotalDegreeStartSolutionsIterator) =
    print(io, it.total, " total degree start solutions for degrees ", it.degrees)
Base.show(io::IO, ::MIME"text/plain", it::TotalDegreeStartSolutionsIterator) = show(io, it)

function TotalDegreeStartSolutionsIterator(degrees::AbstractVector{<:Integer})
    degs = Vector{Int}(undef, length(degrees))
    for (i, d) in zip(eachindex(degs), degrees)
        degs[i] = Int(d)
    end
    isempty(degs) && throw(ArgumentError("degrees cannot be empty"))
    prod128 = Int128(1)
    roots = Vector{Vector{ComplexF64}}(undef, length(degs))
    for i in eachindex(degs)
        d = degs[i]
        d >= 1 || throw(ArgumentError("Each equation degree must be ≥ 1, got d[$i] = $d"))
        prod128 = Base.checked_mul(prod128, Int128(d))
        prod128 > Int128(typemax(Int)) && throw(
            OverflowError(
                "Total-degree Bézout bound exceeds typemax(Int) ($(prod128))"
            )
        )
        roots[i] = ComplexF64[cispi(2 * k / d) for k in 0:(d - 1)]
    end
    return TotalDegreeStartSolutionsIterator(degs, roots, Int(prod128))
end

Base.size(it::TotalDegreeStartSolutionsIterator) = (it.total,)
Base.length(it::TotalDegreeStartSolutionsIterator) = it.total
Base.IndexStyle(::Type{TotalDegreeStartSolutionsIterator}) = IndexLinear()

function Base.getindex(it::TotalDegreeStartSolutionsIterator, idx::Int)
    @boundscheck (1 <= idx <= it.total || throw(BoundsError(it, idx)))
    n = length(it.degrees)
    y = Vector{ComplexF64}(undef, n)
    rem = idx - 1
    @inbounds for i in 1:n
        di = it.degrees[i]
        rem, k = fldmod(rem, di)
        y[i] = it.roots[i][k + 1]
    end
    return y
end

# Every total-degree start root has |y_j| == 1 exactly!
function compute_scale!(s::Vector{Float64}, ::TotalDegreeStartSolutionsIterator)
    fill!(s, 1.0)
    return s
end

##############################################################################
# 3. TotalDegreeHomotopy (F64, DD, QD, SIMD, Unweighted ℙ^n Chart)
##############################################################################

"""
    TotalDegreeHomotopy(F, degrees, γ; chart_spec = nothing)

Construct the homotopy `H(x, t) = (1 - t) F(x) + t G(x)` from the total degree start system
`G_i(x) = γ_i (x_i^{d_i} - 1)` at `t = 1` to the target system `F` at `t = 0`. Here, the `γ_i` are complex numbers of
absolute value one.
"""
struct TotalDegreeHomotopy{S} <: AbstractTapeBlendHomotopy
    F::S
    degrees::Vector{Int}
    γ::SubArray{ComplexF64, 1, Vector{ComplexF64}, Tuple{UnitRange{Int}}, true} # into kernel.p
    chart_spec::Union{Nothing, ChartSpec}
    jac_subset_F::Bool
    kernel::ParameterHomotopy{ModelKit.InterpretedSystem}
end

Base.show(io::IO, H::TotalDegreeHomotopy) =
    print(io, "TotalDegreeHomotopy(degrees = ", Printing.short_list(H.degrees), ")")

checkpoint_start_data(H::TotalDegreeHomotopy) =
    (:total_degree, Checkpoints.content_hash(H.F.system), H.degrees, Vector(H.γ))

function _td_jac_subset_F(F, chart_spec::Union{Nothing, ChartSpec})
    chart_spec === nothing || return false
    F isa ModelKit.InterpretedSystem || return false
    rv = ModelKit.analyze_system(F.system).row_vars
    @inbounds for i in eachindex(rv)
        i in rv[i] || return false
    end
    return true
end

function TotalDegreeHomotopy(
        F::ModelKit.InterpretedSystem,
        degrees::AbstractVector{<:Integer},
        γ::AbstractVector{ComplexF64};
        chart_spec::Union{Nothing, ChartSpec} = nothing,
    )
    m, n = size(F)
    m == n || throw(ArgumentError("TotalDegreeHomotopy requires a square system, got $m × $n"))
    length(degrees) == n || throw(DimensionMismatch("Expected $n degrees, got $(length(degrees))"))
    length(γ) == n || throw(DimensionMismatch("Expected $n γ phases, got $(length(γ))"))
    degs = Int[Int(d) for d in degrees]
    all(>=(1), degs) || throw(ArgumentError("All degrees must be ≥ 1, got $degs"))
    kernel = ParameterHomotopy(
        ModelKit.InterpretedSystem(_td_blend_system(F, degs, chart_spec)),
        ComplexF64[γ; 0], ComplexF64[zeros(n); 1]
    )
    return TotalDegreeHomotopy(
        F, degs, view(kernel.p, 1:n), chart_spec, _td_jac_subset_F(F, chart_spec), kernel
    )
end

# `h_i = b f_i + a_i g_i` with the parameters `(a, b)`: `(γ, 0)` at the start and `(0, 1)` at
# the target.
function _td_blend_system(F::ModelKit.InterpretedSystem, degs::Vector{Int}, spec::Union{Nothing, ChartSpec})
    n = length(degs)
    x = ModelKit.variables(F.system)
    f = ModelKit.expressions(F.system)
    parameters = ModelKit.Variable[blend_variable(i) for i in 1:(n + 1)]
    b = ModelKit.Expression(parameters[end])
    p = spec === nothing ? 0 : spec.pivots[1]
    z = p == 0 ? one(ModelKit.Expression) : ModelKit.Expression(x[p])
    h = Vector{ModelKit.Expression}(undef, n)
    for i in 1:n
        s = i == p ? one(z) : ModelKit.Expression(x[i])
        p == 0 || (s = ModelKit.Expression(spec.σ[i]) * s)
        h[i] = b * f[i] + ModelKit.Expression(parameters[i]) * (s^degs[i] - z^degs[i])
    end
    S = ModelKit.System(h, x, parameters, nothing, ModelKit.definitions(F.system))
    return attach_programs!(
        S, _td_blend_program(F.eval_ComplexF64.sequence, degs, spec, false),
        _td_blend_program(F.jac_ComplexF64.sequence, degs, spec, true)
    )
end

function _td_blend_program(seq::ModelKit.InstructionSequence, degs::Vector{Int}, spec::Union{Nothing, ChartSpec}, need_jac::Bool)
    n = length(degs)
    # The start terms are `s_i^d_i - z^d_i` with `z = 1` or the pivot variable of the chart.
    p = spec === nothing ? 0 : spec.pivots[1]
    B = TapeBuilder(length(seq.constants) + (p == 0 ? n + 1 : 4n), n + 1, n)
    outputs = output_refs(seq, append_program!(B, seq))
    b = parameter_ref(B, n + 1)
    z = p == 0 ? constant_ref!(B, 1.0) : variable_ref(B, p)
    for i in 1:n
        d, a = degs[i], parameter_ref(B, i)
        scale = p == 0 ? 1.0 : spec.σ[i]
        s = variable_ref(B, i)
        isone(scale) || i == p || (s = emit!(B, OP_MUL, constant_ref!(B, scale), s, s, s))
        s_low = d == 1 || i == p ? NO_REF : power_ref!(B, s, d - 1)
        z_low = d == 1 || p == 0 ? NO_REF : power_ref!(B, z, d - 1)
        g = if i == p
            top = constant_ref!(B, scale^d)
            d == 1 ? emit!(B, OP_SUB, top, z, z, z) : emit!(B, OP_SUBMUL, z_low, z, top, top)
        elseif d == 1
            emit!(B, OP_SUB, s, z, z, z)
        elseif p == 0
            emit!(B, OP_MULSUB, s_low, s, z, z)
        else
            emit!(B, OP_MULMULSUB, s_low, s, z_low, z)
        end
        outputs[i, 1] = blend_ref!(B, b, outputs[i, 1], a, g)
        need_jac || continue
        for j in 1:n
            g_j = NO_REF
            if j == p || j == i
                g_j = constant_ref!(B, j == p ? -Float64(d) : d * scale)
                low = j == p ? z_low : s_low
                low == NO_REF || (g_j = emit!(B, OP_MUL, g_j, low, low, low))
            end
            outputs[i, j + 1] = blend_ref!(B, b, outputs[i, j + 1], a, g_j)
        end
    end
    return finish_program(B, outputs)
end

function worker_homotopy(H::TotalDegreeHomotopy)
    kernel = worker_kernel(H)
    return TotalDegreeHomotopy(
        ModelKit.worker_system(H.F), H.degrees, view(kernel.p, 1:length(H.degrees)),
        H.chart_spec, H.jac_subset_F, kernel
    )
end

is_chart_homotopy(H::TotalDegreeHomotopy) = H.chart_spec !== nothing

function homotopy_chart_spec(
        H::TotalDegreeHomotopy, x::AbstractVector{ComplexF64},
        σ::Vector{Float64}; v::Union{Nothing, Vector{Float64}} = nothing,
        min_scaled::Float64 = 1.0e3, allow_weighted::Bool = true
    )
    n = length(x)
    piv = 1
    umax = -1.0
    @inbounds for j in 1:n
        uj = abs(x[j]) / σ[j]
        if uj > umax
            umax = uj
            piv = j
        end
    end
    umax > min_scaled || return nothing
    return ChartSpec([collect(1:n)], [piv], σ)
end

function chart_homotopy(
        H::TotalDegreeHomotopy, spec::ChartSpec,
        F_chart::ModelKit.InterpretedSystem, degs::Vector{Vector{Int}}
    )
    n = length(H.degrees)
    (length(spec.groups) == 1 && length(spec.groups[1]) == n && !is_weighted(spec)) ||
        return nothing
    length(degs) == n || return nothing
    if all(i -> degs[i][1] == H.degrees[i], 1:n)
        return TotalDegreeHomotopy(F_chart, H.degrees, H.γ; chart_spec = spec)
    end
    csys = certifiable(H.F)
    csys isa ModelKit.InterpretedSystem || return nothing
    S_adj = _align_chart_degrees(
        csys.system, F_chart.system, spec, degs, n, 1,
        (i, _) -> H.degrees[i]
    )
    S_adj === nothing && return nothing
    return TotalDegreeHomotopy(ModelKit.InterpretedSystem(S_adj), H.degrees, H.γ; chart_spec = spec)
end

function chart_homotopy(
        H::TotalDegreeHomotopy, spec::ChartSpec,
        F_chart::ModelKit.InterpretedSystem
    )
    n = length(H.degrees)
    (length(spec.groups) == 1 && length(spec.groups[1]) == n && !is_weighted(spec)) ||
        return nothing
    return TotalDegreeHomotopy(F_chart, H.degrees, H.γ; chart_spec = spec)
end

##############################################################################
# 4. Exact Total Degrees, `bezout_number`, `total_degree`, & Start Constructors
##############################################################################

function _exact_total_degrees(
        sys::ModelKit.System;
        supports::Union{Nothing, Vector{Matrix{Int32}}} = nothing
    )
    if supports !== nothing
        n = length(supports)
        degs = Vector{Int}(undef, n)
        for i in 1:n
            A = supports[i]
            dmax = 0
            @inbounds for col in 1:size(A, 2)
                s = 0
                for j in 1:size(A, 1)
                    s += Int(A[j, col])
                end
                s > dmax && (dmax = s)
            end
            degs[i] = dmax
        end
        return degs
    end
    ana = ModelKit.analyze_system(sys)
    if maximum(ana.total_degrees; init = 0) <= 30
        sc = extract_polynomial_support(sys; max_terms = 50_000)
        sc !== nothing && return _exact_total_degrees(sys; supports = sc[1])
    end
    return copy(ana.total_degrees)
end

function _checked_bezout_product(degs::AbstractVector{Int})
    p = Int128(1)
    for d in degs
        d == 0 && return 0
        try
            p = Base.checked_mul(p, Int128(d))
        catch
            bp = BigInt(1)
            for dd in degs
                bp *= BigInt(dd)
            end
            return bp
        end
    end
    return p <= Int128(typemax(Int)) ? Int(p) : BigInt(p)
end

"""
    bezout_number(F; target_parameters = nothing)

Returns the Bézout number of the polynomial system `F`. This is the product of the degrees of the equations.
If one of the equations is a nonzero constant, the result is `0`. An overdetermined system is first replaced by a
square system.
"""
function bezout_number(
        F::StartSystemInput;
        target_parameters::Union{Nothing, AbstractVector} = nothing
    )
    sys = specialize_parameters(unwrap_modelkit_system(F), target_parameters)
    ana = check_polynomial_and_dims(sys)
    m, n = size(sys)
    if m > n
        S_sq = square_up(sys; mode = :matroid)
        sys = S_sq.squared.system
        ana = ModelKit.analyze_system(sys)
    end
    sc = extract_polynomial_support(sys; max_terms = 50_000)
    if sc !== nothing
        _check_degree_zero(sc[1], sc[2]) === :inconsistent && return 0
        return _checked_bezout_product(_exact_total_degrees(sys; supports = sc[1]))
    end
    _check_degree_zero_analysis(sys, ana) === :inconsistent && return 0
    return _checked_bezout_product(ana.total_degrees)
end

"""
    total_degree(F; options...)

Solve the system `F` using a total degree homotopy.
This returns a path tracker and an iterator to compute the start solutions. It is the same as
`solver_startsolutions(F; start_system = :total_degree, options...)`.

## Example
```julia
S, starts = total_degree(F)
results = track.(S, starts)
```
"""
total_degree(F; kwargs...) = solver_startsolutions(F; start_system = :total_degree, kwargs...)

"""
    total_degree_start_solutions(degrees)

Returns an iterator of the start solutions of the system
```math
\\begin{array}{rl}
    z_1^{d_1} - 1 &= 0 \\\\
    z_2^{d_2} - 1 &= 0 \\\\
    &\\vdots \\\\
    z_n^{d_n} - 1 &= 0 \\\\
\\end{array}
```
where ``d_i`` is `degrees[i]`.
"""
total_degree_start_solutions(d) = TotalDegreeStartSolutionsIterator(d)

"""
    total_degree_start_system(F; target_parameters = nothing, scaling = :none, seed = nothing)

Construct a total degree start system for the square polynomial system `F`. Returns a `TotalDegreeHomotopy`
and an iterator for the start solutions. By default, the solutions of the homotopy at `t = 0` are the solutions of `F`.
If `scaling = :auto`, the variables and equations are scaled.
"""
function total_degree_start_system(
        F::StartSystemInput;
        target_parameters::Union{Nothing, AbstractVector} = nothing,
        scaling::Symbol = :none,
        seed::Union{Nothing, Integer} = nothing
    )
    scaling in (:auto, :none) || throw(ArgumentError("scaling must be :auto or :none, got :$scaling"))
    sys = specialize_parameters(unwrap_modelkit_system(F), target_parameters)
    ana = check_polynomial_and_dims(sys)
    m, n = size(sys)
    m == n || throw(
        ArgumentError(
            "total_degree_start_system requires a square system (got $m × $n); use `solve` or `square_up` first."
        )
    )
    supports = nothing
    coeffs = nothing
    sc_ext = extract_polynomial_support(sys; max_terms = 50_000)
    if sc_ext !== nothing
        supports, coeffs = sc_ext
        _check_degree_zero(supports, coeffs) === :inconsistent &&
            throw(ArgumentError("System contains an inconsistent degree-0 equation (0 solutions)."))
    end
    if supports === nothing
        _check_degree_zero_analysis(sys, ana) === :inconsistent &&
            throw(ArgumentError("System contains an inconsistent degree-0 equation (0 solutions)."))
    end
    degs = _exact_total_degrees(sys; supports)
    sc = if scaling === :auto && supports !== nothing
        sc_obj, sc_cfs = compute_torus_scaling(supports, coeffs)
        sys_sc = build_scaled_system(sys, sc_obj; supports, scaled_coeffs = sc_cfs)
        (sc_obj, sys_sc)
    elseif scaling === :auto
        sc_obj = compute_dag_scaling(sys)
        sys_sc = build_scaled_system(sys, sc_obj)
        (sc_obj, sys_sc)
    else
        (identity_torus_scaling(n), sys)
    end
    F_sc = ModelKit.InterpretedSystem(sc[2])
    rng = seed === nothing ? Random.Xoshiro(0x70da1d36e2026001) : Random.Xoshiro(UInt64(hash(seed)))
    γ = ComplexF64[cis(2π * rand(rng)) for _ in 1:n]
    H = TotalDegreeHomotopy(F_sc, degs, γ)
    starts = TotalDegreeStartSolutionsIterator(degs)
    return H, starts
end
