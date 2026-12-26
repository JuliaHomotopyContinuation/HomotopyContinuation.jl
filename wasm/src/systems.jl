module CubicSystems
    using HomotopyContinuation, HomotopyContinuation.ModelKit
    using HomotopyContinuation: HomotopyContinuationCore
    import WasmCodegen

    @assert HomotopyContinuation.WASM_BUILD && !HomotopyContinuation.USE_LAPACK

    include("equations.jl")
    include("sparse.jl")
    include("boxes.jl")
    include("workspace.jl")

    # Retain the dense coefficient order and ModelKit's evaluation order.
    function prepare(n)
        @var x[1:n]
        monomials = [prod(x[j]^power_at(k, j) for j in 1:n) for k in families[n]]
        m = length(monomials)
        @var c[1:(n * m)]
        equations = [sum(c[m * i + r] * monomials[r] for r in 1:m) for i in 0:(n - 1)]
        # Keep ModelKit's optimized cubic tapes. Discard the symbolic system on the host.
        F = InterpretedSystem(System(equations, x, c))
        return workspace(cubic_support(n), InterpretedSystem(F.cache))
    end
    const systems = [prepare(n) for n in 1:3]
    @assert isconcretetype(eltype(systems))
    const active = Ref(systems[1])
    const dimension = Ref(1)
    function activate(a)
        active[] = workspace(a)
        dimension[] = length(a.offsets) - 1
        return nothing
    end
    const extended = Ref{HomotopyContinuation.ExtPoint}(nothing)

    function begin_segment(n::Int32)
        1 <= n <= length(systems) || return Int32(-1)
        resize!(variables, Int(n))
        dimension[] = Int(n)
        active[] = systems[n]
        s = active[]
        clear_endpoint!(s)
        fill!(s.p, 0)
        fill!(s.q, 0)
        return Int32(length(s.p))
    end
    function coefficient(slot::Int32, ar::Float64, ai::Float64, br::Float64, bi::Float64)
        s = active[]
        0 <= slot < length(s.p) || return Int32(-1)
        all(isfinite, (ar, ai, br, bi)) || return Int32(-1)
        s.p[slot + 1] = complex(ar, ai)
        s.q[slot + 1] = complex(br, bi)
        return Int32(0)
    end

    function load_start(xr, xi, yr, yi, zr, zi)
        n = dimension[]
        s = active[]
        s.start[1] = complex(xr, xi)
        n >= 2 && (s.start[2] = complex(yr, yi))
        n == 3 && (s.start[3] = complex(zr, zi))
        HomotopyContinuation.retarget_homotopy!(s.T.homotopy, s.p, s.q)
        return s
    end

    function follow(xr::Float64, xi::Float64, yr::Float64, yi::Float64, zr::Float64, zi::Float64)
        dimension[] <= 3 || return Int32(-1)
        s = load_start(xr, xi, yr, yi, zr, zi)
        return direct!(s)
    end
    function direct!(s)
        clear_endpoint!(s)
        T = s.T
        HomotopyContinuation.set_segment!(T.seg, T.homotopy, 1.0, 0.0)
        r = HomotopyContinuationCore.track_line(T, s.start; workspace = s.state)
        if HomotopyContinuation.EXTENDED_TRACKING
            extended[] = is_success(r) ? r.x_ext : nothing
        end
        is_success(r) && return r.accepted_steps % Int32
        fill!(s.state.x, ComplexF64(NaN))
        return Int32(-1)
    end

    # Read these only after a successful call. A failed or infinite path must
    # never expose the previous endpoint as another finite solution.
    const kind = Ref(Int32(0))
    const winding = Ref(Int32(0))
    const accuracy = Ref(NaN)
    endpoint_kind() = kind[]
    endpoint_winding() = winding[]
    endpoint_accuracy() = accuracy[]
    endpoint_routes() = active[].E.routes
    function follow_endgame(
            method::Int32, xr::Float64, xi::Float64, yr::Float64,
            yi::Float64, zr::Float64, zi::Float64
        )
        dimension[] <= 3 || return Int32(-1)
        return final!(load_start(xr, xi, yr, yi, zr, zi), method)
    end
    function clear_endpoint!(s)
        kind[] = winding[] = Int32(0)
        accuracy[] = NaN
        HomotopyContinuation.EXTENDED_TRACKING && (extended[] = nothing)
        s.E.routes = 0
        return fill!(s.state.x, ComplexF64(NaN))
    end
    function final!(s, method)
        clear_endpoint!(s)
        0 <= method < length(policies) || return Int32(-4)
        s.E.options = policies[method + 1]
        r, result = track_endgame(s.E, s.start)
        result === nothing && return Int32(-1)
        result.kind === :at_infinity && return Int32(-3)
        result.kind in (:regular, :singular) && all(isfinite, result.x) || return Int32(-2)
        copyto!(s.state.x, result.x)
        HomotopyContinuation.EXTENDED_TRACKING && (extended[] = result.x_ext)
        kind[] = result.kind === :regular ? Int32(1) : Int32(2)
        winding[] = Int32(result.winding)
        accuracy[] = result.accuracy
        return Int32(r.accepted_steps + r.rejected_steps + result.steps)
    end

    function coordinate(i::Int32)
        n = dimension[]
        0 <= i < 2n || return NaN
        z = active[].state.x[1 + (i >> 1)]
        return iseven(i) ? real(z) : imag(z)
    end

    # Inspect the last successful endpoint before rounding to JavaScript numbers.
    # Follow step counts refer to the direct segment only, not the endgame samplers.
    follow_dd_steps() = Int32(active[].state.dd_steps)
    follow_qd_steps() = Int32(active[].state.qd_steps)
    function endpoint_limbs()
        x = extended[]
        return x isa Vector{HomotopyContinuation.ComplexQD} ? Int32(4) : x === nothing ? Int32(1) : Int32(2)
    end
    function coordinate_limb(i::Int32, j::Int32)
        0 <= i < 2 * dimension[] && 0 <= j < endpoint_limbs() || return NaN
        x = extended[]
        x === nothing && return coordinate(i)
        z = x[1 + (i >> 1)]
        return (iseven(i) ? real(z) : imag(z))._limbs[j + 1]
    end

    include("solve.jl")
    include("interface.jl")
    include("prepared.jl")
    include("witness.jl")
    include("deflation.jl")

    function build(path = joinpath(@__DIR__, "../build", HomotopyContinuation.WASM_PROFILE, "systems.wasm"))
        mkpath(dirname(path))
        config = WasmCodegen.Config(progress = true, verify = :error)
        exports = Tuple{Function, Tuple}[
            (begin_segment, (Int32,)),
            (coefficient, (Int32, Float64, Float64, Float64, Float64)),
            (
                follow,
                (Float64, Float64, Float64, Float64, Float64, Float64),
            ),
            (
                follow_endgame,
                (Int32, Float64, Float64, Float64, Float64, Float64, Float64),
            ),
            (endpoint_kind, ()), (endpoint_winding, ()),
            (endpoint_accuracy, ()),
            (endpoint_routes, ()), (coordinate, (Int32,)),
        ]
        if HomotopyContinuation.EXTENDED_TRACKING
            append!(
                exports,
                [
                    (follow_dd_steps, ()), (follow_qd_steps, ()),
                    (endpoint_limbs, ()), (coordinate_limb, (Int32, Int32)),
                ]
            )
        end
        push!(exports, (set_path_budget, (Int32,)))
        append!(exports, solver_exports)
        append!(exports, prepared_exports)
        result = WasmCodegen.compile(exports; config)
        if HomotopyContinuation.EXTENDED_TRACKING
            cp(
                pkgdir(parentmodule(HomotopyContinuation.Float64x2), "LICENSE"),
                joinpath(dirname(path), "LICENSE-MultiFloats"); force = true
            )
        end
        # Use the same bit order in the JS adapter and the raw module tests.
        write(joinpath(dirname(path), "routes.txt"), join(HomotopyContinuation.ENDGAME_ROUTES, "\n") * "\n")
        write(
            joinpath(dirname(path), "fields.txt"),
            join(info_names, " ") * "\n" *
                join(field_names, " ") * "\n"
        )
        write(path, result.bytes)
        return println("systems ", length(result.bytes), " bytes")
    end
end
if abspath(PROGRAM_FILE) == @__FILE__
    CubicSystems.build()
end
