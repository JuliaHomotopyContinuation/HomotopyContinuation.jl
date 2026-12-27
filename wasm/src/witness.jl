# An affine complete intersection of m equations in n variables needs
# n-m generic cuts. Track the regular points on that slice to two parallel
# translations and use the native trace defect to check the sample.
const witness_slice = ComplexF64[]
const trace_error = Ref(Inf)
witness_trace() = trace_error[]
function slice_value(i::Int32)
    0 <= i < 2length(witness_slice) || return NaN
    z = witness_slice[1 + (i >> 1)]
    return iseven(i) ? real(z) : imag(z)
end
function translated_points(model, shift, factor, method)
    n = length(model.names)
    copyto!(staged, witness_slice)
    for i in eachindex(shift)
        staged[i * (n + 1)] += factor * shift[i]
    end
    entry = solve_target(model, 0, method)
    entry.error == 0 && length(entry.result.roots) == length(starts[]) || return Point[]
    points = Point[]
    for i in entry.paths
        i > 0 && entry.result.roots[i].kind == 1 || return Point[]
        push!(points, last(entry.result.roots[i].path))
    end
    return points
end
function wasm_witness(method::Int32, seed::Int32)
    empty!(witness_slice)
    trace_error[] = Inf
    answer[] = Result()
    empty!(batch)
    empty!(staged)
    starts[] = Point[]
    model = family[]
    length(model.blocks) == 1 && model.slices > 0 || return Int32(-35)
    0 <= method <= 2 || return Int32(-22)
    rng = Seed(reinterpret(UInt32, seed))
    for _ in 1:model.width
        push!(staged, complex(2uniform!(rng) - 1, 2uniform!(rng) - 1))
    end
    status = bind!(model, 0)
    status < 0 && return status
    f = polynomial(length(model.names))
    f === nothing && return Int32(-23)
    0 < f.bound <= path_budget[] || return Int32(-34)
    result = _total_degree(f, rng, method)
    for root in result.roots
        root.kind == 1 && push!(starts[], copy(last(root.path)))
    end
    base_coefficients[] = f.coefficients
    append!(witness_slice, staged)
    if !isempty(starts[])
        shift = ComplexF64[0.2cis(2π * uniform!(rng)) for _ in 1:model.slices]
        left = translated_points(model, shift, -1.0, method)
        right = translated_points(model, shift, 1.0, method)
        if !isempty(left) && !isempty(right)
            trace_error[] = HomotopyContinuation.Monodromy.relative_trace_error(starts[], left, right, ComplexF64(-1), 1.0e-3)
        end
    end
    empty!(staged)
    answer[] = result
    return Int32(length(result.roots))
end
push!(prepared_exports, (wasm_witness, (Int32, Int32)), (slice_value, (Int32,)), (witness_trace, ()))
