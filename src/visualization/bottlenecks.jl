##########################################################################
## Bottlenecks: pairs p ≠ q of points on the variety such that the line through
## p and q is normal to the variety at both points
##########################################################################

# The curves and surfaces with real points of full dimension, each as its
# equations, its codimension and its membership test
function _real_components(objects)
    out = []
    for object in objects
        sets = object isa WitnessSet ? [object] :
            object isa NumericalIrreducibleDecomposition ?
            reduce(vcat, values(witness_sets(object)); init = WitnessSet[]) :
            throw(ArgumentError("bottlenecks are only computed for equations and witness sets"))
        for W in sets
            n = length(variables(W.system))
            (1 <= dim(W) <= 2 && dim(W) < n) || continue
            member = x -> membership(W, x) === :member
            member(conj.(first(W.points))) || continue
            push!(out, (F = reduced_support(component_system(W)), codim = n - dim(W), member))
        end
    end
    return out
end

# The real bottlenecks with p on X and q on Y
function _bottlenecks(X, Y, rng)
    vars = variables(X.F)
    n = length(vars)
    p, q = [[ModelKit.unique_variable(Symbol(s, i), vars, Variable[]) for i in 1:n] for s in (:p, :q)]
    function conditions(C, point, s)
        ν = [ModelKit.unique_variable(Symbol(s, i), vars, Variable[]) for i in 1:C.codim]
        G = [ModelKit.subs(g, vars => point) for g in _square(C.F, rng, C.codim)]
        normal = [
            p[j] - q[j] - sum(differentiate(G[i], point[j]) * ν[i] for i in 1:C.codim)
                for j in 1:n
        ]
        return [G; normal], ν
    end
    e₁, λ = conditions(X, p, :λ)
    e₂, μ = conditions(Y, q, :μ)
    R = solve(System([e₁; e₂], [p; q; λ; μ]); seed = rand(rng, UInt32), _SOLVE...)
    pairs = Vector{_Point}[]
    # the diagonal p = q consists of singular solutions
    for z in solutions(R)
        _isreal(z[1:(2n)], 1.0e-8) || continue
        a, b = real.(z[1:n]), real.(z[(n + 1):(2n)])
        LinearAlgebra.norm(a - b) > 1.0e-4 || continue
        X.member(ComplexF64.(a)) && Y.member(ComplexF64.(b)) || continue
        push!(pairs, [a, b])
    end
    return pairs
end

function _bottleneck_layers(objects, radius, rng)
    components = _real_components(objects)
    isempty(components) && throw(ArgumentError("bottlenecks need a curve or a surface"))
    found = Vector{_Point}[]
    same(s, t) = LinearAlgebra.norm(s[1] - t[1]) + LinearAlgebra.norm(s[2] - t[2]) < 1.0e-6
    for i in eachindex(components), j in i:length(components)
        for s in _bottlenecks(components[i], components[j], rng)
            maximum(abs, [s[1]; s[2]]) <= radius || continue
            any(t -> same(s, t) || same(reverse(s), t), found) || push!(found, s)
        end
    end
    if isempty(found)
        @warn "no isolated real bottlenecks found in the picture"
        return Layer[]
    end
    sort!(found; by = s -> LinearAlgebra.norm(s[1] - s[2]))
    width = LinearAlgebra.norm(found[1][1] - found[1][2])
    middle = (found[1][1] + found[1][2]) / 2
    text = string(round(width; sigdigits = 3))
    layers = [
        _segment_layer(
            "shortest bottleneck", found[1:1]; points = found[1],
            labels = [(middle, text, "length $text")]
        ),
    ]
    rest = found[2:end]
    isempty(rest) || push!(
        layers,
        _segment_layer("bottlenecks", rest; points = reduce(vcat, rest), dashed = true)
    )
    return layers
end
