module Literature

using LinearAlgebra, Random, TOML, HomotopyContinuationCore, CertifiedPathTracking, MonodromyHomotopy, NumericalAlgebraicGeometry, HomotopyContinuationCore.ModelKit

const catalog = TOML.parsefile(joinpath(@__DIR__, "catalog.toml"))
const additional = TOML.parsefile(joinpath(@__DIR__, "additional.toml"))
const cases = merge(catalog, additional)

# Read the same small polynomial language with either scalar or symbolic operands.
# Only allow literals, listed names and arithmetic. Never execute fixture code.
function polynomial(e, names, number; bound = false)
    e isa Real && return bound ? abs(number(e)) : number(e)
    e isa Symbol && return bound ? max(1, abs(names[e])) : names[e]
    e isa Expr && e.head === :call || error("invalid expression $e")
    op, args... = e.args
    if op === :^
        length(args) == 2 && args[2] isa Int && args[2] >= 0 || error("invalid power $e")
        return polynomial(args[1], names, number; bound)^args[2]
    end
    f = op === :+ ? (+) : op === :- ? (-) : op === :* ? (*) :
        op === :/ && length(args) == 2 ? (/) :
        error("invalid operation $op")
    if bound && op === :/
        return polynomial(first(args), names, number; bound) / abs(polynomial(last(args), names, number))
    end
    bound && op === :- && (f = (+))
    return f((polynomial(a, names, number; bound) for a in args)...)
end

function system(name)
    data = cases[name]
    symbols = Symbol.(data["variables"])
    vars = Variable.(symbols)
    params = Symbol.(get(data, "parameters", String[]))
    values = map(get(data, "values", String[])) do v
        polynomial(Meta.parse(v), Dict(), identity)
    end
    @assert length(values) == length(params)
    @assert allunique([symbols; params])
    rows = Meta.parse.(data["equations"])
    env = Dict{Symbol, Any}(zip([symbols; params], [vars; values]))
    F = System(Expression[polynomial(e, env, identity) for e in rows], vars)
    function evaluate_rows(x; bound = false)
        names = Dict(zip([symbols; params], [x; values]))
        return Complex{BigFloat}[polynomial(e, names, BigFloat; bound) for e in rows]
    end
    return (; F, data, evaluate_rows)
end

# Centered differences in 256-bit arithmetic avoid sharing the solver's
# symbolic differentiation, simplification and instruction evaluator.
function probe(problem, seed)
    (; F, evaluate_rows) = problem
    m, n = size(F)
    rng = Xoshiro(seed)
    x, v = randn(rng, ComplexF64, n), randn(rng, ComplexF64, n)
    u, J = zeros(ComplexF64, m), zeros(ComplexF64, m, n)
    evaluate_and_jacobian!(u, J, InterpretedSystem(F), x)
    return setprecision(256) do
        a, b = Complex{BigFloat}.(x), Complex{BigFloat}.(v)
        h = big(2.0)^(-65)
        expected = evaluate_rows(a)
        derivative = (evaluate_rows(a + h * b) - evaluate_rows(a - h * b)) / (2h)
        relative(y, z) = Float64.(abs.(y - z) ./ max.(1, abs.(z)))
        (; values = relative(u, expected), derivatives = relative(J * v, derivative))
    end
end

end
