# The raw ABI keeps its prebuilt cubic interpreters. Larger inputs provide
# a sparse list of monomials per row at run time, with the same ModelKit
# evaluation and Taylor interface for all tracker precisions.
struct Support
    powers::Vector{Vector{Int}}
    offsets::Vector{Int}
end
slots(a::Support, i) = a.offsets[i]:(a.offsets[i + 1] - 1)
function cubic_support(n)
    keys = [[power_at(k, j) for j in 1:n] for k in families[n]]
    return Support(repeat(keys, n), [1 + i * length(keys) for i in 0:n])
end

# Evaluate a power in a residual without a loop proportional to the degree.
function positive_power(x, d)
    y = one(x)
    while d > 0
        isodd(d) && (y *= x)
        d >>= 1
        d > 0 && (x *= x)
    end
    return y
end
# The expression graph uses ModelKit's own instruction nodes. Leaves are
# parameter and variable slots. Each inner node references earlier slots.
# Compile once per support. The tracker executes standard ModelKit tapes.
using HomotopyContinuation.ModelKit: Instruction, InstructionSequence, OP_ADD, OP_MUL, OP_STOP
mutable struct Graph
    nodes::Vector{Instruction}
    next::Int
end
function node!(g, op, x, y)
    g.next += 1
    push!(g.nodes, Instruction((Int32(x), Int32(y), Int32(1), Int32(1)), op, Int32(g.next)))
    return g.next
end
function instructions(support)
    np = length(support.powers)
    n = length(support.offsets) - 1
    g = Graph(Instruction[], np + n)
    outputs = Tuple{Int, Int}[]
    for i in 1:n
        value = 0
        for k in slots(support, i)
            term = k
            for (j, d) in enumerate(support.powers[k])
                base = np + j
                while d > 0
                    isodd(d) && (term = node!(g, OP_MUL, term, base))
                    d >>= 1
                    d > 0 && (base = node!(g, OP_MUL, base, base))
                end
            end
            value = value == 0 ? term : node!(g, OP_ADD, value, term)
        end
        push!(outputs, (i, value))
    end
    stop = Int32(g.next)
    push!(g.nodes, Instruction((stop, stop, stop, stop), OP_STOP, stop))
    return InstructionSequence(
        g.nodes, Float64[], 1:0, 1:np, (np + 1):(np + n), nothing,
        outputs, n, g.next, outputs, Tuple{Int, Int}[], true, false,
        false, false, false, Instruction[], Instruction[], Instruction[], Instruction[]
    )
end
