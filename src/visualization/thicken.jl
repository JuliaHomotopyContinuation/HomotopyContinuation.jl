##########################################################################
## Thickening of multiple components
##
## A component of multiplicity > 1 is drawn thicker than its reduced variety.
## A hypersurface has one normal direction: the half-width is proportional to
## multiplicity - 1, and the viewer draws the translucent shell. A curve in ℝ³
## has a normal plane: its cross section at p is the convex set whose support
## function in the direction u is the reach of the local algebra at p, sliced
## by the normal plane, in that direction.
##########################################################################

_shell(radius, multiplicity) = radius / 25 * (multiplicity - 1)

# The sum over k of ‖<Λ, (u⋅x)ᵏ>‖^(1/k) over the basis Λ of the dual space
function _reach(A, u)
    total = 0.0
    for k in 1:maximum(sum, A.indices)
        cols = findall(α -> sum(α) == k, A.indices)
        monomial = [factorial(k) / prod(factorial, A.indices[j]) * prod(u .^ A.indices[j]) for j in cols]
        v = LinearAlgebra.norm(transpose(monomial) * A.dual[cols, :])
        v > 1.0e-6 && (total += v^(1 / k))
    end
    return total
end

# Boundary points of the cross section at p, relative to p, and the outer normals.
# `nothing` where the local structure is not the generic one of the component.
function _section(system, reduced, p, t, n1, multiplicity; m = 32)
    vars = variables(system)
    plane = sum(t[i] * (vars[i] - p[i]) for i in eachindex(vars))
    # put p on the reduced curve to full accuracy
    F = System([expressions(reduced); plane], vars)
    for _ in 1:3
        J = _jacobian(F, p)
        p = p - real.(LinearAlgebra.pinv(J; rtol = 1.0e-8) * _evaluate(F, p))
    end
    plane = sum(t[i] * (vars[i] - p[i]) for i in eachindex(vars))
    A = local_algebra(System([expressions(system); plane], vars), p)
    A.multiplicity == multiplicity || return nothing
    n2 = LinearAlgebra.cross(t, n1)
    u(θ) = cos(θ) * n1 + sin(θ) * n2
    h(θ) = _reach(A, u(θ))
    θs = [2π * (k + 0.5) / m for k in 0:(m - 1)]
    offsets = [h(θ) * u(θ) + (h(θ + 1.0e-4) - h(θ - 1.0e-4)) / 2.0e-4 * u(θ + π / 2) for θ in θs]
    return p, offsets, u.(θs)
end

# A tube mesh along the traced arcs of a curve in ℝ³
function _tube(system, reduced, lines, directions, multiplicity, radius)
    width, spacing = 0.16 * radius / 3, radius / 25
    vertices, normals, triangles = _Point[], _Point[], Vector{Int}[]
    for (line, dirs) in zip(lines, directions)
        n1, previous, travelled = nothing, nothing, spacing
        for i in eachindex(line)
            i > 1 && (travelled += LinearAlgebra.norm(line[i] - line[i - 1]))
            (travelled >= spacing || i == lastindex(line)) || continue
            t = dirs[i]
            isempty(t) && continue
            travelled = 0.0
            # carry the normal frame along the curve
            start = isnothing(n1) ?
                LinearAlgebra.cross(t, abs(t[3]) < 0.9 ? [0.0, 0.0, 1.0] : [1.0, 0.0, 0.0]) : n1
            n1 = LinearAlgebra.normalize(start - LinearAlgebra.dot(start, t) * t)
            section = _section(system, reduced, line[i], t, n1, multiplicity)
            if isnothing(section)
                previous = nothing
                continue
            end
            p, offsets, outer = section
            first_index, m = length(vertices), length(offsets)
            append!(vertices, [p + width * o for o in offsets])
            append!(normals, outer)
            if !isnothing(previous)
                for k in 0:(m - 1)
                    a, b = previous + k, previous + (k + 1) % m
                    c, d = first_index + (k + 1) % m, first_index + k
                    push!(triangles, [a, b, c], [a, c, d])
                end
            end
            previous = first_index
        end
    end
    return vertices, normals, triangles
end
