# Small affine systems with known components. Make a fresh System for every trial.
# The same expressions work with either HomotopyContinuation v3 or v2.
function example(name)
    @var x y z
    a = x - 1
    name == :prefix && return System([a^2, a], [x, y])
    name == :tie && return System([a^2, x * a], [x, y])
    name == :double && return System([a^2], [x, y])
    if name == :circle
        c = x^2 + y^2 - 9
        return System([c * (x + y - 3), c * (x - y - 1)], [x, y])
    end
    if name == :mixed
        p = x * y - x^2 - z + 1
        q = x^4 + x^2 - y - 1
        return System([p * q * (x - 3) * (x - 5), p * q * (y - 3) * (y - 5), p * (z - 3) * (z - 5)], [x, y, z])
    end
    if name == :svw
        sphere = x^2 + y^2 + z^2 - 1
        return System(
            [
                (y - x^2) * sphere * (x - 1 / 2), (z - x^3) * sphere * (y - 1 / 2),
                (y - x^2) * (z - x^3) * sphere * (z - 1 / 2),
            ], [x, y, z]
        )
    end
    @var w
    name == :planes && return System([x * z, x * w, y * z, y * w], [x, y, z, w])
    if name == :adjacent
        @var u1 u2 u3 u4
        return System([x * u2 - u1 * y, y * u3 - u2 * z, z * u4 - u3 * w], [x, y, z, w, u1, u2, u3, u4])
    end
    error("Unknown example $name")
end

const examples = (:prefix, :tie, :double, :circle, :mixed)
const catalog_examples = (:planes, :adjacent, :svw)
const seeds = (17, 29, 43)

# Independent checks on the groups returned for these examples only.
# Each group must lie on the specified component and have the correct size.
# The tolerance is for comparison with the known factors, not for clustering.
function matches_components(name, d, groups)
    near(a, b) = isapprox(a, b; atol = 1.0e-7, rtol = 1.0e-7)
    one_group(n, test) = length(groups) == 1 && length(only(groups)) == n &&
        all(test, only(groups))
    if name in (:prefix, :tie, :double)
        return d == 1 ? one_group(1, v -> near(v[1], 1)) : isempty(groups)
    elseif name == :circle
        d == 1 && return one_group(2, v -> near(v[1]^2 + v[2]^2, 9))
        d == 0 && return one_group(1, v -> near(v, [2, 1]))
    elseif name == :planes
        d == 2 || return isempty(groups)
        length(groups) == 2 && all(g -> length(g) == 1, groups) || return false
        return all(I -> count(g -> near(only(g)[I], [0, 0]), groups) == 1, (1:2, 3:4))
    elseif name == :adjacent
        d == 5 || return isempty(groups)
        sort(length.(groups)) == [2, 2, 4] || return false
        # The degree-four component has rank one, so all six minors vanish.
        rank_one = only(filter(g -> length(g) == 4, groups))
        all(
            v -> all(near(v[i] * v[j + 4], v[j] * v[i + 4]) for i in 1:3 for j in (i + 1):4),
            rank_one
        ) || return false
        return all((2, 3)) do i
            count(g -> length(g) == 2 && all(v -> near(v[[i, i + 4]], [0, 0]), g), groups) == 1
        end
    elseif name == :svw
        d == 2 && return one_group(2, v -> near(sum(v .^ 2), 1))
        d == 0 && return one_group(1, v -> near(v, fill(0.5, 3)))
        d == 1 && sort(length.(groups)) == [1, 1, 1, 3] || return false
        cubic = only(filter(g -> length(g) == 3, groups))
        all(v -> near(v[2], v[1]^2) && near(v[3], v[1]^3), cubic) || return false
        lines = [only(g) for g in groups if length(g) == 1]
        any(v -> near(v[[1, 3]], [1 / 2, 1 / 8]), lines) || return false
        return all(x -> any(v -> near(v[1:2], [x, 1 / 2]), lines), (-sqrt(0.5), sqrt(0.5)))
    elseif name == :mixed
        d == 2 && return one_group(2, v -> near(v[1] * v[2] - v[1]^2 + 1, v[3]))
        if d == 1
            length(groups) == 2 || return false
            return all((3, 5)) do z
                any(groups) do g
                    length(g) == 4 && all(
                        v -> near(v[3], z) &&
                            near(v[1]^4 + v[1]^2 - 1, v[2]), g
                    )
                end
            end
        elseif d == 0
            length(groups) == 8 && all(g -> length(g) == 1, groups) || return false
            return all(Iterators.product((3, 5), (3, 5), (3, 5))) do xyz
                any(g -> near(only(g), collect(xyz)), groups)
            end
        end
    end
    return false
end
