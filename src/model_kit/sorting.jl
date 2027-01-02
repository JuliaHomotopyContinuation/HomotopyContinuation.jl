module Sorting

# One stable merge sort for set-up code. `Base.sort!` compiles seven algorithms
# (radix, counting, bracketed, ...) for every element type and ordering.
function merge_sort!(v::AbstractVector, by::B, lt::L, rev::Bool) where {B, L}
    n = length(v)
    n < 2 && return v
    first_index = firstindex(v)
    precedes(a, b) = rev ? lt(by(b), by(a)) : lt(by(a), by(b))
    run = 16
    for lo in 1:run:n
        for i in (lo + 1):min(lo + run - 1, n)
            x = v[first_index + i - 1]
            j = i - 1
            while j >= lo && precedes(x, v[first_index + j - 1])
                v[first_index + j] = v[first_index + j - 1]
                j -= 1
            end
            v[first_index + j] = x
        end
    end
    run >= n && return v
    buffer = Vector{eltype(v)}(undef, n)
    while run < n
        for lo in 1:(2 * run):n
            mid = min(lo + run, n + 1)
            hi = min(lo + 2 * run, n + 1)
            i, j = lo, mid
            for k in lo:(hi - 1)
                if i < mid && (j >= hi || !precedes(v[first_index + j - 1], v[first_index + i - 1]))
                    buffer[k] = v[first_index + i - 1]
                    i += 1
                else
                    buffer[k] = v[first_index + j - 1]
                    j += 1
                end
            end
        end
        for k in 1:n
            v[first_index + k - 1] = buffer[k]
        end
        run *= 2
    end
    return v
end

sort!(v::AbstractVector; by = identity, lt = isless, rev::Bool = false) = merge_sort!(v, by, lt, rev)
sort(v::AbstractVector; by = identity, lt = isless, rev::Bool = false) = merge_sort!(collect(v), by, lt, rev)
function sortperm(v::AbstractVector; by = identity, lt = isless, rev::Bool = false)
    order = collect(1:length(v))
    return merge_sort!(order, i -> by(v[i]), lt, rev)
end

end
