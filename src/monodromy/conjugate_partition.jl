# The witness pool contains one label per point. A shortcut may use only
# proved matches to existing labels. In particular it must never add a point
# to the recovery pool just because its conjugate lies on another component.
function _partition_match(pool, cert, buf)
    is_certified(cert) || return 0
    kd_candidates!(buf, kd_set_box!(pool.index, cert.enclosure))
    for i in buf
        certificate_relation(cert, pool.certs[i]) === :same && return i
    end
    return 0
end

# At a real base slice a complete sample is closed under conjugation.
# This map exchanges some components. It must not be passed to union-find.
function _trace_partners(pool, buf)
    partners = Vector{Int}(undef, length(pool))
    for (i, c) in pairs(pool.certs)
        reflected = _reflected_certificate(c, conj.(c.solution))
        j = _partition_match(pool, reflected, buf)
        j == 0 && return nothing
        partners[i] = j
    end
    return all(i -> partners[partners[i]] == i, eachindex(partners)) ? partners : nothing
end

# Both translations must lie on ONE complex line in the space of offsets.
# Use a common phase and a real direction, with conj(step)/step away from ±1.
function _conjugate_trace_parameters(p0, indices, rng)
    direction = randn(rng, length(indices))
    direction .*= (
        0.2 * max(1.0, LinearAlgebra.norm(view(p0, indices))) /
            LinearAlgebra.norm(direction)
    )
    step = ComplexDF64(cispi(0.175 + 0.15 * rand(rng)))
    base = ComplexDF64.(p0)
    p1 = copy(base)
    for (j, i) in enumerate(indices)
        p1[i] += step * direction[j]
    end
    return base, p1, conj.(p1), conj(step) / step
end

# Transport along P from L to conj(L), then conjugate back to L. Require a
# full permutation. A failed path or an unresolved match rejects the draw.
function _reflected_permutation!(hits, endpoints, pool, cc, buf)
    length(endpoints) == length(hits) || return false
    for (i, x) in pairs(endpoints)
        all(isfinite, x) || return false
        cert = certify_endpoint!(
            cc, conj.(x), pool.p, 0;
            level = :mild, real_system = false, pre_refined = true
        )
        if !is_certified(cert)
            cert = certify_endpoint!(
                cc, conj.(x), pool.p, 0;
                level = :full, real_system = false, pre_refined = true
            )
        end
        j = _partition_match(pool, cert, buf)
        j == 0 && return false
        hits[i] = j
    end
    return isperm(hits)
end

# For two paths P and Q, (conj ∘ T_Q) ∘ (conj ∘ T_P) is transport along
# P followed by conj(Q). Only these products are actual loops. A square
# alone cannot find a transposition, so retain the first map as well.
function _merge_reflected_loops!(parent, hits, closed, anchor)
    merged = _merge_numerical_loop!(parent, hits[hits], closed)
    if isempty(anchor)
        append!(anchor, hits)
    else
        merged |= _merge_numerical_loop!(parent, anchor[hits], closed)
    end
    return merged
end
