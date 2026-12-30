# At a real parameter node of a conjugation-equivariant system, reflection
# maps a unique root and its uniqueness box to a unique root and box.
# Reflection is exact, including for the narrow boxes of an Arb proof.
_reflect_box(x::CDisk) = CDisk(conj(x.m), x.r)
_reflect_box(::Nothing) = nothing
@noinline function _reflect_box(A::Arblib.AcbMatrix)
    B = similar(A)
    Arblib.conjugate!(B, A)
    return B
end

function _reflected_certificate(c::SolutionCertificate, x)
    arb_enc = isnothing(c.arb_enclosure) ? nothing : (@cold _reflect_box(c.arb_enclosure)::Arblib.AcbMatrix)
    arb_uniq = isnothing(c.arb_uniqueness) ? nothing : (@cold _reflect_box(c.arb_uniqueness)::Arblib.AcbMatrix)
    return SolutionCertificate(
        0, c.certified, c.real, c.precision, x,
        _reflect_box.(c.enclosure), _reflect_box.(c.uniqueness),
        arb_enc, arb_uniq
    )
end

# Called once per new representative under the scheduler and pool locks
# (or during serial seeding). Do not recurse on the conjugate. Its image
# is already present. A real fiber can contain both members of a pair.
function _insert_conjugate!(G, nid, oid, origin, F, opts, stats, cc, dc, buf, lift)
    pool = G.nodes[nid].pool
    pid = pool.orbit_rep_point[oid]
    cert = pool.mode === :certified ? pool.certs[pid] : nothing
    !isnothing(cert) && cert.real && return
    x = conj.(pool.points[pid])
    # The weighted norm and the Newton bounds are invariant under conjugation.
    image = isnothing(cert) ? nothing : _reflected_certificate(cert, x)
    prep = _PreparedCandidate(true, x, image, pool.estimates[pid], 0, 0)
    verdict, other, arb = _commit_candidate!(pool, prep, origin, cc, buf, opts.comparison, lift)
    stats.arb_escalations += arb
    verdict === :new || return
    if !isnothing(opts.symmetry)
        _, kc, ac = _close_orbit!(pool, other, opts.symmetry, F, cc, dc, buf, lift)
        stats.krawczyk_certifications += kc
        stats.arb_escalations += ac
    end
    G.conjugate_orbits += 1
    # Keep the originating edge ID for the recapture estimator, but this
    # point has no edge match, even on the edge that supplied its partner.
    _notify_new_orbit!(G, nid, other, 0)
    return nothing
end
