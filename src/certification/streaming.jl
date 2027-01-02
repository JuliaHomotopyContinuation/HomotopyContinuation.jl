export CertificationSummary

"""
    CertificationSummary

The result of [`certify`](@ref) with the option `summary = true`. It contains the numbers of certified solutions, but not the certificates.
Use [`ncertified`](@ref), [`ndistinct_certified`](@ref), [`nreal_certified`](@ref) and [`ncomplex_certified`](@ref) to obtain them.

If [`distinctness_proven`](@ref) returns `false`, it could not be decided for some solutions whether they are equal. In this case, [`ndistinct_certified`](@ref) is only
an upper bound for the number of distinct certified solutions.
If there are many distinct solutions, their certificates are moved to a temporary file during the computation.
"""
struct CertificationSummary
    certified::Int
    real::Int
    nonreal::Int
    failed::Int
    distinct::Int
    distinct_real::Int
    distinct_nonreal::Int
    undecided::Bool
    spilled::Int
    file_bytes::Int64
end
# Older summaries retained only proofs of reality.
CertificationSummary(c, real, failed, d, dr, undecided, spilled, bytes) =
    CertificationSummary(c, real, 0, failed, d, dr, 0, undecided, spilled, bytes)
function Base.show(io::IO, s::CertificationSummary)
    bound = s.undecided ? "at most " : ""
    return print(io, "CertificationSummary(", s.certified, " certified, ", bound, s.distinct, " distinct)")
end

Base.show(io::IO, ::MIME"text/plain", s::CertificationSummary) = Printing.block(io) do io
    Printing.header(io, "CertificationSummary")
    println(
        io, "• $(s.certified) certified $(Printing.plural("interval", s.certified)) ",
        _reality_counts(s.certified, s.real, s.nonreal)
    )
    println(io, "• $(s.failed) not certified")
    bound = s.undecided ? "at most " : ""
    println(
        io, "• $bound$(s.distinct) distinct certified $(Printing.plural("interval", s.distinct)) ",
        _reality_counts(s.distinct, s.distinct_real, s.distinct_nonreal)
    )
    # Further information.
    s.undecided && Printing.warnln(
        io,
        "• distinctness not proven (overlapping intervals), see distinctness_proven"
    )
    s.spilled > 0 && println(
        io, "• $(s.spilled) $(Printing.plural("certificate", s.spilled)) ",
        "moved to disk ($(Base.format_bytes(s.file_bytes)))"
    )
end

ncertified(s::CertificationSummary) = s.certified
nreal_certified(s::CertificationSummary) = s.real
ncomplex_certified(s::CertificationSummary) = s.nonreal
ndistinct_certified(s::CertificationSummary) = s.distinct
ndistinct_real_certified(s::CertificationSummary) = s.distinct_real
ndistinct_complex_certified(s::CertificationSummary) = s.distinct_nonreal
nfailed(s::CertificationSummary) = s.failed
export nnotcertified, certificate_index
"""
    nnotcertified(C)

Return the number of given solutions that could not be certified.
"""
nnotcertified(s::CertificationSummary) = s.failed
nnotcertified(C::CertificationResult) = length(certificates(C)) - ncertified(C)
"""
    certificate_index(c::SolutionCertificate)

Return the index of the solution certificate. Here the index refers to the index of the
provided solution candidates.
"""
certificate_index(c::SolutionCertificate) = c.index
nduplicates(s::CertificationSummary) = s.certified - s.distinct
distinctness_proven(s::CertificationSummary) = !s.undecided

# A bucket points to a representative index. Eviction changes only where
# its certificate lives. A wide interval still triggers a full search.
struct _RootStore
    io::IOStream
    dimension::Int
    capacity::Int
    offsets::Vector{Int64}
    recent::Vector{SolutionCertificate}
end
Base.length(r::_RootStore) = length(r.offsets) + length(r.recent)

function Base.push!(r::_RootStore, c::SolutionCertificate)
    if length(r.recent) == r.capacity
        seekend(r.io)
        for old in r.recent
            push!(r.offsets, position(r.io))
            # The common case needs only two arrays of Float64 balls.
            # Use Julia serialization for certificates with Arb matrices.
            arb = !isnothing(old.arb_enclosure) || !isnothing(old.arb_uniqueness)
            write(r.io, arb)
            if arb
                Serialization.serialize(r.io, old)
            else
                write(r.io, old.index, old.real, old.precision, old.enclosure, old.uniqueness)
            end
        end
        empty!(r.recent)
    end
    push!(r.recent, c)
    return r
end

function Base.getindex(r::_RootStore, i::Int)
    i > length(r.offsets) && return r.recent[i - length(r.offsets)]
    seek(r.io, r.offsets[i])
    read(r.io, Bool) && return Serialization.deserialize(r.io)::SolutionCertificate
    index, real, precision = read(r.io, Int), read(r.io, Bool), read(r.io, Int)
    enc = read!(r.io, Vector{CDisk}(undef, r.dimension))
    uniq = read!(r.io, similar(enc))
    return SolutionCertificate(index, true, real, precision, [b.m for b in enc], enc, uniq)
end

@inline function _kd_store_coord(r::_RootStore, id::Int, ax::Int32)::Float64
    noff = length(r.offsets)
    enc = id > noff ? @inbounds(r.recent[id - noff]).enclosure : r[id].enclosure
    return _kd_enc_coord(enc, ax)
end
@inline function _kd_store_rad(r::_RootStore, id::Int, ax::Int32)::Float64
    noff = length(r.offsets)
    enc = id > noff ? @inbounds(r.recent[id - noff]).enclosure : r[id].enclosure
    return _kd_enc_rad(enc, ax)
end

function _kd_snapshot(r::_RootStore, pts::Vector{Int32}, lo::Int, hi::Int)
    noff = length(r.offsets)
    has_spilled = false
    @inbounds for i in lo:hi
        if Int(pts[i]) <= noff
            has_spilled = true
            break
        end
    end
    has_spilled || return r
    # Load each needed certificate once in ascending id order for sequential disk reads.
    cnt = hi - lo + 1
    ids = Vector{Int32}(undef, cnt)
    @inbounds for i in 1:cnt
        ids[i] = pts[lo + i - 1]
    end
    sort!(ids)
    certs = Vector{SolutionCertificate}(undef, cnt)
    id_to_pos = Dict{Int32, Int}()
    sizehint!(id_to_pos, cnt)
    @inbounds for i in 1:cnt
        id = ids[i]
        certs[i] = r[Int(id)]
        id_to_pos[id] = i
    end
    return _CertBatchView(certs, id_to_pos)
end
