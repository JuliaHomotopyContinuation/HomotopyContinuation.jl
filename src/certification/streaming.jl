export CertificationSummary

"""
    CertificationSummary

Certify batches in parallel. Each worker uses a private cache. A result
iterator tracks each selected path once and supplies its successful endpoints.
With `summary = true`, return counts and the distinctness verdict. Keep at
most one batch of representative certificates in memory, in addition to the
current input batch. A temporary file holds older proof boxes. The spatial
index and file offsets grow with the number of distinct representatives.
Use `distinctness_proven` before using the distinct count. The field
`undecided` refers to equality between roots. Use `nreal_certified` and
`ncomplex_certified` for proofs of reality and nonreality. The remaining
certified roots have undecided reality.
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
    print(io, "CertificationSummary(", s.certified, " certified, ", bound, s.distinct, " distinct)")
end

Base.show(io::IO, ::MIME"text/plain", s::CertificationSummary) = Printing.block(io) do io
    Printing.header(io, "CertificationSummary")
    println(io, "• $(s.certified) certified $(Printing.plural("interval", s.certified)) ",
        _reality_counts(s.certified, s.real, s.nonreal))
    println(io, "• $(s.failed) not certified")
    bound = s.undecided ? "at most " : ""
    println(io, "• $bound$(s.distinct) distinct certified $(Printing.plural("interval", s.distinct)) ",
        _reality_counts(s.distinct, s.distinct_real, s.distinct_nonreal))
    # Information that v2 did not have.
    s.undecided && Printing.warnln(io,
        "• distinctness not proven (overlapping intervals), see distinctness_proven")
    s.spilled > 0 && println(io, "• $(s.spilled) $(Printing.plural("certificate", s.spilled)) ",
        "moved to disk ($(Base.format_bytes(s.file_bytes)))")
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

The number of given solutions that could not be certified.
"""
nnotcertified(s::CertificationSummary) = s.failed
nnotcertified(C::CertificationResult) = length(certificates(C)) - ncertified(C)
"""
    certificate_index(c::SolutionCertificate)

The index of the solution that `c` belongs to in the list given to [`certify`](@ref).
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
    r
end

function Base.getindex(r::_RootStore, i::Int)
    i > length(r.offsets) && return r.recent[i-length(r.offsets)]
    seek(r.io, r.offsets[i])
    read(r.io, Bool) && return Serialization.deserialize(r.io)::SolutionCertificate
    index, real, precision = read(r.io, Int), read(r.io, Bool), read(r.io, Int)
    enc = read!(r.io, Vector{CDisk}(undef, r.dimension))
    uniq = read!(r.io, similar(enc))
    SolutionCertificate(index, true, real, precision, [b.m for b in enc], enc, uniq)
end

@inline function _kd_store_coord(r::_RootStore, id::Int, ax::Int32)::Float64
    noff = length(r.offsets)
    enc = id > noff ? @inbounds(r.recent[id - noff]).enclosure : r[id].enclosure
    _kd_enc_coord(enc, ax)
end
@inline function _kd_store_rad(r::_RootStore, id::Int, ax::Int32)::Float64
    noff = length(r.offsets)
    enc = id > noff ? @inbounds(r.recent[id - noff]).enclosure : r[id].enclosure
    _kd_enc_rad(enc, ax)
end

function _kd_snapshot(r::_RootStore, pts::Vector{Int32}, lo::Int, hi::Int)
    noff = length(r.offsets)
    has_spilled = false
    @inbounds for i = lo:hi
        if Int(pts[i]) <= noff
            has_spilled = true
            break
        end
    end
    has_spilled || return r
    # Load each needed certificate once in ascending id order for sequential disk reads.
    cnt = hi - lo + 1
    ids = Vector{Int32}(undef, cnt)
    @inbounds for i = 1:cnt
        ids[i] = pts[lo + i - 1]
    end
    sort!(ids)
    certs = Vector{SolutionCertificate}(undef, cnt)
    id_to_pos = Dict{Int32,Int}()
    sizehint!(id_to_pos, cnt)
    @inbounds for i = 1:cnt
        id = ids[i]
        certs[i] = r[Int(id)]
        id_to_pos[id] = i
    end
    _CertBatchView(certs, id_to_pos)
end

Base.@nospecializeinfer function _certify_points(@nospecialize(F), @nospecialize(xs), @nospecialize(p);
        level::Symbol, max_precision::Int, workers::Int, summary::Bool, batch_size::Int,
        show_progress::Bool = false, @nospecialize(cache = nothing),
        refine_solution::Bool = true)
    _certify_points_impl(F, xs, p, level, max_precision, workers, summary, batch_size,
        show_progress, cache, refine_solution)
end

Base.@nospecializeinfer @noinline function _certify_points_impl(@nospecialize(F), @nospecialize(xs), @nospecialize(p),
        level::Symbol, max_precision::Int, workers::Int, summary::Bool, batch_size::Int,
        show_progress::Bool, @nospecialize(cache), refine_solution::Bool, @nospecialize(chart = nothing))
    level in (:mild, :full) || throw(ArgumentError("level must be :mild or :full"))
    workers > 0 && batch_size > 0 || throw(ArgumentError("workers and batch_size must be positive"))
    if length(F.system.parameters) != (isnothing(p) ? 0 : length(p))
        xs isa ResultIterator && throw(DimensionMismatch("invalid parameter count"))
        throw(ArgumentError("invalid parameter count"))
    end
    # Construct worker tapes only once, even when the input has many batches.
    nw = min(workers, Threads.nthreads(:default), batch_size, max(1, length(xs)))
    if !isnothing(cache)
        F = _checked_cache_system(F, cache)
    end
    first_cache = isnothing(cache) ? certify_cache(F) : cache
    caches = [k == 1 ? first_cache : certify_cache(worker_system(F)) for k in 1:nw]
    options = (; level, max_precision, refine_solution, real_system = is_real_cert_system(F, p))
    if summary
        return mktemp() do _, io
            store = _RootStore(io, size(F, 2), batch_size, Int64[], SolutionCertificate[])
            d = DistinctCertifiedSolutions(F, p, store, _RootIndex(size(F, 2)), Int[], 0, 0, false)
            _certify_batches(xs, p, caches, options, batch_size, d, show_progress, chart)
        end
    end
    _certify_batches(xs, p, caches, options, batch_size, nothing, show_progress, chart)
end

# Keep one producer for ResultIterator. Its solver owns mutable workspaces.
_cert_candidates(it::ResultIterator) =
    (isnothing(r.x_ext) ? r.x : r.x_ext for r in it if is_nonsingular(r))
_cert_candidates(xs) = xs

Base.@nospecializeinfer @noinline function _certify_batches(@nospecialize(xs), @nospecialize(p),
        @nospecialize(caches), @nospecialize(options), batch_size::Int, @nospecialize(d),
        show_progress::Bool, @nospecialize(chart))
    cs = SolutionCertificate[]
    real_ids, nonreal_ids = BitSet(), BitSet()
    ncert = nreal_cert = nnonreal_cert = nfailed = 0
    done = 0
    seen = 0
    total = length(xs)
    dim = size(first(caches).F, 2)
    points = Any[]
    sizehint!(points, batch_size)
    function flush_batch!()
        n = length(points)
        n == 0 && return
        all(x -> length(x) == dim, points) || throw(DimensionMismatch("invalid point dimension"))
        base = isnothing(d) ? done : 0
        resize!(cs, base + n)
        each_path(view(caches, 1:min(n, length(caches))), n) do cc, j
            c = certify_endpoint!(cc, points[j], p, done + j; options...)
            cs[base + j] = isnothing(d) ? _with_candidate(c, points[j]) : c
        end
        done += n
        empty!(points)
        isnothing(d) && !show_progress && return
        for j in base+1:base+n
            c = cs[j]
            if !is_certified(c)
                nfailed += 1
                continue
            end
            ncert += 1
            if !isnothing(d)
                _, _, representative, _ = _insert_certificate!(d, c;
                    level = options.level, max_precision = options.max_precision, cache = first(caches))
            end
            if is_real(c)
                nreal_cert += 1
                isnothing(d) || push!(real_ids, representative)
            elseif _proven_nonreal(c)
                nnonreal_cert += 1
                isnothing(d) || push!(nonreal_ids, representative)
            end
        end
        show_progress && report()
    end
    function report()
        Progress.observing(:monodromy) && return
        counts = (; certified = ncert, real_certified = nreal_cert,
            nonreal_certified = nnonreal_cert, failed = nfailed,
            paths = seen, iterator = Int(xs isa ResultIterator),
            (isnothing(d) ? (;) : (; distinct = length(d), distinct_real = length(real_ids),
                distinct_nonreal = length(nonreal_ids),
                spilled = length(d.roots.offsets), file_bytes = position(d.roots.io)))...)
        Progress.emit(:batch; stage = :certification, done = seen, total, leg = 1, legs = 1, counts)
    end
    # Normalize on the producer. Keep iterator order, skipped paths and memory bounds.
    candidate(x) = isnothing(chart) ? x : _normalize_start(chart, x)
    if xs isa ResultIterator
        for r in xs
            seen += 1
            if is_nonsingular(r)
                push!(points, candidate(isnothing(r.x_ext) ? r.x : r.x_ext))
                length(points) == batch_size && flush_batch!()
            elseif show_progress && seen % batch_size == 0
                report()
            end
        end
        flush_batch!()
        show_progress && report()
    else
        for x in xs
            seen += 1
            push!(points, candidate(x))
            length(points) == batch_size && flush_batch!()
        end
        flush_batch!()
    end
    if isnothing(d)
        classes, undecided = distinct_classes(cs)
        if !isempty(undecided) && options.level === :full
            classes, undecided = _tighten_undecided_certificates!(
                cs, undecided, first(caches), p, options.real_system, options.max_precision)
        end
        return CertificationResult(cs, classes, undecided, first(caches).F.cache.f64.eval.sequence)
    end
    store = d.roots
    seekend(store.io)
    CertificationSummary(ncert, nreal_cert, nnonreal_cert, nfailed, length(d),
        length(real_ids), length(nonreal_ids), d.undecided, length(store.offsets), position(store.io))
end
