export CertificationSummary

"""
    CertificationSummary

Certify batches in parallel. Each worker uses a private cache. A result
iterator tracks each selected path once and supplies its successful endpoints.
With `summary = true`, return counts and the distinctness verdict. Keep at
most one batch of representative certificates in memory, in addition to the
current input batch. A temporary file holds older proof boxes. The spatial
index and file offsets grow with the number of distinct representatives.
Use `distinctness_proven` before using the distinct count.
"""
struct CertificationSummary
    certified::Int
    real::Int
    failed::Int
    distinct::Int
    distinct_real::Int
    undecided::Bool
    spilled::Int
    file_bytes::Int64
end
function Base.show(io::IO, s::CertificationSummary)
    return print(io, "CertificationSummary(", s.certified, " certified, ", s.distinct, " distinct)")
end

Base.show(io::IO, ::MIME"text/plain", s::CertificationSummary) = _print_block(io) do io
    _print_header(io, "CertificationSummary")
    println(
        io, "• $(s.certified) certified $(_plural("interval", s.certified)) ",
        "($(s.real) real, $(s.certified - s.real) complex)"
    )
    println(io, "• $(s.failed) not certified")
    println(
        io, "• $(s.distinct) distinct certified $(_plural("interval", s.distinct)) ",
        "($(s.distinct_real) real, $(s.distinct - s.distinct_real) complex)"
    )
    # Information that v2 did not have.
    s.undecided && _println_warning(
        io,
        "• distinctness not proven (overlapping intervals), see distinctness_proven"
    )
    s.spilled > 0 && println(
        io, "• $(s.spilled) $(_plural("certificate", s.spilled)) ",
        "moved to disk ($(Base.format_bytes(s.file_bytes)))"
    )
end

ncertified(s::CertificationSummary) = s.certified
nreal_certified(s::CertificationSummary) = s.real
ndistinct_certified(s::CertificationSummary) = s.distinct
ndistinct_real_certified(s::CertificationSummary) = s.distinct_real
nfailed(s::CertificationSummary) = s.failed
nduplicates(s::CertificationSummary) = s.certified - s.distinct
distinctness_proven(s::CertificationSummary) = !s.undecided

# A bucket points to a representative index. Eviction changes only where
# its certificate lives. A wide interval still triggers a full search.
struct _RootStore
    io::IOStream
    dimension::Int
    capacity::Int
    offsets::Vector{Int64}
    recent::Vector{Certificate}
end
Base.length(r::_RootStore) = length(r.offsets) + length(r.recent)

function Base.push!(r::_RootStore, c::Certificate)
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
    read(r.io, Bool) && return Serialization.deserialize(r.io)::Certificate
    index, real, precision = read(r.io, Int), read(r.io, Bool), read(r.io, Int)
    enc = read!(r.io, Vector{CDisk}(undef, r.dimension))
    uniq = read!(r.io, similar(enc))
    return Certificate(index, true, real, precision, [b.m for b in enc], enc, uniq)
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
    certs = Vector{Certificate}(undef, cnt)
    id_to_pos = Dict{Int32, Int}()
    sizehint!(id_to_pos, cnt)
    @inbounds for i in 1:cnt
        id = ids[i]
        certs[i] = r[Int(id)]
        id_to_pos[id] = i
    end
    return _CertBatchView(certs, id_to_pos)
end

Base.@nospecializeinfer function _certify_points(
        @nospecialize(F), @nospecialize(xs), @nospecialize(p);
        level::Symbol, max_precision::Int, workers::Int, summary::Bool, batch_size::Int,
        show_progress::Bool = false, @nospecialize(cache = nothing),
        refine_solution::Bool = true
    )
    if summary
        return _certify_points_summary(
            F, xs, p, level, max_precision, workers, batch_size,
            show_progress, cache, refine_solution
        )
    end
    return _certify_points_result(
        F, xs, p, level, max_precision, workers, batch_size,
        show_progress, cache, refine_solution
    )
end

Base.@nospecializeinfer @noinline function _prepare_certify_points(
        @nospecialize(F), @nospecialize(xs), @nospecialize(p),
        level::Symbol, max_precision::Int, workers::Int, batch_size::Int,
        @nospecialize(cache), refine_solution::Bool
    )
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
    return F, caches, options
end

Base.@nospecializeinfer @noinline function _certify_points_result(
        @nospecialize(F), @nospecialize(xs), @nospecialize(p),
        level::Symbol, max_precision::Int, workers::Int, batch_size::Int,
        show_progress::Bool, @nospecialize(cache), refine_solution::Bool
    )::CertificationResult
    _, caches, options = _prepare_certify_points(
        F, xs, p, level, max_precision, workers, batch_size, cache, refine_solution
    )
    cs, _, _, _ = _certify_batches_loop!(xs, p, caches, options, batch_size, nothing, show_progress)
    classes, undecided = distinct_classes(cs)
    if !isempty(undecided) && options.level === :full
        classes, undecided = _tighten_undecided_certificates!(
            cs, undecided, first(caches), p, options.real_system, options.max_precision
        )
    end
    return CertificationResult(cs, classes, undecided)
end

Base.@nospecializeinfer @noinline function _certify_points_summary(
        @nospecialize(F), @nospecialize(xs), @nospecialize(p),
        level::Symbol, max_precision::Int, workers::Int, batch_size::Int,
        show_progress::Bool, @nospecialize(cache), refine_solution::Bool
    )::CertificationSummary
    F_eff, caches, options = _prepare_certify_points(
        F, xs, p, level, max_precision, workers, batch_size, cache, refine_solution
    )
    return mktemp() do _, io
        store = _RootStore(io, size(F_eff, 2), batch_size, Int64[], Certificate[])
        d = DistinctCertifiedSolutions(F_eff, p, store, _RootIndex(size(F_eff, 2)), Int[], 0, 0, false)
        _, done, real, real_ids = _certify_batches_loop!(
            xs, p, caches, options, batch_size, d, show_progress
        )
        seekend(store.io)
        CertificationSummary(
            done - d.failed, real, d.failed, length(d), length(real_ids),
            d.undecided, length(store.offsets), position(store.io)
        )
    end
end

# Keep one producer for ResultIterator. Its solver owns mutable workspaces.
_cert_candidates(it::ResultIterator) =
    (isnothing(r.x_ext) ? r.x : r.x_ext for r in it if is_success(r))
_cert_candidates(xs) = xs

Base.@nospecializeinfer @noinline function _certify_batches_loop!(
        @nospecialize(xs), @nospecialize(p),
        @nospecialize(caches), @nospecialize(options), batch_size::Int, @nospecialize(d),
        show_progress::Bool
    )::Tuple{Vector{Certificate}, Int, Int, BitSet}
    cs = Certificate[]
    real = 0
    real_ids = BitSet()
    ncert = nreal_cert = nfailed = 0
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
            cs[base + j] = certify_endpoint!(cc, points[j], p, done + j; options...)
        end
        done += n
        empty!(points)
        for j in (base + 1):(base + n)
            c = cs[j]
            is_certified(c) ? (ncert += 1; nreal_cert += is_real(c)) : (nfailed += 1)
        end
        isnothing(d) && (show_progress && report(); return)
        for c in cs
            if !is_certified(c)
                d.failed += 1
                continue
            end
            _, _, representative, _ = _insert_certificate!(
                d, c;
                level = options.level, max_precision = options.max_precision, cache = first(caches)
            )
            if is_real(c)
                real += 1
                push!(real_ids, representative)
            end
        end
        show_progress && report()
    end
    function report()
        _observing(:monodromy) && return
        counts = (;
            certified = ncert, real_certified = nreal_cert, failed = nfailed,
            paths = seen, iterator = Int(xs isa ResultIterator),
            (
                isnothing(d) ? (;) : (;
                        distinct = length(d), distinct_real = length(real_ids),
                        spilled = length(d.roots.offsets), file_bytes = position(d.roots.io),
                    )
            )...,
        )
        _progress(:batch; stage = :certification, done = seen, total, leg = 1, legs = 1, counts)
    end
    if xs isa ResultIterator
        for r in xs
            seen += 1
            if is_success(r)
                push!(points, isnothing(r.x_ext) ? r.x : r.x_ext)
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
            push!(points, x)
            length(points) == batch_size && flush_batch!()
        end
        flush_batch!()
    end
    return (cs, done, real, real_ids)
end
