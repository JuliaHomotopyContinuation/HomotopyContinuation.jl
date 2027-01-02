module Checkpoints

# A checkpoint is a completed mathematical stage, independent of tracker workspaces.
import Arblib
import Mmap
import MultiFloats
import Serialization
import SHA

using ..ModelKit: ModelKit
using ..Printing: Printing
using ..Progress: Progress

export CheckpointStore, MemoryCheckpoints, DirectoryCheckpoints, Checkpoint,
    CheckpointRejected, checkpoint!, checkpoint_value

"""
    CheckpointStore

An abstract type for storing intermediate results. A new type of store has to implement the following two functions:
* `HomotopyContinuation.read_checkpoint(store, key)` returns the stored bytes, or `nothing` if there is no record for `key`.
* `HomotopyContinuation.write_checkpoint!(store, key, bytes)` stores one complete record.

Here, `key` is a SHA-256 hash in lowercase hexadecimal digits. An interrupted call of `write_checkpoint!` must not leave an incomplete record.
Note that the records are read with Julia's deserialization. Therefore, only use data which you trust.
See also `DirectoryCheckpoints` and `MemoryCheckpoints`.
"""
abstract type CheckpointStore end

"""
    MemoryCheckpoints()

A `CheckpointStore` which stores the intermediate results in memory.
"""
struct MemoryCheckpoints <: CheckpointStore
    records::Dict{String, Vector{UInt8}}
    lock::ReentrantLock
end
MemoryCheckpoints() = MemoryCheckpoints(Dict{String, Vector{UInt8}}(), ReentrantLock())

function read_checkpoint(store::MemoryCheckpoints, key::String)
    return lock(store.lock) do
        data = get(store.records, key, nothing)
        isnothing(data) ? nothing : copy(data)
    end
end

function write_checkpoint!(store::MemoryCheckpoints, key::String, bytes::Vector{UInt8})
    lock(store.lock) do
        store.records[key] = copy(bytes)
    end
    return nothing
end

"""
    DirectoryCheckpoints(path)

A `CheckpointStore` which stores the intermediate results as files in the directory `path`. The directory is created if it does not exist.

Damaged files are detected by a checksum. Note that the files are read with Julia's deserialization.
Therefore, only open a directory which you trust.
"""
struct DirectoryCheckpoints <: CheckpointStore
    path::String
    function DirectoryCheckpoints(path::AbstractString)
        isempty(strip(path)) && throw(ArgumentError("provide a nonempty checkpoint directory"))
        dir = abspath(path)
        mkpath(dir)
        return new(dir)
    end
end

const _CheckpointDestination = Union{AbstractString, CheckpointStore}
_checkpoint_store(path::AbstractString) = DirectoryCheckpoints(path)
_checkpoint_store(store::Union{Nothing, CheckpointStore}) = store
_checkpoint_store(_) = throw(ArgumentError("provide a checkpoint directory or a CheckpointStore"))

function _checkpoint_path(store::DirectoryCheckpoints, key::String)
    occursin(r"\A[0-9a-f]{64}\z", key) || throw(ArgumentError("invalid checkpoint key"))
    return joinpath(store.path, key * ".hc")
end

function read_checkpoint(store::DirectoryCheckpoints, key::String)
    path = _checkpoint_path(store, key)
    return isfile(path) ? read(path) : nothing
end

function _publish_checkpoint(f, store::DirectoryCheckpoints, key::String)
    path = _checkpoint_path(store, key)
    # A same-directory rename replaces the old file without an unlink window.
    return mktemp(store.path) do temp, io
        result = f(io)
        flush(io)
        @static if Sys.isunix()
            ccall(:fsync, Cint, (Cint,), fd(io))
        end
        close(io)
        Base.Filesystem.rename(temp, path)
        result
    end
end

function write_checkpoint!(store::DirectoryCheckpoints, key::String, bytes::Vector{UInt8})
    return _publish_checkpoint(store, key) do io
        write(io, bytes) == length(bytes) || error("incomplete checkpoint write")
        nothing
    end
end

"""
    Checkpoint

An intermediate result returned by `checkpoint!`. The stored value is returned by `checkpoint_value`.

The field `source` is `:computed` for a new value, `:reused` if the value was loaded from the store, `:refreshed` if it was computed
again with `refresh = true`, and `:repaired` if the stored record was damaged or not valid and the value was computed again.
"""
struct Checkpoint
    stage::Symbol
    key::String
    id::String
    source::Symbol
    payload::Vector{UInt8}
end

function Base.show(io::IO, c::Checkpoint)
    return print(io, "Checkpoint(:", c.stage, ", :", c.source, ", ", c.id[1:12], "…)")
end

"""
    CheckpointRejected

The exception thrown by `checkpoint!` if a newly computed value is not valid. In this case, the value is not stored.
"""
struct CheckpointRejected <: Exception
    stage::Symbol
    key::String
    value::Any
end
function Base.showerror(io::IO, e::CheckpointRejected)
    print(io, "Checkpoint validation failed at ", e.stage)
    if e.value isa NamedTuple
        for (field, label) in ((:dimension, "dimension"), (:leg, "leg"), (:index, "path"))
            haskey(e.value, field) && print(io, ", ", label, " ", e.value[field])
        end
        haskey(e.value, :reason) && print(io, " (", e.value.reason, ")")
    end
    return print(io, ". Use diagnose(err) for details. Key ", e.key)
end

Base.@nospecializeinfer @noinline function _checkpoint_bytes(@nospecialize(value))
    io = IOBuffer()
    Serialization.serialize(io, value)
    take!(io)
end

# Bind the payload to its exact position in the computation. A file copied
# from another stage must fail before any attempt to deserialize it.
function _checkpoint_digest(key, bytes)
    ctx = SHA.SHA2_256_CTX()
    SHA.update!(ctx, codeunits(key))
    SHA.update!(ctx, bytes)
    return SHA.digest!(ctx)
end

# The layout is: SHA256(key || serialized value), then the value.
# Hash the file in bounded chunks so the serializer can write directly to an
# IOStream. On read, verify and decode the same open file, even across a rename.
const _DIGEST_BYTES = 32
function _checkpoint_digest(key, io::IOStream)
    ctx = SHA.SHA2_256_CTX()
    SHA.update!(ctx, codeunits(key))
    buf = Vector{UInt8}(undef, min(256 * 1024, filesize(io) - position(io)))
    while !eof(io)
        n = readbytes!(io, buf)
        SHA.update!(ctx, buf, n)
    end
    return SHA.digest!(ctx)
end

function _verified_checkpoint(f, store::DirectoryCheckpoints, key; map_payload = false)
    path = _checkpoint_path(store, key)
    isfile(path) || return nothing
    # A writable handle permits a private, writable mapping of a stage. Never
    # expose a read-only mapping as a mutable Vector on read-only filesystems.
    io = try
        open(path, map_payload ? "r+" : "r")
    catch err
        map_payload && err isa SystemError || rethrow()
        open(path, "r")
    end
    return try
        filesize(io) > _DIGEST_BYTES || return :damaged
        expected = read(io, _DIGEST_BYTES)
        _checkpoint_digest(key, io) == expected || return :damaged
        seek(io, _DIGEST_BYTES)
        f(io, bytes2hex(expected))
    finally
        close(io)
    end
end

# Only stage handles need persistent access to the exact original bytes. A
# private mapping keeps large snapshots valid across atomic replacement.
# Copy small records to avoid a separate mapping for every small path batch.
function _stage_payload(io::IOStream)
    n = filesize(io) - _DIGEST_BYTES
    # A mapped file may prevent the publication rename on Windows.
    (n <= 64 * 1024 || !iswritable(io) || Sys.iswindows()) && return read(io, n)
    return Mmap.mmap(io, Vector{UInt8}, (n,), _DIGEST_BYTES; grow = false, shared = false)
end

Base.@nospecializeinfer @noinline function _write_snapshot(
        store::DirectoryCheckpoints,
        key::String, @nospecialize(value), @nospecialize(check = nothing)
    )
    _publish_checkpoint(store, key) do io
        write(io, zeros(UInt8, _DIGEST_BYTES))
        Serialization.serialize(io, value)
        seek(io, _DIGEST_BYTES)
        digest = _checkpoint_digest(key, io)
        seekstart(io)
        write(io, digest) == _DIGEST_BYTES || error("incomplete checkpoint checksum")
        isnothing(check) && return nothing
        # The validator receives an independent value and can reject the
        # stage before publication. Rolling snapshots are validated in place.
        seek(io, _DIGEST_BYTES)
        check(Serialization.deserialize(io))
        seek(io, _DIGEST_BYTES)
        (; payload = _stage_payload(io), id = bytes2hex(digest))
    end
end

# Explicit memory stores and third-party stores retain the byte-vector API.
Base.@nospecializeinfer @noinline function _write_snapshot(
        @nospecialize(store::CheckpointStore),
        key::String, @nospecialize(value), @nospecialize(check = nothing)
    )
    payload = _checkpoint_bytes(value)
    isnothing(check) || check(Serialization.deserialize(IOBuffer(payload)))
    digest = _checkpoint_digest(key, payload)
    write_checkpoint!(store, key, vcat(digest, payload))
    (; payload, id = bytes2hex(digest))
end

Base.@nospecializeinfer @noinline _checkpoint_hash(@nospecialize(value)) =
    bytes2hex(SHA.sha256(_checkpoint_bytes(value)))

function _checkpoint_key(stage, revision, inputs, parents)
    # Bump the format for incompatible changes to the record or its interpretation.
    env = (
        :hc_checkpoint_v3, VERSION, Sys.MACHINE, pkgversion(parentmodule(@__MODULE__)),
        pkgversion(Arblib), pkgversion(MultiFloats),
    )
    return _checkpoint_hash((env, stage, revision, inputs, map(p -> p.id, parents)))
end

function _read_snapshot(store::DirectoryCheckpoints, key)
    return _verified_checkpoint(store, key; map_payload = true) do io, id
        (; payload = _stage_payload(io), id)
    end
end

function _read_snapshot(store, key)
    record = read_checkpoint(store, key)
    isnothing(record) && return nothing
    length(record) > 32 || return :damaged
    payload = record[33:end]
    digest = _checkpoint_digest(key, payload)
    digest == view(record, 1:32) || return :damaged
    return (; payload, id = bytes2hex(digest))
end

"""
    checkpoint_value(c::Checkpoint)

Returns a copy of the value stored in the checkpoint `c`.
"""
function checkpoint_value(c::Checkpoint)
    bytes2hex(_checkpoint_digest(c.key, c.payload)) == c.id ||
        throw(ArgumentError("damaged checkpoint in memory"))
    return Serialization.deserialize(IOBuffer(c.payload))
end

"""
    checkpoint!(compute, store, stage, inputs; validate, parents = (), revision = 1, refresh = false)

Compute `compute(inputs, parent_values...)` and store the result in `store`, or load the result if it was already stored.
Returns a `Checkpoint`. Here, `store` is a `CheckpointStore` or the path of a directory, and the symbol `stage` is a name for the computation.

A result is only accepted if `validate(value, inputs, parent_values...)` returns `true`. If this is not the case for a stored
result, then it is computed again. If it is not the case for a new result, a `CheckpointRejected` exception is thrown, and the previous record is kept.

Note that a stored result is identified by `stage`, `inputs`, `parents` and `revision`. Therefore, `inputs` should contain all the data on which the
result depends, including the options and the random seed. The inputs and the result must be serializable.

### Options

* `validate`: The function that checks a result.
* `parents = ()`: A tuple of earlier checkpoints. Their values are passed to `compute` and `validate`.
* `revision = 1`: An integer which should be changed when `compute` or `validate` is changed.
* `refresh = false`: If `true`, the result is computed again even if it is stored.
"""
Base.@nospecializeinfer function checkpoint!(
        @nospecialize(compute),
        @nospecialize(store::_CheckpointDestination), stage::Symbol, @nospecialize(inputs);
        @nospecialize(validate), @nospecialize(parents::Tuple = ()),
        revision::Integer = 1, refresh::Bool = false
    )
    _checkpoint_impl!(compute, store, stage, inputs, validate, parents, Int(revision), refresh)
end

Base.@nospecializeinfer @noinline function _checkpoint_impl!(
        @nospecialize(compute),
        @nospecialize(store::_CheckpointDestination), stage::Symbol, @nospecialize(inputs),
        @nospecialize(validate), @nospecialize(parents::Tuple), revision::Int, refresh::Bool
    )
    all(p -> p isa Checkpoint, parents) || throw(ArgumentError("expected Checkpoint parents"))
    store = _checkpoint_store(store)
    input_bytes = _checkpoint_bytes(inputs)
    key = _checkpoint_key(stage, revision, input_bytes, parents)
    args() = (Serialization.deserialize(IOBuffer(input_bytes)), map(checkpoint_value, parents)...)
    check(value) = validate(value, args()...) === true

    record = refresh ? nothing : _read_snapshot(store, key)
    if record isa NamedTuple && check(Serialization.deserialize(IOBuffer(record.payload)))
        return Checkpoint(stage, key, record.id, :reused, record.payload)
    end

    value = compute(args()...)
    accept(v) = check(v) || throw(CheckpointRejected(stage, key, value))
    saved = _write_snapshot(store, key, value, accept)
    source = refresh ? :refreshed : isnothing(record) ? :computed : :repaired
    Checkpoint(stage, key, saved.id, source, saved.payload)
end

# The order of terms in ModelKit can depend on which variables a session
# interned first. Hash the DAG by content, sorting only commutative operations.
function _checkpoint_hash(F::ModelKit.System)
    seen = Dict{Int32, String}()
    function fingerprint(id)
        haskey(seen, id) && return seen[id]
        node = ModelKit.dag_node(id)
        k = node.kind
        data = if k === ModelKit.NK_ADD || k === ModelKit.NK_MUL
            children = k === ModelKit.NK_ADD ? node.add_terms : node.mul_factors
            num_val = ModelKit.lit_to_num(node.num)
            if k === ModelKit.NK_ADD
                (num_val, sort!([(fingerprint(i), _checkpoint_hash(ModelKit.lit_to_num(a))) for (i, a) in children]))
            else
                (num_val, sort!([(fingerprint(i), _checkpoint_hash(a)) for (i, a) in children]))
            end
        elseif k === ModelKit.NK_POW
            (fingerprint(node.aux), fingerprint(node.aux2))
        elseif k === ModelKit.NK_UNARY
            (node.aux, fingerprint(node.aux2))
        else
            (node.sym, ModelKit.lit_to_num(node.num))
        end
        return seen[id] = _checkpoint_hash((k, data))
    end
    return _checkpoint_hash(
        (
            F.variables, F.parameters, F.variable_groups,
            [(ModelKit.name(v), fingerprint(e.id)) for (v, e) in F.defs],
            [fingerprint(e.id) for e in F.expressions],
        )
    )
end

# Two slots retain a previous generation if the last write was damaged.
mutable struct _RollingCheckpoint
    store::CheckpointStore
    key::String
    generation::Int
end

function _read_rolling(store::DirectoryCheckpoints, key)
    return _verified_checkpoint(store, key) do io, _
        Serialization.deserialize(io)
    end
end

function _read_rolling(store::CheckpointStore, key)
    data = _read_snapshot(store, key)
    return data isa NamedTuple ? Serialization.deserialize(IOBuffer(data.payload)) : nothing
end

function _open_rolling(store, stage, inputs, validate)
    store = _checkpoint_store(store)
    key = _checkpoint_key(stage, 1, _checkpoint_bytes(inputs), ())
    log = _RollingCheckpoint(store, key, 0)
    latest = nothing
    for slot in 0:1
        entry = _read_rolling(store, _checkpoint_hash((key, slot)))
        entry isa NamedTuple || continue
        if entry.generation > log.generation && validate(entry.value)
            latest = entry.value
            log.generation = entry.generation
        end
    end
    return log, latest
end

Base.@nospecializeinfer @noinline function _save_rolling!(
        log::_RollingCheckpoint,
        @nospecialize(value), @nospecialize(validate)
    )
    generation = log.generation + 1
    key = _checkpoint_hash((log.key, generation % 2))
    validate(value) || throw(CheckpointRejected(:monodromy, key, value))
    _write_snapshot(log.store, key, (; generation, value))
    log.generation = generation
    nothing
end

Base.@nospecializeinfer @noinline function _geometry_stage(
        @nospecialize(f),
        @nospecialize(store), name::Symbol, @nospecialize(inputs), @nospecialize(validate);
        revision::Int = 1
    )
    isnothing(store) && return f()
    c = checkpoint!(
        _ -> f(), store, name, inputs;
        validate = (result, _) -> validate(result), revision
    )
    Progress.emit(:checkpoint; stage = name, c.source)
    checkpoint_value(c)
end

Base.show(io::IO, c::MemoryCheckpoints) = print(
    io, "MemoryCheckpoints(",
    Printing.count_string(length(c.records), "record"), ")"
)
Base.show(io::IO, c::DirectoryCheckpoints) = print(io, "DirectoryCheckpoints(", repr(c.path), ")")
Base.show(io::IO, e::CheckpointRejected) = showerror(io, e)

# Clean unexported module API (no `_` prefixes across module boundaries)
const Destination = _CheckpointDestination
const store = _checkpoint_store
const content_hash = _checkpoint_hash
const open_rolling = _open_rolling
const save_rolling! = _save_rolling!
const geometry_stage = _geometry_stage

end # module Checkpoints
