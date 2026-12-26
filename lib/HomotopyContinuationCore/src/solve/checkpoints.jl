# Only save numerical work. A restored batch must still go through the global
# duplicate, retrack, cycle and certification checks with all other batches.
_start_data(H::TotalDegreeHomotopy) =
    (:total_degree, Checkpoints.content_hash(H.F.system), H.degrees, H.γ)
_start_data(H::MultiHomogeneousHomotopy) =
    (:multihomogeneous, Checkpoints.content_hash(H.F.system), H.G)
_start_data(H::CoefficientHomotopy) =
    (:coefficient, Checkpoints.content_hash(H.F.system), Checkpoints.content_hash(H.G.system))
@static if !WASM_BUILD
    _start_data(H::OpaqueHomotopy) = _start_data(unwrap_homotopy(H))
end

function _checkpoint_first_pass!(run!, batches, H, records, starts, options, scale, r_e, forcing)
    signature = Checkpoints.content_hash((_start_data(H), options, scale, r_e, forcing))
    n = size(H, 2)
    for ids in Iterators.partition(1:length(records), batches.size)
        inputs = (signature, ids, [starts[i] for i in ids])
        check(rs, _) = length(rs) == length(ids) && all(zip(rs, ids)) do (r, i)
            r.start == i && length(r.x) == n && r.stage == 0 &&
                length(r.attempts) == 1 && (!is_nonsingular(r) || all(isfinite, r.x))
        end
        snapshot = checkpoint!(
            batches.store, :first_pass, inputs;
            validate = check, revision = batches.revision
        ) do _
            run!(ids)
            records[ids]
        end
        snapshot.source === :reused && (records[ids] = checkpoint_value(snapshot))
        Progress.emit(:checkpoint; stage = :first_pass, snapshot.source)
        Progress.batch(:tracking, last(ids), length(records))
    end
    return
end

function _checkpoint_endgames!(run!, batches, H, records, certs, indices, options, scale, eo, level::CertifyMode.T)
    signature = Checkpoints.content_hash((_start_data(H), options, scale, eo, _to_symbol(level)))
    n = size(H, 2)
    done = 0
    for chunk in Iterators.partition(indices, batches.size)
        ids = collect(chunk)
        # Bind to the actual post-retrack boundary data. A retrack can change
        # a boundary point even when the start and the target stay the same.
        inputs = (signature, [(i, records[i].x, records[i].x_ext) for i in ids])
        check(rs, _) = length(rs) == length(ids) && all(zip(rs, ids)) do (row, i)
            r = row.result
            row.id == i && r isa EndgameResult && length(r.x) == n &&
                (r.kind !== :regular || all(isfinite, r.x))
        end
        snapshot = checkpoint!(
            batches.store, :initial_endgames, inputs;
            validate = check, revision = batches.revision
        ) do _
            run!(ids)
            [
                (id = i, result = records[i].endgame, cert = isnothing(certs) ? nothing : certs[i])
                    for i in ids
            ]
        end
        done += length(ids)
        Progress.emit(:checkpoint; stage = :endgame, snapshot.source)
        Progress.batch(:endgame, done, length(indices))
        if snapshot.source === :reused
            for row in checkpoint_value(snapshot)
                set_verdict!(records[row.id], row.result)
                isnothing(certs) || (certs[row.id] = row.cert)
            end
        end
    end
    return
end
