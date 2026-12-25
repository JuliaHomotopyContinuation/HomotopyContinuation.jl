# Only save numerical work. A restored batch must still go through the global
# duplicate, retrack, cycle and certification checks with all other batches.
_start_data(H::TotalDegreeHomotopy) =
    (:total_degree, _checkpoint_hash(H.F.system), H.degrees, H.γ)
_start_data(H::MultiHomogeneousHomotopy) =
    (:multihomogeneous, _checkpoint_hash(H.F.system), H.G)
_start_data(H::CoefficientHomotopy) =
    (:coefficient, _checkpoint_hash(H.F.system), _checkpoint_hash(H.G.system))
_start_data(H::ToricHomotopy) = (:toric, H.table, H.cell_c_hat, H.cell_m_hat,
    H.cell_ρ, H.cell_e, H.has_cell_gauge, H.cell_of_path, _checkpoint_hash(H.F_generic.system))

function _checkpoint_first_pass!(run!, batches, H, records, starts, options, scale, r_e, forcing)
    signature = _checkpoint_hash((_start_data(H), options, scale, r_e, forcing))
    n = size(H, 2)
    for ids in Iterators.partition(1:length(records), batches.size)
        inputs = (signature, ids, [starts[i] for i in ids])
        check(rs, _) = length(rs) == length(ids) && all(zip(rs, ids)) do (r, i)
            r.start == i && length(r.x) == n && r.stage == 0 &&
                length(r.attempts) == 1 && (!is_nonsingular(r) || all(isfinite, r.x))
        end
        snapshot = checkpoint!(batches.store, :first_pass, inputs;
            validate = check, revision = batches.revision) do _
            run!(ids)
            records[ids]
        end
        snapshot.source === :reused && (records[ids] = checkpoint_value(snapshot))
        _progress(:checkpoint; stage = :first_pass, snapshot.source)
        _progress_batch(:tracking, last(ids), length(records))
    end
end

function _checkpoint_endgames!(run!, batches, H, records, certs, indices, options, scale, eo, level)
    signature = _checkpoint_hash((_start_data(H), options, scale, eo, level))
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
        snapshot = checkpoint!(batches.store, :initial_endgames, inputs;
            validate = check, revision = batches.revision) do _
            run!(ids)
            [(id = i, result = records[i].endgame, cert = isnothing(certs) ? nothing : certs[i])
                for i in ids]
        end
        done += length(ids)
        _progress(:checkpoint; stage = :endgame, snapshot.source)
        _progress_batch(:endgame, done, length(indices))
        if snapshot.source === :reused
            for row in checkpoint_value(snapshot)
                set_verdict!(records[row.id], row.result)
                isnothing(certs) || (certs[row.id] = row.cert)
            end
        end
    end
end
