const _wasm_tracker_options = TrackerOptions(; factorization = HomotopyContinuation.DenseLUOnly())
const policies = [
    EndgameOptions(;
        method,
        max_precision = _wasm_tracker_options.max_precision,
        max_qd_retries = 2,
        max_qd_detours = 6,
        allow_cauchy_qd = true
    )
        for method in (:auto, :power_series, :cauchy)
]

function workspace(support, F = InterpretedSystem(instructions(support)))
    n = size(F, 2)
    p = zeros(ComplexF64, length(support.powers))
    q = copy(p)
    H = ParameterHomotopy(F, p, q)
    T = Tracker(H; options = _wasm_tracker_options)
    start = zeros(ComplexF64, n)
    state = HomotopyContinuation.TrackState(copy(start), 0.0)
    E = Endgame(
        H, nothing; options = _wasm_tracker_options, scale = ones(n),
        endgame = first(policies), symbolic = Val(false)
    )
    proof = proof_workspace(n, F)
    pool = HomotopyContinuation.FiberPool(n, q; mode = :kantorovich, auto_escalate_arb = false)
    duplicates = HomotopyContinuation.DuplicateCache(F; lu = HomotopyContinuation.SplitLU(n))
    return (; p, q, T, start, state, E, proof, pool, duplicates, support)
end
