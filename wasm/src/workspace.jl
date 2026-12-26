const policies = [
    EndgameOptions(; method, max_precision = TrackerOptions().max_precision)
        for method in (:auto, :power_series, :cauchy)
]

function workspace(support, F = InterpretedSystem(instructions(support)))
    n = size(F, 2)
    p = zeros(ComplexF64, length(support.powers))
    q = copy(p)
    H = ParameterHomotopy(F, p, q)
    T = Tracker(H)
    start = zeros(ComplexF64, n)
    state = HomotopyContinuation.TrackState(copy(start), 0.0)
    E = Endgame(H, nothing; scale = ones(n), endgame = first(policies))
    proof = proof_workspace(n, F)
    pool = HomotopyContinuation.FiberPool(n, q; mode = :kantorovich, auto_escalate_arb = false)
    duplicates = HomotopyContinuation.DuplicateCache(F)
    return (; p, q, T, start, state, E, proof, pool, duplicates, support)
end
