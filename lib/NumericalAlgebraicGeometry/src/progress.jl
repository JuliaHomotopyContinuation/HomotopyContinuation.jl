# NAG progress panel hooks (extend Core's `Val{mode}`-dispatched progress engine).

update_progress_panel!(::Val{:pseudo_witness}, p, e, width) = _update_pseudo_witness_panel!(p, e, width)
finish_progress_mode!(::Val{:pseudo_witness}, D) = _finish_pseudo_witness_progress(D)
function finish_progress_mode!(::Val{:geometry}, D)
    report = diagnose(D)
    issues = [e.reason for e in report.events if e.outcome === :unresolved]
    _progress(
        :finish; status = report.status, issues = length(issues), reasons = unique(issues),
        witnesses = sum(degree, D.sets; init = 0), components = length(D.components)
    )
    return D
end
