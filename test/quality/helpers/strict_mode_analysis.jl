# Shared StrictMode `:typestable` proof helper for `strict_mode.jl`.
# Requires `Test`, `StrictMode`, `StrictModeTest`, and `unexempted_dispatch`
# (from `test/quality/helpers/jet_analysis.jl`) in scope.
#
# Runtime dispatch is accepted only when JET charges every dispatch site to
# `exemptions` and matches at least one listed exemption. Returning `Union{}`
# is rejected on explicit entry points unless `allow_bottom = true`.

function typestable_failures(
        f, types::Tuple, targets, exemptions;
        allow_bottom::Bool = false,
        source_pattern::Regex = r"^(src|lib|ext)/",
    )
    findings = StrictModeTest.proof_findings(f, types; guarantees = (:typestable,))
    isempty(findings) && error("StrictMode returned no findings for $(f)$(types)")
    tt = Tuple{typeof(f), types...}
    jet_checked = false
    jet_exempted_only = false
    return filter(findings) do finding
        finding.status === :pass && return false
        allow_bottom && startswith(finding.reason, "return type Union{} ") && return false
        dispatch_only = finding.status === :fail &&
            startswith(finding.reason, "internal instability / runtime dispatch (") &&
            !occursin("unoptimized frame", finding.reason)
        if dispatch_only
            if !jet_checked
                hit = Set{Tuple{Symbol, String, String}}()
                unex = unexempted_dispatch(tt, targets, exemptions, hit; source_pattern)
                jet_exempted_only = isempty(unex) && !isempty(hit)
                jet_checked = true
            end
            return !jet_exempted_only
        end
        return true
    end
end

function test_strict_mode_signatures(
        signatures, targets, exemptions;
        label::AbstractString = "StrictMode",
    )
    @testset "compiled type stability ($label)" begin
        @test !isempty(signatures)
        for (f, types) in signatures
            failures = typestable_failures(f, types, targets, exemptions)
            isempty(failures) || @info join(
                ("$(r.func)$(r.signature) at $(r.file):$(r.line): $(r.reason)" for r in failures),
                "\n",
            )
            @test isempty(failures)
        end
    end
    return
end
