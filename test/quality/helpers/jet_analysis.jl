# JET analysis shared by root and subpackage quality checks.

function package_method(frame, targets)
    method = frame.linfo.def
    return method isa Method && method.module in targets ? method : nothing
end

const REPOSITORY = dirname(dirname(dirname(@__DIR__)))

# The package call site a report is attributed to: the innermost frame owned by
# `owners` whose source matches `source_pattern`, as `(function, path, callee)`
# with `path` relative to the repository. `callee` is the immediate non-package
# function invoked by that frame (`"Module.name"`), `"Base"` for a function of
# Base or Core, whose internal names change between Julia versions, or `":self"`
# when the dispatch happens directly inside the package frame itself.
function call_site(report, owners; source_pattern::Regex = r"^(lib/[^/]+/)?(src|ext)/")
    vst = report.vst
    for idx in length(vst):-1:1
        method = package_method(vst[idx], owners)
        method === nothing && continue
        path = replace(relpath(string(method.file), REPOSITORY), '\\' => '/')
        occursin(source_pattern, path) || continue
        name = string(method.name)
        startswith(name, "#") && (name = split(name, '#')[2])
        callee = if idx < length(vst)
            callee_def = vst[idx + 1].linfo.def
            if callee_def isa Method && Base.moduleroot(callee_def.module) in (Base, Core)
                "Base"
            elseif callee_def isa Method
                cname = string(callee_def.name)
                startswith(cname, "#") && (cname = split(cname, '#')[2])
                "$(callee_def.module).$cname"
            else
                string(callee_def)
            end
        else
            ":self"
        end
        return (Symbol(name), path, callee)
    end
    return nothing
end

# Every lock's slow path reaches `Base.wait_forever`, the scheduler's last resort,
# which prints a fatal error through `display_error`.
scheduler_fatal_error(report) = any(report.vst) do frame
    method = frame.linfo.def
    method isa Method && method.module === Base && method.name === :wait_forever
end

# Logging macros (`@info`, `@warn`) call `Base.fixup_stdlib_path(@__FILE__)`, whose
# cold branch reaches `print_to_string` depending on JET's cache order.
stdlib_path_fixup(report) = any(report.vst) do frame
    method = frame.linfo.def
    method isa Method && method.module === Base && method.name === :fixup_stdlib_path
end

report_text(report) = sprint(show, MIME("text/plain"), report)

function test_no_reports(reports)
    isempty(reports) || @info "unexpected JET reports" map(report_text, reports)
    @test isempty(reports)
    return
end

# Runtime dispatch reachable from `tt` charged to a call site of `owners` outside `exemptions`.
function unexempted_dispatch(
        tt, owners, exemptions, hit = Set{Tuple{Symbol, String, String}}();
        source_pattern::Regex = r"^(lib/[^/]+/)?(src|ext)/",
    )
    return filter(JET.get_reports(JET.report_opt(tt))) do r
        r isa JET.OptimizationFailureReport &&
            (isempty(r.vst) || package_method(r.vst[end], owners) === nothing) && return false
        scheduler_fatal_error(r) && return false
        stdlib_path_fixup(r) && return false
        site = call_site(r, owners; source_pattern)
        site === nothing && return false
        push!(hit, site)
        return !haskey(exemptions, site)
    end
end
