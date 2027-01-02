using Test: @test, @testset
using HomotopyContinuation
using SemialgebraicSets

# Intentional type-erasure seams (opaque wrappers, cold orchestration structs,
# UI/progress observers, and symbolic IR storage). Every other struct field in
# HomotopyContinuation and its extensions must have a concrete type so accidental
# abstract fields on hot structs fail CI immediately.
const ALLOWED_ABSTRACT_FIELDS = Set{String}(
    [
        "HomotopyContinuation.CertifiedPathTracking._ExactSegment.p0_exact",
        "HomotopyContinuation.CertifiedPathTracking._ExactSegment.p1_exact",
        "HomotopyContinuation.Checkpoints.CheckpointRejected.value",
        "HomotopyContinuation.Checkpoints._RollingCheckpoint.store",
        "HomotopyContinuation.HCCore.BatchWorkspace.F_int",
        "HomotopyContinuation.HCCore.BatchWorkspace.batch_work",
        "HomotopyContinuation.HCCore.BatchWorkspace.batch_work_ref",
        "HomotopyContinuation.HCCore.ChartTemplate.parent_templates",
        "HomotopyContinuation.HCCore.ChordSegment.work",
        "HomotopyContinuation.HCCore.DDResidualBuf.aux",
        "HomotopyContinuation.HCCore.Endgame.certsys",
        "HomotopyContinuation.HCCore.EndgameFinishSink.deferred",
        "HomotopyContinuation.HCCore.Extended.aux",
        "HomotopyContinuation.HCCore.OpaqueHomotopy.inner",
        "HomotopyContinuation.HCCore.OpaqueHomotopy.inner_ref",
        "HomotopyContinuation.HCCore.OpaqueHomotopy.kernel",
        "HomotopyContinuation.HCCore.OpaqueSegment.inner",
        "HomotopyContinuation.HCCore.OpaqueSegment.inner_ref",
        "HomotopyContinuation.HCCore.OpaqueSystem.inner",
        "HomotopyContinuation.HCCore.OpaqueSystem.inner_ref",
        "HomotopyContinuation.HCCore.ReverseCheckSink.starts",
        "HomotopyContinuation.HCCore.Solver.base_starts",
        "HomotopyContinuation.HCCore.Solver.bootstrap_opts",
        "HomotopyContinuation.HCCore.Solver.core_solver",
        "HomotopyContinuation.HCCore.Solver.lift_bufs",
        "HomotopyContinuation.HCCore.Solver.pool",
        "HomotopyContinuation.HCCore.SymmetryGroup.generators",
        "HomotopyContinuation.HCCore._CertBatchState.points",
        "HomotopyContinuation.HCCore._CertBatchTask.points",
        "HomotopyContinuation.HCCore._DispatchHomotopyChecked.H",
        "HomotopyContinuation.HCCore._HomotopySolveTask.H",
        "HomotopyContinuation.HCCore._HomotopySolveTask.bitmask",
        "HomotopyContinuation.HCCore._HomotopySolveTask.starts",
        "HomotopyContinuation.HCCore._HomotopySolveTask.stop_early_cb",
        "HomotopyContinuation.HCCore._InterruptTask.expected",
        "HomotopyContinuation.HCCore._InterruptTask.targets",
        "HomotopyContinuation.HCCore._InterruptTask.task",
        "HomotopyContinuation.HCCore._SolverPool.Es",
        "HomotopyContinuation.HCCore._SolverPool.dcs",
        "HomotopyContinuation.HCCore._StartsSolveTask.F",
        "HomotopyContinuation.HCCore._StartsSolveTask.starts",
        "HomotopyContinuation.HCCore._TypedHomotopyChecked.H",
        "HomotopyContinuation.HCCore._TypedHomotopySolveTask.H",
        "HomotopyContinuation.HCCore._TypedHomotopySolveTask.starts",
        "HomotopyContinuation.HCCore._TypedReusingChecked.S",
        "HomotopyContinuation.HCCore._TypedReusingChecked.exp_arg",
        "HomotopyContinuation.HCCore._TypedReusingChecked.p",
        "HomotopyContinuation.HCCore._TypedReusingChecked.q",
        "HomotopyContinuation.HCCore._TypedReusingNoParamTask.S",
        "HomotopyContinuation.HCCore._TypedReusingNoParamTask.exp_arg",
        "HomotopyContinuation.HCCore._TypedReusingNoParamTask.path_range",
        "HomotopyContinuation.HCCore._TypedReusingNoParamTask.q",
        "HomotopyContinuation.HCCore._TypedReusingStartsTask.S",
        "HomotopyContinuation.HCCore._TypedReusingStartsTask.exp_arg",
        "HomotopyContinuation.HCCore._TypedReusingStartsTask.p",
        "HomotopyContinuation.HCCore._TypedReusingStartsTask.q",
        "HomotopyContinuation.HCCore._TypedReusingStartsTask.starts",
        "HomotopyContinuation.ModelKit.InstructionSequence.constants",
        "HomotopyContinuation.ModelKit.TapeBuilder.constants",
        "HomotopyContinuation.ModelKit.TaylorPlans.plans",
        "HomotopyContinuation.ModelKit._RowExpansion.constants",
        "HomotopyContinuation.ModelKit._RowPlan.constants",
        "HomotopyContinuation.Monodromy.MonodromyGraph.F_cert",
        "HomotopyContinuation.Monodromy.MonodromyOptions.parameter_sampler",
        "HomotopyContinuation.Monodromy.MonodromyOptions.stop_callback",
        "HomotopyContinuation.Monodromy.MonodromyResult.parameters",
        "HomotopyContinuation.Monodromy.MonodromyResult.system",
        "HomotopyContinuation.Monodromy._SchedulerState.trace_hook",
        "HomotopyContinuation.NumericalAlgebraicGeometry.ProjectedDecomposition.map",
        "HomotopyContinuation.NumericalAlgebraicGeometry.PseudoWitnessSet.map",
        "HomotopyContinuation.NumericalAlgebraicGeometry._ProductSlices.map",
        "HomotopyContinuation.Progress.TerminalProgress.io",
        "HomotopyContinuation.Progress._ProgressObserver.emit",
        "HomotopyContinuation.StartSystems._AbInitioDictTask.F",
        "HomotopyContinuation.StartSystems._AbInitioDictTask.expected",
        "HomotopyContinuation.StartSystems._AbInitioDictTask.seed",
        "HomotopyContinuation.StartSystems._AbInitioSolverPlan.pool_stage2",
        "HomotopyContinuation.StartSystems._AbInitioSolverPlan.starts",
        "HomotopyContinuation.StartSystems._AbInitioStreamTask.F",
        "HomotopyContinuation.StartSystems._AbInitioStreamTask.bitmask",
        "HomotopyContinuation.StartSystems._AbInitioStreamTask.stop_early_cb",
        "HomotopyContinuation.StartSystems._AbInitioTypedTask.F",
        "HomotopyContinuation.StartSystems._AbInitioTypedTask.target_parameters",
        "HomotopyContinuation.StartSystems._AbInitioTypedTask.variable_groups",
    ],
)

function collect_submodules(root::Module)
    mods = Module[root]
    seen = Set{Module}(mods)
    i = 1
    while i <= length(mods)
        m = mods[i]
        i += 1
        for name in names(m; all = true, imported = false)
            isdefined(m, name) || continue
            val = getfield(m, name)
            if val isa Module && parentmodule(val) === m && !(val in seen)
                push!(seen, val)
                push!(mods, val)
            end
        end
    end
    return mods
end

function contains_typevar(t)
    t isa TypeVar && return true
    t isa UnionAll && return true
    if t isa DataType
        return any(contains_typevar, t.parameters)
    elseif t isa Union
        return contains_typevar(t.a) || contains_typevar(t.b)
    end
    return false
end

function is_abstract_field_type(ft)
    (ft === Any || isabstracttype(ft)) && return true
    if !contains_typevar(ft) && ft isa DataType && ft <: AbstractArray
        et = eltype(ft)
        return et === Any || isabstracttype(et)
    end
    return false
end

@testset "Concrete struct fields" begin
    ext = Base.get_extension(
        HomotopyContinuation, :HomotopyContinuationSemialgebraicSetsExt
    )
    @test ext isa Module
    mods = vcat(collect_submodules(HomotopyContinuation), Module[ext])

    seen_typenames = Set{Core.TypeName}()
    found_keys = Set{String}()
    unexpected = String[]

    for m in mods
        for name in names(m; all = true, imported = false)
            isdefined(m, name) || continue
            val = getfield(m, name)
            val isa Type || continue
            u = Base.unwrap_unionall(val)
            (u isa DataType && isstructtype(u) && !isabstracttype(u) && u.name.module === m) ||
                continue
            startswith(string(u.name.name), "#") && continue
            u.name in seen_typenames && continue
            push!(seen_typenames, u.name)

            w = Base.unwrap_unionall(u.name.wrapper)
            for (fn, ft) in zip(fieldnames(w), fieldtypes(w))
                is_abstract_field_type(ft) || continue
                key = "$(m).$(w.name.name).$(fn)"
                push!(found_keys, key)
                if !(key in ALLOWED_ABSTRACT_FIELDS)
                    push!(unexpected, "$(key)::$(ft)")
                end
            end
        end
    end

    stale = sort!(collect(setdiff(ALLOWED_ABSTRACT_FIELDS, found_keys)))
    @test sort!(unexpected) == String[]
    @test stale == String[]
end
