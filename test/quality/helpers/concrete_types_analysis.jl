# Shared CheckConcreteStructs contract helper for root and subpackage
# `concrete_types.jl` scripts. Requires `Test` and `CheckConcreteStructs.all_concrete`
# to be in scope.

function parametric_instantiations!(found, T, seen, modules)
    T in seen && return found
    push!(seen, T)
    if T isa Union
        parametric_instantiations!(found, T.a, seen, modules)
        parametric_instantiations!(found, T.b, seen, modules)
    elseif T isa DataType
        own = T.name.module in modules
        own && !isempty(T.parameters) && isconcretetype(T) && isstructtype(T) &&
            !(T <: Function) && push!(found, T)
        foreach(p -> parametric_instantiations!(found, p, seen, modules), T.parameters)
        own && isconcretetype(T) &&
            foreach(F -> parametric_instantiations!(found, F, seen, modules), fieldtypes(T))
    end
    return found
end

function workload_instantiations(modules, run, workloads)
    outputs = map(name -> run(Val(name)), workloads)
    found, seen = Set{DataType}(), Set{Any}()
    for mod in modules, name in names(mod; all = true)
        isdefined(mod, name) || continue
        for method in methods(getfield(mod, name))
            method.module in modules || continue
            for mi in Base.specializations(method)
                mi isa Core.MethodInstance &&
                    parametric_instantiations!(found, mi.specTypes, seen, modules)
            end
        end
    end
    foreach(output -> parametric_instantiations!(found, typeof(output), seen, modules), outputs)
    return found
end

function _collect_submodules(root_modules)
    out = Module[]
    seen = Set{Module}()
    function visit(m::Module)
        m in seen && return
        push!(seen, m)
        push!(out, m)
        for name in names(m; all = true)
            isdefined(m, name) || continue
            val = getfield(m, name)
            val isa Module || continue
            val === m && continue
            parentmodule(val) === m || continue
            visit(val)
        end
        return
    end
    for m in root_modules
        visit(m)
    end
    return out
end

function test_concrete_types(
        root_modules, run, workloads;
        allowlist::Set{Tuple{Symbol, Symbol}} = Set{Tuple{Symbol, Symbol}}()
    )
    modules = _collect_submodules(root_modules)
    @testset "CheckConcreteStructs" begin
        checked = Set{Tuple{Symbol, Symbol}}()
        seen_types = Set{DataType}()
        for mod in modules, name in names(mod; all = true)
            isdefined(mod, name) || continue
            T = getfield(mod, name)
            T isa Type || continue
            u = Base.unwrap_unionall(T)
            u isa DataType || continue
            isabstracttype(u) && continue
            isstructtype(u) || continue
            parentmodule(u) === mod || continue
            startswith(string(name), "#") && continue
            u in seen_types && continue
            push!(seen_types, u)
            key = (nameof(mod), nameof(u))
            push!(checked, key)
            label = length(modules) == 1 ? "$(nameof(u))" : "$(nameof(mod)).$(nameof(u))"
            @testset "$label" begin
                if key in allowlist
                    # Fail if an allowlisted struct became concrete so the list can only shrink.
                    @test !all_concrete(T; verbose = false)
                else
                    @test all_concrete(T; verbose = false)
                end
            end
        end
        for key in allowlist
            key[1] in nameof.(modules) || continue
            @test key in checked
        end
        @testset "$(first(string(T), 100))" for T in sort!(collect(workload_instantiations(modules, run, workloads)); by = string)
            key = (nameof(parentmodule(T)), nameof(T))
            key in allowlist && continue
            @test all_concrete(T; verbose = false)
        end
    end
    return nothing
end
