# Run separately in each package environment. Keep the methods in a plain
# text file so reviewers can compare dispatch and keywords as well as names.
using HomotopyContinuation
const HC = HomotopyContinuation

function _is_submodule_of(m::Module, root::Module)
    cur = m
    while true
        cur === root && return true
        p = parentmodule(cur)
        p === cur && return false
        cur = p
    end
    return
end

function inventory(dir)
    mkpath(dir)
    return open(joinpath(dir, "methods.tsv"), "w") do methods_io
        println(methods_io, "module\tname\tdefining_module\tsignature\tkeywords")
        open(joinpath(dir, "bindings.tsv"), "w") do io
            println(io, "module\tname\tkind\tshow")
            modules = isdefined(HC, :TrackerCode) ? (HC, HC.ModelKit, HC.TrackerCode) : (HC, HC.ModelKit)
            for mod in modules, name in names(mod)
                value = isdefined(mod, name) ? getfield(mod, name) : nothing
                kind = !isdefined(mod, name) ? "undefined" :
                    value isa Union ? "union" : value isa Type ? (isabstracttype(value) ? "abstract" : "type") :
                    value isa Module ? "module" : value isa Function ? "function" : "value"
                display_method = "-"
                if kind == "type"
                    m = which(show, Tuple{IO, value})
                    display_method = string(m.module, " ", m.sig)
                end
                println(io, join((nameof(mod), name, kind, display_method), '\t'))
                (value isa Union{DataType, UnionAll, Function}) || continue
                for m in methods(value)
                    # Exclude methods from unrelated packages extending e.g. norm.
                    own = m.module in modules
                    own || _is_submodule_of(m.module, parentmodule(value)) || continue
                    keywords = join(Base.kwarg_decl(m), ",")
                    println(methods_io, join((nameof(mod), name, m.module, m.sig, keywords), '\t'))
                end
            end
        end
    end
end
inventory(only(ARGS))
