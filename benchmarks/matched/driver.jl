using Serialization, SHA, LinearAlgebra, Random
const mode = ARGS[1]
const src = ENV["FAIR_SRC"]
const cache = ENV["FAIR_CACHE"]
const out = joinpath(src, "data")
const reps = parse(Int, get(ENV, "REPS", "3")); @assert reps >= 2
include(joinpath(src, "benchmarks/harness/load_system.jl"))
BLAS.set_num_threads(1); @assert Threads.nthreads() == 1
if startswith(mode, "hc-") || mode == "certify"
    using HomotopyContinuation
    const pkg = HomotopyContinuation
    @assert pkgversion(pkg) == v"2.22.4"
else
    using HomotopyContinuation
    const pkg = HomotopyContinuation
end

hashfile(p) = open(io -> bytes2hex(sha256(io)), p)
function digest(x)
    io = IOBuffer(); serialize(io, x)
    return bytes2hex(sha256(take!(io)))
end
function setup(F, d)
    if startswith(mode, "hc-")
        H = pkg.ParameterHomotopy(F, d.p₀, d.p₁; compile = mode == "hc-all" ? :all : :none)
        return first(pkg.solver_startsolutions(H, d.start; seed = UInt32(0x6831)))
    else
        G = pkg.ModelKit.InterpretedSystem(F)
        return pkg.ParameterHomotopy(G, d.p₀, d.p₁)
    end
end
function run(S, starts)
    return if startswith(mode, "hc-")
        pkg.solve(S, starts; threading = false, show_progress = false, catch_interrupt = false)
    else
        pkg.solve(S, starts; certify = :none)
    end
end
function endpoints(R)
    if startswith(mode, "hc-")
        return [(; status = pkg.is_success(r) && pkg.is_singular(r) ? :singular : Symbol(r.return_code), x = copy(pkg.solution(r))) for r in R]
    end
    return [(; status = r.status, x = copy(r.x)) for r in R.records]
end
function docert(F, xs, p)
    opts = (; threading = false, show_progress = false, compile = :none)
    isempty(xs) && return (0, 0, 0, 0)
    excluded = 0
    C = try
        pkg.certify(F, xs, p; opts...)
    catch e
        e isa LinearAlgebra.LAPACKException || rethrow()
        keep = filter(xs) do x
            try
                pkg.certify(F, [x], p; opts...); true
            catch e2
                e2 isa LinearAlgebra.LAPACKException || rethrow(); false
            end
        end
        excluded = length(xs) - length(keep); isempty(keep) && return (0, 0, 0, excluded)
        pkg.certify(F, keep, p; opts...)
    end
    return (pkg.ncertified(C), pkg.ndistinct_certified(C), pkg.ndistinct_real_certified(C), excluded)
end
function writefile(f, p)
    tmp = p * ".tmp"; open(f, tmp, "w")
    return mv(tmp, p; force = true)
end
function scenario(name, m)
    dir = joinpath(out, m, name); mkpath(dir)
    file = joinpath(cache, name * ".jls"); h = hashfile(file); d = deserialize(file)
    desc = load_system(d.system); @assert desc.vars == d.vars && desc.params == d.params
    tp = joinpath(dir, "times.tsv")
    if isfile(tp)
        old = readlines(tp)[2:end]; @assert length(old) == reps + 1
        @assert all(r -> split(r, '\t')[4] == h, old) "refusing stale cache: $tp"
    end
    if mode == "certify"
        isfile(joinpath(dir, "times.tsv")) || return
        isfile(joinpath(dir, "cert.tsv")) && return
        F = build_system(desc, pkg.Variable, pkg.System)
        writefile(joinpath(dir, "cert.tsv")) do io
            println(io, "rep\tpaths\tregular\tsingular\tcertified\tdistinct\tdistinct_real\tsingular_lapack\tcert_first_s\tcert_warm_s")
            for p in sort(filter(endswith(".jls"), readdir(dir)))
                obj = deserialize(joinpath(dir, p)); @assert obj.cache_sha == h
                E = obj.E; xs = [e.x for e in E if e.status in (:success, :singular)]
                t = @elapsed C = docert(F, xs, d.p₁)
                ts = Float64[]
                for _ in 1:reps
                    GC.gc(); tw = @elapsed C2 = docert(F, xs, d.p₁); @assert C2 == C
                    push!(ts, tw)
                end
                println(io, join((p, length(E), count(e -> e.status == :success, E), count(e -> e.status == :singular, E), C..., t, join(ts, ',')), '\t'))
            end
        end
        return
    end
    # Outputs for one immutable (revision,mode,scenario) may be resumed unchanged.
    isfile(joinpath(dir, "times.tsv")) && return
    inputs = digest((d.start, d.p₀, d.p₁)); Random.seed!(0x6831)
    sym = @elapsed F = build_system(desc, pkg.Variable, pkg.System)
    st = @elapsed S = setup(F, d)
    seen = Dict{String, Int}(); rows = []
    for rep in 0:reps
        GC.gc(); Random.seed!(0x6831)
        # Rep 0 exercises exactly the same full set, not just the first path.
        sec = @elapsed R = run(S, d.start)
        E = endpoints(R); @assert length(E) == length(d.start) && inputs == digest((d.start, d.p₀, d.p₁))
        eh = digest(E); origin = get!(seen, eh, rep)
        if origin == rep
            writefile(io -> serialize(io, (; cache_sha = h, E)), joinpath(dir, "end$rep.jls"))
        end
        push!(rows, (name, m, length(E), h, rep, sym, st, sec, origin, eh, string(typeof(S))))
        println(name, " ", m, " ", rep, " ", sec); flush(stdout)
    end
    return writefile(joinpath(dir, "times.tsv")) do io
        println(io, "scenario\tmode\tpaths\tcache_sha\trep\tsymbolic_s\tsetup_s\tsolve_s\tendpoint_rep\tendpoint_sha\tprepared_type")
        for r in rows
            println(io, join(r, '\t'))
        end
    end
end

names = sort(filter(endswith(".jls"), readdir(cache)); by = f -> (filesize(joinpath(cache, f)), f)); @assert length(names) == 40
rx = Regex(get(ENV, "ONLY", "")); modes = mode == "certify" ? ARGS[2:end] : [mode]; @assert !isempty(modes)
@assert all(m -> m in ("hc-all", "hc-none", "v3-interpreted"), modes)
failed = Ref(false)
println("Julia ", VERSION, "; ", Sys.cpu_info()[1].model, "; BLAS threads ", BLAS.get_num_threads(), "; ", src)
for f in names, m in modes
    name = first(splitext(f)); occursin(rx, name) || continue
    try
        scenario(name, m)
    catch e
        e isa InterruptException && rethrow()
        failed[] = true
        p = joinpath(out, m, name, "$mode.error"); mkpath(dirname(p))
        open(io -> showerror(io, e, catch_backtrace()), p, "w"); println(stderr, "ERROR: ", p)
    end
end
failed[] && exit(2)
