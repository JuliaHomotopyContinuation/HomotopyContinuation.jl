# julia --project=. -t1 benchmarks/harness/simd_codegen.jl [output_directory]
using InteractiveUtils, HomotopyContinuation
const HC = HomotopyContinuation
const MK = HC.ModelKit
function inspect_kernel(label, f, types, width)
    asm = sprint(io -> code_native(io, f, types; debuginfo = :none))
    ir = sprint(io -> code_llvm(io, f, types; debuginfo = :none, optimize = true))
    if !isempty(ARGS)
        mkpath(ARGS[1])
        write(joinpath(ARGS[1], "$(label)_$width.s"), asm)
        write(joinpath(ARGS[1], "$(label)_$width.ll"), ir)
    end
    native = count(line -> occursin(r"\bf(?:mul|add|sub|div|mla|mls|nmul)(?:\.2d\b|\s+v[0-9]+\.2d)|\bv?(?:mul|add|sub|div|f[n]?m(?:add|sub)\d*)pd\b", line), eachline(IOBuffer(asm)))
    vectors = count(line -> occursin(r"(?:f(?:mul|sub|div|add)|llvm.fma).*<\d+ x double>", line), eachline(IOBuffer(ir)))
    fused = count(line -> occursin(r"\bf(?:mla|mls)(?:\.2d\b|\s+v[0-9]+\.2d)|\bvfn?m(?:add|sub)\d*pd\b", line), eachline(IOBuffer(asm)))
    println(join((label, width, vectors, native, fused), '\t'))
    flush(stdout)
    if Sys.ARCH === :aarch64 && label in (:fma, :op_mul, :op_muladd, :op_sqr, :op_div)
        # One NEON operation covers two Float64 lanes. A scalar tail in any
        # of these fixed arithmetic sequences must fail the check.
        per_pair = label === :fma ? 1 : label in (:op_mul, :op_muladd) ? 4 : label === :op_sqr ? 5 : 9
        per_pair_fma = label === :op_muladd ? 4 : label === :op_mul ? 2 : label === :fma ? 1 : 0
        fused >= per_pair_fma * (width ÷ 2) || error("Missing vector FMA for $label at width $width")
        native >= per_pair * (width ÷ 2) || error("Partial vectorization for $label at width $width")
    elseif Sys.ARCH in (:aarch64, :x86_64)
        native > 0 || error("No vector arithmetic for $label at width $width")
    end
end
function main()
    println("kernel\twidth\tllvm_vector_ops\tnative_vector_ops\tnative_vector_fma")
    for n in (2,4,8)
        V = MK.ComplexVec{n}
        R = NTuple{n,Float64}
        inspect_kernel(:fma, MK._vfma, Tuple{R,R,R}, n)
        for (f, nargs) in ((MK.op_mul, 2), (MK.op_muladd, 3), (MK.op_sqr, 1),
                (MK.op_cb, 1), (MK.op_inv, 1), (MK.op_div, 2), (MK._op_inv4, 4),
                (abs2, 1), (MK.op_mul3, 3), (MK.op_mul4, 4), (MK.op_mulsub, 3),
                (MK.op_submul, 3), (MK.op_mulmuladd, 4), (MK.op_mulmulsub, 4),
                (HC._fnmadd, 3), (HC._cmul_vec, 2))
            inspect_kernel(nameof(f), f, Tuple{ntuple(_ -> V, nargs)...}, n)
        end
        # Look through the keyword wrapper to the actual packed multiply loop.
        @assert which(MK.op_pow_int, (V, Int)) === which(MK.op_pow_int, (ComplexF64, Int))
        power = Base.power_by_squaring
        body = Base.bodyfunction(which(power, (V, Int)))
        inspect_kernel(:power, body, Tuple{typeof(*),typeof(power),V,Int}, n)
        inspect_kernel(:real_division, MK.op_div, Tuple{V,Float64}, n)
        inspect_kernel(:fused, MK._exec_fused!, Tuple{Vector{V},MK._FusedProgram}, n)
        inspect_kernel(:dot, MK._exec_fused_dot_run!,
            Tuple{Vector{V},Vector{MK._FusedInstruction},Vector{Int32},Int,Int}, n)
        for (k, f) in enumerate((MK.execute_linear_k1!, MK.execute_linear_k2!, MK.execute_linear_k3!))
            inspect_kernel(Symbol(:linear_taylor, k), f,
                Tuple{Matrix{V},Vector{MK.LinTaylorInstr},Vector{Tuple{Int32,UInt8}}}, n)
            for high in (false, true)
                inspect_kernel(Symbol(high ? :high_taylor : :taylor, k), MK._execute_taylor_pair!,
                    Tuple{Matrix{V},Vector{MK.Instruction},Val{k},Int,Val{high}}, n)
            end
        end
        inspect_kernel(:factor, HC._factorize_batch_split_inplace!,
            Tuple{HC.BatchSplitLU{n}}, n)
        n == 8 && inspect_kernel(:solve_rank4, HC._ldiv_batch_split_rank4!,
            Tuple{Vector{V}, HC.BatchSplitLU{n}}, n)
        if n == 8
            inspect_kernel(:constant_rows, HC.batch_ldiv!,
                Tuple{Vector{V},HC.BatchConstRowSchurLU{8},Vector{V}}, n)
            inspect_kernel(:determinant, HC._simd_det_split8, Tuple{HC.BatchSplitLU{8}}, n)
            inspect_kernel(:row_norm, HC._add_abs2_8, Tuple{NTuple{8,Float64},V}, n)
        end
        inspect_kernel(:solve, HC._ldiv_batch_split_vec!,
            Tuple{Vector{V}, HC.BatchSplitLU{n}}, n)
    end
end
main()
