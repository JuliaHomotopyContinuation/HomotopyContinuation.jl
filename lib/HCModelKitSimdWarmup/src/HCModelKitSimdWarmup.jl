module HCModelKitSimdWarmup

import HomotopyContinuationModelKit
using HomotopyContinuationModelKit: ModelKit
import PrecompileTools

if !ModelKit.WASM_BUILD
    PrecompileTools.@setup_workload begin
        empty_instrs = ModelKit.Instruction[]
        empty_runs = ModelKit.OpRun[]

        # Parametric 2-var, 2-param InstructionSequence: [x1^3 - p1, x2^3 - p2].
        # Using OP_CB + OP_SUB warms both the hot linear kernels and `_exec_lin_poly_fallback!`
        # once in Stage 1 instead of five times across Stage 2 and Stage 3.
        instrs = ModelKit.Instruction[
            ModelKit.Instruction((Int32(4), Int32(0), Int32(0), Int32(0)), ModelKit.OP_CB, Int32(6)),
            ModelKit.Instruction((Int32(6), Int32(2), Int32(0), Int32(0)), ModelKit.OP_SUB, Int32(7)),
            ModelKit.Instruction((Int32(5), Int32(0), Int32(0), Int32(0)), ModelKit.OP_CB, Int32(8)),
            ModelKit.Instruction((Int32(8), Int32(3), Int32(0), Int32(0)), ModelKit.OP_SUB, Int32(9)),
            ModelKit.Instruction((Int32(0), Int32(0), Int32(0), Int32(0)), ModelKit.OP_STOP, Int32(0)),
        ]
        seq = ModelKit.InstructionSequence(
            instrs, Number[1.0], 1:1, 2:3, 4:5, nothing,
            Tuple{Int, Int}[(1, 7), (2, 9)], 2, 9,
            Tuple{Int, Int}[(1, 7), (2, 9)], Tuple{Int, Int}[], Tuple{Int32, Int32, Int32}[],
            true, false, true, true, false, false, false,
            empty_instrs, empty_instrs, empty_instrs, empty_instrs,
            ModelKit._build_op_runs(instrs), empty_runs, empty_runs, empty_runs, empty_runs,
        )

        # Non-parametric 2-var InstructionSequence: [x1^3 - 1, x2^3 - 1].
        instrs_np = ModelKit.Instruction[
            ModelKit.Instruction((Int32(2), Int32(0), Int32(0), Int32(0)), ModelKit.OP_CB, Int32(4)),
            ModelKit.Instruction((Int32(4), Int32(1), Int32(0), Int32(0)), ModelKit.OP_SUB, Int32(5)),
            ModelKit.Instruction((Int32(3), Int32(0), Int32(0), Int32(0)), ModelKit.OP_CB, Int32(6)),
            ModelKit.Instruction((Int32(6), Int32(1), Int32(0), Int32(0)), ModelKit.OP_SUB, Int32(7)),
            ModelKit.Instruction((Int32(0), Int32(0), Int32(0), Int32(0)), ModelKit.OP_STOP, Int32(0)),
        ]
        seq_np = ModelKit.InstructionSequence(
            instrs_np, Number[1.0], 1:1, 2:1, 2:3, nothing,
            Tuple{Int, Int}[(1, 5), (2, 7)], 2, 7,
            Tuple{Int, Int}[(1, 5), (2, 7)], Tuple{Int, Int}[], Tuple{Int32, Int32, Int32}[],
            true, false, true, true, false, false, false,
            empty_instrs, empty_instrs, empty_instrs, empty_instrs,
            ModelKit._build_op_runs(instrs_np), empty_runs, empty_runs, empty_runs, empty_runs,
        )

        x_f64 = ComplexF64[1.1 + 0.2im, 0.9 - 0.15im]
        p_f64 = ComplexF64[1.0 + 0.1im, 1.0 - 0.1im]
        u_f64 = zeros(ComplexF64, 2)
        tx1_f64 = ModelKit.TaylorVector{1}(ComplexF64, 2)
        tx2_f64 = ModelKit.TaylorVector{2}(ComplexF64, 2)
        tx3_f64 = ModelKit.TaylorVector{3}(ComplexF64, 2)
        tp_f64 = ModelKit.TaylorVector{2}(ComplexF64, 2)
        for j in 1:2
            tx1_f64.data[1, j] = x_f64[j]
            tx2_f64.data[1, j] = x_f64[j]
            tx3_f64.data[1, j] = x_f64[j]
            tp_f64.data[1, j] = p_f64[j]
            tp_f64.data[2, j] = ComplexF64(0.1, -0.05)
        end

        T8 = ModelKit.ComplexVec8
        x8 = T8[T8(ComplexF64(1.1, 0.2)), T8(ComplexF64(0.9, -0.15))]
        p8 = T8[T8(ComplexF64(1.0, 0.1)), T8(ComplexF64(1.0, -0.1))]
        p_slope = ComplexF64[0.1 - 0.05im, -0.05 + 0.1im]
        u8 = zeros(T8, 2)
        U8 = zeros(T8, 2, 2)
        tx1 = ModelKit.TaylorVector{1}(T8, 2)
        tx2 = ModelKit.TaylorVector{2}(T8, 2)
        tx3 = ModelKit.TaylorVector{3}(T8, 2)
        tv4 = ModelKit.TaylorVector{4}(T8, 2)
        for j in 1:2
            tx1.data[1, j] = x8[j]
            tx2.data[1, j] = x8[j]
            tx3.data[1, j] = x8[j]
        end

        x_dd = ModelKit.ComplexDF64[ModelKit.ComplexDF64(x_f64[1]), ModelKit.ComplexDF64(x_f64[2])]
        p_dd = ModelKit.ComplexDF64[ModelKit.ComplexDF64(p_f64[1]), ModelKit.ComplexDF64(p_f64[2])]
        u_dd = zeros(ModelKit.ComplexDF64, 2)
        U_dd = zeros(ModelKit.ComplexDF64, 2, 2)

        PrecompileTools.@compile_workload begin
            # 1. SIMD ComplexVec8 fast linear predictor & 9-row TaylorTape.
            plan = ModelKit._predictor_plan(seq)
            ptape8 = ModelKit._predictor_tape(seq, T8, plan)
            ModelKit.execute_linear_predictor_fast!(u8, Val(1), ptape8, tx1, p8, p_slope, (UInt(1), 1), false)
            ModelKit.execute_linear_predictor_fast!(u8, Val(2), ptape8, tx2, p8, p_slope, (UInt(1), 1), true)
            ModelKit.execute_linear_predictor_fast!(u8, Val(3), ptape8, tx3, p8, p_slope, (UInt(1), 1), true)

            plan_np = ModelKit._predictor_plan(seq_np)
            ptape8_np = ModelKit._predictor_tape(seq_np, T8, plan_np)
            ModelKit.execute_linear_predictor_fast!(u8, Val(1), ptape8_np, tx1, false)
            ModelKit.execute_linear_predictor_fast!(u8, Val(2), ptape8_np, tx2, true)
            ModelKit.execute_linear_predictor_fast!(u8, Val(3), ptape8_np, tx3, true)
            ModelKit.execute_linear_predictor_fast!(tv4, Val(1), ptape8_np, tx1, false)
            ModelKit.execute_linear_predictor_fast!(tv4, Val(2), ptape8_np, tx2, true)
            ModelKit.execute_linear_predictor_fast!(tv4, Val(3), ptape8_np, tx3, true)

            # 2. Scalar ComplexF64 linear Taylor (param and non-param, highest-order output).
            ttape = ModelKit.TaylorTape{ComplexF64}(seq)
            ModelKit.execute_taylor!(u_f64, Val(1), ttape, tx1_f64, nothing, tp_f64, false, true)
            ModelKit.execute_taylor!(u_f64, Val(2), ttape, tx2_f64, nothing, tp_f64, true, true)
            ModelKit.execute_taylor!(u_f64, Val(3), ttape, tx3_f64, nothing, tp_f64, true, true)

            ttape_np = ModelKit.TaylorTape{ComplexF64}(seq_np)
            ModelKit.execute_taylor!(u_f64, Val(1), ttape_np, tx1_f64, nothing, nothing, false, true)
            ModelKit.execute_taylor!(u_f64, Val(2), ttape_np, tx2_f64, nothing, nothing, true, true)
            ModelKit.execute_taylor!(u_f64, Val(3), ttape_np, tx3_f64, nothing, nothing, true, true)

            # 3. SIMD ComplexVec8 fused eval/jac + TapeCache + DD evaluators.
            interp8 = ModelKit.interpreter(
                Vector{T8}, seq; variables = Symbol[:_px, :_py], parameters = Symbol[:_pa, :_pb],
            )
            ModelKit.execute!(u8, interp8, x8, p8)
            ModelKit.execute!(u8, U8, interp8, x8, p8)
            interp_f64 = ModelKit.interpreter(
                Vector{ComplexF64}, seq;
                variables = Symbol[:_px, :_py], parameters = Symbol[:_pa, :_pb],
            )
            tc = ModelKit.TapeCache(interp_f64, interp_f64)
            ModelKit.tapes(tc, Vector{T8})
            ModelKit._predictor_tape(tc, T8)
            ModelKit._build_dd_tapes!(tc)

            interp_dd = ModelKit.interpreter(
                Vector{ModelKit.ComplexDF64}, seq;
                variables = Symbol[:_px, :_py], parameters = Symbol[:_pa, :_pb],
            )
            ModelKit.execute!(u_dd, interp_dd, x_dd, p_dd)
            ModelKit.execute!(u_dd, U_dd, interp_dd, x_dd, p_dd)
            interp_dd_np = ModelKit.interpreter(
                Vector{ModelKit.ComplexDF64}, seq_np;
                variables = Symbol[:_px, :_py], parameters = Symbol[],
            )
            ModelKit.execute!(u_dd, interp_dd_np, x_dd, nothing)
            ModelKit.execute!(u_dd, U_dd, interp_dd_np, x_dd, nothing)
            sort!(Float64[2.0, 1.0])
            sort!(Int[2, 1])
            sort!(Tuple{Float64, Int}[(2.0, 2), (1.0, 1)])
            nothing
        end
    end
end

end # module HCModelKitSimdWarmup
