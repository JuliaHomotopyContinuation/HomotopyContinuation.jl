module Kernels

import Arblib: Arblib, Acb, AcbRef
using ..ModelKit:
    ModelKit, _KernelCodegen,
    ComplexVec, ComplexVec2, ComplexVec4, ComplexVec8,
    Instruction, InstructionSequence, Interpreter, LinTaylorInstr,
    OP_CB, OP_DIV, OP_MUL3, OP_MUL4, OP_POW_INT,
    OpRun, OpType, TAYLOR_MAX_ORDER, TaylorTape, TaylorVector,
    TruncatedTaylorSeries, WASM_BUILD, @cold,
    _BatchScalar, _FastPolynomialScalar,
    _FusedInstruction, _FusedProgram, _LinDotSpec,
    _op_inv4, _op_inv_inline, _quotient_coeff, _taylor_op_invoke,
    op_add, op_add3, op_add4,
    op_inv, op_mul, op_muladd, op_mulmuladd, op_mulmulsub, op_mulsub,
    op_neg, op_sqr, op_sub, op_submul,
    taylor_op_add, taylor_op_add3, taylor_op_add4, taylor_op_cb,
    taylor_op_identity, taylor_op_mul, taylor_op_mul3, taylor_op_mul4,
    taylor_op_muladd, taylor_op_mulmuladd, taylor_op_mulmulsub, taylor_op_mulsub,
    taylor_op_neg, taylor_op_pow_int, taylor_op_sqr, taylor_op_sub,
    taylor_op_submul, zero!
import ..ModelKit:
    _check_taylor_bounds, _exec_stage!, _execute_taylor_pair!,
    _extract_jacobian!, _load_tape_inputs!, _sync_param_stage!, _val_egal,
    execute!, execute_instructions!, execute_instructions_poly!,
    execute_linear_predictor_fast!,
    execute_preloaded_p!, execute_taylor!, execute_taylor_tape_poly!,
    taylor_coefficient

include("instruction_interpreter.jl")

end # module Kernels
