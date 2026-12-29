module Kernels

import Arblib: Arblib, Acb, AcbRef
using ..ModelKit:
    ModelKit,
    ComplexVec, ComplexVec2, ComplexVec4, ComplexVec8,
    HOT_OPS, Instruction, InstructionSequence, Interpreter, LinTaylorInstr,
    OP_ADD, OP_ADD3, OP_ADD4, OP_CB, OP_DIV, OP_IDENTITY, OP_MUL, OP_MUL3,
    OP_MUL4, OP_MULADD, OP_MULMULADD, OP_MULMULSUB, OP_MULSUB, OP_NEG,
    OP_POW_INT, OP_SQR, OP_STOP, OP_SUB, OP_SUBMUL,
    OpRun, OpType, TAYLOR_MAX_ORDER, TaylorTape, TaylorVector,
    TruncatedTaylorSeries, WASM_BUILD, @cold,
    _BatchScalar, _CODE_C2, _CODE_C2A, _CODE_C3, _CODE_C4, _CODE_DOT,
    _CODE_DOT_C, _CODE_INV, _FUSED_OPS, _FastPolynomialScalar,
    _FusedInstruction, _FusedProgram, _K1S_INV,
    _LIN_DOT, _LIN_DOT2, _LIN_DOT2_ACC, _LIN_DOT2_PPAIR, _LIN_DOT2_PPAIR_ACC,
    _LIN_INV, _LIN_INV_D1, _LIN_INV_D2, _LIN_PASS_SPECS, _LinDotSpec,
    _op_inv4, _op_inv_inline, _quotient_coeff, _taylor_op_invoke,
    acb_op_call, arity, nested_ifs, op_add, op_add3, op_add4, op_call,
    op_inv, op_mul, op_muladd, op_mulmuladd, op_mulmulsub, op_mulsub,
    op_neg, op_sqr, op_sub, op_submul, ordered_ops,
    taylor_op_call, taylor_op_cb, taylor_op_mul3, taylor_op_mul4,
    taylor_op_pow_int, zero!
import ..ModelKit:
    _check_taylor_bounds, _exec_stage!, _execute_taylor_pair!,
    _extract_jacobian!, _load_tape_inputs!, _sync_param_stage!, _val_egal,
    execute!, execute_instructions!, execute_instructions_poly!,
    execute_linear_predictor_fast!,
    execute_preloaded_p!, execute_taylor!, execute_taylor_tape_poly!,
    taylor_coefficient

include("instruction_interpreter.jl")

end # module Kernels
