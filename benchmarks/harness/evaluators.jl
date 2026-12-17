function harness_evaluator(mode)
    mode == "interpreted" && return InterpretedSystem
    throw(ArgumentError("unknown benchmark evaluator: $mode (expected interpreted)"))
end
