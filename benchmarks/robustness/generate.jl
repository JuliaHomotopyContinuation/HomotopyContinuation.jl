include("reference.jl")
BLAS.set_num_threads(1)
1 <= length(ARGS) <= 4 || error("generate.jl REFERENCE [INPUTS [SAMPLE [MAX_STEPS]]]")
make_reference(
    ARGS[1], length(ARGS) >= 2 ? ARGS[2] : nothing,
    length(ARGS) >= 3 ? parse(Int, ARGS[3]) : 64;
    max_steps = length(ARGS) >= 4 ? parse(Int, ARGS[4]) : 4096
)
