# Displays for monodromy option types.

Base.show(io::IO, o::MonodromyOptions) = print(
    io, "MonodromyOptions(graph = :", o.graph,
    ", stopping = :", o.stopping, ")"
)
Base.show(io::IO, ::MIME"text/plain", o::MonodromyOptions) =
    _print_block(io -> _print_fieldnames(io, o; title = "MonodromyOptions"), io)
