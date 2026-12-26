# One Wasm instance owns one prepared family. The template and start points
# survive individual solves, target failures and subsequent batches.
struct Family
    names::Vector{Int}
    blocks::Vector{Point}   # constant block, then one per parameter
    slices::Int            # number of appended affine rows
    width::Int             # complex inputs per target
end
Family() = Family(Int[], Point[], 0, 0)

struct BatchEntry
    result::Result
    paths::Vector{Int}     # 1-based root index or negative tracking status
    error::Int32
end
const family = Ref(Family())
const prepared_system = Ref(systems[1])
const ambient_names = Int[]
function declare_variable(id::Int32)
    if id == 0
        empty!(ambient_names)
    else
        id > 0 && id != 8 && id != 12 && !(id in ambient_names) || return Int32(-28)
        push!(ambient_names, Int(id))
    end
    Int32(0)
end
const base_coefficients = Ref(ComplexF64[])
const starts = Ref(Point[])
const staged = ComplexF64[]
const batch = BatchEntry[]

function clear_values()
    empty!(staged)
    Int32(0)
end
function put_value(re::Float64, im::Float64)
    isfinite(re) && isfinite(im) || return Int32(-26)
    push!(staged, complex(re, im))
    Int32(0)
end

# The parameter mask uses one bit per lower-case letter, starting at a.
# An optional ambient mask (x=1,y=2,z=4) permits additional slice rows.
function wasm_prepare(len::Int32, params::Int32, ambient::Int32)
    empty!(witness_slice)
    trace_error[] = Inf
    # A rejected family must not leave the previous system available.
    family[] = Family()
    starts[] = Point[]
    base_coefficients[] = ComplexF64[]
    empty!(batch)
    empty!(staged)
    answer[] = Result()
    equation_index[] = 0
    -1 <= ambient <= 7 && 0 <= params < 1<<26 || return Int32(-27)
    letters = Char[]
    for k in 0:25
        params & (1<<k) == 0 && continue
        letter = Char(97+k)
        letter in ('e', 'i', 'x', 'y', 'z') && return Int32(-27)
        push!(letters, letter)
    end
    rows = Row[]
    names = Int[]
    status = read_rows!(rows, names, len, letters)
    status < 0 && return status
    if ambient != 0
        declared = ambient == -1 ? copy(ambient_names) : [k for k in 1:3 if ambient & (1<<(k-1)) != 0]
        all(j -> j in declared, names) || return Int32(-28)
        names = declared
    end
    n = length(names)
    m = length(rows)
    n > 0 && m <= n || return Int32(-28)
    width = length(letters) + (n-m)*(n+1)
    width > 0 || return Int32(-28)
    status = configure!(rows, names)
    status < 0 && return status
    blocks = Point[]
    for j in 0:length(letters)
        c = zeros(ComplexF64, length(active[].q))
        pack_rows!(c, rows, names, j)
        j > 0 && all(iszero, c) && return Int32(-27)
        push!(blocks, c)
    end
    prepared_system[] = active[]
    family[] = Family(names, blocks, n-m, width)
    Int32(width)
end

# Check the row rank before starting any paths. Each row is [A..., b].
function independent_rows(a, off, n, d)
    d == 0 && return true
    rows = zeros(ComplexF64, d, n)
    for i in 1:d
        scale = 0.0
        for j in 1:n
            v = a[off+(i-1)*(n+1)+j]
            rows[i, j] = v
            scale = max(scale, abs(v))
        end
        0 < scale < Inf || return false
        for j in 1:n
            rows[i, j] /= scale
        end
    end
    d == 1 || HomotopyContinuation.LA.numerical_rank(rows; atol = 1e-14) == d
end

function bind!(model, off)
    n = length(model.names)
    active[] = prepared_system[]
    dimension[] = n
    resize!(variables, n)
    for j in 1:n
        variables[j] = model.names[j]
    end
    dest = active[].q
    copyto!(dest, model.blocks[1])
    for k in 2:length(model.blocks)
        v = staged[off+k-1]
        slope = model.blocks[k]
        for j in eachindex(dest)
            dest[j] += slope[j]*v
        end
    end
    off += length(model.blocks)-1
    d = model.slices
    independent_rows(staged, off, n, d) || return Int32(-29)
    a = active[].support
    for i in 1:d
        row = n-d+i
        dest[a.offsets[row]] = -staged[off+n+1]
        for k in slots(a, row)
            sum(a.powers[k]) == 1 || continue
            for j in 1:n
                a.powers[k][j] == 1 && (dest[k] = staged[off+j])
            end
        end
        off += n+1
    end
    Int32(0)
end

# With zero supplied points, solve the start system once. Require a full
# regular start set in that mode. Explicit starts can select a subset.
function wasm_set_start(count::Int32, method::Int32, seed::Int32)
    model = family[]
    n = length(model.names)
    n > 0 || return Int32(-30)
    0 <= method <= 2 || return Int32(-22)
    0 <= count <= path_budget[] && length(staged) == model.width+n*Int(count) || return Int32(-26)
    status = bind!(model, 0)
    status < 0 && return status
    f = polynomial(n)
    f === nothing && return Int32(-23)
    points = Point[]
    if count == 0
        0 < f.bound <= path_budget[] || return Int32(-34)
        r = _total_degree(f, Seed(reinterpret(UInt32, seed)), method)
        length(r.roots) == f.bound || return Int32(-31)
        for root in r.roots
            root.kind == 1 || return Int32(-31)
            push!(points, copy(last(root.path)))
        end
    else
        proof = active[].proof
        for i in 1:Int(count)
            off = model.width + (i-1)*n
            x = staged[(off + 1):(off + n)]
            # The raw residual alone can accept arbitrary points when a row
            # has very small coefficients. Check the normalized equations too.
            last(residual(f.coefficients, x)) <= 1e-10 || return Int32(-32)
            last(residual(f.target, x)) <= 1e-10 || return Int32(-32)
            factor_jacobian!(proof, x, f.coefficients) || return Int32(-32)
            push!(points, x)
        end
    end
    empty!(witness_slice)
    trace_error[] = Inf
    base_coefficients[] = f.coefficients
    starts[] = points
    empty!(batch)
    answer[] = Result()
    Int32(length(points))
end

function solve_target(model, off, method)
    status = bind!(model, off)
    status < 0 && return BatchEntry(Result(), Int[], status)
    f = polynomial(length(model.names), false)
    f === nothing && return BatchEntry(Result(), Int[], Int32(-23))
    reset_pool!(f)
    roots = Root[]
    stats = Statistics()
    legs = Leg[(base_coefficients[], f.coefficients)]
    indices = Int[]
    for (i, x) in enumerate(starts[])
        push!(indices, path!(roots, stats, f, method, x, legs, i-1))
    end
    BatchEntry(finish(f, roots, stats), indices, Int32(0))
end

function wasm_solve_many(method::Int32)
    model = family[]
    empty!(batch)
    answer[] = Result()
    isempty(starts[]) && return Int32(-30)
    0 <= method <= 2 || return Int32(-22)
    length(staged) % model.width == 0 || return Int32(-26)
    for i in 1:div(length(staged), model.width)
        push!(batch, solve_target(model, (i-1)*model.width, method))
    end
    Int32(length(batch))
end
function select_target(i::Int32)
    answer[] = Result()
    0 <= i < length(batch) || return Int32(-26)
    entry = batch[i+1]
    answer[] = entry.result
    entry.error < 0 ? entry.error : Int32(length(entry.result.roots))
end
function path_outcome(i::Int32, j::Int32)
    0 <= i < length(batch) || return Int32(-26)
    paths = batch[i+1].paths
    0 <= j < length(paths) || return Int32(-26)
    idx = paths[j+1]
    Int32(idx > 0 ? idx-1 : idx)
end
prepared_dimension() = Int32(length(family[].names))

const prepared_exports = Tuple{Function,Tuple}[(wasm_prepare, (Int32, Int32, Int32)),
                                               (prepared_dimension, ()), (clear_values, ()),
                                               (put_value, (Float64, Float64)),
                                               (wasm_set_start, (Int32, Int32, Int32)),
                                               (wasm_solve_many, (Int32,)),
                                               (select_target, (Int32,)),
                                               (path_outcome, (Int32, Int32))]

function verify_staged(len::Int32)
    checked[] = ProofBox(ComplexF64[], 0.0, Int32(-1))
    n = read_system(len)
    n < 0 && return n
    length(staged) == n || return Int32(-24)
    s = active[]
    checked[] = check_box!(s.proof, s.q, staged; allow_dd = false)
    Int32(checked[].radius > 0)
end
push!(prepared_exports, (declare_variable, (Int32,)), (verify_staged, (Int32,)))
