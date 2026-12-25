# The text and dense-coefficient APIs call the same serial solver.
const answer = Ref(Result())
const checked = Ref(ProofBox(ComplexF64[], 0.0, Int32(-1)))

function run_system(mode, method, seed)
    0 <= mode <= 1 && 0 <= method <= 2 || return Int32(-22)
    f = polynomial(dimension[])
    f === nothing && return Int32(-23)
    0 < f.bound <= path_budget[] || return Int32(-34)
    rng = Seed(reinterpret(UInt32, seed))
    r = mode == 0 ? _monodromy(f, rng, method) : _total_degree(f, rng, method)
    answer[] = r
    Int32(length(r.roots))
end

"""
    wasm_solve(len, mode, method, seed) -> Int32

Solve the first `len` characters supplied by `put_char`. Select monodromy (0)
or total degree (1) and automatic (0), power series (1) or Cauchy (2) endgame.
The return value is the root count or a negative error code.
"""
function wasm_solve(len::Int32, mode::Int32, method::Int32, seed::Int32)
    answer[] = Result()
    status = read_system(len)
    status < 0 && return status
    run_system(mode, method, seed)
end
# Keep the first Wasm ABI available to existing hosts.
solve_text(len::Int32, mode::Int32, method::Int32, seed::Int32) =
    wasm_solve(len, mode, method, seed)

function solve_system(mode::Int32, method::Int32, seed::Int32)
    answer[] = Result()
    equation_index[] = 0
    for j in 1:dimension[]
        variables[j] = j
    end
    run_system(mode, method, seed)
end
function verify_text(len::Int32, n::Int32, xr::Float64, xi::Float64, yr::Float64, yi::Float64,
                     zr::Float64, zi::Float64)
    checked[] = ProofBox(ComplexF64[], 0.0, Int32(-1))
    status = read_system(len)
    status < 0 && return status
    status == n && n <= 3 || return Int32(-24)
    x = ComplexF64[complex(xr, xi), complex(yr, yi), complex(zr, zi)]
    s = active[]
    checked[] = check_box!(s.proof, s.q, x[1:n]; allow_dd = false)
    Int32(checked[].radius > 0)
end

# All indices on the external interface start at zero. Numeric selectors
# are shared with the adapter through the build script.
const info_names = (:dimension, :bound, :roots, :certified, :legs, :steps, :failedLegs, :loops,
                    :unresolved, :infinite, :equation)
function info(k::Int32)
    r = answer[]
    s = r.stats
    v = (length(r.degrees), r.bound, length(r.roots), Int(r.certified), s.legs, s.steps, s.failed,
         s.loops, s.unresolved, s.infinite, equation_index[])
    0 <= k < length(v) ? Int32(v[k+1]) : Int32(-1)
end
function variable(i::Int32)
    0 <= i < length(answer[].names) ? Int32(answer[].names[i+1]) : Int32(-1)
end
function row_degree(i::Int32)
    0 <= i < length(answer[].degrees) ? Int32(answer[].degrees[i+1]) : Int32(-1)
end
const field_names = (:index, :loop, :kind, :winding, :accuracy, :routes, :limbs, :residual,
                     :relative, :path)
function root_field(i::Int32, k::Int32)
    0 <= i < length(answer[].roots) || return NaN
    r = answer[].roots[i+1]
    vals = (Float64(r.index), Float64(r.loop), Float64(r.kind), Float64(r.winding), r.accuracy,
            Float64(r.routes), Float64(size(r.parts, 2)), r.residual, r.relative,
            Float64(length(r.path)))
    0 <= k < length(vals) ? vals[k+1] : NaN
end
function path_coordinate(i::Int32, k::Int32, j::Int32)
    0 <= i < length(answer[].roots) || return NaN
    path = answer[].roots[i+1].path
    0 <= k < length(path) && 0 <= j < 2length(path[k+1]) || return NaN
    z = path[k+1][(j>>1)+1]
    iseven(j) ? real(z) : imag(z)
end
function root_limb(i::Int32, j::Int32, k::Int32)
    0 <= i < length(answer[].roots) || return NaN
    a = answer[].roots[i+1].parts
    0 <= j < size(a, 1) && 0 <= k < size(a, 2) ? a[j+1, k+1] : NaN
end
function box_field(i::Int32, k::Int32)
    -1 <= i < length(answer[].roots) || return NaN
    box = i == -1 ? checked[] : answer[].roots[i+1].box
    k == -2 && return box.radius
    k == -1 && return Float64(box.real_status)
    0 <= k < 2length(box.center) || return NaN
    z = box.center[(k>>1)+1]
    iseven(k) ? real(z) : imag(z)
end
const solver_exports = Tuple{Function,Tuple}[(put_char, (Int32, Int32)),
                                             (wasm_solve, (Int32, Int32, Int32, Int32)),
                                             (solve_text, (Int32, Int32, Int32, Int32)),
                                             (solve_system, (Int32, Int32, Int32)),
                                             (info, (Int32,)), (variable, (Int32,)),
                                             (row_degree, (Int32,)), (root_field, (Int32, Int32)),
                                             (path_coordinate, (Int32, Int32, Int32)),
                                             (root_limb, (Int32, Int32, Int32)),
                                             (box_field, (Int32, Int32)),
                                             (verify_text,
                                              (Int32, Int32, Float64, Float64, Float64, Float64,
                                               Float64, Float64))]
