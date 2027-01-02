import { testEngines, read, adaptive } from './runtime.mjs'
import { strict as assert } from 'node:assert'

assert(adaptive, 'The precision test requires the adaptive build.')
const bytes = read('systems.wasm')
assert.deepEqual(WebAssembly.Module.imports(new WebAssembly.Module(bytes)), [])

function run(base64) {
  const wasm = Uint8Array.from(atob(base64), (c) => c.charCodeAt(0))
  const t = new WebAssembly.Instance(new WebAssembly.Module(wasm)).exports
  // Track x = 1 to d and (y-x)^3 = 1 to 2. Expanded terms near d^3
  // nearly cancel. The positive branch ends at y = d + cbrt(2).
  function path(d, endgame = false) {
    if (t.begin_segment(2) !== 20) throw Error('Wrong dimension')
    for (const [slot, a, b = a] of [
      [0, -1, -d],
      [1, 1],
      [10, -1, -2],
      [13, -1],
      [16, 3],
      [18, -3],
      [19, 1],
    ])
      if (t.coefficient(slot, a, 0, b, 0) !== 0) throw Error('Wrong coefficient')
    const start = [1, 0, 2, 0, 0, 0]
    const steps = endgame ? t.follow_endgame(0, ...start) : t.follow(...start)
    if (
      steps < 1 ||
      t.coordinate(0) !== d ||
      t.coordinate(1) !== 0 ||
      t.coordinate(3) !== 0 ||
      !(t.coordinate(2) > d)
    )
      throw Error('Path failed at ' + d + ' with status ' + steps)
    const dd = endgame ? undefined : t.follow_dd_steps()
    const qd = endgame ? undefined : t.follow_qd_steps()
    const n = t.endpoint_limbs()
    const y = Array.from({ length: n }, (_, j) => t.coordinate_limb(2, j))
    if (y[0] !== t.coordinate(2) || !Number.isNaN(t.coordinate_limb(2, n)))
      throw Error('Bad endpoint access')
    // Check the polynomial independently using integer arithmetic, with
    // enough binary places to keep every bit of these Float64 components.
    const scale = 2 ** 256
    const residual = (k) => {
      let diff = -BigInt(d * scale)
      for (const v of y.slice(0, k)) {
        if (!Number.isInteger(v * scale)) throw Error('Unexpected exponent')
        diff += BigInt(v * scale)
      }
      return Math.abs(Number(diff ** 3n - 2n * BigInt(scale) ** 3n) / scale ** 3)
    }
    const error = residual(n)
    if (endgame && t.endpoint_kind() !== 1) throw Error('Expected regular endgame')
    if (
      d === 1e6 &&
      !(n === 2 && (endgame || (dd > 0 && qd === 0)) && error < 1e-12 && residual(1) > 1e-11)
    )
      throw Error('Double-double failed ' + JSON.stringify({ dd, qd, y, error }))
    if (endgame && d === 1e8 && !(error < 1e-8)) throw Error('Regular endgame lost the derivative')
    if (
      (d === 1e9 || d === 2e8) &&
      !(n === 4 && (endgame || (dd > 0 && qd > 0)) && error < 1e-31 && residual(2) > 1e-27)
    )
      throw Error('Quad-double failed ' + JSON.stringify({ dd, qd, y, error }))
    if (!endgame && d === 2 && !(n === 1 && dd === 0 && qd === 0 && error < 1e-12))
      throw Error('Precision did not reset')
    return { d, endgame, ...(endgame ? {} : { dd, qd }), n, error }
  }
  // Take x close to a pole at the midpoint. The endpoint is well scaled.
  // Each direct path must use QD. Whether it is back in Float64 at the end depends on
  // rounding, so only one of the paths has to be.
  function peaks() {
    const paths = [5e-8, 6e-8, 7e-8, 8e-8, 9e-8].map(peak)
    if (!paths.some((p) => p.n === 1)) throw Error('No return to Float64 ' + JSON.stringify(paths))
    return paths
  }
  function peak(distance) {
    t.begin_segment(2)
    for (const [slot, a] of [
      [0, -1],
      [10, -1],
      [13, -1],
      [16, 3],
      [18, -3],
      [19, 1],
    ])
      t.coefficient(slot, a, 0, a, 0)
    t.coefficient(1, 1, 0, -1, distance)
    const start = [1, 0, 2, 0, 0, 0]
    const check = () => {
      if (
        !(
          Math.abs(t.coordinate(0) + 1) < 1e-13 &&
          Math.abs(t.coordinate(1) + distance) < 1e-13 &&
          Math.abs(t.coordinate(2)) < 1e-13 &&
          Math.abs(t.coordinate(3) + distance) < 1e-13
        )
      )
        throw Error('Wrong endpoint after precision change')
    }
    const steps = t.follow(...start)
    const dd = t.follow_dd_steps(),
      qd = t.follow_qd_steps(),
      n = t.endpoint_limbs()
    if (!(steps > 0 && qd > 0))
      throw Error('No quad-double steps ' + JSON.stringify({ distance, steps, dd, qd }))
    check()
    if (t.follow_endgame(0, ...start) <= 0 || t.endpoint_kind() !== 1)
      throw Error('Endgame failed after passing near a pole')
    check()
    return { distance, dd, qd, n }
  }
  return [path(1e6), path(1e9), path(2), path(1e6, true), path(1e8, true), path(2e8, true), ...peaks()]
}
const data = bytes.toString('base64')

await testEngines(run, data)
