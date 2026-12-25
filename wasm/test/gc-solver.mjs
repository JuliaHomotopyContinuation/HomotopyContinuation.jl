import { testEngines, read, adaptive } from './runtime.mjs'
import { strict as assert } from 'node:assert'
import { systems } from './systems.mjs'

const tracker = read('systems.wasm')
assert.deepEqual(WebAssembly.Module.imports(new WebAssembly.Module(tracker)), [])
const data = {
  adaptive,
  source: 'data:text/javascript;base64,' + read('solver.mjs').toString('base64'),
  tracker: tracker.toString('base64'),
  systems,
}
async function run({ source, tracker, systems, adaptive }) {
  const { createHomotopySolver } = await import(source)
  const bytes = (base64) => Uint8Array.from(atob(base64), (c) => c.charCodeAt(0))
  const solve = createHomotopySolver(bytes(tracker))
  for (const [options, stage] of [
    [{ mode: 'total', endgame: 'cauchy', seed: 42 }, 'cauchy'],
    [{ mode: 'total', endgame: 'power_series' }, 'power_series'],
    [{}, 'power_series'],
  ]) {
    const r = await solve('x^3=0', options)
    if (
      r.mode !== (options.mode ?? 'monodromy') ||
      r.seed !== (options.seed ?? 17) ||
      r.roots.length !== 1 ||
      !r.roots[0].endgame.routes.includes(stage)
    )
      throw Error('Wrong per-call options or stale endgame method')
  }
  let legs = 0,
    loops = 0,
    worst = 0,
    count = 0
  for (const [text, expected] of systems)
    for (const mode of ['total', 'monodromy']) {
      const result = await solve(text, { mode })
      if (!result.certified || !result.reachedBound || result.roots.length !== expected)
        throw Error(
          text + ' ' + mode + ' roots=' + result.roots.length + ' certified=' + result.certified,
        )
      for (const r of result.roots) {
        if (r.endgame?.kind !== 'regular' || r.endgame.winding !== 1)
          throw Error('Regular endgame failed for ' + text)
        if (!r.endgame.routes.includes('boundary')) throw Error('Missing endgame trace for ' + text)
        if (JSON.stringify(r.path.at(-1).point) !== JSON.stringify(r.point) || r.path.at(-1).t !== 1)
          throw Error('Wrong path endpoint for ' + text)
        if (
          mode === 'monodromy' &&
          r.loop &&
          (r.path.length !== 4 ||
            r.from >= result.roots.indexOf(r) ||
            JSON.stringify(r.path[0].point) !== JSON.stringify(result.roots[r.from].point))
        )
          throw Error('Wrong monodromy source for ' + text)
        if (adaptive) {
          const c = r.endgame.components
          if (
            c.length !== r.point.length ||
            !c.every(
              (pair, i) =>
                pair.length === 2 &&
                pair.every(
                  (v, j) =>
                    [1, 2, 4].includes(v.length) &&
                    v.every(Number.isFinite) &&
                    Math.abs(v[0] - r.point[i][j]) < 1e-12,
                ),
            )
          )
            throw Error('Invalid adaptive endpoint for ' + text)
        }
        worst = Math.max(worst, r.relative)
      }
      if (expected > 1 && mode === 'monodromy' && result.stats.loops < 1) throw Error('No loop')
      count++
      legs += result.stats.legs
      loops += result.stats.loops
    }
  if (adaptive) {
    // Dividing the expanded cubic by 3 changes its coefficient ratios in
    // Float64. The adaptive solver must keep the original binary inputs.
    const r = await solve('x=1000000; (y-x)^3=2', { mode: 'total' })
    if (r.roots.length !== 3 || !r.certified || !r.reachedBound || r.stats.failedLegs !== 0)
      throw Error('Expected three certified roots from the double-double disk check')
    if (
      r.roots.filter((root) => root.certificate?.real === true).length !== 1 ||
      r.roots.filter((root) => root.certificate?.real === false).length !== 2
    )
      throw Error('Expected one real root and two nonreal roots')
    for (const { point } of r.roots) {
      const a = point[1][0] - point[0][0],
        b = point[1][1] - point[0][1]
      if (!(Math.hypot(a ** 3 - 3 * a * b * b - 2, 3 * a * a * b - b ** 3) < 1e-8))
        throw Error('Coefficient scaling lost precision')
    }
  }
  let singular = 0
  for (const endgame of ['auto', 'power_series', 'cauchy']) {
    const numerical = createHomotopySolver(bytes(tracker), { endgame })
    for (const [text, winding, n] of [
      ['x^3=0', 3, 1],
      ['x^2=0', 2, 1],
      ['x^2=0;y=1', 2, 1],
      ['x^3=0;y^2=1;z=1', 3, 2],
    ]) {
      const r = await numerical(text, { mode: 'total' })
      if (r.certified || r.reachedBound || r.roots.length !== n || r.stats.failedLegs !== 0)
        throw Error('Incorrect repeated-root result for ' + text + ' using ' + endgame)
      for (const root of r.roots) {
        const e = root.endgame
        if (!e?.routes.includes(endgame === 'cauchy' ? 'cauchy' : 'power_series'))
          throw Error('Missing sampler for ' + text + ' using ' + endgame)
        if (
          e?.kind !== 'singular' ||
          e.winding !== winding ||
          !(e.accuracy < 1e-9) ||
          !(Math.hypot(...root.point[0]) < 1e-9) ||
          !(root.relative < 1e-10) ||
          root.certificate
        )
          throw Error('Incorrect singular endpoint for ' + text + ' using ' + endgame)
      }
      if (n === 2 && ![-1, 1].every((y) => r.roots.some((r) => Math.abs(r.point[1][0] - y) < 1e-9)))
        throw Error('Missing branch in ' + text)
      singular++
    }
    // Reuse the same instance after singular targets.
    const regular = await numerical('x^3=8', { mode: 'total' })
    if (!regular.certified || regular.roots.some((r) => r.endgame.kind !== 'regular'))
      throw Error('Stale endgame state for ' + endgame)
    numerical.close()
  }
  const repeated = await solve('x^3=0')
  if (
    repeated.certified ||
    repeated.reachedBound ||
    repeated.roots[0]?.endgame?.winding !== 3 ||
    repeated.stats.loops ||
    repeated.stats.failedLegs
  )
    throw Error('Incorrect monodromy seed for repeated root')
  const mixed = await solve('x^3 - 3x + 2 = 0')
  if (
    mixed.certified ||
    mixed.reachedBound ||
    mixed.roots.length !== 2 ||
    !mixed.roots.some(
      (r) => r.endgame.kind === 'regular' && r.certificate?.real && Math.abs(r.point[0][0] + 2) < 1e-10,
    ) ||
    !mixed.roots.some(
      (r) => r.endgame.kind === 'singular' && !r.certificate && Math.abs(r.point[0][0] - 1) < 1e-10,
    )
  )
    throw Error('A singular first seed hid the regular root')
  if (
    solve.certify('z^3=1', [[1, 0]])?.real !== true ||
    solve.certify('x^3=i', [[0, -1]])?.real !== false ||
    solve.certify('x^3=1', [[1.00001, 0]]) ||
    solve.certify('x^3=0', [[0, 0]])
  )
    throw Error('Incorrect interval proof')
  for (const [text, settings] of [
    ['x^1.5=1', {}],
    ['x/0', {}],
    ['x^3=1', { precision: 'arb' }],
    ['x^3=1', { mode: 'other' }],
    ['x^3=1', { endgame: 'unknown' }],
    ['x^3=1', { seed: -1 }],
  ]) {
    let failed = false
    try {
      await solve(text, settings)
    } catch {
      failed = true
    }
    if (!failed) throw Error('Accepted an unsupported request')
  }
  const inconsistent = await solve('x*y=1;x*y=2')
  if (inconsistent.certified || inconsistent.roots.length !== 0) throw Error('Inconsistent system')
  solve.close()
  // Exercise raw failure statuses that a polynomial parser would reject.
  const t = new WebAssembly.Instance(new WebAssembly.Module(bytes(tracker))).exports
  const path = (degree, a, b, c, d, x) => {
    t.begin_segment(1)
    t.coefficient(0, a, 0, c, 0)
    t.coefficient(degree, b, 0, d, 0)
    return t.follow_endgame(0, x, 0, 0, 0, 0, 0)
  }
  if (path(1, -1, 1, -1, 1, 1) <= 0 || t.coordinate(0) !== 1) throw Error('Regular start')
  // p*x = 1 as p tends to zero, then a singular start for x^3 = p.
  if (path(1, -1, 1, -1, 0, 1) !== -3 || !Number.isNaN(t.coordinate(0)) || t.endpoint_kind() !== 0)
    throw Error('Infinite endpoint exposed as a root')
  if (
    path(3, 0, 1, -1, 1, 0) !== -1 ||
    t.endpoint_winding() !== 0 ||
    !Number.isNaN(t.endpoint_accuracy())
  )
    throw Error('Invalid start reused the previous endpoint')
  t.begin_segment(1)
  if (
    t.endpoint_kind() ||
    !Number.isNaN(t.coordinate(0)) ||
    t.coefficient(0, 0, 0, NaN, 0) !== -1 ||
    t.coefficient(1, Infinity, 0, 1, 0) !== -1
  )
    throw Error('Invalid segment data or stale endpoint')
  return { count, legs, loops, worst, singular }
}

await testEngines(run, data)
