import { testEngines, read } from './runtime.mjs'

const load = (name) => read(name).toString('base64')
const data = {
  source: 'data:text/javascript;base64,' + load('solver.mjs'),
  bytes: load('systems.wasm'),
}

async function run({ source, bytes }) {
  const { createHomotopySolver } = await import(source)
  const api = createHomotopySolver(Uint8Array.from(atob(bytes), (c) => c.charCodeAt(0)))
  function check(ok, msg) {
    if (!ok) throw Error(msg)
  }
  function rejects(fn, expected) {
    try {
      fn()
    } catch (e) {
      if (expected && !expected.test(e.message)) throw e
      return
    }
    throw Error('Expected invalid request to fail')
  }
  const near = (x, y) => Math.abs(x - y) < 1e-10
  const p = api.prepare('x^3=p', { parameters: ['p'] })
  check(Object.isFrozen(p) && Object.values(p).every((f) => typeof f === 'function'), 'Exposed state')
  rejects(() => p.solve({ p: 1 }))
  check(p.setStart({ p: 1 }) === 3, 'Incomplete starts')
  const targets = [{ p: 8 }, { p: 0 }, { p: 27 }, { p: 8 }, { p: [0, 1] }]
  const results = p.solveMany(targets)
  check(results.length === targets.length, 'Missing targets')
  for (const [i, r] of results.entries()) {
    const t = targets[i].p
    const [re, im] = Array.isArray(t) ? t : [t, 0]
    check(r.stats.legs === 3 && !r.stats.failedLegs && r.paths.length === 3, 'Wrong path count')
    check(r.roots.length === (t === 0 ? 1 : 3) && r.certified === (t !== 0), 'Wrong roots or proof')
    for (const path of r.paths) {
      const root = r.roots[path.root]
      const [x, y] = root.point[0]
      check(near(x ** 3 - 3 * x * y * y, re) && near(3 * x * x * y - y ** 3, im), 'Bad target')
      const [a, b] = root.path[0].point[0]
      check(near(a ** 3 - 3 * a * b * b, 1) && near(3 * a * a * b - b ** 3, 0), 'Wrong start')
      if (t === 0) check(root.endgame.winding === 3 && !root.certificate, 'Singularity')
    }
  }
  const circle = api.prepare('x^2+y^2=1', { variables: ['x', 'y'] })
  const horizontal = (y) => ({ A: [[0, 1]], b: [y] })
  check(circle.setStart(horizontal(0)) === 2, 'Circle starts')
  const inferred = api.prepare('x^2+y^2=1')
  check(inferred.setStart(horizontal(0)) === 2, 'Inferred ambient dimension')
  check(inferred.solve(horizontal(0.6)).certified, 'Inferred slice')
  inferred.close()
  const tiny = api.prepare('1e-14*(x-p)', { parameters: ['p'] })
  check(tiny.setStart({ p: 1 }, [[1]]) === 1, 'Valid start at small scale')
  rejects(() => tiny.setStart({ p: 1 }, [[99]]), /regular solution/)
  check(near(tiny.solve({ p: 2 }).roots[0].point[0][0], 2), 'Invalid start changed the system')
  tiny.close()
  const [offset, bad, vertical] = circle.solveMany([
    horizontal(0.6),
    { A: [[0, 0]], b: [1] },
    { A: [[1, 0]], b: [0] },
  ])
  check(
    offset.roots.length === 2 &&
      offset.certified &&
      offset.roots.every((r) => near(Math.abs(r.point[0][0]), 0.8) && near(r.point[1][0], 0.6)),
    'Horizontal intersection',
  )
  check(bad.code === -29 && bad.roots.length === 0 && !bad.certified, 'Invalid slice')
  check(
    vertical.roots.length === 2 &&
      vertical.certified &&
      vertical.roots.every((r) => near(r.point[0][0], 0) && near(Math.abs(r.point[1][0]), 1)),
    'Vertical intersection',
  )
  check(p.setStart({ p: 8 }, [[2]]) === 1, 'Explicit starts')
  rejects(() => p.setStart({ p: 8 }, [[-1]]))
  rejects(() => p.solveMany([{ p: 1 }, { p: NaN }]))
  check(near(p.solve({ p: 27 }).roots[0].point[0][0], 3), 'Start changed after invalid input')
  check(results[0].roots.length === 3 && results[0].stats.legs === 3, 'Overwrote previous result')
  check(p.solveMany([]).length === 0, 'Empty batch')
  const two = api.prepare('x^2=a; y-x=b', { parameters: ['b', 'a'] })
  two.setStart({ a: 1, b: 1 }, [[1, 2]])
  const many = two.solveMany(Array.from({ length: 100 }, (_, i) => ({ a: 4, b: i / 100 })))
  check(
    many.length === 100 &&
      many.every(
        (r, i) =>
          r.certified &&
          !r.reachedBound &&
          near(r.roots[0].point[0][0], 2) &&
          near(r.roots[0].point[1][0], 2 + i / 100),
      ),
    'Parameter batch',
  )
  const sphere = api.prepare('x^2+y^2+z^2=1', { variables: ['x', 'y', 'z'] })
  const line = (y, z) => ({
    A: [
      [0, 1, 0],
      [0, 0, 1],
    ],
    b: [y, z],
  })
  sphere.setStart(line(0, 0))
  const r = sphere.solve(line(0.3, 0.4))
  check(
    r.certified &&
      r.roots.length === 2 &&
      r.roots.every(
        (q) =>
          near(Math.abs(q.point[0][0]), Math.sqrt(0.75)) &&
          near(q.point[1][0], 0.3) &&
          near(q.point[2][0], 0.4),
      ),
    'Sphere intersection',
  )
  const lines = api.prepare('', { variables: ['x', 'y'] })
  lines.setStart({
    A: [
      [1, 0],
      [0, 1],
    ],
    b: [0, 0],
  })
  const point = lines.solve({
    A: [
      [1, 1],
      [-1, 1],
    ],
    b: [3, 1],
  })
  check(
    point.certified && near(point.roots[0].point[0][0], 1) && near(point.roots[0].point[1][0], 2),
    'Line intersection',
  )
  rejects(() => api.prepare('x^3=p^2', { parameters: ['p'] }))
  rejects(() => api.prepare('x^3=p', { parameters: ['q'] }))
  rejects(() => circle.solve({ A: [[0, 1, 0]], b: [0] }))
  p.close()
  p.close()
  rejects(() => p.solve({ p: 8 }), /closed/)
  rejects(() => p.solveMany([]), /closed/)
  rejects(() => p.setStart({ p: 8 }), /closed/)
  api.close()
  api.close()
  rejects(() => api.prepare('x=p', { parameters: ['p'] }), /closed/)
  rejects(() => api.certify('x=1', [[1, 0]]), /closed/)
  const closed = await api('x=1').then(
    () => false,
    (e) => /closed/.test(e.message),
  )
  check(closed, 'Missing close error')
  check(circle.solve(horizontal(0.5)).roots.length === 2, 'Dependent lifetimes')
  for (const object of [two, circle, sphere, lines]) object.close()
  return '100 targets, parameter reuse, circle, sphere and line intersections passed'
}

await testEngines(run, data)
