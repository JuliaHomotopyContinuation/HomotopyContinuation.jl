import { testEngines, read } from './runtime.mjs'

const source = 'data:text/javascript;base64,' + read('solver.mjs').toString('base64')
const bytes = read('systems.wasm').toString('base64')

async function run({ source, bytes }) {
  const { createHomotopySolver } = await import(source)
  const module = new WebAssembly.Module(Uint8Array.from(atob(bytes), (c) => c.charCodeAt(0)))
  const api = createHomotopySolver(module)
  function check(ok, message) {
    if (!ok) throw Error(message)
  }
  async function rejects(action, pattern) {
    try {
      await action()
    } catch (e) {
      if (pattern.test(e.message)) return
      throw e
    }
    throw Error('Expected rejection for ' + pattern)
  }
  const chain = 'x1^4=1; x2=x1; x3=x2; x4=x3'
  const five = 'x1^2=1; x2^2=1; x3^2=1; x4^2=1; x5^2=1'
  for (const mode of ['monodromy', 'total']) {
    for (const [text, count] of [['x^5=1', 5], [chain, 4], [five, 32]]) {
      const r = await api(text, { mode })
      check(r.certified && r.reachedBound && r.roots.length === count, mode + ' ' + text)
      for (const root of r.roots) {
        check(root.relative < 1e-10 && api.certify(text, root.point), 'Independent interval check')
      }
    }
  }
  const powers = await api('(x-1)^5=32', { mode: 'total' })
  check(powers.certified && powers.roots.length === 5, 'Power of a sum')
  const ordered = await api('x10=x2+1; x2=x1+1; x1=1')
  check(ordered.variables.join() === 'x1,x2,x10', 'Numeric variable order')
  const limited = createHomotopySolver(module, { maxPaths: 3 })
  await rejects(() => limited(chain), /path budget/)
  await rejects(() => api('x^50000=1;y^50000=1'), /path budget/)
  await rejects(() => api('x^1000000000=1'), /path budget/)
  const selected = limited.prepare('x1^4=p;x2=x1;x3=x2;x4=x3', { parameters: ['p'] })
  selected.setStart({ p: 1 }, [[1, 1, 1, 1]])
  const one = selected.solve({ p: 16 })
  check(one.certified && !one.reachedBound && Math.abs(one.roots[0].point[3][0] - 2) < 1e-10,
    'Known starts bypass enumeration')
  selected.close()
  limited.close()
  const many = api.prepare(five.replace('x1^2=1', 'x1^2=p'), { parameters: ['p'] })
  const starts = (await api(five, { mode: 'total' })).roots.map((root) => root.point)
  check(many.setStart({ p: 1 }, starts) === 32, 'More than 27 explicit points')
  const moved = many.solve({ p: 4 })
  check(moved.certified && moved.reachedBound && moved.paths.length === 32, '32 parameter paths')
  many.close()
  for (const [text, x, ranks] of [
    ['x^4=0', [0], '0,0,0,1'],
    ['(x-1)^2=0;y=x', [1, 1], '1,2'],
    ['x^2=0;y^2=0', [0, 0], '0,2'],
    ['x=1;y=x;(z-x)^2=0', [1, 1, 1], '2,3'],
  ]) {
    const d = api.deflate(text, x.map((a) => [a, 0]))
    check(d.regularized && !d.certified && d.ranks.join() === ranks && d.residual < 1e-10, text)
  }
  const capped = api.deflate('x^4=0', [[0, 0]], { maxDepth: 1 })
  check(!capped.regularized && capped.ranks.length === 2, 'Deflation depth')
  await rejects(() => api.deflate('x^2=0', [[1, 0]]), /numerical checks/)
  for (const [text, dimension] of [
    ['x^2+y^2=1', 1], ['x^2+y^2+z^2=1', 2], ['x1^2+x2^2+x3^2+x4^2=1', 3],
  ]) {
    const w = api.witnessSet(text)
    check(w.dimension === dimension && w.degree === 2 && w.certified, 'Witness degree ' + text)
    check(w.points.length === 2 && w.slice.A.length === dimension, 'Generic slice ' + text)
    check(w.traceError !== null && w.traceError < 1e-8, 'Trace error ' + text)
    const slice = {
      A: Array.from({ length: dimension }, (_, i) =>
        Array.from({ length: dimension + 1 }, (_, j) => Number(j === i + 1))),
      b: Array(dimension).fill(0),
    }
    const r = w.solve(slice)
    check(r.certified && r.roots.length === 2 && r.paths.length === 2, 'Move slice ' + text)
    check(r.roots.every((q) => Math.abs(Math.abs(q.point[0][0]) - 1) < 1e-9), 'Slice endpoints')
    check(w.deflate(w.points[0]).ranks[0] === dimension + 1, 'Original witness retained')
    w.close()
    await rejects(() => w.solve(slice), /closed/)
  }
  const double = api.witnessSet('(x-y)^2=0')
  check(double.degree === null && double.points.length === 0, 'Nonreduced slice')
  const d = double.deflate(double.roots[0].point)
  check(d.regularized && !d.certified && d.ranks.join() === '1,2', 'Witness deflation')
  double.close()
  api.close()
  return 'Runtime instructions, 32 starts, numerical deflation, witness sets and trace tests passed'
}

await testEngines(run, { source, bytes })
