import { testEngines, read, adaptive } from './runtime.mjs'

const data = {
  adaptive,
  names: read('routes.txt').toString().trim().split('\n'),
  bytes: read('systems.wasm').toString('base64'),
}

// Exercise the production module directly so rejected paths are visible too.
// A mask records entry into a stage. The status and analytic solution are
// independent checks of its outcome. No special test policies are installed.
function run({ adaptive, names, bytes }) {
  const wasm = Uint8Array.from(atob(bytes), (c) => c.charCodeAt(0))
  const t = new WebAssembly.Instance(new WebAssembly.Module(wasm)).exports
  const auto = 0,
    series = 1,
    cauchy = 2
  const hits = new Set()
  let calls = 0
  function path(label, method, rows, start, required, status, root, winding = 1) {
    const n = rows.length
    const width = t.begin_segment(n) / n
    if (t.endpoint_routes() !== 0) throw Error(label + ': stale trace')
    for (const [i, row] of rows.entries()) {
      // Slots in the dense family, in the order used by systems.jl.
      for (const [j, a, b = a] of row)
        if (t.coefficient(i * width + j, a, 0, b, 0) !== 0) throw Error(label + ': invalid slot')
    }
    const args = start.flatMap((x) => [x, 0])
    while (args.length < 6) args.push(0)
    const result = t.follow_endgame(method, ...args)
    const mask = t.endpoint_routes()
    const stages = names.filter((_, i) => mask & (1 << i))
    const fail = (why) => {
      throw Error(JSON.stringify({ label, why, result, stages }))
    }
    for (const name of required) if (!stages.includes(name)) fail('missing ' + name)
    if (method === series && stages.includes('cauchy')) fail('unexpected Cauchy fallback')
    if (method === cauchy && stages.includes('power_series')) fail('unexpected power series')
    if (status < 0) {
      if (
        result !== status ||
        t.endpoint_kind() ||
        t.endpoint_winding() ||
        !Number.isNaN(t.endpoint_accuracy()) ||
        !Number.isNaN(t.coordinate(0))
      )
        fail('failure state')
    } else {
      if (result <= 0 || t.endpoint_kind() !== status || t.endpoint_winding() !== winding)
        fail('wrong endpoint')
      for (let i = 0; i < n; i++)
        if (!(Math.hypot(t.coordinate(2 * i) - root[i], t.coordinate(2 * i + 1)) < 1e-10))
          fail('wrong root')
    }
    for (const stage of stages) hits.add(stage)
    calls++
    return stages
  }

  const cubic = [
    [
      [3, 1],
      [0, -1, 0],
    ],
  ]
  path('power series', series, cubic, [1], ['boundary', 'power_series'], 2, [0], 3)
  path('Cauchy', cauchy, cubic, [1], ['boundary', 'cauchy'], 2, [0], 3)
  // x^3 = y, y^3 = z, z^3 = c gives x^27 = c. The fixed build needs
  // Cauchy sampling above 16 turns. A failed series cannot supply a winding.
  const nested = [
    [
      [3, 1],
      [4, -1],
    ],
    [
      [9, 1],
      [10, -1],
    ],
    [
      [19, 1],
      [0, -1, 0],
    ],
  ]
  path(
    '27 turns',
    auto,
    nested,
    [1, 1, 1],
    adaptive ? ['power_series', 'high_winding'] : ['power_series', 'series_to_cauchy', 'cauchy'],
    2,
    [0, 0, 0],
    27,
  )
  if (adaptive) path('27 turns, series', series, nested, [1, 1, 1], ['high_winding'], 2, [0, 0, 0], 27)
  else path('unresolved winding', series, nested, [1, 1, 1], ['confirm', 'singular_residual'], -2)
  path('27 turns, Cauchy', cauchy, nested, [1, 1, 1], ['cauchy'], 2, [0, 0, 0], 27)
  // (c - a) x = 1 - a crosses a pole before reaching the regular endpoint.
  const pole = (a) => [
    [
      [1, 1 - a, -a],
      [0, a - 1],
    ],
  ]
  path(
    'automatic fallback',
    auto,
    pole(0.025),
    [1],
    ['power_series', 'series_to_cauchy', 'cauchy', 'confirm', 'resume'],
    1,
    [-39],
  )
  if (adaptive)
    path(
      'pole detour',
      auto,
      pole(0.075),
      [1],
      ['cauchy_retry', 'confirm_retry', 'tight_retry', 'detour'],
      1,
      [-37 / 3],
    )
  // The straight path crosses the branch point before c reaches zero.
  path(
    'unresolved crossing',
    series,
    [
      [
        [3, 1],
        [0, -1, 1e-12],
      ],
    ],
    [1],
    ['confirm', 'singular_residual'],
    -2,
  )
  path(
    'infinity',
    auto,
    [
      [
        [1, 1, 0],
        [0, -1],
      ],
    ],
    [1],
    ['confirm', 'resume'],
    -3,
  )
  const failed = path(
    'singular start',
    auto,
    [
      [
        [3, 1],
        [0, 0, -1],
      ],
    ],
    [0],
    [],
    -1,
  )
  if (failed.length) throw Error('A failed start reached the endgame')
  const simple = path(
    'regular finish',
    auto,
    [
      [
        [3, 1],
        [0, -1, -8],
      ],
    ],
    [1],
    ['boundary', 'finish'],
    1,
    [2],
  )
  if (simple.length !== 2) throw Error('Unexpected sampler or stale trace')
  const extended = ['high_winding', 'cauchy_retry', 'confirm_retry', 'tight_retry', 'detour']
  for (const name of names)
    if (hits.has(name) !== (adaptive || !extended.includes(name)))
      throw Error('Unexpected coverage for ' + name)
  return { calls, stages: hits.size, adaptive }
}

await testEngines(run, data)
