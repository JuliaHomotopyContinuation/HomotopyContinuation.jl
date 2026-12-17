// Only input and result conversion live here. The module accepts either
// equation text or dense coefficient arrays and returns a complete batch.
const messages = {
  10: 'Use 1 to 65,536 characters.',
  11: 'Enter at least one equation. Use one line per equation.',
  12: 'Expected a finite number, a variable, i or a parenthesis.',
  13: 'Use a nonnegative 32-bit integer exponent.',
  14: 'The expanded degree exceeds a signed 32-bit integer.',
  15: 'A coefficient is too large.',
  16: 'Use at most 32 levels of parentheses.',
  17: 'Close the parentheses.',
  18: 'Divide only by a nonzero constant.',
  19: 'Check the operators and the equals sign.',
  20: 'Each equation must contain a variable.',
  21: 'Use one equation for each variable.',
  22: 'Unknown solve or endgame method.',
  23: 'Rescale the coefficients.',
  24: 'Supply one finite complex number per variable.',
  25: 'Use only affine expressions in the parameters.',
  26: 'Check the number and values of the parameters and coordinates.',
  27: 'Declare each parameter once. Use a single lower-case letter except e, i, x, y and z.',
  28: 'Declare parameters or leave space for linear equations in the ambient variables.',
  29: 'The slice matrix must have independent rows.',
  30: 'Set a start system before solving targets.',
  31: 'The start system needs a full regular solution set. Supply known regular points or change the start.',
  32: 'The supplied point must be a regular solution of the start system.',
  33: 'The expansion or workspace exceeds the browser memory budget.',
  35: 'Use fewer equations than variables and fix all parameters for a witness set.',
  36: 'The point failed the numerical checks for deflation.',
  37: 'Use a nonnegative 32-bit integer for maxDepth.',
  34: 'The degree bound exceeds the path budget. Increase maxPaths or supply known starts.',
}
function variableName(id) {
  return id <= 3 ? 'xyz'[id - 1] : id <= 26 ? String.fromCharCode(93 + id) : 'x' + (id - 26)
}
function variableId(name) {
  if (typeof name === 'string') {
    if (/^[xyz]$/.test(name)) return 'xyz'.indexOf(name) + 1
    if (/^[a-df-hj-w]$/.test(name)) return name.charCodeAt(0) - 93
    if (/^x[1-9][0-9]*$/.test(name) && Number(name.slice(1)) <= 2147483621)
      return 26 + Number(name.slice(1))
  }
  throw Error('Use single letters except e and i, or indexed variables x1, x2 and so on.')
}
const list = (n, fn) => Array.from({ length: n }, (_, i) => fn(i))
const point = (n, read) => list(n, (i) => [read(2 * i), read(2 * i + 1)])
function checkOptions(options, allowed) {
  if (!options || typeof options !== 'object' || Array.isArray(options))
    throw Error('Use an object for solver options.')
  for (const key of Object.keys(options))
    if (!allowed.includes(key)) throw Error('Unsupported Wasm option ' + key + '.')
}
function endgameCode(name) {
  const code = ['auto', 'power_series', 'cauchy'].indexOf(name)
  if (code < 0) throw Error(messages[22])
  return code
}

export function createHomotopySolver(bytes, options = {}, legacyOptions = {}) {
  // Previous releases took a second Wasm byte array and options in position 3.
  if (ArrayBuffer.isView(options) || options instanceof ArrayBuffer) options = legacyOptions
  checkOptions(options, ['endgame', 'maxPaths'])
  const maxPaths = options.maxPaths ?? 10000
  if (!Number.isInteger(maxPaths) || maxPaths < 1 || maxPaths > 2147483647)
    throw Error('Use a positive 32-bit integer for maxPaths.')
  const defaultMethod = endgameCode(options.endgame ?? 'auto')
  const module = bytes instanceof WebAssembly.Module ? bytes : new WebAssembly.Module(bytes)
  return instance(module, defaultMethod, maxPaths)
}

// Each object owns a private instance. The module code is shared.
function instance(module, defaultMethod, maxPaths, prepared) {
  let w = new WebAssembly.Instance(module).exports
  w.set_path_budget(maxPaths)
  const info = (key) => w.info(HC_INFO[key])
  function requireOpen() {
    if (!w) throw Error('This solver is closed.')
  }
  function input(text) {
    if (typeof text !== 'string' || text.length > 65536) throw Error(messages[10])
    for (let i = 0; i < text.length; i++) w.put_char(i, text.charCodeAt(i))
    return text.length
  }
  function check(status) {
    if (status >= 0) return status
    const row = info('equation')
    throw Error((row ? 'Equation ' + row + '. ' : '') + (messages[-status] || 'Solver error.'))
  }
  function certificate(i, n) {
    const radius = w.box_field(i, -2)
    if (!(radius > 0)) return null
    const real = w.box_field(i, -1)
    return { center: point(n, (j) => w.box_field(i, j)), radius, real: real < 0 ? null : real === 1 }
  }
  function root(i, n, mode) {
    const get = (name) => w.root_field(i, HC_FIELDS[name])
    const length = get('path')
    const path = list(length, (k) => ({
      t: k / (length - 1),
      point: point(n, (j) => w.path_coordinate(i, k, j)),
    }))
    const mask = get('routes')
    const endgame = {
      kind: get('kind') === 1 ? 'regular' : 'singular',
      winding: get('winding'),
      accuracy: get('accuracy'),
      routes: HC_ENDGAME_ROUTES.filter((_, k) => mask & (1 << k)),
    }
    const limbs = get('limbs')
    if (limbs) endgame.components = point(n, (j) => list(limbs, (k) => w.root_limb(i, j, k)))
    const index = get('index')
    const source =
      mode === 'monodromy' ? { loop: get('loop'), from: index < 0 ? null : index } : { index }
    return {
      point: path.at(-1).point,
      path,
      endgame,
      ...source,
      residual: get('residual'),
      relative: get('relative'),
      certificate: certificate(i, n),
    }
  }
  async function solve(text, settings = {}) {
    requireOpen()
    checkOptions(settings, ['mode', 'endgame', 'seed'])
    const { mode = 'monodromy', endgame, seed = 17 } = settings
    const method = endgame === undefined ? defaultMethod : endgameCode(endgame)
    const code = ['monodromy', 'total'].indexOf(mode)
    if (code < 0) throw Error(messages[22])
    if (!Number.isInteger(seed) || seed < 0 || seed > 0xffffffff)
      throw Error('Use an unsigned 32-bit seed.')
    const count = check(w.wasm_solve(input(text), code, method, seed))
    return result(text, mode, seed, count)
  }
  function result(text, mode, seed, count) {
    const n = info('dimension'),
      bound = info('bound') < 0 ? null : info('bound')
    const stats = { discovered: count }
    for (const key of ['legs', 'steps', 'failedLegs', 'loops', 'unresolved', 'infinite'])
      stats[key] = info(key)
    return {
      text,
      mode,
      seed,
      workers: 0,
      bound,
      stats,
      variables: list(n, (i) => variableName(w.variable(i))),
      degrees: list(n, (i) => w.row_degree(i)),
      roots: list(count, (i) => root(i, n, mode)),
      reachedBound: count === bound,
      certified: info('certified') === 1,
    }
  }
  function stagePoint(x) {
    requireOpen()
    if (
      !Array.isArray(x) ||
      !x.length ||
      Array.from(x).some(
        (z) => !Array.isArray(z) || z.length !== 2 || !Number.isFinite(z[0]) || !Number.isFinite(z[1]),
      )
    )
      throw Error(messages[24])
    w.clear_values()
    for (const [re, im] of x) check(w.put_value(re, im))
  }
  solve.deflate = (text, x, settings) => deflate(text, x, settings, false)
  function deflate(text, x, settings = {}, witness = false) {
    checkOptions(settings, ['maxDepth'])
    const maxDepth = settings.maxDepth ?? 4
    if (!Number.isInteger(maxDepth) || maxDepth < 0 || maxDepth > 2147483647)
      throw Error(messages[37])
    stagePoint(x)
    const length = check(
      witness ? w.deflate_witness_point(maxDepth) : w.wasm_deflate(input(text), maxDepth),
    )
    const ranks = list(length, (i) => w.deflation_rank(i))
    return {
      point: point(x.length, (j) => w.deflation_value(j)),
      residual: w.deflation_value(-1),
      ranks,
      regularized: ranks.length > 1 && ranks.at(-1) === x.length,
      certified: false,
    }
  }
  solve.certify = (text, x) => {
    stagePoint(x)
    check(w.verify_staged(input(text)))
    return certificate(-1, x.length)
  }
  function close() {
    w = null
  }
  if (prepared) return prepareObject(prepared.text, prepared.settings, prepared.witness)
  solve.witnessSet = (text, settings = {}) => {
    requireOpen()
    checkOptions(settings, ['variables', 'endgame', 'seed'])
    return instance(module, defaultMethod, maxPaths, { text, settings, witness: true })
  }
  solve.prepare = (text, settings = {}) => {
    requireOpen()
    return instance(module, defaultMethod, maxPaths, { text, settings })
  }
  solve.close = close
  return solve

  function prepareObject(text, settings, witness) {
    checkOptions(settings, ['parameters', 'variables', 'endgame', 'seed'])
    const { parameters = [], variables = [], seed = 17, endgame } = settings
    const method = endgame === undefined ? defaultMethod : endgameCode(endgame)
    if (!Number.isInteger(seed) || seed < 0 || seed > 0xffffffff)
      throw Error('Use an unsigned 32-bit seed.')
    if (
      !Array.isArray(parameters) ||
      new Set(parameters).size !== parameters.length ||
      Array.from(parameters).some((k) => typeof k !== 'string' || !/^[a-df-hj-w]$/.test(k))
    )
      throw Error(messages[27])
    if (!Array.isArray(variables) || variables.some((v) => parameters.includes(v)))
      throw Error('Use distinct names for variables and parameters.')
    check(w.declare_variable(0))
    for (const v of variables) check(w.declare_variable(variableId(v)))
    const names = [...parameters].sort()
    const mask = names.reduce((m, k) => m | (1 << (k.charCodeAt(0) - 97)), 0)
    const ambient = variables.length ? -1 : 0
    const width = check(w.wasm_prepare(input(text), mask, ambient))
    const n = w.prepared_dimension()
    const rows = (width - names.length) / (n + 1)
    if (rows && names.includes('b')) throw Error('Use a parameter other than b with affine slices.')
    const keys = rows ? [...names, 'A', 'b'] : names
    let startCount = 0
    function put(value) {
      if (Number.isFinite(value)) check(w.put_value(value, 0))
      else if (
        Array.isArray(value) &&
        value.length === 2 &&
        Number.isFinite(value[0]) &&
        Number.isFinite(value[1])
      )
        check(w.put_value(value[0], value[1]))
      else throw Error(messages[26])
    }
    function writeTarget(target) {
      if (!target || typeof target !== 'object') throw Error(messages[26])
      checkOptions(target, keys)
      for (const k of names) put(target[k])
      if (!rows) return
      const { A, b } = target
      if (!Array.isArray(A) || !Array.isArray(b) || A.length !== rows || b.length !== rows)
        throw Error('Supply ' + rows + ' rows for A and b.')
      for (let i = 0; i < rows; i++) {
        if (!Array.isArray(A[i]) || A[i].length !== n) throw Error('Wrong slice matrix width.')
        for (const value of A[i]) put(value)
        put(b[i])
      }
    }
    function setStart(target, points) {
      requireOpen()
      w.clear_values()
      writeTarget(target)
      if (points !== undefined) {
        if (!Array.isArray(points) || !points.length || points.length > maxPaths) throw Error(messages[26])
        for (const p of points) {
          if (!Array.isArray(p) || p.length !== n) throw Error(messages[26])
          for (const value of p) put(value)
        }
      }
      startCount = check(w.wasm_set_start(points?.length ?? 0, method, seed))
      return startCount
    }
    function solveMany(targets) {
      requireOpen()
      if (!startCount) throw Error(messages[30])
      if (!Array.isArray(targets)) throw Error('Supply an array of targets.')
      w.clear_values()
      for (const target of targets) writeTarget(target)
      const count = check(w.wasm_solve_many(method))
      return list(count, (i) => {
        const size = w.select_target(i)
        if (size < 0)
          return {
            error: messages[-size],
            code: size,
            roots: [],
            certified: false,
            reachedBound: false,
          }
        const r = result(text, rows ? 'slice' : 'parameter', seed, size)
        r.paths = list(startCount, (j) => {
          const index = w.path_outcome(i, j)
          return index < 0 ? { error: index } : { root: index }
        })
        return r
      })
    }
    const operations = { solve: (target) => solveMany([target])[0], solveMany, close }
    if (!witness) return Object.freeze({ setStart, ...operations })
    const size = check(w.wasm_witness(method, seed))
    const r = result(text, 'witness', seed, size)
    const slice = list(rows, (i) => point(n + 1, (j) => w.slice_value(2 * i * (n + 1) + j)))
    const points = r.roots.filter((root) => root.endgame.kind === 'regular').map((root) => root.point)
    startCount = points.length
    const traceError = w.witness_trace()
    const traceOk = Number.isFinite(traceError) && traceError < 1e-6
    const complete = r.certified && size === points.length && (r.reachedBound || traceOk)
    return Object.freeze({
      ...r,
      dimension: rows,
      degree: complete ? size : null,
      points,
      slice: { A: slice.map((row) => row.slice(0, n)), b: slice.map((row) => row[n]) },
      traceError: Number.isFinite(traceError) ? traceError : null,
      deflate: (x, settings) => deflate(text, x, settings, true),
      ...operations,
    })
  }
}
