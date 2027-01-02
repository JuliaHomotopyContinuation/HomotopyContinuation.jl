const $ = (id) => document.getElementById(id)
const examples = [
  'x^3 - y = 0\ny^3 - x = 0',
  'x^3 - x + 1 = 0',
  'x^3 + y = 1\ny^3 + z = 1\nz^3 + x = 1',
  'x^2 + y^2 = 5\nx*y = 2',
  'x^3 + (1+i)*x = 2i',
  'x^3 - 3x + 2 = 0',
  'x1^4 = 1\nx2 = x1\nx3 = x2\nx4 = x3',
  'x^2 + y^2 = 1',
  'x^2 + y^2 + z^2 = 1',
]
// the colors of src/visualization/style.css, as in all visualizations of the package
const css = (name) => getComputedStyle(document.documentElement).getPropertyValue(name).trim()
const color = (i) => css('--c' + (i % 6))
const mode = () => $('editor').elements.mode.value
const hint = () =>
  ($('hint').textContent =
    mode() === 'monodromy'
      ? 'Start with one root. Track loops to find other roots of the same system.'
      : mode() === 'witness'
        ? 'Add generic linear equations to sample a curve or surface.'
        : 'Track all starts from roots of unity to your equations.')
let result,
  solver,
  axis = 0,
  selected = -1,
  fit = false,
  frame,
  markers = []
function stop() {
  cancelAnimationFrame(frame)
  frame = null
  $('play').textContent = '▶ Replay'
}
function clear(message) {
  stop()
  result = null
  $('count').textContent = message
  $('quality').textContent = $('summary').textContent = $('note').textContent = ''
  $('error').textContent = ''
  $('error').hidden = true
  $('play').disabled = $('scrub').disabled = $('fit').disabled = $('save').disabled = true
  $('axes').replaceChildren()
  document.querySelector('thead').replaceChildren()
  document.querySelector('tbody').replaceChildren()
  draw()
}
async function run() {
  clear('Solving…')
  $('solve').disabled = true
  const text = $('equations').value
  const settings = { mode: mode(), seed: Number($('seed').value) }
  $('examples').disabled = true
  try {
    solver ??= createHomotopySolver(wasmBytes)
    const start = performance.now()
    const sample = settings.mode === 'witness' ? solver.witnessSet(text, { seed: settings.seed }) : null
    const r = sample ? { ...sample } : await solver(text, settings)
    try {
      for (const root of r.roots) {
        if (root.endgame.kind !== 'singular') continue
        try {
          root.deflation = sample ? sample.deflate(root.point) : solver.deflate(text, root.point)
        } catch (error) {
          root.deflation = { error: error.message }
        }
      }
    } finally {
      sample?.close()
    }
    r.ms = performance.now() - start
    if (text === $('equations').value && mode() === r.mode && Number($('seed').value) === r.seed)
      render(r)
  } catch (e) {
    fail(e.message)
  } finally {
    $('solve').disabled = $('examples').disabled = false
  }
}
function fail(message) {
  clear('No result')
  $('error').hidden = false
  $('error').textContent = message
  $('solve').disabled = false
}
function format([a, b]) {
  const num = (n) => (Math.abs(n) < 1e-13 ? '0' : String(Number(n.toPrecision(9))))
  if (num(b) === '0') return num(a)
  return (
    (num(a) === '0' ? (b < 0 ? '−' : '') : num(a) + (b < 0 ? ' − ' : ' + ')) + num(Math.abs(b)) + 'i'
  )
}
function selectRoot(i) {
  stop()
  $('scrub').value = 1000
  selected = selected === i ? -1 : i
  document.querySelectorAll('tbody tr').forEach((row, j) => {
    row.classList.toggle('chosen', j === selected)
    row.querySelector('button').setAttribute('aria-pressed', j === selected)
  })
  draw()
}
function setAxis(i) {
  axis = i
  Array.from($('axes').children).forEach((b, j) => b.setAttribute('aria-pressed', j === axis))
  draw()
}
function render(r) {
  result = r
  const { roots, variables, bound, stats, mode, ms, reachedBound } = result
  selected = -1
  fit =
    roots.length > 0 &&
    roots.every((r) => r.path.every((p) => p.point.every((z) => Math.max(...z.map(Math.abs)) <= 3)))
  $('fit').textContent = fit ? 'Fit roots' : 'Fit paths'
  $('scrub').value = 1000
  $('save').disabled = false
  $('play').disabled = $('scrub').disabled = $('fit').disabled = !roots.length
  $('count').textContent =
    roots.length + ' numerical ' + (roots.length === 1 ? 'solution' : 'solutions')
  const real = roots.filter((r) => r.certificate?.real === true).length
  $('summary').textContent = [
    real + ' certified real',
    mode === 'monodromy' ? stats.loops + ' loops' : mode === 'witness' ? 'Dimension ' + r.dimension : 'Total degree',
    stats.legs + ' path segments',
    'This tab',
    ms.toFixed(1) + ' ms',
  ].join('  ·  ')
  const full = reachedBound && r.certified
  $('quality').textContent =
    (full ? 'Certified' : reachedBound ? 'Check required' : 'Partial result') +
    '  ' +
    roots.length +
    ' / ' +
    bound
  $('quality').classList.toggle('warn', !full)
  $('note').textContent =
    reachedBound && !full
      ? 'The number of solutions reached the bound. The interval checks did not prove all roots distinct.'
      : full
        ? 'Select a solution to isolate its path. The residual is the largest absolute equation error.'
        : 'The solver did not reach the degree bound. Check for multiple roots, paths to infinity or tracking failures.'
  if (mode === 'witness') {
    const trace = r.traceError === null ? 'unavailable' : r.traceError.toExponential(2)
    $('note').textContent = 'Regular witness points ' + r.points.length +
      ' · Trace error ' + trace + '. Certificates apply to this slice only.'
  }
  variables.forEach((v, j) => {
    const b = document.createElement('button')
    b.textContent = v
    b.onclick = () => setAxis(j)
    $('axes').append(b)
  })
  const head = document.querySelector('thead').insertRow()
  for (const name of ['Root', ...variables, 'Residual', 'Endgame', 'Krawczyk test', 'Source']) {
    const th = document.createElement('th')
    th.textContent = name
    head.append(th)
  }
  roots.forEach((r, j) => {
    const row = document.querySelector('tbody').insertRow()
    const b = document.createElement('button')
    b.innerHTML =
      '<span class="dot" style="background:var(--c' + (j % 6) + ')"></span>' + String(j + 1).padStart(2, '0')
    b.setAttribute('aria-pressed', 'false')
    row.insertCell().append(b)
    row.onclick = () => selectRoot(j)
    for (const z of r.point) row.insertCell().textContent = format(z)
    row.insertCell().textContent = r.residual.toExponential(2)
    row.insertCell().textContent =
      r.endgame.kind === 'singular' ? 'Singular · winding ' + r.endgame.winding : 'Regular'
    if (r.deflation) {
      const cell = row.cells[row.cells.length - 1]
      cell.textContent += r.deflation.error
        ? ' · Deflation failed'
        : ' · Ranks ' + r.deflation.ranks.join(' → ')
      if (r.deflation.error) cell.title = r.deflation.error
    }
    const check = row.insertCell()
    check.textContent = r.certificate
      ? r.certificate.real === true
        ? 'Certified real'
        : 'Certified'
      : 'Unverified'
    if (r.certificate) check.title = 'Box radius ' + r.certificate.radius.toExponential(3)
    row.insertCell().textContent =
      mode !== 'monodromy'
        ? 'Start ' + (r.index + 1)
        : r.loop
          ? 'Loop ' + r.loop + ' from #' + (r.from + 1)
          : 'Seed root'
  })
  setAxis(0)
}

function draw() {
  const canvas = $('chart'),
    ctx = canvas.getContext('2d')
  const w = canvas.clientWidth,
    h = canvas.clientHeight,
    ratio = devicePixelRatio
  canvas.width = w * ratio
  canvas.height = h * ratio
  ctx.scale(ratio, ratio)
  const roots = result?.roots || []
  markers = []
  let radius = 0
  for (const root of roots) {
    for (const sample of fit ? root.path : [root]) {
      const [x, y] = sample.point[axis]
      radius = Math.max(radius, (Math.abs(x) * h) / w, Math.abs(y))
    }
  }
  radius = (radius || 1) * (fit ? 1.13 : 1.43)
  const unit = h / (2 * radius)
  const screen = (point) => [w / 2 + point[axis][0] * unit, h / 2 - point[axis][1] * unit]
  const step0 = 60 / unit,
    p = 10 ** Math.floor(Math.log10(step0))
  const step = [1, 2, 5, 10].find((v) => v * p >= step0) * p
  function line(a, b, stroke, width = 1, alpha = 1) {
    ctx.beginPath()
    ctx.moveTo(...a)
    ctx.lineTo(...b)
    ctx.strokeStyle = stroke
    ctx.lineWidth = width
    ctx.globalAlpha = alpha
    ctx.stroke()
    ctx.globalAlpha = 1
  }
  const fg = css('--fg'),
    grid = css('--grid')
  ctx.fillStyle = fg
  ctx.font = '11px system-ui'
  for (let i = 0; i < 2; i++) {
    const half = (i ? h : w) / 2,
      m = Math.ceil(half / (step * unit))
    for (let k = -m; k <= m; k++) {
      const d = k * step * unit
      line(
        i ? [0, half - d] : [half + d, 0],
        i ? [w, half - d] : [half + d, h],
        grid,
        k ? 1 : 1.2,
        k ? 0.5 : 1,
      )
      if (k && Math.abs(d) < half - 30) {
        const label = String(Number((k * step).toPrecision(3)))
        ctx.fillText(label, i ? w / 2 + 7 : half + d - 6, i ? half - d - 5 : h / 2 + 16)
      }
    }
  }
  ctx.fillText('Im', w / 2 + 7, 17)
  ctx.fillText('Re', w - 24, h / 2 - 7)
  const time = Number($('scrub').value) / 1000
  let shown = 0
  roots.forEach(({ path }, i) => {
    const t = selected !== -1 ? time : Math.min(1, Math.max(0, time * roots.length - i))
    if (t === 0 && time < 1) return
    const focus = selected === i,
      muted = selected !== -1 && !focus
    ctx.globalAlpha = muted ? 0.08 : focus ? 0.98 : 0.78
    ctx.strokeStyle = color(i)
    ctx.lineWidth = focus ? 3.2 : 2.2
    ctx.lineJoin = 'round'
    ctx.beginPath()
    let xy
    const last = Math.floor(t * (path.length - 1))
    for (let j = 0; j <= last; j++) {
      xy = screen(path[j].point)
      if (j === 0) ctx.moveTo(...xy)
      else ctx.lineTo(...xy)
    }
    ctx.stroke()
    markers.push({ xy, i, focus, muted })
    if (t === 1) shown++
  })
  for (const { xy, i, focus, muted } of markers) {
    ctx.globalAlpha = muted ? 0.28 : 1
    ctx.beginPath()
    ctx.arc(...xy, focus ? 6 : 4, 0, Math.PI * 2)
    ctx.fillStyle = color(i)
    ctx.fill()
    ctx.strokeStyle = css('--bg')
    ctx.lineWidth = 2
    ctx.stroke()
    if (focus || (!muted && roots.length <= 10)) {
      ctx.font = '600 12px system-ui'
      ctx.strokeStyle = css('--bg')
      ctx.lineWidth = 3
      ctx.strokeText(i + 1, xy[0] + 8, xy[1] - 7)
      ctx.fillText(i + 1, xy[0] + 8, xy[1] - 7)
    }
  }
  ctx.globalAlpha = 1
  $('plotnote').textContent = selected === -1 ? shown + ' / ' + roots.length : 'Root ' + (selected + 1)
}
$('chart').onclick = (e) => {
  const hit = markers.find(({ xy }) => Math.hypot(xy[0] - e.offsetX, xy[1] - e.offsetY) < 13)
  selectRoot(hit?.i ?? -1)
}
$('fit').onclick = () => {
  fit = !fit
  $('fit').textContent = fit ? 'Fit roots' : 'Fit paths'
  draw()
}
$('scrub').oninput = () => {
  stop()
  draw()
}
$('play').onclick = () => {
  if (frame) {
    stop()
    return
  }
  const duration = selected === -1 ? Math.min(16000, result.roots.length * 750 + 1500) : 3000
  const start = performance.now() - (($('scrub').value % 1000) / 1000) * duration
  $('play').textContent = 'Ⅱ Pause'
  function tick(now) {
    $('scrub').value = Math.min(1000, (1000 * (now - start)) / duration)
    draw()
    if ($('scrub').value < 1000) frame = requestAnimationFrame(tick)
    else stop()
  }
  frame = requestAnimationFrame(tick)
}
$('info').onclick = () => $('guide').showModal()
$('close').onclick = () => $('guide').close()
$('save').onclick = () => {
  const a = document.createElement('a')
  a.href = URL.createObjectURL(new Blob([JSON.stringify(result)], { type: 'application/json' }))
  a.download = 'homotopy-continuation-' + result.mode + '.json'
  a.click()
  setTimeout(() => URL.revokeObjectURL(a.href), 1000)
}
$('examples').onchange = () => {
  const index = $('examples').selectedIndex
  $('equations').value = examples[index]
  if (index >= 7) $('editor').elements.mode.value = 'witness'
  else if (mode() === 'witness') $('editor').elements.mode.value = 'monodromy'
  hint()
  $('equations').rows = Math.max(2, $('equations').value.split('\n').length)
  run()
}
$('editor').oninput = (e) => {
  if (e.target === $('equations')) $('examples').selectedIndex = examples.length
  if (e.target !== $('examples')) clear('Select Solve system to update the results.')
  hint()
}
$('editor').onsubmit = (e) => {
  e.preventDefault()
  run()
}
$('equations').onkeydown = (e) => {
  if ((e.ctrlKey || e.metaKey) && e.key === 'Enter') $('editor').requestSubmit()
}
new ResizeObserver(draw).observe($('viewport'))
matchMedia('(prefers-color-scheme:dark)').addEventListener('change', draw)
hint()
run()
