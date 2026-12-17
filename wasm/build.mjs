import { readFileSync, writeFileSync, copyFileSync } from 'node:fs'
import { execFileSync } from 'node:child_process'
import { gzipSync } from 'node:zlib'

const profile = process.argv[2]
if (!['float64', 'adaptive'].includes(profile)) throw Error('Select float64 or adaptive.')
const dir = 'build/' + profile + '/'
const read = (file) => readFileSync(file, 'utf8')
const wasm = readFileSync(dir + 'systems.wasm')
const module = new WebAssembly.Module(wasm)
if (WebAssembly.Module.imports(module).length) throw Error('The module requires host imports.')
const adaptive = profile === 'adaptive'
if (WebAssembly.Module.exports(module).some((e) => e.name === 'endpoint_limbs') !== adaptive)
  throw Error('The Wasm module does not match the requested precision.')

// Generate selectors from the same Julia definitions as the exported functions.
const [info, fields] = read(dir + 'fields.txt')
  .trim()
  .split('\n')
const indices = (line) => Object.fromEntries(line.split(' ').map((name, i) => [name, i]))
const selectors = {
  HC_INFO: indices(info),
  HC_FIELDS: indices(fields),
  HC_ENDGAME_ROUTES: read(dir + 'routes.txt')
    .trim()
    .split('\n'),
}
const adapter =
  Object.entries(selectors)
    .map(([name, value]) => 'const ' + name + ' = ' + JSON.stringify(value) + '\n')
    .join('') + read('src/solver.mjs')
writeFileSync(dir + 'solver.mjs', adapter)

const script = [
  adapter,
  "const wasmBytes = Uint8Array.from(atob('" + wasm.toString('base64') + "'), c => c.charCodeAt(0))",
  read('web/app.js'),
].join('\n')
const html = read('web/index.html')
  .replace('{{PRECISION}}', adaptive ? 'Adaptive tracking' : 'Double precision')
  .replace('/*BUNDLE*/', () => script)
writeFileSync(dir + 'index.html', html)

copyFileSync('../LICENSE-HomotopyContinuation', dir + 'LICENSE-HomotopyContinuation')
for (const name of ['WasmCodegen', 'WasmBuilder'])
  copyFileSync('build/deps/' + name + '/LICENSE', dir + 'LICENSE-' + name)
const notes = adaptive ? read('adaptive/README.md') : 'The tracker in this build uses Float64.\n'
writeFileSync(dir + 'README.md', read('PACKAGE.md') + '\n' + notes)

const files = ['index.html', 'systems.wasm', 'solver.mjs']
for (const file of files) {
  const data = readFileSync(dir + file)
  console.log(profile, file, data.length, 'bytes', gzipSync(data, { level: 9 }).length, 'gzip')
}
execFileSync(
  'zip',
  [
    '-q',
    '-FS',
    '../homotopy-continuation-' + profile + '.zip',
    ...files,
    'README.md',
    'LICENSE-HomotopyContinuation',
    'LICENSE-WasmCodegen',
    'LICENSE-WasmBuilder',
    ...(adaptive ? ['LICENSE-MultiFloats'] : []),
  ],
  { cwd: dir },
)
