import { readFileSync } from 'node:fs'

export const adaptive = process.env.HC_ADAPTIVE === '1'
export const dir = adaptive ? 'build/adaptive/' : 'build/float64/'
export const read = (file) => readFileSync(new URL('../' + dir + file, import.meta.url))

// Playwright serializes the function and its input. Run the same assertions
// against the same bytes in Node and each offline browser.
export async function testEngines(run, data) {
  console.log('Node', await run(data))
  for (const name of process.argv.slice(2)) {
    const playwright = await import('playwright')
    const browser = await playwright[name].launch()
    try {
      const page = await browser.newPage()
      await page.context().setOffline(true)
      console.log(name, 'offline', await page.evaluate(run, data))
    } finally {
      await browser.close()
    }
  }
}
