import { strict as assert } from 'node:assert'
import * as playwright from 'playwright'

import { dir } from './runtime.mjs'

const pageURL = new URL('../' + dir + 'index.html', import.meta.url)
for (const name of process.argv.slice(2)) {
  const browser = await playwright[name].launch()
  try {
    const page = await browser.newPage({ viewport: { width: 1290, height: 915 } })
    const errors = []
    page.on('pageerror', (e) => errors.push(e.message))
    page.on('request', (r) => {
      if (/^https?:/.test(r.url())) errors.push(r.url())
    })
    if (name !== 'webkit') await page.context().setOffline(true)
    await page.goto(pageURL.href)
    await page.context().setOffline(true)
    const verify = async (n) => {
      await page.waitForFunction(
        () => !document.querySelector('#save').disabled || !document.querySelector('#error').hidden,
        null,
        { timeout: 10000 },
      )
      assert.equal(await page.locator('#error').innerText(), '')
      assert.equal(await page.locator('tbody tr').count(), n)
      assert.equal(await page.locator('#quality').innerText(), 'Certified ' + n + ' / ' + n)
    }
    await verify(9)
    if (name === 'chromium') await page.screenshot({ path: dir + 'page.png', fullPage: true })
    await page.selectOption('#examples', { index: 2 })
    await verify(27)
    await page.fill('#equations', 'x^3 - 8 = 0')
    await page.click('input[value="total"] + span')
    await page.click('#solve')
    await verify(3)
    await page.fill('#equations', 'x^3=0')
    await page.click('#solve')
    await page.waitForFunction(() => document.querySelector('tbody')?.innerText.includes('Singular'))
    assert.equal(await page.locator('tbody tr').count(), 1)
    assert.match(await page.locator('tbody').innerText(), /Singular · winding 3/)
    assert.match(await page.locator('tbody').innerText(), /Unverified/)
    assert.match(await page.locator('#quality').innerText(), /Partial result/)
    assert.match(await page.locator('tbody').innerText(), /Ranks 0 → 0 → 1/)
    await page.selectOption('#examples', { index: 6 })
    await verify(4)
    assert.match(await page.locator('thead').innerText(), /x4/i)
    await page.selectOption('#examples', { index: 8 })
    await verify(2)
    assert.match(await page.locator('#note').innerText(), /Regular witness points 2/)
    assert.match(await page.locator('#summary').innerText(), /Dimension 2/)
    await page.click('input[value="total"] + span')
    await page.fill('#equations', 'x^1.5=1')
    await page.click('#solve')
    assert.match(await page.locator('#error').innerText(), /exponent/)
    assert.deepEqual(errors, [])
    console.log(name, 'WasmGC page passed')
  } finally {
    await browser.close()
  }
}
