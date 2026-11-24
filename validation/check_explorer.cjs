const { chromium } = require('C:/Users/hp/.cache/codex-runtimes/codex-primary-runtime/dependencies/node/node_modules/playwright');
const { pathToFileURL } = require('url');
const path = require('path');
const fs = require('fs');
const assert = require('assert');

(async () => {
  const browser = await chromium.launch({headless:true, executablePath:'C:/Program Files/Google/Chrome/Application/chrome.exe'});
  const context = await browser.newContext({offline:true, viewport:{width:1100,height:900}});
  const page = await context.newPage();
  const errors = [];
  const artifacts = path.join(__dirname,'artifacts/explorer');
  fs.mkdirSync(artifacts,{recursive:true});
  page.on('pageerror', error => errors.push(String(error)));
  await page.goto(pathToFileURL(path.resolve(__dirname,'../apps/ei_explorer.html')).href);
  const original = await page.evaluate(() => window.demoState);
  assert(Math.abs(original.peak - 2.2386) < 0.001);
  assert(original.eigenvalues.every(value => value === -1));
  const records = [original];
  for (const [ne, ni, a, scaling] of [[5,3,3,'population'],[5,3,3,'total'],[8,2,3,'total'],[2,8,0,'total']]) {
    await page.evaluate(({ne,ni,a,scaling}) => {
      for (const [id,value] of Object.entries({ne,ni,a,scaling})) document.getElementById(id).value=value;
      document.getElementById('a').dispatchEvent(new Event('input'));
    },{ne,ni,a,scaling});
    records.push(await page.evaluate(() => window.demoState));
  }
  assert(Math.abs(records[1].ePoints[100][1]-original.ePoints[100][1])<1e-12);
  assert(Math.abs(records[2].eigenvalues.at(-1) + 0.25)<1e-12);
  assert(records[3].eigenvalues.at(-1)>0);
  await page.selectOption('#matrix-kind','J');
  await page.setViewportSize({width:390,height:844});
  assert(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth));
  assert.deepEqual(errors,[]);
  await page.screenshot({path:path.join(artifacts,'topic8-mobile.png'),fullPage:true});
  await page.setViewportSize({width:1100,height:900});
  await page.screenshot({path:path.join(artifacts,'topic8-desktop.png'),fullPage:true});
  fs.writeFileSync(path.join(artifacts,'topic8-checks.json'),JSON.stringify(records,null,2));
  await browser.close();
  console.log('Passed default reproduction, population-size controls, strength controls, normalization, stability, matrix display and mobile layout.');
})().catch(error => {console.error(error);process.exit(1);});
