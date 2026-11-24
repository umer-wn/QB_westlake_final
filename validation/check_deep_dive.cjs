const {chromium}=require('C:/Users/hp/.cache/codex-runtimes/codex-primary-runtime/dependencies/node/node_modules/playwright');
const {pathToFileURL}=require('url');
const path=require('path');
const fs=require('fs');
const assert=require('assert');

(async()=>{
  const browser=await chromium.launch({headless:true,executablePath:'C:/Program Files/Google/Chrome/Application/chrome.exe'});
  const context=await browser.newContext({offline:true,viewport:{width:1300,height:950}});
  const page=await context.newPage();
  const errors=[];
  const artifacts=path.join(__dirname,'artifacts/deep_dive');
  fs.mkdirSync(artifacts,{recursive:true});
  page.on('pageerror',error=>errors.push(String(error)));
  await page.goto(pathToFileURL(path.resolve(__dirname,'../docs/deep_dive/neural-deep-dive.html')).href);
  const inspect=()=>page.evaluate(()=>({
    mathCount:document.querySelectorAll('math').length,
    emptyMath:[...document.querySelectorAll('math')].filter(e=>e.getBoundingClientRect().height<5).length,
    missing:[...document.querySelectorAll('a[href^="#"]')].filter(e=>!document.getElementById(e.getAttribute('href').slice(1))).length,
    overflow:document.documentElement.scrollWidth>innerWidth,
    rawMarkers:/\[FIG:|MATHBLOCK|FIGBLOCK/.test(document.body.innerText)
  }));
  const light=await inspect();
  assert.equal(light.mathCount,44);assert.equal(light.emptyMath,0);assert.equal(light.missing,0);
  assert(!light.overflow&&!light.rawMarkers);
  await page.locator('#s3').scrollIntoViewIfNeeded();
  await page.screenshot({path:path.join(artifacts,'qa-matrix-exponential.png')});
  await page.locator('#s7').scrollIntoViewIfNeeded();
  await page.screenshot({path:path.join(artifacts,'qa-radius-derivation.png')});
  await page.locator('#tt').click();
  await page.locator('#s5').scrollIntoViewIfNeeded();
  await page.screenshot({path:path.join(artifacts,'qa-transient-dark.png')});
  const dark=await inspect();assert(!dark.overflow);
  await page.locator('figure').first().scrollIntoViewIfNeeded();
  await page.screenshot({path:path.join(artifacts,'qa-figure-dark.png')});
  await page.locator('#tt').click();
  await page.setViewportSize({width:390,height:844});
  await page.locator('#s4').scrollIntoViewIfNeeded();
  const mobile=await inspect();assert(!mobile.overflow);
  await page.screenshot({path:path.join(artifacts,'qa-mobile.png')});
  assert.deepEqual(errors,[]);
  fs.writeFileSync(path.join(__dirname,'records/deep-dive-checks.json'),JSON.stringify({light,dark,mobile,errors},null,2));
  await browser.close();
  console.log('Offline mathematics, references, two themes and mobile layout passed.');
})().catch(error=>{console.error(error);process.exit(1)});
