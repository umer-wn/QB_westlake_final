const fs=require('fs');
const path=require('path');
const {pathToFileURL}=require('url');
const {chromium}=require('C:/Users/hp/.cache/codex-runtimes/codex-primary-runtime/dependencies/node/node_modules/playwright');
(async()=>{
 const root=path.resolve(__dirname,'../docs/selected_topics');
 const qa=path.join(__dirname,'artifacts/selected_topics');fs.mkdirSync(qa,{recursive:true});
 const browser=await chromium.launch({headless:true,executablePath:'C:/Program Files/Google/Chrome/Application/chrome.exe'});
 const context=await browser.newContext({viewport:{width:1365,height:960},offline:true});
 const results=[];
 for(const fn of fs.readdirSync(root).filter(x=>/^\d\d_.*\.html$/.test(x))){
  const page=await context.newPage();let errors=[];page.on('pageerror',e=>errors.push(String(e)));
  await page.goto(pathToFileURL(path.join(root,fn)).href);await page.waitForLoadState('load');
  const slug=fn.slice(0,2);
  await page.screenshot({path:path.join(qa,slug+'-top.png')});
  const desktop=await page.evaluate(()=>({
   title:document.title,math:document.querySelectorAll('math').length,
   overflow:document.documentElement.scrollWidth>innerWidth+1,
   missing:[...document.querySelectorAll('a[href^="#"]')].filter(a=>!document.getElementById(a.getAttribute('href').slice(1))).map(a=>a.getAttribute('href')),
   rawMarkers:/\[(EQ|M|FIG|RESULT|C):/.test(document.body.innerText),
   mathEmpty:[...document.querySelectorAll('math')].some(m=>m.getBoundingClientRect().height<5),
   figures:document.querySelectorAll('figure svg').length,
  }));
  await page.locator('.eq').first().scrollIntoViewIfNeeded();
  await page.screenshot({path:path.join(qa,slug+'-math-light.png')});
  await page.locator('#tt').click();
  await page.locator('figure').scrollIntoViewIfNeeded();
  await page.screenshot({path:path.join(qa,slug+'-figure-dark.png')});
  const dark=await page.evaluate(()=>({theme:document.documentElement.dataset.theme,bg:getComputedStyle(document.body).backgroundColor}));
  await page.locator('#tt').click();
  const light=await page.evaluate(()=>document.documentElement.dataset.theme);
  await page.setViewportSize({width:390,height:844});
  await page.locator('.eq').first().scrollIntoViewIfNeeded();
  await page.screenshot({path:path.join(qa,slug+'-mobile.png')});
  const mobile=await page.evaluate(()=>({overflow:document.documentElement.scrollWidth>innerWidth+1,width:document.documentElement.scrollWidth}));
  results.push({file:fn,desktop,dark,light,mobile,errors});await page.close();
 }
 await browser.close();fs.writeFileSync(path.join(__dirname,'records/selected-report-checks.json'),JSON.stringify(results,null,2));
 console.log(JSON.stringify(results,null,2));
 if(results.some(r=>r.desktop.overflow||r.desktop.missing.length||r.desktop.rawMarkers||r.desktop.mathEmpty||r.mobile.overflow||r.errors.length))process.exitCode=1;
})().catch(e=>{console.error(e);process.exit(1)});
