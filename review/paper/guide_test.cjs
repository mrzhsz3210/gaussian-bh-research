const {chromium}=require('playwright');
const assert=require('node:assert/strict');
const path=require('path'), fs=require('fs');
(async()=>{
 const browser=await chromium.launch({executablePath:process.env.BROWSER_EXE,headless:true});
 try {
 for(const width of [1296,720,390,320]){
   const page=await browser.newPage({viewport:{width,height:width<800?860:950}});
   const errors=[];page.on('pageerror',e=>errors.push(e.message));
   await page.route(/^https?:\/\//,route=>{errors.push(route.request().url());route.abort()});
   await page.goto(require('url').pathToFileURL(path.resolve(process.argv[2]||'BH-guide.html')).href);
   await page.evaluate(()=>document.fonts.ready);
   await page.screenshot({path:'first-'+width+'.png'});
   if(width==1296||width===390){
     await page.locator('.demo').screenshot({path:'demo-'+width+'.png'});
     await page.locator('#seven').screenshot({path:'seven-'+width+'.png'});
   }
   const scores=[];
   for(let u of [0,1])for(let a of [0,1]){
     for (const [g,x] of [['u',u],['a',a]]){
       await page.locator('button[data-g="'+g+'"][data-x="'+x+'"]').click();
     }
     scores.push(await page.locator('#fdp').innerText());
   }
   assert.deepEqual(scores,['0%','1 / 2 = 50%','1 / 1 = 100%','1 / 2 = 50%']);
   await page.evaluate(()=>Array.from(document.querySelectorAll("details"),d=>d.open=true));
   const check=await page.evaluate(()=>{
     return {width:document.documentElement.scrollWidth,anchors:[...document.querySelectorAll('a[href^="#"]')].every(x=>document.querySelector(x.getAttribute('href'))),
     spills:[...document.querySelectorAll('main *')].filter(e=>e.clientWidth&&e.scrollWidth>e.clientWidth+3).map(e=>[e.tagName,e.className,e.scrollWidth-e.clientWidth])}
   });
   console.log(width,JSON.stringify(check),scores,errors);
   assert.equal(check.anchors,true);
   assert.deepEqual(errors,[]);
   assert.equal(check.width,width);
   await page.close();
 }
 }finally{await browser.close()}
})().catch(e=>{console.error(e);process.exit(1)});
