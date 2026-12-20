'use strict';
const {chromium}=require('playwright');
const path=require('node:path');
const os=require('node:os');
const fs=require('node:fs');
const {pathToFileURL}=require('node:url');
const assert=require('node:assert/strict');
const {root,percent}=require('./build.cjs');
const folder=process.env.BH_WORK||fs.mkdtempSync(path.join(os.tmpdir(),'bh-reader-'));
async function test(browser,width,name,source){
  const page=await browser.newPage({viewport:{width,height:width<500?860:990}});
  const issues=[];
  page.on('pageerror',e=>issues.push(e.message));
  await page.route(/^https?:\/\//,r=>{issues.push(r.request().url());r.abort()});
  await page.goto(pathToFileURL(source).href,{waitUntil:'load'});
  await page.evaluate(()=>document.fonts.ready);
  const layout=await page.evaluate(()=>{
    const $=s=>[...document.querySelectorAll(s)];
    return {width:document.documentElement.scrollWidth,viewport:innerWidth,
    formula:$('.katex').length,articles:$('article').length,
    errors:$('.katex-error,.merror').length,rows:$('#numbers tbody tr').length,
    broken:$('a[href^="#"]').filter(a=>a.hash.length>1&&!document.getElementById(a.hash.slice(1))).map(a=>a.hash),
    wide:$('main>*,.compare,.demo,.eq,p,li').filter(e=>e.getBoundingClientRect().right>innerWidth+1).map(e=>[e.tagName,e.textContent.slice(0,35)]).slice(0,8),
    inline:$('article p,article li').filter(e=>e.scrollWidth>e.clientWidth+6).map(e=>[e.clientWidth,e.scrollWidth,e.textContent.slice(0,26)]).slice(0,16),
    formulas:$('article .eq').filter(e=>e.scrollWidth>e.clientWidth+5).length};
  });
  console.log(name,JSON.stringify(layout));
  assert.equal(layout.errors,0);
  assert.equal(layout.articles,12);
  assert.equal(layout.rows,43);
  assert(layout.formula>1500);
  assert(!layout.broken.length);
  await page.screenshot({path:path.join(folder,'reader-'+name+'.png')});
  const results=await page.evaluate(()=>{
    const rows=JSON.parse(document.querySelector('#results').textContent);
    return rows.map(row=>{
      const input=document.getElementById('dim');
      input.value=row.k;
      input.dispatchEvent(new Event('input'));
      return {...row,up:document.getElementById('up').textContent,lo:document.getElementById('lo').textContent,
        selected:+document.querySelector('#numbers .selected').dataset.row,
        gap:document.getElementById('gap').textContent};
    });
  });
  for(const r of results){
    assert.equal(r.up,percent(r.upper,true)+'%');
    assert.equal(r.lo,percent(r.lower,false)+'%');
    assert(r.upper<r.lower && r.selected===r.k);
    assert(r.gap.startsWith(percent(r.lower-r.upper,false)));
  }
  await page.locator('#prev').click();
  assert.equal(await page.locator('#current').textContent(),'49');
  await page.locator('#next').click();
  assert(await page.locator('#next').isDisabled());
  await page.locator('.quick button[data-k="8"]').click();
  assert(await page.locator('#prev').isDisabled());
  await page.locator('#list summary').click();
  await page.locator('#numbers button[data-k="49"]').click();
  assert.equal(await page.locator('#current').textContent(),'49');
  await page.locator('#list summary').click();
  const all=await page.evaluate(()=>{
    const byId=id=>document.getElementById(id);
    const samples=[];
    for(let i=0;i<9;i++)for(let j=0;j<2;j++){
      byId('largeDim').value=i;
      byId('clip').value=j;
      byId('clip').dispatchEvent(new Event('change'));
      samples.push([i,j,byId('allUpper').textContent,byId('allLower').textContent,byId('allGap').textContent]);
    }
    return samples;
  });
  assert.equal(all.length,18);
  for(const [i,j,u,l,g] of all){
    assert(parseFloat(l)>parseFloat(u));
    assert(parseFloat(g)>(j?.0036:.004));
    if(i===8)assert.equal(u,j?'0.798120%':'0.930800%');
  }
  await page.locator('.longrange').screenshot({path:path.join(folder,'regimes-'+name+'.png')});
  const demo=await page.evaluate(()=>{
    const p=['pickU','pickV','pickW'].map(k=>document.getElementById(k));
    let count=0;
    for(let i=1;i<=8;i++)for(let j=1;j<=8;j++)for(let k=1;k<=8;k++){
      [i,j,k].forEach((x,r)=>p[r].value=x);
      p[0].dispatchEvent(new Event('change'));
      const trues=[i,i,j,j,k];
      let R=7;
      while(R>0 && trues.filter(x=>x<=R).length+Number(i>2&&4<=R)+Number(j>2&&4<=R)<R) R--;
      const V=trues.filter(x=>x<=R).length;
      if(+document.getElementById('exR').textContent!==R||+document.getElementById('exV').textContent!==V)throw Error('rank mismatch');
      if(document.querySelectorAll('.stage.last').length!==Number(R>0))throw Error('rank highlight');
      count++;
    }
    return count;
  });
  assert.equal(demo,512);
  await page.locator('[data-test="3,8,8"]').click();
  await page.locator('.demo').screenshot({path:path.join(folder,'demo-'+name+'.png')});
  if(width<990){
    await page.locator('#menu').click();
    assert(await page.locator('#side').isVisible());
  }
  await page.locator('.side a[href="#seven-tiny"]').click();
  assert(page.url().endsWith('#seven-tiny'));
  await page.waitForTimeout(100);
  await page.screenshot({path:path.join(folder,'proof-'+name+'.png')});
  if(width<990)await page.locator('#menu').click();
  await page.locator('.side a[href="#files"]').click();
  await page.locator('#files button[data-file="logs/compare-fine.txt"]').click();
  assert((await page.locator('#sourceText').textContent()).includes('PASS range comparisons'));
  await page.locator('#closeSheet').click();
  await page.locator('#files button[data-file="aligned.json"]').click();
  assert.equal(await page.evaluate(()=>JSON.parse(document.getElementById('sourceText').textContent).length),277);
  await page.keyboard.press('Escape');
  assert.equal(await page.locator('#sheet').isVisible(),false);
  assert(!issues.length,JSON.stringify(issues));
  assert(layout.width<=layout.viewport+1 && !layout.wide.length,JSON.stringify(layout));
  console.log('PASS',name,results.length,'rows,',all.length,'general bounds,',demo,'rank examples, file dialogs, no external requests');
  await page.close();
}
(async()=>{
  const source=path.resolve(process.argv[2]||path.join(root,'index.html'));
  const browser=await chromium.launch({headless:true,executablePath:process.env.BH_BROWSER||undefined});
  try{
    await test(browser,1440,'wide',source);
    await test(browser,390,'mobile',source);
  }finally{await browser.close()}
})().catch(e=>{console.error(e);process.exitCode=1});
