'use strict';
const {chromium}=require('playwright');
const path=require('node:path');
const os=require('node:os');
const fs=require('node:fs');
const {pathToFileURL}=require('node:url');
const assert=require('node:assert/strict');
const {root,percent}=require('./build.cjs');
require('./screen-check.cjs');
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
  assert.equal(layout.inline.length,0);
  assert.equal(layout.articles,51);
  assert.equal(layout.rows,77);
  assert(layout.formula>8000);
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
  assert.equal(await page.locator('#current').textContent(),'83');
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
  const grouped=await page.evaluate(()=>{
    const e=id=>document.getElementById(id);
    const p=e('repParts'),m=e('repMode');
    let count=0,open=0;
    for(const val of [...p.options].map(x=>x.value)){
      p.value=val;p.dispatchEvent(new Event('change'));
      for(const mode of ['nonpos','loose','near','any']){
        m.value=mode;m.dispatchEvent(new Event('change'));
        const num=[...val].reduce((a,b)=>a+Number(b),0);
        if(e('repTiles').children.length!==7 || e('repTiles').querySelectorAll('.other').length!==7-num)throw Error('group markers');
        const text=e('repAnswer').textContent;
        const expected=val.length<=2?(mode==='near'?'5%':'4.989%'):mode==='any'?'open':
          val.length===num?'5%':val==='221'?
            (mode==='near'?'5.01277%':'5.004715%'):'5%';
        if(text!==(expected==='open'?'一般情况尚未排除':'FDR < '+expected))throw Error('group charge '+val);
        if(!e(e('repProof').hash.slice(1)))throw Error('group jump');
        if(expected==='open')open++;
        count++;
      }
    }
    p.value='221';m.value='nonpos';m.dispatchEvent(new Event('change'));
    return {count,open};
  });
  assert.equal(grouped.count,92);assert.equal(grouped.open,13);
  await page.locator('#repCard').screenshot({path:path.join(folder,'rep-'+name+'.png')});
  await page.locator('#repProof').click();
  assert(page.url().endsWith('#separated'));
  await page.locator('#repMode').selectOption('near');
  await page.locator('#repCard').screenshot({path:path.join(folder,'near-'+name+'.png')});
  await page.locator('#repProof').click();
  assert(page.url().endsWith('#compression'));
  const input=page.locator('#rhoInput');
  for(const [key,status,text] of [
    ['example','separated','FDR < 5.004715%'],['near','separated','FDR < 5.01277%'],
    ['nominal','nominal','FDR < 5%'],['open','open','现有判据未排除']]){
    await page.locator('[data-matrix="'+key+'"]').click();
    assert.equal(await page.locator('#matrixScreen').getAttribute('data-result'),status);
    assert.equal(await page.locator('#rhoOutcome').textContent(),text);
  }
  const sample='1,.02,.02,.02,.02\n.02,1,.02,.02,.02\n.02,.02,1,.02,.02\n.02,.02,.02,1,.02\n.02,.02,.02,.02,1';
  await input.fill(sample);
  assert.equal(await page.locator('#rhoOutcome').textContent(),'FDR < 5.0120%');
  await page.locator('[data-matrix="near"]').click();
  await page.locator('#matrixScreen').screenshot({path:path.join(folder,'matrix-'+name+'.png')});
  await page.locator('#rhoProof').click();
  assert(page.url().endsWith('#compression'));
  await page.locator('#restoreMatrix').click();
  assert.equal(await input.inputValue(),sample);
  await input.fill('1 1 1 0\n1 1 0 0\n1 0 1 0\n0 0 0 1');
  assert.equal(await input.getAttribute('aria-invalid'),'true');
  assert((await page.locator('#rhoWhy').textContent()).includes('半正定'));
  assert(!await page.locator('#rhoProof').isVisible());
  await page.locator('[data-matrix="example"]').click();
  await page.locator('#asymptotic a[href="#projection"]').click();
  assert(page.url().endsWith('#projection'));
  const rates=await page.evaluate(()=>{
    const e=id=>document.getElementById(id);
    for(let j=1;j<=40;j++){
      const input=e('lawRange');input.value=j;input.dispatchEvent(new Event('input'));
      let value=Math.min(j,20)/20;
      if(+e('lawRatio').textContent!==value||+e('lawA').textContent!==j/20)throw Error('limit value');
      if(Math.abs(+e('lawPoint').getAttribute('cy')-160+137*value)>1e-8)throw Error('vertical axis');
      if(Math.abs(+e('lawPoint').getAttribute('cx')-34-150*j/20)>1e-8)throw Error('horizontal axis');
    }
    e('lawRange').value=12;e('lawRange').dispatchEvent(new Event('input'));return 40;
  });
  for(const proof of ['sparse','direct']){
    await page.locator('#scaling a[href="#'+proof+'"]').click();
    assert(page.url().endsWith('#'+proof));
  }
  await page.locator('#scaling').screenshot({path:path.join(folder,'law-'+name+'.png')});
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
  await page.locator('#files button[data-file="near.json"]').click();
  assert.equal(await page.evaluate(()=>Object.keys(JSON.parse(document.getElementById('sourceText').textContent)).length),10);
  await page.locator('#closeSheet').click();
  await page.locator('#files button[data-file="compression.json"]').click();
  assert.equal(await page.evaluate(()=>Object.keys(JSON.parse(document.getElementById('sourceText').textContent)).length),12);
  await page.locator('#closeSheet').click();
  await page.locator('#files button[data-file="logs/separated-fine.txt"]').click();
  assert((await page.locator('#sourceText').textContent()).includes('PASS seven'));
  await page.locator('#closeSheet').click();
  assert(!issues.length,JSON.stringify(issues));
  assert(layout.width<=layout.viewport+1 && !layout.wide.length,JSON.stringify(layout));
  console.log('PASS',name,results.length,'rows,',all.length,'general bounds,',demo,'rank examples,',grouped.count,'group choices,',rates,'growth rates, matrix screening, file dialogs, no external requests');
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
