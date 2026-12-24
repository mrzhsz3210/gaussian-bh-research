'use strict';
const {chromium}=require('playwright');
const fs=require('node:fs'),path=require('node:path');
const {pathToFileURL}=require('node:url');
const {root,chapters}=require('./build.cjs');
const local=name=>fs.readFileSync(path.resolve(__dirname,name),'utf8');
const output=path.join(root,'Gaussian-BH-Continuation-zh-CN.pdf');
async function run(browser){
 const page=await browser.newPage({viewport:{width:980,height:1150}});
 const errors=[];
 page.on('pageerror',e=>errors.push(e.message));
 await page.route(/^https?:\/\//,r=>{errors.push(r.request().url());r.abort()});
 await page.emulateMedia({media:'print'});
 await page.goto(pathToFileURL(path.join(root,'index.html')).href);
 await page.addStyleTag({content:local('print.css')});
 const state=await page.evaluate(async({front,chapters})=>{
   const make=(tag,cls,html='')=>{
     const el=document.createElement(tag);el.className=cls;el.innerHTML=html;return el
   };
   const mast=document.querySelector('.mast'),wrap=document.querySelector('.wrap');
   const proofNodes=[...document.querySelectorAll('article')];
   const tab=document.getElementById('numbers').cloneNode(true);
   const pages=make('div','printbook');
   mast.hidden=true;wrap.hidden=true;
   wrap.style.setProperty('display','none','important');
   mast.style.setProperty('display','none','important');
   document.body.append(pages);
   const sections=[];
   const fixed=make('div','',front);
   const cover=fixed.querySelector('#cover');
   const toc=fixed.querySelector('#toc-print'), next=fixed.querySelector('#toc-next');
   function pageFor(label,id){
     const page=make('div','printpage');
     if(id)page.id='paper-'+id;
     const index=pages.children.length+1;
     page.dataset.label=label;
     page.append(make('div','presshead','<span>Gaussian BH Research</span><span>'+label+'</span>'));
     let body=make('div','pressbody');
     page.append(body);
     page.append(make('div','pressfoot','<span>研究稿 v1.5.0　 /　2026.12.24</span><b>'+String(index).padStart(2,'0')+'</b>'));
     pages.append(page);
     if(id)sections.push([label,id,index]);
     return body;
   }
   pageFor('单侧高斯检验','cover').append(cover);
   pageFor('读者导引','guide').append(fixed.querySelector('#guide'));
   pageFor('研究路线','road').append(fixed.querySelector('#road'));
   pageFor('研究路线　 /　续','road2').append(fixed.querySelector('#road2'));
   pageFor('新增结果','advance').append(fixed.querySelector('#advance'));
   const rows=[...tab.querySelectorAll('tbody tr')];
   for(const group of [rows.slice(0,22),rows.slice(22,43),rows.slice(43,60),rows.slice(60)]){
     const l=group[0].dataset.row,r=group.at(-1).dataset.row;
     const body=pageFor('5% 数值对照　 /　'+l+' 至 '+r+' 维','values-'+l);
     const layered=Number(l)>50;
     const schema=layered?'每组含 n 个相同的真零值。r 为组数，m 为完整备择层数，u 为末层备择数。每行满足 K = r(n + m) + u。':'每个主组有 n 个相同的真零值和 1 个备择。r 为主组数，d 为额外的真零副本数。每行满足 K = r(n + 1) + d。';
     const content=make('section','front','<div class="sup">加密核验数据　 /　5% 名义水平</div><h1>'+l+' 至 '+r+' 维的上界与下界</h1>'+
      '<p>'+schema+'右列以百分点表示，三列结果均向保守方向舍入。</p>');
     const matrix=make('table','dims','<thead><tr><th>K</th><th>r</th><th>n</th><th>'+(layered?'m/u':'d')+'</th><th>全零上界</th><th>混合下界</th><th>差距下界</th></tr></thead><tbody></tbody>');
     for(const row of group){
        let x=row.cloneNode(true);
        x.className=['8','31','32','49','50','51','60','61','73','84'].includes(x.dataset.row)?'marked':'';
        x.firstElementChild.textContent=x.dataset.row;
        matrix.querySelector('tbody').append(x);
     }
     content.append(matrix);
     content.append(make('p','dims-note',layered?'本表使用组间负相关和未截短的分层备择。51 至 60 维的证明见第 24 章，61 至 84 维见第 25 至 27 章。附加条件下的独立分组构造及下界另见离线阅读页。':l==='8'?'上界取自第一章的负边计数。混合下界向下取整，来自第二章的截短分组例子。八维采用此构造便于横向比较。若使用两组反向的构造，八维下界可达 5.25%。':'8 至 31 维与 32 至 50 维采用不同的全零上界，因此换方法时表值可能下降。49 维在这一段的证书差距较小。表格不声称真实最坏值随维数单调。'));
     body.append(content);
   }
   const measure=make('div','printpage');measure.id='print-measure';
   const block=make('div','pressbody');
   measure.append(block);document.body.append(measure);
   const available=document.querySelector('.pressbody').getBoundingClientRect().height;
   const width=document.querySelector('.pressbody').getBoundingClientRect().width;
   // Force the complete set of text and math faces to load before measuring.
   for(const src of proofNodes){
      const copy=src.cloneNode(true);
      const temp=make('div','item',copy.innerHTML);
      block.append(temp);
   }
   await document.fonts.ready;
   void block.offsetHeight;
   await document.fonts.ready;
   block.replaceChildren();
   const summary=[];
   const shrink=[];
   for(let chap=0;chap<proofNodes.length;chap++){
     let src=proofNodes[chap],id=src.id,short=src.dataset.short;
     const atoms=[];
     const nodes=[...src.children].map(x=>x.cloneNode(true));
     for(let i=0;i<nodes.length;i++){
       const n=nodes[i];
       n.querySelectorAll('.katex-mathml').forEach(e=>e.remove());
       n.querySelectorAll('.katex-html').forEach(e=>e.removeAttribute('aria-hidden'));
       n.querySelectorAll('a[data-file]').forEach(a=>{
         let s=document.createElement('span');s.textContent=a.textContent;
         s.style.color='#315c60'; a.replaceWith(s)
       });
       n.querySelectorAll('a[href^="#"]').forEach(a=>a.setAttribute('href','#paper-'+a.hash.slice(1)));
       n.classList.remove('wide-math');
       if(n.matches('p') && n.firstElementChild?.textContent.startsWith('研究稿，')){
         const head=n.firstElementChild;
         if(head.tagName==='STRONG')head.remove();
       }
       if(n.tagName==='UL'||n.tagName==='OL'){
         [...n.children].forEach((item,ind)=>{
           const sub=make(n.tagName.toLowerCase(),'');
           if(n.tagName==='OL')sub.start=ind+1;
           sub.append(item);
           const part=make('div','item');part.append(sub);atoms.push(part)
         });
       } else {
         const part=make('div','item');
         part.append(n);atoms.push(part);
       }
     }
     block.replaceChildren(...atoms);
     await document.fonts.ready;
     for(const a of atoms){
       const eq=a.querySelector('.eq');
       if(eq){
         const el=eq.querySelector('.katex-display');
         const w=el.getBoundingClientRect().width;
         if(w>width-2){
            let f=(width-7)/w;
            eq.style.fontSize=(f*100)+'%';
            shrink.push([id,Math.round(w),+f.toFixed(3)]);
         }
       }
     }
     const sizes=atoms.map(a=>a.getBoundingClientRect().height);
     const types=atoms.map(a=>a.firstElementChild);
     let N=atoms.length;
     function partition(limit){
       let dp=Array(N+1).fill(Infinity),back=Array(N+1).fill(-1);
       dp[0]=0;
       for(let end=1;end<=N;end++){
         if(end<N && types[end-1].matches('h1,h2,h3,.kicker'))continue;
         if(end<N && end<3)continue;
         let height=0;
         for(let start=end-1;start>=0;start--){
           height+=sizes[start];
           if(height>limit)break;
           if(!Number.isFinite(dp[start]))continue;
           const vacant=(limit-height)/limit;
           let score=dp[start]+1+vacant*vacant*1.35;
           if(end<N && types[end].matches('.eq'))score+=.026;
           if(end<N && types[end].matches('h2,h3'))score-=.018;
           if(end<N && types[end-1].matches('.eq'))score+=.01;
           if(score<dp[end]){dp[end]=score;back[end]=start}
         }
       }
       if(!Number.isFinite(dp[N]))throw new Error('Failed to paginate '+id);
       const groups=[];
       for(let i=N;i>0;i=back[i])groups.unshift([back[i],i]);
       return groups;
     }
     const groups=partition(available-3);
     const num=pages.children.length+1;
     const name=src.querySelector('h1').textContent;
     (chap<27?toc:next).append(make('div','toc-line','<span>'+src.dataset.num+'</span><a href="#paper-'+id+'">'+name+'</a><b>'+num+'</b>'));
     let heights=[];
     groups.forEach(([a,b],i)=>{
        const body=pageFor(src.dataset.num+'　/　'+short,i===0?id:null);
        const part=atoms.slice(a,b);
        const raw=sizes.slice(a,b).reduce((v,w)=>v+w,0);
        const extra=Math.max(0,Math.min(8,(available-raw-4)/Math.max(1,b-a)));
        part.forEach((e,j)=>{if(j<part.length-1)e.style.paddingBottom=extra+'px';body.append(e)});
        heights.push(Math.round(raw));
     });
     summary.push([id,num,heights]);
   }
   measure.remove();
   await document.fonts.ready;
   let checks=[];
   for(const [n,body] of [...pages.querySelectorAll('.pressbody')].entries()){
     const dom=body.getBoundingClientRect();
     const last=body.lastElementChild.getBoundingClientRect();
     const wide=[...body.querySelectorAll('table,p,.katex-display,li')].filter(el=>
       el.getBoundingClientRect().right>dom.right+3||el.scrollWidth>el.clientWidth+5);
     checks.push({page:n+1,bottom:Math.round(dom.bottom-last.bottom),textLength:body.innerText.length,
       width:Math.round(body.scrollWidth-body.clientWidth),
       extra:wide.map(el=>[el.tagName,el.scrollWidth-el.clientWidth,el.textContent.slice(0,12)])});
   }
   return {pages:pages.children.length,available,summary,checks,shrink};
 },{front:local('print-front.html'),chapters});
 console.log(JSON.stringify({n:state.pages,capacity:state.available,details:state.summary,shrink:state.shrink}));
 const overflow=state.checks.filter(x=>x.bottom<0||x.width>3||x.extra.length);
 console.log('Layout issues',JSON.stringify(overflow));
 if(process.env.BH_WORK){
   fs.writeFileSync(path.join(process.env.BH_WORK,'pagination.json'),JSON.stringify(state,null,2));
 }
 if(overflow.length||errors.length)throw Error('Review overflow before printing '+errors.join(', '));
 await page.pdf({path:output,preferCSSPageSize:true,printBackground:true,displayHeaderFooter:false,outline:true,tagged:true});
 console.log('PASS printed',state.pages,'pages');
 await page.close();
}
(async()=>{
 const browser=await chromium.launch({headless:true,executablePath:process.env.BH_BROWSER||undefined});
 try{await run(browser)}finally{await browser.close()}
})().catch(e=>{console.error(e);process.exitCode=1});
