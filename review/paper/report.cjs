const fs=require('fs'),path=require('path');
const katex=require('katex'),md=require('markdown-it')({html:true,breaks:false,typographer:false});
const {chromium}=require("playwright");
const cn=x=>('0'+x).slice(-2);
let formulas=0;
function render(src) {
  let tags=[];
  function put(tex,displayMode){
    formulas++;
    let html=katex.renderToString(tex.trim(),{displayMode,output:"html",throwOnError:true,strict:false,trust:false});
    tags.push(html);return 'MATHXX'+(tags.length-1)+'XXX';
  }
  src=src.replace(/\$\$([\s\S]+?)\$\$/g,(_,x)=>'\n\n'+put(x,true)+'\n\n').replace(/\$([^$\n]+)\$/g,(_,x)=>put(x,false));
  return md.render(src).replace(/<p>(MATHXX\d+XXX)<\/p>/g,(_,s)=>s).replace(/MATHXX(\d+)XXX/g,(_,id)=>tags[Number(id)]);
}
async function main(){
  const pages=fs.readFileSync('notes.md','utf8').replace(/\r/g,'').trim().split(/\n---PAGE---\n/g);
  if(pages.length!==20)throw new Error("Unexpected page count");
  const css=fs.readFileSync('report.css','utf8');
  let blocks=pages.map((p,i)=>{
    let [label,title,...body]=p.trim().split('\n');
    let cls=i==0?'cover':'';
    return '<section id="p'+(i+1)+'" class="'+cls+'"><header><span><b>BH</b>　概率与统计　/　计算复核</span><span>2026.12.13　 ·　讨论稿</span></header><main><div class="eyebrow">'+label+'</div><h1>'+title+'</h1>'+render(body.join('\n'))+'</main><footer><span>单侧高斯多重检验　 ·　 待独立复核</span><span>'+cn(i+1)+'　/　'+cn(pages.length)+'</span></footer></section>'
  });
  const file='proof.html';
  fs.writeFileSync(file,'<!doctype html><html lang="zh-CN"><head><meta charset="UTF-8"><title>单侧高斯 BH 检验的全零最不利性 · 四维复核与七维反例</title><link rel="stylesheet" href="./node_modules/katex/dist/katex.min.css"><style>'+css+'</style></head><body>'+blocks.join('\n')+'</body></html>');
  const browser=await chromium.launch({headless:true,executablePath:process.env.BROWSER_EXE});
  try{
    const page=await browser.newPage({viewport:{width:1024,height:1180}});
    page.on('pageerror',e=>console.log('pageerror',e));
    await page.goto(require('url').pathToFileURL(path.resolve(file)).href);
    await page.emulateMedia({media:"print"});
    await page.evaluate(async()=>{await document.fonts.ready});
    let result=await page.evaluate(()=>[...document.querySelectorAll('section')].map((s,i)=>{
        const body=s.querySelector('main'),foot=s.querySelector('footer');
        const over=[...s.querySelectorAll('.katex-display,.katex-display .katex,table,p,li,code,.katex-html')].filter(x=>x.getBoundingClientRect().right>body.getBoundingClientRect().right+3||x.getBoundingClientRect().left<body.getBoundingClientRect().left-4||x.clientWidth&&x.scrollWidth>x.clientWidth+3).map(x=>[x.className,x.scrollWidth-x.clientWidth,x.textContent.slice(0,38)]);
        return [i+1,Math.round(foot.getBoundingClientRect().top-body.getBoundingClientRect().bottom),over.slice(0,6)];
    }));
    console.log('formulas',formulas,'free space and width defects',JSON.stringify(result));
    if(result.some(x=>x[1]<6 || x[2].length))throw new Error("Layout check failed");
    await page.pdf({path:"technical.pdf",printBackground:true,preferCSSPageSize:true,displayHeaderFooter:false,tagged:true,outline:true});
  }finally{await browser.close()}
}
main().catch(e=>{console.error(e);process.exit(1)});
