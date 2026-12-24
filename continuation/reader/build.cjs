'use strict';
const fs=require('node:fs'),path=require('node:path'),assert=require('node:assert/strict');
const katex=require('katex');
const md=require('markdown-it')({html:false, typographer:false, linkify:false});
const root=path.resolve(__dirname,'..');
const file=(name,folder=root)=>fs.readFileSync(path.resolve(folder,name),'utf8').replace(/\r\n/g,'\n');
const local=name=>file(name,__dirname);
const safe=s=>JSON.stringify(s).replaceAll('<','\\u003c').replaceAll('>','\\u003e').replaceAll('&','\\u0026');
const katexRoot=path.resolve(path.dirname(require.resolve('katex')),'..');
const chapters=[
  ['global','负边计数与全零上界'],
  ['blocks','分组构造与精确公式'],
  ['crossings','相邻命中秩的限制'],
  ['all-dimensions','分层构造与简短证明'],
  ['uniform','不限制维数的全零界'],
  ['bridge','所有八维起的 0.2% 结论'],
  ['three','七维的三个真零'],
  ['nonpositive','真零间非正相关'],
  ['weak-positive','允许少量正相关'],
  ['seven','两个重复对和单独项'],
  ['seven-tiny','七维小水平反例'],
  ['two-groups','两种真零值与任意备择'],
  ['clusters','一组或两组相近真零'],
  ['turns','两对和单项的方向偏转'],
  ['families','合并重复真零后的比较'],
  ['separated','必须出现的正相关区间'],
  ['compression','放宽组内相关与唯一例外'],
  ['hierarchy','树形分组与对数余项'],
  ['projection','多种投影的高维构造'],
  ['occupancy','竞争叶子与投影误差'],
  ['schedule','预设秩与三重对数下界'],
  ['sparse','任意增长路径的首项'],
  ['direct','首项的单尺度证明'],
  ['through70/incidence','部分分层与三角计数'],
  ['quartets/quadruples','四点比较与双组入选'],
  ['quartets/support','四点比较中的先前命中'],
  ['quartets/last-rank','四点比较中的末次命中'],
  ['sixtrue','七维的六个真零与一个备择'],
  ['sixlimit/endpoint','六维的显式小水平区间'],
  ['sixlimit/radial','极值簇的定量近似'],
  ['sixlimit/pairs','两对真零的稳定性'],
  ['sixlimit/local','近重复对的逐样本比较'],
  ['sixlimit/prices','六维的有限价格余量'],
  ['sixlimit/common','分量合并与严格余量'],
  ['moving','全零超额的联合渐近式'],
  ['scale','半正定约束的修正项'],
  ['adjacent','小参数与相邻块大小'],
  ['power','检验数按幂次增长'],
  ['weighted','非正相关的带权展开'],
  ['retained','保留双块增益的下界'],
  ['saturation','块数增加时的饱和区间'],
  ['positive-cost','组间非正的代价'],
  ['recovery','全零的秩恢复上界'],
  ['recovery-mixed','任意备择与调和数'],
  ['counting','从条件估计到整数秩'],
  ['labels','两种标签精度'],
  ['banks','高维构造的分组与编号'],
  ['coincidence','编号重合与竞争项'],
  ['barriers','分层门槛与额外限制'],
  ['dense','稠密段的混合下界'],
  ['audit','交叉核验与证明依赖']
];
const ids=chapters.map(c=>c[0]);
function style(){
  const licence=file('LICENSE',katexRoot);
  const source=file('dist/katex.min.css',katexRoot);
  let count=0;
  const result=source.replace(/src:url\(fonts\/([^()]+\.woff2)\)[^;}]*/g, (m,name)=>{
    const font=fs.readFileSync(path.join(katexRoot,'dist','fonts',name)).toString('base64');
    count++;
    return 'src:url(data:font/woff2;base64,'+font+') format("woff2")';
  });
  assert.equal(count,20);
  assert(!result.includes('url(fonts/'));
  return '/*\nKaTeX\n'+licence+'\n*/\n'+result+'\n'+local('reader.css');
}
function gather(){
  const sources={};
  let names=fs.readdirSync(root).filter(x=>x.endsWith('.py')||['aligned.json','near.json','compression.json','requirements.txt'].includes(x)).sort();
  names.push(...fs.readdirSync(path.join(root,'logs')).filter(x=>x.endsWith('.txt')).sort().map(x=>'logs/'+x));
  for(const name of names)sources[name]=file(name);
  assert.equal(names.filter(x=>x.startsWith('logs/')).length,47);
  for(const sub of ['through70','quartets','sixlimit','sixtrue']){
    for(const name of fs.readdirSync(path.join(root,sub)).sort()){
      if(/[.](txt|py|json|hpp|cpp)$/.test(name)) sources[sub+'/'+name]=file(sub+'/'+name);
    }
  }
  return sources;
}
function numbers(sources){
  const a=sources['logs/compare-fine.txt'].trim().split('\n');
  const b=sources['logs/crossings-fine.txt'].trim().split('\n');
  const rows=[];
  for(const line of [...a.slice(3,27),...b.slice(2,-1)]){
    const v=line.split(/\s+/).map(Number);
    assert(v.every(Number.isSafeInteger));
    let [k,r,n,d]=v;
    let [upper,lower]=v.length===7?[v[4],v[6]]:[v[8],v[9]];
    assert(k===8+rows.length && k===r*(n+1)+d);
    assert(lower-upper>(k>31?2000000:8000000));
    rows.push({k,r,n,d,upper,lower});
  }
  assert.equal(rows.length,43);
  const readRows=name=>sources[name].trim().split('\n').filter(s=>/^\d+ /.test(s)).map(s=>s.split(/\s+/).map(Number));
  const clipped=readRows('through70/clipped.txt');
  const triples=readRows('through70/fine.txt');
  const quads=readRows('quartets/fine.txt').filter(s=>s[0]>=61&&s[0]<=84&&s.length>=11);
  for(const a of triples.filter(a=>a[0]>=51 && a[0]<=60 && a.length===13)){
    const [k,r,n,m,u]=a,[kc,rc,nc,mc,uc,,low]=clipped[k-51];
    assert(kc===k && (nc+mc)*rc+uc===k);
    rows.push({k,r,n,m,u,upper:a[10],lower:a[11],clip:low,rc,nc});
  }
  for(const a of quads){
    const [k,r,n,,,upper,early,,,large,gap,rc,nc,clip]=a;
    const m=Math.floor((k-r*n-1)/r),u=k-r*(n+m);
    const lower=Math.min(early,large);
    assert.equal(lower-upper,gap);
    rows.push({k,r,n,m,u,upper,lower,clip,rc,nc});
  }
  assert.equal(rows.length,77);
  rows.slice(43).forEach(({k,r,n,m,u,upper,lower,clip},i)=>{
    assert(k===51+i && k===r*(n+m)+u && u>0 && u<=r && n>=m+1);
    assert(lower-upper>2000000);
    if(k<=73)assert(clip-upper>2000000);
  });
  return rows;
}
function digits(n){return String(n).padStart(2,'0')}
function percent(v,up){
  const x=(up?Math.ceil:Math.floor)(5*v/1000);
  return Math.floor(x/1e6)+'.'+String(x%1e6).padStart(6,'0');
}
function numTable(rows){
  return rows.map(({k,n,r,d,m,u,upper,lower})=>'<tr data-row="'+k+'"><td><button type="button" data-k="'+k+'">'+k+'</button></td><td>'+r+'</td><td>'+n+'</td><td>'+(k<=50?d:m+'/'+u)+'</td><td>'+percent(upper,true)+'%</td><td>'+percent(lower,false)+'%</td><td>'+percent(lower-upper,false)+'</td></tr>').join('');
}
let fcount=0;
function chapter(id,name,i,sources){
  let original=file(id+'.md');
  let parts=[];
  const placeholder=(tex,block)=>{
    let math;
    try{
      math=katex.renderToString(tex.trim(),{displayMode:block,strict:'ignore',throwOnError:true,trust:false,output:'htmlAndMathml'});
    }catch(e){console.error(id,tex);throw e}
    const key='XKATEX'+parts.length+'ENDX';
    parts.push(block?'<div class="eq">'+math+'</div>':math);
    fcount++;
    return block?'\n\n'+key+'\n\n':key;
  };
  original=original.replace(/\$\$([\s\S]*?)\$\$/g,(_,tex)=>placeholder(tex,true));
  original=original.replace(/\$([^$\n]+)\$/g,(_,tex)=>placeholder(tex,false));
  if(original.includes('$'))throw Error('Unpaired math delimiters in '+id);
  let out=md.render(original);
  out=out.replace(/<p>(XKATEX\d+ENDX)<\/p>/g,'$1')
    .replace(/XKATEX(\d+)ENDX/g,(_,n)=>parts[+n])
    .replace(/<table>/g,'<div class="table"><table>').replace(/<\/table>/g,'</table></div>')
    .replace(/<a href="([^"]+)">/g,(_,url)=>{
      if(url.startsWith('https://'))return '<a href="'+url+'">';
      url=path.posix.normalize(path.posix.join(path.posix.dirname(id),url));
      if(url.endsWith('.md')&&ids.includes(url.slice(0,-3)))return '<a href="#'+url.slice(0,-3)+'">';
      assert(Object.hasOwn(sources,url),id+' broken reference '+url);
      return '<a href="#files" data-file="'+url+'">';
    });
  assert(out.includes('<h1>')&&!out.includes('XKATEX'));
  return '<article id="'+id+'" data-short="'+name+'" data-num="'+digits(i+1)+'"><div class="kicker">证明 '+digits(i+1)+'　/　'+name+'</div>'+out+'</article>';
}
function build(){
  const sources=gather();
  const rows=numbers(sources);
  const bins=sources['logs/bridge.txt'].split('\n').filter(x=>x.includes('all-null ceiling')).map(x=>{
    let [mixed,upper]=x.split(' ').slice(-2).map(Number);
    assert([mixed,upper].every(Number.isSafeInteger)&&mixed-upper>2000000);
    return {mixed,upper};
  });
  const labels=['8 至 50','51 至 450','451 至 999','1,000 至 3,999','4,000 至 9,999','1 万至不足 10 万','10 万至不足 1 亿','1 亿至不足 10²⁰','10²⁰ 及以上'];
  assert.equal(bins.length,labels.length+1);
  const nav=chapters.map(([id,name],i)=>'<a href="#'+id+'"><span>'+digits(i+1)+'</span>'+name+'</a>').join('');
  const chaptersHtml=chapters.map(([id,name],i)=>chapter(id,name,i,sources)).join('\n');
  const button=name=>'<button type="button" data-file="'+name+'">'+name.replace('logs/','')+'</button>';
  const selectors=['U · 两项','V · 两项','W · 一项'].map((s,i)=>'<label>'+s+'<select id="pick'+s[0]+'">'+Array.from({length:8},(_,j)=>'<option value="'+(j+1)+'" '+(j===[2,7,7][i]?'selected':'')+'>'+(j===7?'大于 5%':'第 '+(j+1)+' 箱')+'</option>').join('')+'</select></label>');
  const dict={
    BRIDGE:safe(bins),BINS:labels.map((s,i)=>'<option value="'+i+'"'+(i===8?' selected':'')+'>'+s+'</option>').join(''),
    CSS:style(),JS:local('screen.js')+'\n'+local('app.js'),TOC:nav,ROWS:safe(rows),TABLE:numTable(rows),SELECTS:selectors.join(''),
    STAGES:Array.from({length:7},(_,i)=>'<div class="stage"><span>秩 '+(i+1)+'</span><strong></strong><small></small></div>').join(''),
    PICKS:[8,31,50,60,73,84].map(k=>'<button type="button" data-k="'+k+'">'+k+'</button>').join(''),
    CHAPTERS:chaptersHtml, SOURCES:safe(sources),
    CODE:Object.keys(sources).filter(k=>!k.endsWith('.txt')||k==='requirements.txt').map(button).join(''),
    LOGS:Object.keys(sources).filter(k=>k.endsWith('.txt')&&k!=='requirements.txt').map(button).join('')
  };
  const html=local('layout.html').replace(/@@([A-Z]+)@@/g,(_,k)=>{assert(Object.hasOwn(dict,k));return dict[k]});
  assert(!html.includes('@@CSS@@')&&!html.includes('katex-error'));
  fs.writeFileSync(path.join(root,'index.html'),html);
  console.log('Reader built',chapters.length,'chapters,',fcount,'formulas,',rows.length,'dimensions,',Object.keys(sources).length,'embedded sources');
}
if(require.main===module)build();
module.exports={chapters,numbers,percent,root,gather};
