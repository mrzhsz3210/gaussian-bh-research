(() => {
  'use strict';
  const rows = JSON.parse(document.getElementById('results').textContent);
  const sources = JSON.parse(document.getElementById('sources').textContent);
  const get = id => document.getElementById(id);
  const replace = (id, text) => {get(id).textContent = text};
  const percent = (score, up) => {
    let v = (up ? Math.ceil : Math.floor)(5 * score / 1000);
    return Math.floor(v/1e6) + '.' + String(v%1e6).padStart(6,'0') + '%';
  };
  function select(n){
    n = Math.min(84, Math.max(8, +n));
    const a=rows[n-8];
    get('dim').value=n;
    get('dim').setAttribute('aria-valuetext',n+' 项检验');
    get('dim').style.setProperty('--progress',((n-8)/76*100)+'%');
    get('prev').disabled=n===8;
    get('next').disabled=n===84;
    for (const b of document.querySelectorAll('button[data-k]')){
      b.setAttribute('aria-pressed',+b.dataset.k===n?'true':'false');
    }
    replace('current', n);
    replace('up',percent(a.upper,true));
    replace('lo',percent(a.lower,false));
    replace('gap',percent(a.lower-a.upper,false).replace('%','')+' 个百分点');
    const large=n>=51, quad=n>=61;
    const layers=(r,b)=>{const m=Math.floor((n-r*b-1)/r);return r+' 组，每组 '+b+' 个相同的真零值，另有 '+m+' 层完整备择和末层 '+(n-r*(b+m))+' 个备择。'};
    replace('group',large?'组间负相关。'+layers(a.r,a.n):a.r+' 组，每组 '+a.n+' 个相同的真零值和 1 个备择'+(a.d?'，再补 '+a.d+' 个同值真零，填充值独立于各主组':'')+'。');
    get('method').setAttribute('href',quad?'#quartets/support':large?'#through70/incidence':n<32?'#global':'#crossings');
    replace('method',quad?'四点计数与末次命中费用':large?'部分分层和三角形计数':n<32?'按负相关坐标对合并各秩贡献':'按相邻命中秩限制每次新增的坐标');
    get('witness').href=quad?'#quartets/quadruples':large?'#through70/incidence':'#blocks';
    replace('witness',quad?'双组入选构造':large?'分层构造':'分组公式');
    replace('rankword',a.clip?'截短备择另有独立分组例子，下界为 '+percent(a.clip,false)+'。'+layers(a.rc,a.nc):large?'这里给出一般模型的比较。附加严格正相关等限制的 5% 结论目前覆盖至 73 维。':n===8?'此处用独立分组的截短例子。允许两组反向时，已有例子可达到 5.25%。':'分组和上界随维数改变，表中数值不表示精确最坏值。');
    const span = Math.ceil((a.lower*5/1e9-5)*10+.25)/10;
    get('rail').style.setProperty('--hi',(100*(a.upper/1e9-1)*5/span)+'%');
    get('rail').style.setProperty('--lo',(100*(a.lower/1e9-1)*5/span)+'%');
    replace('midTick',(5+span/2).toFixed(2)+'%');
    replace('maxTick',(5+span).toFixed(2)+'%');
    document.querySelectorAll('#numbers tr[data-row]').forEach(r=>{
      r.classList.toggle('selected',Number(r.dataset.row)===n);
    });
    get('rail').setAttribute('aria-label','横轴从 5% 到 '+(5+span).toFixed(2)+'%。全零上界 '+percent(a.upper,true)+'，混合下界 '+percent(a.lower,false));
  }
  get('dim').addEventListener('input',e=>select(e.target.value));
  get('prev').onclick=()=>select(+get('dim').value-1);
  get('next').onclick=()=>select(+get('dim').value+1);
  document.querySelectorAll('[data-k]').forEach(b=>b.onclick=()=>select(b.dataset.k));
  select(8);
  const bins=JSON.parse(get('bridgeRows').textContent);
  function grouping(){
    const clipped=+get('clip').value, group=+get('largeDim').value;
    const {mixed,upper}=bins[group===8?8+clipped:group];
    const p=clipped?18:20;
    const display=(value,up=false)=>((up?Math.ceil:Math.floor)(p*value/10000)/1e6).toFixed(6);
    replace('allCaption','取名义水平 '+(p/100)+'%');
    replace('allUpper',display(upper,true)+'%');
    replace('allLower',display(mixed)+'%');
    replace('allGap',display(mixed-upper)+' 个百分点');
  }
  get('largeDim').addEventListener('change',grouping);
  get('clip').addEventListener('change',grouping);
  grouping();
  const picks=['pickU','pickV','pickW'].map(get);
  function demo(){
    let [i,j,k]=picks.map(s=>+s.value);
    const A=i<=2?8:4, B=j<=2?8:4;
    const sorted = [i,i,j,j,k,A,B].sort((a,b)=>a-b);
    const R = sorted.reduce((r,b,l)=> b<=l+1 ? l+1:r,0);
    const V = [i,i,j,j,k].filter(x=>x<=R).length;
    const pct=R?100*V/R:0;
    const show=x=> x===8?'大于 5%':x+'h';
    replace('gateState','A 为 '+show(A)+'，B 为 '+show(B)+'。');
    replace('exR',R);
    replace('exV',V);
    replace('exD',Number(pct.toFixed(2))+'%');
    const cols=[...document.querySelectorAll('#stages .stage')];
    for(let x=1;x<=7;x++){
      const el=cols[x-1],count=sorted.filter(v=>v<=x).length;
      el.className='stage'+(x<=count?' ok':'')+(x===R?' last':'');
      el.querySelector('strong').textContent=count;
      el.querySelector('small').textContent=x===R?'末秩':x<=count?'可行':'未过';
    }
    replace('demoText',R?'最大可行秩为 '+R+'。入选 '+R+' 项，其中 '+V+' 项是真零。':'没有可行秩，本轮不选中任何项目。');
  }
  picks.forEach(x=>x.addEventListener('change',demo));
  document.querySelectorAll('[data-test]').forEach(b=>b.onclick=()=>{
    b.dataset.test.split(',').forEach((x,i)=>picks[i].value=x);
    demo();
  });
  demo();
  function parts(n,top=n){
    if(n===0)return [[]];
    const output=[];
    for(let k=Math.min(n,top);k>=1;k--){
      for(const rest of parts(n-k,k))output.push([k,...rest]);
    }
    return output;
  }
  const partitions=get('repParts'),condition=get('repMode');
  for(const n of [4,5,6]){
    const group=document.createElement('optgroup');
    group.label=n+' 个真零';
    for(const p of parts(n))group.append(new Option(p.join(' + '),p.join('')));
    partitions.append(group);
  }
  partitions.value='221';
  function validateGroup(){
    const weights=[...partitions.value].map(Number);
    const n=weights.reduce((a,b)=>a+b,0), mode=condition.value, near=mode==='near';
    const tiles=get('repTiles');
    tiles.replaceChildren();
    function tile(txt,cls){
      const el=document.createElement('span');
      el.className=cls;el.textContent=txt;tiles.append(el);
    }
    weights.forEach((s,i)=>{for(let j=1;j<=s;j++)tile('组 '+(i+1),'null-'+i%2);});
    for(let j=n;j<7;j++)tile('备择','other');
    replace('repLabel',n+' 个真零，'+(7-n)+' 个备择　 /　名义水平 5%');
    let id='separated',out='FDR < 5%',txt='所有满足这些条件的配置都低于名义水平。';
    if(near){
      id='compression';
      if(partitions.value==='221'){
        out='FDR < 5.01277%';
        txt='这是该相关条件下唯一可能超过 5% 的分组，仍低于已知全零例子的 5.01439490%。';
      }else{
        txt='在给定相关范围内，即使同组真零并不完全相同，仍低于名义水平。';
      }
    }else if(weights.length<=2){
      id='two-groups';out='FDR < 4.989%';txt='至多两种真零代表值即可得到这个统一上界，代表之间相关不限。';
    }else if(mode==='any'){
      id='compression';out='一般情况尚未排除';txt='仅凭这个分组，仍缺少对相关系数的控制。可以继续检查必要的正相关条件。';
    }else if(weights.length===n){
      id=mode==='nonpos'?'nonpositive':n===4?'separated':'weak-positive';txt='每组只有一项。所有真零之间的正相关都在已覆盖的范围内。';
    }else if(partitions.value==='221'){
      out='FDR < 5.004715%';txt='这类例子可以超过 5%，仍严格低于已知全零例子的 5.01439490%。';
    }else if(mode==='nonpos'){
      id='families';txt='对每一种重复次数分别核算，控制各项备择对整组真零的影响。';
    }
    replace('repAnswer',out);replace('repReason',txt);get('repProof').href='#'+id;
    get('repCard').dataset.open=mode==='any'&&weights.length>2?'yes':'no';
  }
  [partitions,condition].forEach(el=>el.addEventListener('change',validateGroup));
  validateGroup();
  const matrixInput=get('rhoInput');
  const fillSquare=(n,off)=>Array.from({length:n},(_,i)=>
    Array.from({length:n},(_,j)=>i===j?1:off(i,j)).join('  ')).join('\n');
  function paired(v){
    return fillSquare(5,(i,j)=>Math.max(i,j)===4?-.347:((i>>1)===(j>>1)?v:-.459));
  }
  const examples={example:paired(1),near:paired(.9985),
    nominal:fillSquare(4,(i,j)=>i+j===1?.9985:.01),open:fillSquare(5,()=>.25)};
  const buttons=[...document.querySelectorAll('[data-matrix]')];
  let draft=null;
  function displayMatrix(active){
    for(const b of buttons)b.setAttribute('aria-pressed',String(b.dataset.matrix===active));
    const proof=get('rhoProof');
    const frame=get('matrixScreen');
    matrixInput.rows=Math.max(4,Math.min(6,matrixInput.value.trim().split('\n').length));
    try{
      const result=BHScreen.check(matrixInput.value);
      frame.dataset.result=result.status;
      matrixInput.setAttribute('aria-invalid','false');
      replace('rhoOutcome',result.status==='open'?'现有判据未排除':'FDR < '+result.upper);
      replace('rhoInfo',result.info); replace('rhoWhy',result.reason);
      proof.hidden=false;proof.href='#'+result.link;
    }catch(err){
      frame.dataset.result='invalid';matrixInput.setAttribute('aria-invalid','true');
      replace('rhoOutcome','请检查矩阵');replace('rhoInfo','');replace('rhoWhy',err.message);proof.hidden=true;
    }
  }
  function preset(name){
    matrixInput.value=examples[name];displayMatrix(name);
    get('restoreMatrix').hidden=draft===null;
  }
  matrixInput.addEventListener('input',()=>{
    draft=matrixInput.value;get('restoreMatrix').hidden=true;displayMatrix('');
  });
  get('restoreMatrix').onclick=()=>{
    if(draft!==null){matrixInput.value=draft;displayMatrix('');get('restoreMatrix').hidden=true}
  };
  buttons.forEach(b=>b.onclick=()=>preset(b.dataset.matrix));
  preset('example');
  function growth(){
    const step=+get('lawRange').value;
    const a=step/20, ratio=Math.min(1,a), x=34+a*150, y=160-137*ratio;
    replace('lawA',a);replace('lawRatio',ratio);
    replace('lawReason',step<20?'维数增长较慢，log K 决定首项。':step===20?'两个对数的比值趋于 1。':'维数增长更快，log(1/q) 决定首项。');
    get('lawPoint').setAttribute('cx',x);get('lawPoint').setAttribute('cy',y);
    get('lawPointer').setAttribute('d','M'+x+',160V'+y+'H34');
    get('lawRange').style.setProperty('--progress',((step-1)/39*100)+'%');
    get('lawRange').setAttribute('aria-valuetext','指数 '+a+'，极限 '+ratio);
  }
  get('lawRange').addEventListener('input',growth);growth();
  const sheet=get('sheet');
  let now='';
  function openSource(id){
    if (!Object.hasOwn(sources,id)) return;
    now=id;
    replace('sourceTitle',id);
    replace('sourceText',sources[id]);
    get('saveSource').download=id.split('/').pop();
    const blob = new Blob([sources[id]],{type:'text/plain;charset=utf-8'});
    get('saveSource').href=URL.createObjectURL(blob);
    sheet.showModal();
    get('sourceText').scrollTop=0;
  }
  sheet.addEventListener('close',()=>{
    if(now){URL.revokeObjectURL(get('saveSource').href);now='';}
  });
  get('closeSheet').onclick=()=>sheet.close();
  document.addEventListener('click',e=>{
    const a=e.target.closest('[data-file]');
    if(a){e.preventDefault();openSource(a.dataset.file);}
    const link=e.target.closest('.side a, a.jump');
    if(link){get('side').classList.remove('visible');get('menu').setAttribute('aria-expanded','false')}
  });
  get('menu').onclick=()=>{
    let v=get('side').classList.toggle('visible');
    get('menu').setAttribute('aria-expanded',v?'true':'false');
  };
  document.addEventListener('keydown',e=>{
    if(e.key==='Escape'){get('side').classList.remove('visible');get('menu').setAttribute('aria-expanded','false');}
  });
  const list = Array.from(document.querySelectorAll('.side nav a'));
  const sec=list.map(a=>get(a.hash.substring(1)));
  let pending=false;
  function track(){
    pending=false;
    let active=0;
    sec.forEach((el,i)=>{if(el && el.getBoundingClientRect().top<165)active=i;});
    list.forEach((a,i)=>{if(i===active)a.setAttribute('aria-current','location');else a.removeAttribute('aria-current')});
  }
  window.addEventListener('scroll',()=>{if(!pending){requestAnimationFrame(track);pending=true}},{passive:true});
  track();
})();
function markWideElements(){
  document.querySelectorAll("article .eq, article .table, section .table").forEach(el=>{
    el.classList.toggle("wide-math",el.scrollWidth>el.clientWidth+4);
  });
}
document.fonts.ready.then(markWideElements);
window.addEventListener("resize",markWideElements);
document.getElementById("list").addEventListener("toggle",markWideElements);
