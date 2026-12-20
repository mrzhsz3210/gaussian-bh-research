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
    n = Math.min(50, Math.max(8, +n));
    const a=rows[n-8];
    get('dim').value=n;
    get('dim').setAttribute('aria-valuetext',n+' 项检验');
    get('dim').style.setProperty('--progress',((n-8)/42*100)+'%');
    get('prev').disabled=n===8;
    get('next').disabled=n===50;
    for (const b of document.querySelectorAll('button[data-k]')){
      b.setAttribute('aria-pressed',+b.dataset.k===n?'true':'false');
    }
    replace('current', n);
    replace('up',percent(a.upper,true));
    replace('lo',percent(a.lower,false));
    replace('gap',percent(a.lower-a.upper,false).replace('%','')+' 个百分点');
    replace('group',a.r+' 组，每组 '+a.n+' 个相同的真零值和 1 个备择'+(a.d?'，再补 '+a.d+' 个同值真零，填充值独立于各主组':'')+'。');
    get('method').setAttribute('href',n<32?'#global':'#crossings');
    replace('method',n<32?'按负相关坐标对合并各秩贡献':'按相邻命中秩限制每次新增的坐标');
    replace('rankword',n===8?'此处用独立分组的截短例子。允许两组反向时，已有例子可达到 5.25%。':n===49?'这里是这 43 个维数中，证书给出的差距最小的一行。':'数字由分组公式和全零上界计算。维数改变时，用到的分组和上界也会改变。');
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
