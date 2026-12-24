// Exact tests for decimal correlation matrices in the seven-test note.
// Arithmetic uses integers scaled by 10^9.  No tolerance or eigenvalue clipping.
'use strict';
const BHScreen = (() => {
  const unit = 1000000000n;
  const milli = k => BigInt(k) * 1000000n;
  const bp = k => BigInt(k) * 100000n;
  const weak = milli(10), near = bp(9985);
  const pairs = {13:[9950,9930],22:[9981,9976],14:[9986,9981],23:[9990,9985],
                 15:[9983,9979],24:[9984,9981],33:[9978,9975]};
  function decimal(t) {
    const m=t.replace('−','-').match(/^([+-]?)(\d{1,9}(?:\.\d{0,9})?|\.\d{1,9})$/);
    if(!m) throw Error('请使用普通十进制数，小数点后最多 9 位。');
    const [a,b='']=m[2].split('.');
    const v=BigInt(a||'0')*unit+BigInt(b.padEnd(9,'0'));
    if(v>unit)throw Error('每个相关系数都应在 −1 和 1 之间。');
    return m[1]==='-'?-v:v;
  }
  function format(v) {
    if(v<0n) return '−'+format(-v);
    return String(v/unit)+((v%unit)?'.'+String(v%unit).padStart(9,'0').replace(/0+$/,''):'');
  }
  function parse(text) {
    if(!text.trim()) throw Error('先填入 4、5 或 6 个真零的相关矩阵。');
    if(text.length>1600) throw Error('只需要真零子矩阵，每行最多 6 个系数。');
    const rows=text.trim().split(/\r?\n/).map(s=>s.trim().split(/\s*[,，]\s*|\s+/));
    const n=rows.length;
    if(n<4||n>6||rows.some(a=>a.length!==n))
      throw Error('请粘贴 4×4、5×5 或 6×6 的方阵，每一行的数字数目应与行数相同。');
    const A=rows.map(row=>row.map(decimal));
    for(let i=0;i<n;i++){
      if(A[i][i]!==unit)throw Error('第 '+(i+1)+' 行的对角元必须为 1。');
      for(let j=0;j<i;j++) if(A[i][j]!==A[j][i])
        throw Error('第 '+(i+1)+' 行、第 '+(j+1)+' 列与它的对称位置不相等。');
    }
    if(!psd(A))throw Error('矩阵不是半正定的，无法作为联合高斯相关矩阵。请核对输入及舍入。');
    return A;
  }
  function psd(A) {
    // A zero diagonal of a PSD matrix forces the entire row to be zero.
    // For a positive pivot, recurse on the pivot times the Schur complement.
    while(A.length) {
      const p=A[0][0],u=A[0].slice(1);
      if(p<0n||(p===0n&&u.some(x=>x!==0n)))return false;
      A=A.slice(1).map((row,i)=>row.slice(1).map((x,j)=>p===0n?x:p*x-u[i]*u[j]));
    }
    return true;
  }
  function check(text) {
    const A=parse(text), n=A.length, ids=A.map((_,i)=>i);
    const edges=ids.flatMap(i=>ids.slice(i+1).map(j=>[i,j,A[i][j]]));
    const mid=edges.filter(e=>weak<e[2]&&e[2]<near);
    const max=edges.reduce((a,e)=>a>e[2]?a:e[2],-unit);
    const info=n+' 个真零，'+(7-n)+' 个备择。'+edges.length+' 对中有 '+mid.length+
      ' 对落在 (0.01, 0.9985)，最大相关为 '+format(max)+'。';
    function answer(status,reason,link,upper=''){
      return {status,reason,link,upper,info,mid:mid.length,n};
    }
    const low=(reason,link)=>answer('nominal',reason,link,'5%');
    const spectral=k=>psd(A.map((a,i)=>a.map((v,j)=>i===j?milli(k):(v>0n?-v:0n))));
    const parts=sets=>sets.map(g=>'第 '+g.map(i=>i+1).join('、')+' 项').join(' / ');
    if(edges.every(e=>e[2]>=milli([760,900,965][n-4])) ||
       edges.reduce((s,e)=>s+e[2],0n)>=BigInt(edges.length)*milli([875,965,993][n-4]))
      return low('组内最小相关或平均相关达到整组判据，允许备择读取所有真零。','clusters');
    if(mid.length===0) {
      const groups=[];
      for(const i of ids) {
        const g=groups.find(a=>A[a[0]][i]>=near);
        if(g)g.push(i);else groups.push([i]);
      }
      const shape=groups.map(g=>g.length).sort((a,b)=>b-a).join(' + ');
      const msg='按相关至少 0.9985 分成 '+shape+'。组内下标为 '+parts(groups)+'。';
      if(shape==='2 + 2 + 1'){
        const exact=edges.every(e=>e[2]<=weak||e[2]===unit);
        return answer('separated',msg+'这类分组可以超过 5%，但上界低于全零例子的 5.01439490%。',
                      exact?'separated':'compression',exact?'5.004715%':'5.01277%');
      }
      return low(msg+'该分组在已排除的范围内。','compression');
    }
    if(spectral([3,70,80][n-4]))
      return low('正相关部分的谱范数在名义水平判据以内。','weak-positive');
    let possible;
    // Exactly one group contains index 0. All nontrivial bipartitions occur once.
    for(let bits=1;bits<2**n-1;bits+=2) {
      const a=ids.filter(i=>bits&(1<<i)),b=ids.filter(i=>!(bits&(1<<i)));
      const shape=[a.length,b.length].sort((u,v)=>u-v).join('');
      const [c,d]=pairs[shape];
      const inside=edges.filter(([i,j])=>!!(bits&(1<<i))===!!(bits&(1<<j)));
      if(inside.every(e=>e[2]>=bp(c)))
        return low(parts([a,b])+'。两组各自的相关都达到 '+format(bp(c))+'，组间不限。','clusters');
      if(inside.every(e=>e[2]>=bp(d)))
        possible=answer('separated',parts([a,b])+'。两组各自的相关都达到 '+format(bp(d))+
          '，可排除严格反例。这个界没有排除超过名义水平。','clusters','5.014393%');
    }
    if(possible)return possible;
    if(spectral([10,80,80][n-4]))
      return answer('separated','正相关部分的谱范数满足全零比较判据。这个界没有排除超过名义水平。','weak-positive','5.0120%');
    // Use cos(3 pi / 8)^2 = (1 - sqrt(1/2))/2 after one doubling.
    const a=2n*max*max-unit*unit;
    const h=unit**4n-2n*a*a;
    if(n===6 && (max<=0n || a<=0n || (h>=0n && 2n*h*h>=unit**8n)))
      return answer('separated','六个真零的最大相关不超过 cos(3π/16)。单个备择取任意方向和非降函数时，上界仍低于全零例子。','sixtrue','5.0139264%');
    const [i,j,v]=mid[0];
    return answer('open','第 '+(i+1)+'、'+(j+1)+' 项的相关为 '+format(v)+
      '。目前的筛查条件不足以判定，仍需指定备择、计算 FDR，再与全零上确界比较。','compression');
  }
  return {check,psd};
})();
if (typeof module!=='undefined' && module.exports) module.exports=BHScreen;
