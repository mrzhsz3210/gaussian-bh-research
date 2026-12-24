'use strict';
const assert=require('node:assert/strict');
const {psd,check}=require('./screen.js');

// Compare the exact Schur test to all principal minors by Laplace expansion.
// These independent reference calculations only use integers of absolute
// value <= 6!*4^6, hence are exact in binary64.
function det(A){
  if(!A.length)return 1;
  const rest=A.slice(1);
  let value=0;
  for(const [i,v] of A[0].entries())if(v)
    value+=(i%2?-1:1)*v*det(rest.map(row=>row.filter((_,j)=>j!==i)));
  return value;
}
function minors(A) {
  for(let b=1;b<2**A.length;b++){
    const sub=(_,j)=>b&(1<<j);
    if(det(A.filter(sub).map(row=>row.filter(sub)))<0)return false;
  }
  return true;
}
const make=(n,at)=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>at(i,j)));
function equal(n,r){
  return make(n,(i,j)=>i===j?'1':String(r)).map(a=>a.join(' ')).join('\n');
}
function compare(A){
  assert.equal(psd(A.map(row=>row.map(BigInt))),minors(A),JSON.stringify(A));
}
for(let i=0;i<5**6;i++){
  let x=i;
  const A=make(4,(a,b)=>a===b?2:0);
  for(let j=0;j<4;j++)for(let k=0;k<j;k++){
    A[j][k]=A[k][j]=x%5-2;x=Math.floor(x/5);
  }
  compare(A);
}
let seed=7;
function bit(){
  seed=(Math.imul(seed,1664525)+1013904223)>>>0;
  return seed>>>31?-1:1;
}
for(let i=0;i<256;i++){
  const n=5+(i%2),rows=make(n,()=>bit()).map(row=>row.slice(0,4));
  const A=make(n,(x,y)=>rows[x].reduce((s,a,j)=>s+a*rows[y][j],0));
  compare(A);
  A[0][1]+=A[0][1]>=0?-1:1;A[1][0]=A[0][1];
  compare(A);
}
for(const [n,t,link,expected] of [
  [4,'.01','compression','nominal'],[4,'.010000001','compression','open'],
  [4,'.759999999','compression','open'],[4,'.76','clusters','nominal'],
  [5,'.0175','weak-positive','nominal'],[5,'.020','weak-positive','separated'],
  [5,'.020000001','compression','open'],[6,'.016','weak-positive','nominal'],
  [6,'.016000001','sixtrue','separated'],[6,'.831469612','sixtrue','separated'],
  [6,'.831469613','compression','open'],[6,'−.20','compression','nominal'],
  [6,'1','clusters','nominal']]){
  const v=check(equal(n,t));assert.equal(v.status,expected,n+' '+t);assert.equal(v.link,link);
}
assert.throws(()=>check(equal(6,'-.200000001')),/半正定/);
for(const text of ['',equal(7,.2),equal(5,1.01),equal(4,'NaN'),equal(4,'.1234567891'),
                    equal(4,'.5').replace('.5','.6'),equal(5,.1).replace('1','0')])
  assert.throws(()=>check(text));
const blocks=(r,c)=>make(5,(i,j)=>i===j?1:(i<2)===(j<2)?r:c).map(a=>a.join('，')).join('\n');
assert.equal(check(blocks(.9985,.4)).status,'separated');
assert.equal(check(blocks(.999,.4)).status,'nominal');
assert.equal(check(blocks(.998499999,.4)).status,'open');
assert.equal(check(blocks(.9985,.01)).status,'nominal');
console.log('PASS 16,137 exact PSD comparisons, boundary cases and invalid matrices');
