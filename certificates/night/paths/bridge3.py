from triprice import np,mult,g,Q,knots
from pathlib import Path
import json
classes=[(4,4,6,4,6,6),(4,4,6,5,5,5),(4,4,6,5,5,6)]
cuts=[0,6,12,20,30,44,55,70,90]
def scores(zset):
    vals=np.zeros((len(zset),2,3),np.int64)
    for k,z in enumerate(zset):
        for t,offset in enumerate((2,14)):
            c={u:Q(z[offset+i],mult)for i,u in enumerate(knots)}
            assert all(v<=0 or u==1 for u,v in c.items())
            prev=None
            for i,d in enumerate(cuts[4:8]):
                w=int((mult*g(c,Q(d,20))).upper().ceil().unique_fmpz())
                if i:vals[k,t,i-1]=max(prev,w)
                prev=w
    return vals
def build(rows,factors):
    mats=[]
    for p,zset in zip(factors,zip(*rows)):
        vals=scores(zset)
        weight=np.array([3*z[0]+z[1]for z in zset])
        chosen=[]
        for s in classes:
            x=weight+sum(vals[:,int(i in [2,4,5]),j-4] for i,j in enumerate(s))
            chosen.append((int(x.min()),zset[int(x.argmin())]))
        mats.append(chosen)
    return list(zip(*mats))
if __name__=='__main__':
    a=json.loads(Path('tri_try.json').read_text())
    mats=build([r[4]for r in a['rows']],a['plans'])
    with open('bridge3.txt','w')as f:
        print(len(a['plans']),file=f)
        for p in a['plans']:print(*p,file=f)
        for s,choices in zip(classes,mats):
            print(*[k for j in s for k in cuts[j:j+2]],*(u for u,v in choices),file=f)
    Path('bridge3.json').write_text(json.dumps(dict(plans=a['plans'],rows=[[*s,[v for u,v in c]]for s,c in zip(classes,mats)]),separators=(',',':')),encoding='ascii')

