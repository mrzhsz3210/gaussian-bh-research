"""Independent labelled BH replay and rederivation of all weights in run/rows.txt.

Use after prove.py or prove.py --summary. This file does not import the price
extractor, layout, bound or Gaussian kernel. No exchangeability assumption.
"""
from itertools import product
from pathlib import Path
from functools import lru_cache
import json
import numpy as np

layouts={
'T':('0001',2,[(0,50),(0,100)]),'F':('0000',2,[(60,100)]),
'A':('0011',3,[(0,15),(35,100),(0,60)]),
'B':('0011',2,[(0,15),(35,100),(60,100)]),
'C':('0011',2,[(15,25),(25,100),(15,100)]),
'D':('0011',2,[(25,35),(25,100),(25,100)]),
'E':('0011',2,[(35,47),(35,100),(35,100)]),
'G':('0011',2,[(47,60),(47,100),(47,100)])}
segments={'A':(0,20,27,40,70,500,1000000),'B':(0,20,32,40,50,65,90,150,500,1000000)}
data=np.array(list(product(range(6),repeat=5)),dtype=np.int64)
truth=data[:,:4]
ranks=np.arange(1,6)
R=np.max(np.where(np.sort(data,axis=1)<ranks,ranks,0),axis=1)
V=(truth<R[:,None]).sum(1)
target=V*(600000//np.maximum(R,1))
eye=np.eye(5,dtype=np.int64)
dz=eye-np.eye(5,k=-1,dtype=np.int64)
dl=dz[1:]
@lru_cache(None)
def arrangements(labels,gate):
    ids=np.array(list(map(int,labels)))
    other=data[:,4]>=gate
    result=[]
    for i in range(4):
        parts={int(j):np.flatnonzero((ids==j)&(np.arange(4)!=i)) for j in np.unique(ids)}
        # Positions in the context table are ranks of sorted tuples, not
        # positions of the actual labelled states in the data.
        k=np.column_stack([*(np.sort(truth[:,p],axis=1) for p in parts.values()),other])
        nodes,idx=np.unique(k,axis=0,return_inverse=True)
        idx=idx.ravel()
        columns=np.column_stack([np.ones(len(data),dtype=np.int64)]+
            [(truth[:,p]<=v).sum(1) for p in parts.values() if len(p) for v in range(5)]+[other])
        nodepos={t.tobytes():j for j,t in enumerate(nodes)}
        moves=[]
        for p in range(4):
            if p==i:continue
            j=int(ids[p])
            slc=slice(sum(len(z)for a,z in parts.items() if a<j),sum(len(z)for a,z in parts.items() if a<=j))
            var=next(a for a,t in enumerate(parts[j]) if p==t)+slc.start
            # Label p is allowed at every sorted position in its group.
            for v in range(5):
                sel=np.flatnonzero(nodes[:,var]==v)
                arr=nodes[sel].copy()
                arr[:,var]+=1
                arr[:,slc].sort(axis=1)
                col=1+5*sum(bool(len(t))for a,t in parts.items()if a<j)+v
                moves.append((col,sel,np.array([nodepos[t.tobytes()]for t in arr])))
        sel=np.flatnonzero(nodes[:,-1]==1)
        z=nodes[sel].copy()
        z[:,-1]=0
        moves.append((columns.shape[1]-1,sel,np.array([nodepos[t.tobytes()]for t in z])))
        dest=[(int(j),5)for j,p in parts.items()if len(p)]+[(len(parts),1)]
        result.append((idx,columns,moves,dest))
    return ids,other,result
def check(name,certificate):
    labels,gate,intervals=layouts[name]
    ids,other,info=arrangements(labels,gate)
    W,U,F=certificate
    assert min(F)>=0
    assert all(abs(v)<10**9 for t in (W,U) for part in t for row in part for v in row)
    score=sum(F)*(other & (np.min(truth,axis=1)<5)).astype(np.int64)
    base=0
    pairs={}
    for i,(idx,columns,moves,dest) in enumerate(info):
        s=int(ids[i])
        w=np.array(W[s],dtype=np.int64)
        base+=int(w[:,0].sum())
        u=np.array(U[s],dtype=np.int64)
        assert u.shape==(4,idx.max()+1)
        transitions=np.zeros((6,len(idx)),np.int64)
        transitions[:5]=(columns@w.T).T
        transitions[1:5]+=u[:,idx]
        transitions[:4]-=u[:,idx]
        score+=transitions[truth[:,i],np.arange(len(idx))]
        costs=np.zeros((4,w.shape[1]),np.int64)
        for col,a,b in moves:
            diff=u[:,a]-u[:,b]
            assert diff.min()>=0
            costs[:,col]=np.maximum(costs[:,col],diff.max(1))
        start=1
        for j,length in dest:
            cols=slice(start,start+length)
            A=dz.T@w[:,cols]
            B=A+dz.T@dl.T@costs[:,cols]
            edges=np.stack([A,B])
            times=1 if length==1 else len([t for t in range(4) if t!=i and ids[t]==j])
            key=tuple(sorted((s,j)))
            pairs[key]=pairs.get(key,0)+times*edges
            start+=length
        assert start==w.shape[1]
    assert (score>=target).all()
    lines=[]
    for interval,(a,b) in zip(intervals,[pairs[e] for e in sorted(pairs)if e[-1]<len(F)],strict=True):
        def add(M):
            return (M+np.tril(M,-1).T)[np.triu_indices(5)].tolist()
        lines.append([*interval,*add(a),*add(b)])
    for i,t in enumerate(F):lines.append([t,*pairs[i,len(F)].ravel().tolist()])
    return base,lines
def main():
    assert __debug__
    weights=json.loads(Path('weights.json').read_text(encoding='ascii'))
    caps=Path('caps.txt').read_text(encoding='ascii').splitlines()
    table=iter(Path('run/rows.txt').read_text(encoding='ascii').splitlines())
    total=n=0
    top=(-1,'')
    for level in range(5):
        for name in layouts:
            cut=segments.get(name,(0,20,32,40,50,65,90,150,1000000))
            for index,(lo,hi) in enumerate(zip(cut,cut[1:])):
                tag=f'{level}{name}{index}'
                c=weights.pop(tag)
                base,lines=check(name,c)
                total+=len(data)
                for t in range(4):
                    key=tag+str(t)
                    a=(4*level+t)*2500
                    row=next(table).split()
                    assert row[0]==key and list(map(int,row[1:]))==[a,a+2500,lo,hi,base,len(lines)-len(c[2]),len(c[2])]
                    for part in lines:assert list(map(int,next(table).split()))==part
                    label,*parts,amount,_=caps[n].split()
                    n+=1
                    assert label==key and len(parts)==len(lines)
                    value=base*10**7+sum(int(p.split('@')[0])for p in parts)
                    assert value==int(amount)
                    top=max(top,(value,key))
    assert not weights and next(table,None) is None and len(caps)==n==1260
    assert top==(29990667044214,'4B83')
    print('PASS labelled states',total,'including ties and no true rejection')
    print('PASS all directional costs and all',n,'row totals. Maximum',*top)
if __name__=='__main__':main()
