"""Candidate search for the additional third-rank charge."""
from charge import shared,optimize,np,json,Path
from xprice import check
from xcheck import cells
plans=[(a,0,c,0,u)for u in [8,4,0]for a,c in [(2,4),(3,3),(3,4),(4,4),(0,4),(2,2),(4,2),(4,3)]]
def fit(cells,plans,path):
    rows=[list(x)+[[]]for x in cells]
    for p in plans:
        v=shared(p)
        m=np.arange(0,len(v),400)
        top=0
        for l,h,q,r,k,row in rows:
            _,x,m=optimize(m,v,(l/20,h/20),(q/20,r/20),(k/20,30))
            raw=[round(a*10**6)for a in x]
            z=check(p,raw,True)
            top=max(top,z[0]-raw[0])
            row.append(z)
        print(p,'repair',top,flush=True)
    Path(path).write_text(json.dumps(dict(factors=plans,rows=rows),separators=(',',':')),encoding='ascii')
if __name__=='__main__':
    import sys
    fit(cells,plans,sys.argv[1])

