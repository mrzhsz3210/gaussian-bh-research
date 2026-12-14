"""Generate suggested prices for two internal distances. The checker uses no optimizer."""
from twofit import optimize,fit_pair,np,Path,json
from pricing import price
from paired_check import cells
directions=[
 (4,0,3,0),(3,0,4,0),(3,0,3,0),(4,0,2,0),(2,0,4,0),
 (4,2,4,0),(4,0,4,2),(3,1,4,0),(4,0,3,1),
 (3,2,4,0),(4,0,3,2),(4,2,4,2),(3,2,3,2),(4,1,4,1),
 (2,2,4,0),(2,3,4,0),(2,4,4,0),(4,0,2,2),(4,0,2,3),
 (3,3,4,0),(4,0,3,3),(2,2,2,2),(3,2,3,0),(3,0,3,2),
 (0,4,4,0),(0,4,3,0),(0,4,2,0),(0,4,1,0),(0,4,0,0),(0,4,2,2),
 (0,4,3,2),(0,4,0,4),(0,4,4,2),(0,4,2,4),(2,4,3,0),(1,3,4,0)]
def fit_all(path):
    rows=[list(x)+[[]] for x in cells]
    for a,b,c,d in directions:
        prof=fit_pair((a,b,c,d))
        m=np.arange(0,len(prof),400)
        top=0
        for l,h,q,r,k,row in rows:
            _,x,m=optimize(m,prof,(l/20,h/20),(q/20,r/20),(k/20,30))
            coeff=[round(v*10**6) for v in x]
            adjusted=price(a,b,coeff,True,c,d)
            top=max(top,adjusted[0]-coeff[0])
            row.append(adjusted)
        print(a,b,c,d,'repair',top,flush=True)
    Path(path).write_text(json.dumps(dict(factors=directions,rows=rows),separators=(',',':')),encoding='ascii')
if __name__=='__main__':
    import sys
    fit_all(sys.argv[1])

