from envelopes import *
from pricing import price,export
factors=[(0,0),(1,0),(2,0),(3,0),(4,0),(0,4),(2,2),(3,2),(3,3),(4,1),(4,2),(4,4)]
ranges=[(12,16),(16,20),(20,25),(25,30),(30,32),(32,35),(35,37),(37,40),(40,44)]
def publish(D,out):
    data=dict(factors=factors,rows=[[D,l,h,[]] for l,h in ranges])
    for a,b in factors:
        t=time.time()
        p=fit((a/4,b/4,1))
        m=np.r_[np.arange(0,len(p),400),np.arange(len(p)-20,len(p))]
        top=0
        for _,l,h,row in data['rows']:
            y,x,m=secondary(m,p,(l/20,h/20),D/20)
            co=[round(float(v)*10**6) for v in x]
            adjusted=price(a,b,co,True)
            top=max(top,adjusted[0]-co[0])
            row.append(adjusted)
        print(a,b,'repair',top,'sec',round(time.time()-t,2),flush=True)
    Path(out+'.json').write_text(json.dumps(data,separators=(',',':')))
    export(out+'.json',out+'.txt')
if __name__=='__main__':publish(int(sys.argv[1]),sys.argv[2])

