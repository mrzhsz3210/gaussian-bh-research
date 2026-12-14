from design import *
import design as raw
import sys
def generate(cut,eps=.0001):
    raw.SCALE=24000
    data=data_cached('candidate.npz',32,4,levels)
    tri=[];gate=[]
    for low,high in regions:
        vals,P,K,knots,U,V=solve(data,cut,low,high,eps)
        p=np.rint(index(np.arange(33),knots)@P).astype(int)
        p[:cut]=0
        gap=6*raw.SCALE-U.max()-V.max()
        a=round(U.max()+.36*gap)
        b=round(V.max()+.63*gap)
        tri.append([*vals[:84],*p,a])
        gate.append([round(low*120000),round(high*120000),*vals[84:],*p,K,b])
    for name,rows in [('triple.txt',tri),('gate.txt',gate)]:
        Path(name).write_text(str(len(rows))+' '+str(cut)+'\n'+''.join(' '.join(map(str,row))+'\n' for row in rows))
if __name__=='__main__':generate(int(sys.argv[1]))
