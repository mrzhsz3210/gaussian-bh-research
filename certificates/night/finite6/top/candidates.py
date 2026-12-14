"""Optional floating search. The rigorous replay uses only the frozen prices."""
from sparse import search,grid,write,F,Path
from multi import read
import sys

def params(K,group,l):
    if K==5 and int(l*10000) in (6145,6157):return group,.00015,32
    if K==5:return group,.0002,24
    key=int(10000*l)
    if K==7:
        return group,{6800:.00005,6820:.00007,6850:.00009,6880:.00012,6920:.00015}[key],20
    if group==(3,4):return group,.00025,20
    if key==6300:return (5,),.00007,32
    eps,size={6310:(.00007,24),6320:(.000075,24),6340:(.0001,24),
              6360:(.00012,24),6400:(.00015,20),6460:(.00022,20),6550:(.00035,16)}[key]
    return (3,4,5),eps,size

if __name__=='__main__':
    K=int(sys.argv[1])
    for file in sorted((Path('prices')/str(K)).glob('*/*.txt')):
        l,r,p=read(K,file)
        group,eps,size=params(K,tuple(map(int,file.parent.name)),l)
        out=search(K,grid(K,r,size),r,eps,group)
        dest=Path('candidates')/file.relative_to('prices')
        dest.parent.mkdir(parents=True,exist_ok=True)
        write(dest,l,r,out)
        print(dest,'same integer prices',bool((p==out).all()),flush=True)

