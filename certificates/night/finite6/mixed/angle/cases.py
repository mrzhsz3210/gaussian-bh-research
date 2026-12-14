"""Five truth coordinates, sorted angular bounds in units of pi/32."""
from itertools import combinations

edges=list(combinations(range(5),2))
triangles=list(combinations(range(5),3))
def model(case):
    high=10 if case==4 else 8
    limits={e:(0,high) for e in edges}
    if case in (0,1,2):
        short=[(0,1),(2,3)][:case]
        limits={e:(0,2) if e in short else (2,8) for e in edges}
    elif case==3:
        limits[2,3]=limits[3,4]=(0,2)
        limits[2,4]=(0,4)
    elif case==4:
        for e in combinations(range(1,5),2):
            limits[e]=(0,3)
    else:
        raise ValueError(case)
    def kind(t):
        if case==0:return 0
        if case==2:
            if 4 not in t:return 2
            return int(t[:2] in ((0,1),(2,3)))
        return sum(i<(1 if case==4 else 2) for i in t)
    groups=[[t for t in triangles if kind(t)==k] for k in sorted(set(map(kind,triangles)))]
    boxes=[]
    for group in groups:
        lower=[32]*3;upper=[0]*3
        for t in group:
            sub=[limits[e] for e in combinations(t,2)]
            a,b=map(sorted,zip(*sub))
            lower=list(map(min,lower,a));upper=list(map(max,upper,b))
        boxes.append((lower,upper))
    return limits,groups,boxes
