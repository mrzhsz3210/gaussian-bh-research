"""Use only entire legacy cells contained in one of the proved two-pair regions."""
from intersect import here,order,csv,Counter
from paired_check import cells
def shapes():
    b=[0,6,12,20,30,44,55,70,90]
    def cover(i,j,k):
        for a in range(b[i],b[i+1]):
            for d in range(b[j],b[j+1]):
                l,u=sorted([a,d])
                if not any(x<=l<h and y<=u<r and c<=b[k]for x,h,y,r,c in cells):
                    return False
        return True
    return {(i,j,k) for i,j,k in [(0,2,8),(0,3,7),(2,4,7),(3,4,6),(3,5,6),(4,4,6),(4,5,6)]if cover(i,j,k)}
def matches(p):
    for a in order:
        i,j=p[a[0]],p[a[-1]]
        if i>j:continue
        for u,v,k in proved:
            if (u,v)==(i,j)and min(p[r]for r in a[1:-1])>=k:return i,j,k
    return None
proved=shapes()
if __name__=='__main__':
    assert __debug__ and len(proved)==7
    with (here/'after_single.csv').open(encoding='ascii')as f:
        header,*data=csv.reader(f)
    assert len(data)==551 and header==['12','13','14','23','24','34']
    result=Counter()
    rem=[header]
    for row in data:
        group=matches(list(map(int,row)))
        if group:result[group]+=1
        else:rem.append(row)
    out=here/'after_pairs.csv'
    content=''.join(','.join(row)+'\n'for row in rem)
    if out.exists():assert out.read_text(encoding='ascii')==content
    else:out.write_text(content,encoding='ascii')
    print('PASS covered groups',sorted(result.items()))
    print('Input',len(data),'removed',sum(result.values()),'remaining',len(rem)-1)
    print('Minima',dict(Counter(min(map(int,x))for x in rem[1:])))

