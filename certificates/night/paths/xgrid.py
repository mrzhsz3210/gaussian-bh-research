"""Consequences of charged.cpp assuming completion of xcheck.py."""
from intersect import here,order,csv,Counter
from xcheck import cells
def proof():
    for l in range(20,30):
        for h in range(20,30):
            assert any(a<=l<b and c<=h<d and k==90 for a,b,c,d,k in cells)
    for l in range(30,44):
        for h in range(l,71):
            assert any(a<=l<b and c<=h<d and k==44 and (h<70 or d==1000)for a,b,c,d,k in cells)
def hit(s):
    for a in order:
        i,j=s[a[0]],s[a[-1]]
        q=min(s[r]for r in a[1:-1])
        if i==j==3 and q>=8:return '3'
        if i==4 and j>=4 and q>=5:return '4'
    return None
def main():
    assert __debug__
    proof()
    with (here/'after_pairs.csv').open(encoding='ascii')as f:header,*data=csv.reader(f)
    assert len(data)==448 and header==['12','13','14','23','24','34']
    rem=[header]
    result=Counter()
    for row in data:
        group=hit(list(map(int,row)))
        if group:result[group]+=1
        else:rem.append(row)
    out=here/'after_x.csv'
    content=''.join(','.join(row)+'\n'for row in rem)
    if out.exists():assert out.read_text(encoding='ascii')==content
    else:out.write_text(content,encoding='ascii')
    print('PASS removed',dict(result),'remaining',len(rem)-1)
    print('Minima',dict(Counter(min(map(int,x))for x in rem[1:])))
if __name__=='__main__':main()

