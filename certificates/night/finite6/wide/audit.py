"""Check the complete roster in the stored replay logs."""
from pathlib import Path
from recheck import grids,check,read,verify,compare
from tables import P

def gate():
    _,prices=read('inputs/gate.txt')
    coverage={(j,k):(l,r) for j,row in enumerate(grids(),1)
              for l,k,r in zip(row[:1]+row,row,row[1:]+row[-1:])}
    count=boxes=deep=0
    for file in ['log14.txt','log57.txt','log6.txt']:
        lines=Path(file).read_text(encoding='utf-8-sig').splitlines()
        found=set()
        n=m=0
        for s in lines:
            a=s.split()
            if len(a)==13 and a[0]=='PASS' and a[5]=='depth':
                j,k,l,r=map(int,a[1:5])
                check(coverage.pop((j,k))==(l,r))
                check(int(a[10])<int(a[12])==P*prices[j-1][-1])
                check(a[7]=='boxes' and a[9]=='top' and a[11]=='target')
                layer=int(a[6])
                check(32<=layer<=8192 and layer&(layer-1)==0)
                found.add(j)
                n+=1;m+=int(a[8]);deep=max(deep,layer)
        summary='PASS gate rows '+' '.join(map(str,sorted(found)))+f' nodes {n} boxes {m}'
        check(summary in lines)
        print(summary)
        boxes+=m;count+=n
    check(not coverage)
    print('PASS gate nodes',count,'boxes',boxes,'depth',deep)

def truth():
    _,prices=read('inputs/triple.txt')
    lines=Path('logT.txt').read_text(encoding='utf-8-sig').splitlines()
    layer=32
    n=0
    last=None
    targets=[]
    for line in lines:
        a=line.split()
        if not a:continue
        if a[0]=='stage':
            check(int(a[1])==layer)
            check(last is None or last==int(a[3]))
            last=int(a[5]);layer*=2;n+=int(a[3])
        if a[0]=='OK':
            check(int(a[1])==len(targets)+1 and int(a[3])<int(a[5]))
            targets.append(int(a[5]))
    check(last==0 and targets==[3*P*x[-1] for x in prices])
    check(f'PASS {len(prices)} rows denominator {3*P} boxes {n}' in lines)
    print('PASS triple rows',len(prices),'boxes',n,'depth',layer//2)

if __name__=='__main__':
    compare(verify())
    truth()
    gate()
