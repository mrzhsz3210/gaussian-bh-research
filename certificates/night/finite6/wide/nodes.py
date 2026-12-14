from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from gate_tables import quantile,tables,P,r,z
from verify import grid

def budget(k):
    y=quantile(k)
    e=4
    for i,x in enumerate(z,1):
        y0=x if i*1000 in (k,120000-k) else y
        while not tables.error(x,y0,r)*P+2<e:
            e*=2
        if e>65536:raise ValueError((k,i))
    return e

def lists():
    old=grid()
    small=old[0]
    mid=old[1]
    high=sorted(set(j for v in old[2:] for j in v))
    third=[10,60,120,200,300,400,500,600,700,800,900,975,1000,1025,1100,
           1200,1300,1400,1500,1600,1700,1800,1900,1950,1980,2000,2020,2050,
           2100,2175,2250,2400]
    return [small,mid,high,third,high,mid[:-1]+high]
