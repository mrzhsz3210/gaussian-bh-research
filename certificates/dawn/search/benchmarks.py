"""Find and then certify all-null benchmarks. Output floors to units of 1e-14."""
from fractions import Fraction as Q
from equi import solve
from null_arb import certified,arb
from math import floor
from pathlib import Path
import json

levels=[".0001",".001",".005",".01",".025",".04",".045",".05",".055",".075",".09",".1",
        ".125",".15",".175",".2",".25",".275",".3",".325",".35",".375",".4",".425",".45",".475",
        ".49",".5",".51",".52",".53",".54",".545",".55",".555",".56",".565",".57",".575",".58",".59",
        ".6",".61",".62",".625",".629"]
def table():
    rows=[]
    for q in map(Q,levels):
        p0=max(q,3*q-1)
        rank_one=(float(p0),2,Q(0) if p0==q else Q(-1))
        cases=[rank_one]
        for d in [2,3,6]:
            r,p=solve(float(q),d)
            cases.append((p,d,Q(round(r*1000000),1000000)))
        p,d,r=max(cases)
        if r in (0,-1):
            lower=int(p0*10**14)
            enclosure=str(p0)
        else:
            v=certified(q,r,d)
            lower=floor(float(v)*10**14)-1
            assert v>arb(lower)/10**14
            enclosure=str(v)
        print(q,d,r,lower,enclosure,flush=True)
        rows.append(dict(q=str(q),d=d,r=str(r),floor14=lower,enclosure=enclosure))
    Path('benchmarks.json').write_text(json.dumps(rows,indent=2),encoding="utf-8")
if __name__=='__main__':table()


