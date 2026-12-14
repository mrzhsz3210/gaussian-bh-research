"""Integer path and projection verification. No linear programming required."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from subprocess import run
from tempfile import TemporaryDirectory
import sys,os,json,csv
from pricing import export

base=Path(__file__).resolve().parent
sibling=base.parent/'six'
limit=1999000
def check_ranges(path):
    data=json.loads(path.read_text())
    last=12
    for D,l,h,blocks in data['rows']:
        assert D==55 and l==last and l<h<=44
        assert all(type(x)==int for x in (D,l,h))
        last=h
    assert last==44
    print('PASS d12 in [12,44], other edges in [55,infinity), scale 20',flush=True)

def main():
    assert __debug__ and sys.byteorder=='little'
    os.chdir(base)
    path=base/'tested55.json'
    check_ranges(path)
    with TemporaryDirectory(dir=base) as tmp:
        tmp=Path(tmp)
        costs=tmp/'costs.txt'
        export(path,costs)
        n=len(json.loads(path.read_text())['rows'])
        lut=tmp/'rates.bin'
        run([sys.executable,'-B','-c',
             'from repeats import write_more,Path; import sys; write_more(Path(sys.argv[1]))',str(lut)],
             cwd=sibling,check=True)
        exe=tmp/'strong.exe'
        run(['g++','-O3','-std=c++17','strong.cpp','-o',exe],check=True)
        def batch(i):
            last=min(i+18,240)
            job=run([exe,costs,str(i),str(last),'2',str(limit),lut],
                    check=True,capture_output=True,text=True)
            maxima=[line.split() for line in job.stdout.splitlines()if line.startswith('MAX ')]
            assert len(maxima)==n
            assert [int(row[1]) for row in maxima]==list(range(n))
            bound=max(int(row[2]) for row in maxima)
            return i,last,bound,job.stdout
        tested=[]
        worst=0
        with ThreadPoolExecutor(max_workers=3) as pool:
            for i,last,bound,log in pool.map(batch,range(0,241,20)):
                print('T',i,last,'upper',bound,flush=True)
                if bound>=2000000:print(log)
                tested.extend(range(i,last+1,2))
                worst=max(worst,bound)
        assert tested==list(range(0,241,2))
        assert worst<=limit
        print('PASS 121 panels x 253 gate pairs. Upper on E I - 6:',worst-2000000,'/ 1000000')

if __name__=='__main__':main()

