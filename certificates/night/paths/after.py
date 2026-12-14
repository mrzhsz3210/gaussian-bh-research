"""Grid consequence of verify_paths.py for the grid surviving ../six/spectrum.py."""
from pathlib import Path
from collections import Counter
import csv
with open('../six/residual.csv',encoding='ascii') as f:
    header,*lines=csv.reader(f)
assert __debug__ and header==['12','13','14','23','24','34']
assert len(lines)==1023
left=[header]
for row in lines:
    a,b,*_=sorted(map(int,row))
    if not(2<=a<=4 and b>=6):left.append(row)
out=Path('after55.csv')
s=''.join(','.join(row)+'\n'for row in left)
if out.exists():assert out.read_text(encoding='ascii')==s
else:out.write_text(s,encoding='ascii')
assert len(left)==848
print('After the 55/20 separation check:',len(left)-1,'of',len(lines),'remain.')
print('Minima',dict(Counter(min(map(int,row))for row in left[1:])))

