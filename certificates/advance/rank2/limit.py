"""Certified limiting ratio for the moving construction."""
from verify import terms,arb,require,Q
def mass(i,j,r):
    t=(arb(i)/j).log()/r
    return i*Q(r/2+t)+j*Q(r/2-t)
a,b,t=arb('6.93'),arb('9.49'),arb('45.34').exp()
gain=mass(1,t,b)-mass(2,t,b)/2
penalty=(2-mass(2,t,a))/3
change=gain-penalty
print('gain and penalty per h',gain.str(14),penalty.str(14))
for x,L in zip((a,b),terms):
    s=sum(w*mass(i,j,x)/60 for i,j,w in L)
    print('pair coefficient',s.str(14))
    change+=s
uncertainty=5*mass(7,7,a+b)/4
lower=(change-uncertainty)/7
upper=(change+uncertainty)/7
print('limit excess per q between',lower.str(16),'and',upper.str(16))
require(lower>arb('0.003785') and upper<arb('0.003786'),'ratio')
print('PASS')
