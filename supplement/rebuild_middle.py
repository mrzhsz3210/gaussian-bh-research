"""Recreate the integer verifier input using an independent numeric route.
Usage: python -B rebuild_middle.py PROJECT_DIRECTORY [NEW_OUTPUT_FILE]
Without an output path only check the complete file digest. An existing
file is never overwritten. The doubles plus mpmath precision heuristics
are for reproduction, not certification. Only accept exact SHA-256 matches.
For rigorous error bounds refer to next/audit/make_arb.py and audit.md.
"""
from fractions import Fraction as F
from pathlib import Path
from hashlib import sha256
import numpy as np
from scipy.special import ndtri,ndtr
import sys,io,struct
import mpmath as mp
root=Path(sys.argv[1] if len(sys.argv)>1 else Path(__file__).resolve().parents[1]/'research')/'next/audit'
if not __debug__:raise SystemExit('Run without -O')
possible=[]
A, N, L = 4096, 131072, 16384
P,Q=2**30,2**27
den=1/(2*np.sin((np.arange(N)+.5)*(np.pi/(2*N)))**2)
cot=.5/np.tan(np.arange(1,A//2)*np.pi/A)
def near(x):return np.floor(x+.5).astype('int64')
def inc(u,v):
 return np.exp(-((u+v)**2/4)*den[::-1]-((u-v)**2/4)*den).reshape(A,-1).sum(axis=1)
def series(a):
 # pairwise summation from the ends of a dyadic tree
 a=a.copy()
 j=1
 while j<a.size:
  g=a.reshape(-1,j*2)
  g[:,j:]+=g[:,j-1:j]
  j*=2
 return a
def levels():
 t=F(4,7)
 for i in range(1,122):
  s=max(t*F(49,50),F(1,20))
  yield i,s,t
  t=s
 assert t==F(1,20)
with io.BytesIO() as out:
 out.write(near(np.sin(np.arange(A+1)*np.pi/A)*Q).tobytes())
 out.write(near(P*ndtr(np.arange(8*L+1)/L)).tobytes())
 goals={int(x):int(y) for x,y in [row.split() for row in (root/'arb_records.txt').read_text(encoding='utf-8-sig').splitlines()]}
 for i,s,t in levels():
  r,l=float(t/4),float(s/4)
  z=ndtri(np.arange(1,5)*r)
  y,w=ndtri([2*l,4*l])
  g=4*l-3/(2*N)+series((2*inc(y,w)-inc(w,w))[A//2:])/(2*N)
  goal=near(max(4*l,g.max())*P/r)-1
  assert goal==goals[i]
  out.write(np.asarray([i,goal,near(P/r),*near(Q*z)],dtype='int64').tobytes())
  e=np.exp(-z*z/2)/np.sqrt(2*np.pi)/r
  for gap in [2*e[0]-e[1],1.5*e[1]-e[2]]:
   out.write(np.r_[P,np.minimum(P,near(P*(2*ndtr(gap*cot)-1))+1),0].astype('int64').tobytes())
  for a in range(4):
   for b in range(a,4):
    x=(1+a)*P
    vals=x-P/(2*r*N)*series(inc(z[a],z[b]))
    for u in np.where(abs(vals-near(vals))>0.499998)[0]: possible.append((i,a,b,int(u)+1,out.tell()+8*(int(u)+1)))
    out.write(np.minimum.accumulate(np.r_[x,near(vals)]).astype('int64').tobytes())
 res=bytearray(out.getvalue())
print(len(possible), 'pair-table entries close to rounding midpoint')
mp.mp.dps=36
den_mp=[1/(1-mp.cospi(mp.mpf(2*k+1)/(2*N))) for k in range(N)]
for i,a,b,num,pos in possible:
 r=mp.mpf(1)/7*(mp.mpf(49)/50)**(i-1)
 z=lambda k:mp.sqrt(2)*mp.erfinv(2*(k+1)*r-1)
 p,h=(z(a)+z(b))**2/4,(z(a)-z(b))**2/4
 y=(a+1)*P-P/(2*r*N)*mp.fsum(mp.exp(-p*den_mp[N-1-t]-h*den_mp[t]) for t in range(num*(N//A)))
 struct.pack_into('<q',res,pos,int(mp.nint(y)))
s=np.frombuffer(res,dtype='int64')
gstart=8*L+1+A+1
data=s[gstart:].reshape(121,-1)
def exact(v):return int(mp.nint(v))
pi=mp.pi
def updates(v,arr,func):
 for j in np.where(np.abs(v-near(v))>0.49998)[0]:
  new=func(int(j))
  if arr[j]!=new:
   print('repaired',j,arr[j],new)
   arr[j]=new
updates(np.sin(np.arange(A+1)*np.pi/A)*Q,s[:A+1],lambda j: exact(Q*mp.sinpi(mp.mpf(j)/A)))
updates(P*ndtr(np.arange(8*L+1)/L),s[A+1:gstart],lambda j: exact(P*mp.ncdf(mp.mpf(j)/L)))
for i,sl,t in levels():
 r=float(t/4)
 R=mp.mpf(t.numerator)/(4*t.denominator)
 z=ndtri(np.arange(1,5)*r)
 arr=data[i-1]
 zz=[mp.sqrt(2)*mp.erfinv(2*(j+1)*R-1) for j in range(4)]
 v=[i,arr[1],exact(P/R),*[exact(Q*k) for k in zz]]
 assert list(arr[:7])==v
 e=np.exp(-z*z/2)/np.sqrt(2*np.pi)/r
 ee=[mp.exp(-k*k/2)/mp.sqrt(2*pi)/R for k in zz]
 for h,(gap,G) in enumerate(zip([2*e[0]-e[1],1.5*e[1]-e[2]],[2*ee[0]-ee[1],1.5*ee[1]-ee[2]])):
  updates(P*(2*ndtr(gap*cot)-1),arr[8+h*2049:8+h*2049+2047],lambda j:min(P,1+exact(P*mp.erf(G*mp.cot(pi*(j+1)/A)/(2*mp.sqrt(2))))))
expected="4aade30f3314e821f2820041e9436dd78c34c2338ba031857be429b5a9bfa1a4"
sig=sha256(s.tobytes()).hexdigest()
print(sig)
if sig!=expected:
 raise ArithmeticError('Hash mismatch. No input written. Use the original Arb generator.')
if len(sys.argv)>2:
 with open(sys.argv[2],'xb') as fp:fp.write(s.tobytes())
print('PASS: 121 targets and SHA-256 of the complete input match the archive')
