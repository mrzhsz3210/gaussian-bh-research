"""Independent numerical regression checks. Not used as a proof of the theorem."""
from fractions import Fraction
from itertools import product
from pathlib import Path
import subprocess
import tempfile
import numpy as np
from scipy.integrate import quad_vec
from scipy.special import ndtr,ndtri

root=Path(__file__).resolve().parents[1]
bins=np.array(list(product(range(1,6),repeat=3)))
i,j,k=bins.T
s=np.sort(bins,axis=1)
ranks=np.arange(1,4)
n=((s<=ranks+1)*ranks).max(axis=1)
H=np.maximum((s<=ranks).any(axis=1),n/(n+1))
D=(bins==1)&(n==1)[:,None]
E=(bins==2)&(n==1)[:,None]
Q=(k==5)*(.5*((i<=2)&(j<=2))+((i==3)&(j>=2)&(j<=3)))
pay=np.column_stack((H,-D.astype(float),-E.astype(float),-Q))


def planar(a,b,z):
    # X1=t, X2=t*cos(a)+U*sin(a), X3=t*cos(a+b)+U*sin(a+b).
    def integrand(t):
        y=ndtr((z-t*np.cos(a))/np.sin(a))[:,None]
        if abs(a+b-np.pi)<1e-12:
            prob=y*(-t<=z)
        elif a+b<np.pi:
            prob=np.minimum(y,ndtr((z-t*np.cos(a+b))/np.sin(a+b)))
        else:
            prob=np.maximum(0,y-ndtr((z-t*np.cos(a+b))/np.sin(a+b)))
        return prob*np.exp(-t*t/2)/np.sqrt(2*np.pi)
    parts=[quad_vec(integrand,u,v,epsabs=1e-11,epsrel=1e-11,
                    points=-z[:4])[0] for u,v in zip(np.r_[-np.inf,z[:4]],z)]
    return np.cumsum(parts,axis=0)


def interior(theta,z):
    # Move all correlations together along a straight line from independence.
    def derivative(t):
        out=np.zeros((5,5,5))
        for m in range(3):
            a,b,c=np.roll(np.cos(theta),-m)
            u,v,w=t*a,t*b,t*c
            x,y=z[:4,None,None],z[None,:4,None]
            var=1-(v*v+w*w-2*u*v*w)/(1-u*u)
            mean=((w-u*v)*x+(v-u*w)*y)/(1-u*u)
            weight=a*np.exp(-(x*x+y*y-2*u*x*y)/(2*(1-u*u)))/(2*np.pi*np.sqrt(1-u*u))
            out.transpose(np.roll(np.arange(3),-m))[:4,:4,:]+=weight*ndtr((z-mean)/np.sqrt(var))
        return out
    return np.einsum('i,j,k->ijk',*[ndtr(z)]*3)+quad_vec(derivative,0,1,epsabs=1e-12)[0]


def check(row):
    ix,a,b,c=map(int,row[:4])
    theta=np.pi*np.array([a,b,c])/16
    h=float(Fraction(1,7)*Fraction(49,50)**(ix-1))
    z=np.r_[ndtri(h*np.arange(1,5)),np.inf]
    if c==min(a+b,32-a-b):
        vals=planar(*theta[:2],z)
    else:
        vals=interior(theta,z)
    T=vals/h
    lo,hi=row[4:254].reshape(125,2).T
    if not (np.all(T.ravel()>=lo-1e-8) and np.all(T.ravel()<=hi+1e-8)):
        raise ArithmeticError(('CDF',ix,a,b,c))
    for axis in range(3):
        T=np.diff(T,axis=axis,prepend=0.)
    if not np.all(T.ravel()@pay<=row[254:]+1e-8):
        raise ArithmeticError(('payoffs',ix,a,b,c))


if __name__=='__main__':
    with tempfile.TemporaryDirectory() as tmp:
        exe=str(Path(tmp)/'audit.exe')
        subprocess.run(['g++','-std=c++17','-O2','-ffp-contract=off','-fopenmp',
                        str(root/'mid/audit.cpp'),'-o',exe],check=True)
        output=subprocess.check_output([exe],cwd=root,text=True)
    samples=np.loadtxt(output.splitlines())
    for row in samples:
        check(row)
    if len(samples)!=32:
        raise ArithmeticError('missing samples')
    print('PASS 16 planar and 16 interior cases, 4000 CDF entries and 256 payoff upper bounds.')
