"""Uniform certificate for z=-Phi^{-1}(q/4)>=10 via x=z*theta and d=1/z^2."""
from pathlib import Path
import sys

import numpy as np
from flint import arb

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "theory"))
from certify_pair import (S, N, LIMIT, check, compressed_table, down,
                          pointwise, require, up)

STEP = arb(8)/N
SUB = 2
R = arb("0.985")
ROOT = (2*arb.pi()).sqrt()


def mills(i, d, D):
    w = arb(i).log()
    a = (1-2*D*w).sqrt()
    lo, hi = w/(1+D), w/a
    require(a > R and hi/2 < 1/(1+2*D), "quantile")
    for _ in range(4):
        lo = w/(1+D*(1/a-lo/2))
        hi = w/(1+d*(1/(1+2*D)-hi/2))
    return lo, hi, 1-D*hi, 1-d*lo, 1-D*hi+d/(1+2*D), 1-d*lo+D/a


def cdf(d, D):
    p = {i: mills(i, d, D) for i in range(1, 5)}
    cells = []
    for i in p:
        for j in range(i, 5):
            u, U, a, A, r, R1 = p[i]
            v, V, b, B, s, S1 = p[j]
            low = (i*j*r*s).sqrt()/ROOT
            high = (i*j*R1*S1).sqrt()/ROOT
            require(high < arb("1.65") and (i == j or v > U), "density")
            cells.append((i, j, low, high, (a+b)**2/32, (A+B)**2/32,
                          (v-U)**2/2 if i < j else 0,
                          (V-u)**2/2 if i < j else 0))
    lo = np.zeros((6, 6, N), dtype=np.int64)
    hi = lo.copy()
    for i in range(1, 5):
        lo[5, i] = hi[5, i] = lo[i, 5] = hi[i, 5] = i*S
    step = STEP/SUB
    err = arb("1.65")*step
    upper = [arb(i) for i, j, *_ in cells]
    lower = upper.copy()
    delta, Delta = d.sqrt()/2, D.sqrt()/2
    for k in range(N):
        for l, (i, j, *_) in enumerate(cells):
            hi[i,j,k] = hi[j,i,k] = min(i*S, up(upper[l]+err))
        for m in range(k*SUB, (k+1)*SUB):
            x = step*(2*m+1)/2
            t = (x*delta).tan()/delta if d > 0 else x
            T = (x*Delta).tan()/Delta
            y, Y = t*t, T*T
            w, W = 1/Y, 1/y
            for l, (i, j, c, C, a, A, b, B) in enumerate(cells):
                upper[l] -= step*c*(-A*Y-B*W).exp()
                lower[l] -= step*C*(-a*y-b*w).exp()
        if k < N-1:
            for l, (i, j, *_) in enumerate(cells):
                lo[i,j,k] = lo[j,i,k] = max(0, down(lower[l]-err))
    require(np.all(hi >= lo), "CDF enclosure")
    return compressed_table(lo, hi, floor=1)


def angular_data():
    width = up((arb(4)/3).log()/(R*ROOT))
    sines = [down(10*(i*STEP/20).sin()) for i in range(3*N+1)]
    top = [up(i*STEP) for i in range(N+1)]
    helper = np.zeros((2,N+1), dtype=np.int64)
    for m in (1, 2):
        a = (m+1)*(arb(m+1)/m).log()/(R*arb(8).sqrt())
        helper[m-1,0] = S
        for i in range(1, N+1):
            helper[m-1,i] = min(S,up((a/(i*STEP)).erf()))
    return helper, sines, top, width


if __name__ == "__main__":
    pointwise()
    require(4*(-arb(50)).exp() < arb(1)/S, "negative correlations")
    angles = angular_data()
    for k in range(10):
        print(f"d in [{k}/1000, {k+1}/1000]", flush=True)
        print(check(cdf(arb(k)/1000, arb(k+1)/1000), *angles, scaled=True), flush=True)
    print("PASS for z>=10; FDR/h <=", LIMIT, "/", S)
