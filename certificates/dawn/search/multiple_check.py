"""Exact finite stress tests for multiple.md (3)-(6) and the equal-weight step.

P and N are lists of positive and reverse thresholds, respectively.
A static flag is represented as a reverse threshold above the support or zero.
No distributional or asymptotic statement is inferred by this program.
"""
from math import lcm
from random import Random

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def integral(w, P, N, scale):
    K = len(w)+len(P)+len(N)
    pts = {r*v for r in range(1,K+1) for v in w}
    pts.update(t for d in P+N for t in d[1:] if 0<t<K*w[0])
    lo = I = 0
    for hi in sorted(pts):
        for r in range(K,0,-1):
            j = sum(r*v>=hi for v in w)
            c = j+sum(d[r]<=lo for d in P)+sum(d[r]>=hi for d in N)
            if c>=r:
                assert c==r
                I += (hi-lo)*j*(scale//r)
                break
        lo = hi
    return I


def rightmost(w, P, N):
    best = (0,0,0,0)
    for j,v in enumerate(w,1):
        for l in range(len(P)+len(N)+1):
            r = j+l
            U = r*v
            # A nonempty intersection ends at a true or reverse threshold.
            for t in [U]+[d[r] for d in N if 0<d[r]<U]:
                cost = [0]+[0 for d in N if t<=d[r]]+[d[r] for d in P if t>=d[r]]
                if len(cost)>l:
                    best = max(best,(t,j,l,-sorted(cost)[l]))
    return best


def check(w, P, N, Q):
    m = len(P)+len(N)
    K = len(w)+m
    S = sum(w)
    A = max(j*v for j,v in enumerate(w,1))
    I = integral(w,P,N,Q)
    B,k,l,negC = rightmost(w,P,N)
    assert A<=B and I<=Q*B
    static = N.copy()
    cost = 0
    for d in P:
        e = next((r for r in range(1,K+1) if d[r]<=r*w[max(0,r-m-1)]),K+1)
        static.append([0 if r<e else K*w[0] for r in range(K+1)])
        if e<=K:
            cost += m*d[e]*(Q//e)
    I2 = integral(w,[],static,Q)
    assert (m+1)*(Q*S-I2)>=Q*(S-A)
    assert I<=I2+cost
    G = I-Q*S
    if G>0:
        assert B>S and l>0 and w[0]<(m+1)*w[k-1]
        assert G<=Q*m*w[k-1] and G*k<=Q*m*S
        if (k+1+m)*l <= (k+1+l)*(k+l):
            assert G*(k+l)<=Q*l*(-negC)
    if w[0]==w[-1]:
        # Independent reconstruction by jumps of the auxiliary r(t).
        a = len(w)
        r0 = None
        J = Q*a*w[0]
        for t in sorted({0}|{u for d in P+N for u in d[1:]}):
            r = max(k for k in range(a,K+1)
                    if sum(d[k]<=t for d in P)+sum(d[k]>t for d in N)>=k-a)
            if r0 is not None:
                J += a*(max(0,Q*w[0]-t*(Q//r))-max(0,Q*w[0]-t*(Q//r0)))
            r0 = r
        assert J==I
    return G>0, k<m, I>I2


def main():
    rng = Random(20261214)
    ran = rng.randint
    count = [0]*6
    for case in range(6000):
        n,m = ran(1,9),ran(1,9)
        K = n+m
        Q = lcm(*range(1,K+1))
        top = ran(1,n)
        w = sorted([ran(1,8) if i>=top else ran(60,90) for i in range(n)],reverse=True)
        if case%4==0:
            w = [80]*n
        w = [v*Q for v in w]
        P,N = [],[]
        for j in range(m):
            c = ran(1,90*K)*Q
            sign = ran(0,4)
            if sign==0:
                a = ran(1,K+1)
                N.append([0 if r<a else K*w[0] for r in range(K+1)])
            elif sign==1:
                N.append([0]+[r*(c//K) for r in range(1,K+1)])
            elif sign==2:
                P.append([0]+[c//r for r in range(1,K+1)])
            else:
                d = sorted(ran(0,90*K)*Q for r in range(K))
                (P if sign==3 else N).append([0]+(d[::-1] if sign==3 else d))
        pos,small,loss = check(w,P,N,Q)
        for j,x in enumerate((True,pos,pos and small,pos and not small,loss,w[0]==w[-1])):
            count[j] += int(x)
    assert all(count)
    print("cases positive positive_k<m positive_k>=m static_loss equal_weights")
    print(*count)


if __name__=="__main__":
    main()

