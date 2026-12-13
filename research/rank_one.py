"""Exact rank-one verification of the small-dimensional classification (q < 1/2)."""
from fractions import Fraction as F
from itertools import product
from math import lcm


def best(k, a, b, inc):
    """FDR/q for a left and b right true nulls and inc increasing alternatives."""
    m = k-a-b
    scale = lcm(*range(1, k+1))
    # For a decreasing alternative store k+2 minus the first crossing rank.
    states = list(product(range(1, k+2), repeat=m))
    previous = [0]*len(states)
    strides = [(k+1)**j for j in range(m-1, -1, -1)]
    for left in (True, False):
        n = a if left else b
        for r in (range(1, k+1) if left else range(k, 0, -1)):
            current = []
            for i, state in enumerate(states):
                alts = [x if j < inc else k+2-x for j, x in enumerate(state)]
                bins = sorted(alts + [r]*n + [k+1]*(a+b-n))
                R = max([0] + [j for j, x in enumerate(bins, 1) if x <= j])
                gain = n*(scale//R) if r <= R else 0
                # Prefix maximum over the product order, in lexicographic traversal.
                val = previous[i] + gain
                for x, stride in zip(state, strides):
                    if x > 1:
                        val = max(val, current[i-stride])
                current.append(val)
            previous = current
    return F(previous[-1], scale*k)


def unrestricted(m, n):
    return n + sum(F(n, n+j) for j in range(1, m+1))


if __name__ == "__main__":
    for k in range(1, 9):
        peak = F(1)
        for n in range(1, k):
            m = k-n
            for a in range(n//2+1):
                b = n-a
                bound = (unrestricted(m, a)+unrestricted(m, b))/k
                if bound <= 1:
                    continue
                scores = [best(k, a, b, i) for i in range(m+1)]
                print(f"K={k}, a={a}, b={b}, m={m}, oracle={bound}, "
                      f"monotone by direction: {', '.join(map(str,scores))}")
                peak = max(peak, *scores)
        if peak != (1 if k < 8 else F(21, 20)):
            raise ArithmeticError((k, peak))
        print("K =", k, "maximum FDR/q =", peak)
    print("PASS")
