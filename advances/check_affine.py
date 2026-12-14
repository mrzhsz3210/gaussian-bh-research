"""Audit every affine envelope used by the two- and three-alternative programs.

The old expression is evaluated only to quantify the correction. The checks
use the actual corrected code and the radial profile on the original grid.
"""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parents[1]/'research'/'next'/'seven'
sys.path.insert(0, str(HERE))
import two


def main():
    original = two.affine
    seen = {}
    calls = 0

    def checked(a, b, r, v):
        nonlocal calls
        key = (a, b, r, v)
        if key in seen:
            return seen[key][1]
        f0, slope, weights = two.chords(*key)
        # Evaluate every original knot, including those with no slope change.
        H = two.grid(a+b, r, v)[0]
        knots = [F(0)]+sorted({F(i, j) for i, j in product(range(1, H+1), repeat=2)})
        residuals = []
        for x in knots:
            y = two.profile(*key, 'gain', x)
            direct = f0+slope*x+sum(c*min(x, u) for u, c in weights.items())
            two.require(y == direct, ('radial reconstruction', key, x))
            residuals.append(y-slope*x)
            calls += 1
        now = original(*key)
        two.require(min(residuals) < max(residuals) == now-slope, ('envelope', key))
        old = slope+max(f0+sum(c*min(x, u) for u, c in weights.items())-slope*x
                        for x in [F(0)]+list(weights))
        seen[key] = old, now
        return now

    # Intercept the real callers, including imports performed by three.py.
    two.affine = checked
    try:
        two.verify()
        runpy.run_path(str(HERE/'three.py'), run_name='__main__')
    finally:
        two.affine = original
    case = (1, 2, 4, 2)
    two.require(seen[case] == (F(1, 2), F(3, 5)), 'regression 1')
    two.require(two.profile(*case, 'gain', F(1)) == F(3, 5), 'regression 2')
    changed = [k for k, (x, y) in seen.items() if x != y]
    two.require(len(seen) == 247 and len(changed) == 29, 'unexpected call set')
    print('PASS 1/2 corrected to 3/5 at (1,2,4,2), profile at x=1 is 3/5')
    print('PASS', len(seen), 'distinct calls,', len(changed), 'changed bounds,', calls, 'knots')
    for b in [1, 2]:
        checked(1, b, 2, 0)
        x, y = seen[(1, b, 2, 0)]
        two.require(x == y <= 2, 'same.py changed')
    print('PASS both values used by same.py are unchanged')
    for k in sorted(changed, key=repr):
        print('changed', k, *seen[k])


if __name__ == '__main__':
    main()
