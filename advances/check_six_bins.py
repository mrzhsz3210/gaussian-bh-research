"""Local combinatorial checks for Section 31. No claim about the six-test optimum."""
from fractions import Fraction as F
from itertools import product


def check(ok, event):
    if not ok:
        raise ArithmeticError(event)


def main():
    n = 0
    # Rank bins 1,...,6 and 7 = above q. Keep two copies of U, two
    # nulls above q and the original two alternatives in the reduced score.
    for u, a, b in product(range(1, 8), repeat=3):
        bins = sorted([u, u, 7, 7, a, b])
        r = max([0]+[k for k, x in enumerate(bins, 1) if x <= k])
        score = F(2*int(u <= r), max(1, r))
        base = F(1) if u <= 2 else F(1, 2) if u <= 4 else F(0)
        gain, loss = max(0, score-base), max(0, base-score)
        check(6*gain == int(u == 3 and min(a,b) <= 3 and max(a,b) > 4), (u,a,b))
        check(loss >= F(int(u <= 2 and b <= 3), 3)+F(int(u == 4 and b > 4), 2), (u,a,b))
        error = int(u <= 4 and (a <= 4) != (u > 2))
        check(error <= 2*loss+6*gain+int(u <= 2 and b > 4), ('initial mismatch',u,a,b))
        n += 1
    print("PASS", n, "labelled rank triples, equation (7a) and initial mismatch inequality.")
    print("The extension from 4h to 6h uses conditional monotonicity in the written proof.")


if __name__ == '__main__':
    main()
