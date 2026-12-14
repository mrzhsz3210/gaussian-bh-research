"""Direct finite sample spaces for the three last-crossing recursions.

All coordinates are labelled. The second example uses signed bin masses to test
that the algebra does not depend on positivity. K, gates and cuts are tiny here.
"""

from fractions import Fraction as F
from itertools import product
from math import prod

from check_27 import forward
from check_203 import last_rank
from check_small import scores


def direct(c, n, signals):
    cap = len(c) - 1
    p = [None] + [c[j] - c[j - 1] for j in range(1, cap + 1)] + [1 - c[cap]]
    result = [None] + [F(0)] * (cap + 1)
    for outcome in product(range(1, cap + 2), repeat=n):
        if sum(b <= cap for b in outcome) > cap - signals:
            continue
        mass = prod(p[b] for b in outcome)
        for gate in range(1, cap + 2):
            ordered = sorted((*outcome, *([gate] * signals)))
            last = max([0] + [j for j, b in enumerate(ordered, 1) if j <= cap and b <= j])
            if last:
                result[gate] += mass * F(sum(b <= last for b in outcome), last)
    return result


def main():
    checked = 0
    for signed in (False, True):
        for n in range(1, 6):
            for signals in (1, 2):
                K = n + signals
                limits = [K] if signals == 1 else range(3, K + 1)
                for L in limits:
                    c = [
                        F(j * j * (-1 if signed and j % 2 else 1), (L + 2) ** 2)
                        for j in range(L + 1)
                    ]
                    a = direct(c, n, signals)
                    for gate in range(1, L + 2):
                        if signals == 1:
                            if not (
                                scores(K, c, gate, False) == forward(K, c, gate) == a[gate]
                            ):
                                raise ArithmeticError((signed, K, gate, "one signal"))
                            if scores(K, c, gate, True) != (a[1] + a[gate]) / 2:
                                raise ArithmeticError((signed, K, gate, "folded gates"))
                        elif last_rank(c, gate, n, L) != a[gate]:
                            raise ArithmeticError((signed, K, gate, L, "two signals"))
                        checked += 1
    print(
        "PASS",
        checked,
        "exact rational gate comparisons, including signed masses and late cuts.",
    )


if __name__ == "__main__":
    main()
