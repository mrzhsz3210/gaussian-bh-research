from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb, lcm


@lru_cache(None)
def groups(x, y):
    # b remaining, lower truth, total paid when high
    out = {}
    for i in range(x + 1):
        for j in range(y + 1):
            for p in range(x - i + 1):
                for q in range(y - j + 1):
                    key = (i, j, p, p + q, x - i - p, x + y - i - j - p - q)
                    out[key] = out.get(key, 0) + comb(x, i) * comb(y, j) * comb(
                        x - i, p
                    ) * comb(y - j, q)
    return [(*a, b) for a, b in out.items()]


def exact(K, r, n, verbose=0):
    m, u = divmod(K - r * n - 1, r)
    u += 1
    assert m >= 0 and 1 <= u <= r and (m or u == r)
    layers = [r] * m + [u]
    a = [n]
    for t in layers:
        a.append(a[-1] + t)
    scale = lcm(*range(1, K + 1))
    # remaining long, remaining short, truth count, assigned paid, pending
    hist = {(u, r - u, 0, 0, 0): [1, 0]}
    paths = 0
    for k in range(1, K + 1):
        active = sum(b <= k for b in a[1:])
        incoming = k in a[1:]
        wait = a[0] < k < a[-1] and not incoming
        div = scale // k
        cur = {}
        for (x, y, v, s, z), (h, g) in hist.items():
            if incoming:
                s += z
                z = 0
            assert not z or wait
            for i, j, longlow, low, longup, up, ways in groups(x, y):
                paid = (
                    s
                    + (m * up + longup)
                    + low * min(active, m)
                    + longlow * int(active > m)
                )
                pending = z + (low if active < m else longlow) * wait
                truth = v + low
                count = (
                    truth * n + paid + (i + j) * min(active, m) + i * int(active > m)
                )
                key = (i, j, truth, paid, pending)
                val = cur.get(key)
                G = (truth * n * div * h if count >= k else g) * ways
                if val:
                    val[0] += h * ways
                    val[1] += G
                else:
                    cur[key] = [h * ways, G]
                paths += 1
        hist = cur
    C = [0] * (r + 1)
    E = [0] * (r + 1)
    for (x, y, v, s, z), (h, g) in hist.items():
        assert z == 0
        C[r - x - y] += h
        E[r - x - y] += g
    assert C == [comb(r, j) * (2 * K) ** j for j in range(r + 1)]
    assert E[0] == 0
    W = [F(2 * r * E[j], C[j] * scale * j) for j in range(1, r + 1)]
    V = [
        sum(comb(i, b) * 9 ** (i - b) * W[b] / 10**i for b in range(i + 1))
        for i in range(r)
    ]
    if verbose:
        print(K, r, n, paths, float(V[-1]), V[-1] == min(V))
    return V


def direct():
    # Independent literal sorting of all lower/upper/central bin assignments.
    tested = 0
    for K, r, n in [(7, 2, 2), (10, 3, 2), (11, 3, 2), (12, 3, 2)]:
        m, u = divmod(K - n * r - 1, r)
        u += 1
        a = [n + j * r for j in range(m + 1)] + [K - r * n + n]
        q = F(1, 20)
        simple = F(0)
        for digits in product(range(-K, K + 1), repeat=r):
            p = []
            for i, z in enumerate(digits):
                b = z if z > 0 else K + 1
                p += [b] * n
                for j in range(m + int(i < u)):
                    h = a[j + 1] if b > a[j] else K + 1
                    p.append(min(h, -z) if z < 0 else h)
            assert len(p) == K
            R = max((i for i, v in enumerate(sorted(p), 1) if v <= i), default=0)
            act = sum(bool(z) for z in digits)
            if R:
                simple += (
                    F(n * sum(0 < z <= R for z in digits), R)
                    * (q / K) ** act
                    * (1 - 2 * q) ** (r - act)
                )
            tested += 1
        assert simple == q * exact(K, r, n)[-1]
    print("PASS clipped direct sorting", tested)


if __name__ == "__main__":
    from pathlib import Path

    from seventy_layers import parameters

    direct()
    files = [
        Path(__file__).with_name(n + ".txt").read_text("utf8")
        for n in ("regular", "fine")
    ]
    print("K r n m u | all-null upper, clipped lower and gap in 1e-9")
    for k in range(51, 61):
        r, n, m, u = parameters(k)
        upper = max(
            int(
                next(x for x in s.splitlines() if x.startswith(str(k) + " ")).split()[
                    -3
                ]
            )
            for s in files
        )
        coeff = exact(k, r, n)
        low = min(coeff) * 10**9 // 1
        print(k, r, n, m, u, upper, low, low - upper, flush=True)
        assert low > upper + 2000000
    print("PASS independently grouped clipped signals through 60")
