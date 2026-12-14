"""Run py -3.11 -B audit.py from this folder with NumPy and assertions enabled.

Read the final tables and trivariate logs only. Recompute all ordered BH state
comparisons, initial angular box counts, printed targets and stage counts.
The analytic enclosures themselves must be reproduced with the original kernels.
"""
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path

import numpy as np

if not __debug__:
    raise RuntimeError('Assertions must be enabled')

ROOT = Path(__file__).resolve().parents[1]
BINS = range(1, 7)
STATES = np.array(list(product(BINS, repeat=5)), dtype=np.int64).T
# Use counts at the five thresholds, without sorting or quotienting by symmetry.
R = np.zeros(STATES.shape[1], dtype=np.int64)
for j in range(1, 6):
    R[(STATES <= j).sum(axis=0) >= j] = j
V = (STATES[:4] <= R).sum(axis=0)
DEN = np.maximum(R, 1)
INITIAL = [(i, j, k) for i, j, k in combinations_with_replacement(range(32), 3)
           if k <= i + j + 1 and i + j + k < 64]


def lines(name):
    return (ROOT / (name + '.txt')).read_text(encoding='utf-8-sig').splitlines()


def table(name):
    n, *data = lines(name)
    assert len(data) == int(n) > 0
    rows = [tuple(map(int, text.split())) for text in data]
    for row in rows:
        assert max(map(abs, row)) <= 10**6  # also ensures int64 headroom
        if len(row) == 11:
            assert 0 <= row[0] < row[1] <= 10**6 and row[8] == 0
            assert row[9] >= 0 if name == 'seven32/gates' else row[9] == 0
        else:
            assert len(row) in (58, 128) and row[-3:-1] == (0, 0)
    return rows


def group(path, names, suffix=''):
    return list(zip(*(table(path + '/' + name + suffix) for name in names), strict=True))


def score(row):
    # Expand prices for all ordered triples. A tagged price sorts only its pair.
    vals = np.zeros((7, 7, 7), dtype=np.int64)
    if len(row) == 58:
        labels = combinations_with_replacement(BINS, 3)
        prices = dict(zip(labels, row[:-2], strict=True))
        for x in product(BINS, repeat=3):
            vals[x] = prices[tuple(sorted(x))]
    else:
        labels = (ij + (z,) for ij in combinations_with_replacement(BINS, 2) for z in BINS)
        prices = dict(zip(labels, row[:-2], strict=True))
        for x, y, z in product(BINS, repeat=3):
            vals[x, y, z] = prices[min(x, y), max(x, y), z]
    return lambda i, j, k: vals[STATES[i], STATES[j], STATES[k]]


def gate(row, indices, threshold=2):
    # Twelve times the mean over the specified true nulls.
    price = np.array(row[2:8], dtype=np.int64)
    value = sum(price[STATES[i] - 1] for i in indices)
    return value * (STATES[4] > threshold) * (12 // len(indices))


def compare(value, scale, target, factor=12):
    assert np.all(DEN * value >= (factor * scale) * V)
    bound = Fraction(target, 100 * scale * factor)
    assert bound < Fraction(501, 10000)
    return bound


def star(a, b, left=None, right=None, scale=48000):
    A, B = score(a), score(b)
    value = 12 * A(0, 1, 2) + 4 * sum(B(i, j, 3) for i, j in combinations(range(3), 2))
    goal = a[-1] + b[-1]
    if left is not None:
        assert left[:2] == right[:2]
        value += gate(left, range(3)) + gate(right, [3])
        goal += left[-1] + right[-1]
    return compare(value, scale, 12 * goal)


def pair(a, b, left, right, third=None, threshold=2, divisor=2, scale=48000):
    assert left[:2] == right[:2]
    A, B = score(a), score(b)
    value = 6 * (A(0, 1, 2) + A(0, 1, 3) + B(2, 3, 0) + B(2, 3, 1))
    value += gate(left, [0, 1], threshold) + gate(right, [2, 3], threshold)
    goal = a[-1] + b[-1] + left[-1] + right[-1]
    if third is not None:
        value += gate(third, [0, 1], 3)
        goal += third[-1]
    return compare(value, scale, 12 * goal, 6 * divisor)


def ordered():
    results = {}
    p, q, s = table('close/prices')
    C = score(p)
    results['close'] = [
        compare(sum(C(*t) for t in combinations(range(4), 3)), 6000, 4 * p[-1], 4),
        star(q, s, scale=6000)]
    rows = group('close/mixed', ['tight', 'cross', 'inside', 'outside'])
    results['mixed'] = [star(*row, scale=24000) for row in rows]
    P, S = table('close/dual/prices'), table('close/dual/gates')
    results['dual'] = [pair(P[i], P[j], S[i], S[j], threshold=3,
                            divisor=4 if i == j else 2, scale=24000)
                       for i, j in [(0, 0), (1, 1), (2, 2), (3, 3), (4, 5), (6, 7)]]
    for key in 'ABCD':
        f = star if key == 'D' else pair
        rows = group('bridge', ['first', 'second', 'left', 'right'], key)
        results['bridge' + key] = [f(*row) for row in rows]
    rows = group('thin', ['first', 'second', 'x2', 'y2', 'x3'])
    results['thin'] = [pair(*row) for row in rows]
    results['seven32'] = []
    for a, l in group('seven32', ['prices', 'gates']):
        C = score(a)
        value = 3 * sum(C(*t) for t in combinations(range(4), 3)) + gate(l, range(4))
        # At most one gate requires its additional payment l[-2].
        target = 12 * (a[-1] + l[-1]) + 3 * l[-2]
        results['seven32'].append(compare(value, 60000, target))
    for key in '21':
        rows = group('star', ['leaves', 'center', 'leafgate', 'centergate'], key)
        results['star' + key] = [star(*row) for row in rows]
    count = 0
    for key, bounds in results.items():
        count += len(bounds) * len(R)
        print('ordered', key, 'rows', len(bounds), 'max', max(bounds))
        if key == 'star2':
            top = max(max(v) for k, v in results.items() if k != 'star1')
            print('main cover', count, 'comparisons, max', top)
    print('including optional star1', count, 'comparisons')
    assert count == 668736


def logged(path, groups):
    records = iter(s.split() for s in lines(path) if s.startswith(('stage ', 'OK ', 'PASS ')))
    boxes = nrows = 0
    for condition, rows in groups:
        expected = sum(condition(*abc) for abc in INITIAL)
        assert expected > 0
        n, count = 32, 0
        while expected:
            row = next(records)
            assert row[:5] == ['stage', str(n), 'boxes', str(expected), 'children']
            assert len(row) == 6 and n <= 8192
            count += expected
            expected = int(row[-1])
            assert expected >= 0
            n *= 2
        for i, row in enumerate(rows, 1):
            t = next(records)
            assert len(t) == 6 and t[:3] == ['OK', str(i), 'upper'] and t[4] == 'target'
            assert int(t[3]) < int(t[5]) == row[-1] * 3 * 2**30
            nrows += 1
        assert next(records) == ['PASS', str(len(rows)), 'rows', 'denominator',
                                 '3221225472', 'boxes', str(count)]
        boxes += count
    assert next(records, None) is None
    print('trivariate', path, nrows, 'rows', boxes, 'boxes')
    return nrows, boxes


def logs():
    main = []
    prices = table('close/prices')
    main.append(logged('close/log', [
        (lambda a, b, c: 4 <= c < 8, prices[:1]),
        (lambda a, b, c: c < 4, prices[1:2]),
        (lambda a, b, c: a < 4 and c < 8, prices[2:])]))
    main.append(logged('close/mixed/log', [
        (lambda a, b, c: c < 5, table('close/mixed/tight')),
        (lambda a, b, c: a < 5 and b >= 3, table('close/mixed/cross'))]))
    prices = table('close/dual/prices')
    small = [prices[j] for j in (0, 1, 4, 6)]
    large = [prices[j] for j in (2, 3, 5, 7)]
    main.append(logged('close/dual/log', [
        (lambda a, b, c: a < 2 and c >= 5, small),
        (lambda a, b, c: 2 <= b < 5 and c >= 5, large),
        (lambda a, b, c: 2 <= a < 5 and c >= 5, large)]))
    main.append(logged('thin/v00', [
        (lambda a, b, c: a < 2 and b >= 3 and c >= 5, table('thin/first'))]))
    for e in range(3):
        main.append(logged('thin/v1' + str(e), [
            (lambda a, b, c: a >= 3 and (a, b, c)[e] >= 5, table('thin/second'))]))
    leaves = lambda a, b, c: a >= 5
    wide = lambda a, b, c: a >= 7
    middle = lambda a, b, c: 4 <= a < 7
    domains = [lambda a, b, c: 2 <= a < 4 and b >= 5, leaves,
               lambda a, b, c: 4 <= a < 7 and b >= 7, wide,
               middle, middle, wide, lambda a, b, c: 4 <= a < 7 and c >= 7]
    tables = [table('bridge/' + k + s) for s in 'ABCD' for k in ['first', 'second']]
    main.append(logged('bridge/all', zip(domains, tables, strict=True)))
    main.append(logged('star/log2', [
        (leaves, table('star/leaves2')),
        (lambda a, b, c: 2 <= a < 5 and c >= 5, table('star/center2'))]))
    main.append(logged('seven32/certificate', [(wide, table('seven32/prices'))]))
    rows, boxes = map(sum, zip(*main))
    assert (rows, boxes) == (166, 6210004)
    print('main cover', rows, 'rows', boxes, 'boxes')
    extra, additional = logged('star/log1', [
        (leaves, table('star/leaves1')),
        (lambda a, b, c: 1 <= a < 5 and c >= 5, table('star/center1'))])
    print('including optional star1', rows + extra, 'rows', boxes + additional, 'boxes')


if __name__ == '__main__':
    ordered()
    logs()
    print('PASS')

