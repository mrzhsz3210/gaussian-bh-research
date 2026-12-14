"""Integer checks for the three gate rules in quartet.md. No dependencies."""
from itertools import product

assert __debug__
bins = range(1, 8)
cells = range(1, 7)
baseline = (0, 60, 60, 30, 30, 0, 0, 0)


def fdp(i, j, x, y):
    r = max(k for k in range(7) if
            2*(i <= k) + 2*(j <= k) + (x <= k) + (y <= k) >= k)
    return 120*((i <= r) + (j <= r)) // max(r, 1)


def assigned(i, x):
    return 5*((2*(i == 3)-(i <= 2))*(x <= 3)
              + 2*((i == 3)-(i == 4))*(x >= 5))


def adjustment(rule, i, j, x, y):
    if rule == 'both':
        return assigned(i, x)+min(assigned(j, x), assigned(j, y))
    if rule == 'one':
        return 10*((i == 3)*(min(x,y) <= 3)
                   + ((j == 3)-2*(j <= 2))*(x <= 3)
                   + ((j == 3)-(j == 4))*(x >= 5))
    assert rule == 'neither'
    return 0


def price(rule, i, j):
    return max(fdp(i, j, x, y)-baseline[i]-baseline[j]-adjustment(rule, i, j, x, y)
               for x, y in product(bins, repeat=2)
               if rule != 'neither' or min(x, y) > 3 or max(x, y) <= 4)


# Each row contains m, b, c, then integer multipliers on cumulative
# differences and individual cell differences. It proves (b S - c T)/m.
certs = {
    'both': [
        (1, 0, 2, [(1,5,8),(1,6,38),(2,3,8),(2,4,4),(2,5,16),(2,6,76),
                   (3,4,12),(3,5,16),(3,6,86),(4,5,8),(4,6,84),(5,6,42)], []),
        (1, 42, 0, [(3,6,29),(4,4,1),(5,6,1)],
         [(1,6,1),(2,6,2),(3,3,1),(3,5,1),(4,4,6),(5,3,6),(5,4,8),(5,5,5),(5,6,1)]),
        (3, 136, 0, [(1,6,8),(2,6,16),(3,4,8),(3,6,108),(4,4,16),(5,6,8)],
         [(4,4,24),(5,3,24),(5,4,36)])],
    'one': [
        (1, 0, 2, [(1,4,3),(1,5,5),(1,6,38),(2,4,14),(2,5,6),(2,6,76),
                   (3,2,1),(3,4,12),(3,5,16),(3,6,76),(4,1,4),(4,2,1),
                   (4,5,8),(4,6,84),(5,6,42)], []),
        (1, 42, 0, [(1,6,4),(3,6,32),(5,5,2),(5,6,2)],
         [(2,5,8),(2,6,8),(3,5,8),(5,5,2)]),
        (1, 43, 0, [(1,6,5),(2,6,10),(3,6,43),(4,4,2),(5,5,2),(5,6,3)],
         [(4,3,8),(4,4,8),(5,3,8),(5,4,8)])],
    'neither': [
        (1, 0, 2, [(1,6,38),(2,4,12),(2,5,8),(2,6,76),(3,5,28),
                   (3,6,66),(4,5,8),(4,6,84),(5,6,42)], []),
        (1, 42, 0, [(3,4,6),(3,5,16),(3,6,20)], [(5,5,6),(5,6,2)]),
        (1, 42, 0, [(1,6,6),(2,6,12),(3,4,4),(3,6,50),(4,4,12),(5,5,4),(5,6,2)],
         [(5,3,4),(5,4,8)])]
}

for rule, rows in certs.items():
    w = {(i,j):price(rule,i,j) for i,j in product(bins, repeat=2)}
    assert all(w[i,7] == w[7,i] == 0 for i in bins)
    for region, (m,b,c,cum,single) in enumerate(rows):
        assert m > 0
        d = {(i,j):0 for i,j in product(cells, repeat=2)}
        for i,j,v in cum:
            assert 1 <= j <= 6 and v > 0
            for k in range(1, j+1):
                d[i,k] += -v if region else v
                d[i+1,k] += v if region else -v
        for i,j,v in single:
            assert v > 0 and (region == 1 or (region == 2 and j <= 5 and i+j <= 9))
            d[i+1,j] += v
            d[i,j] -= v
        for i,j in d:
            s = 1-(i <= 3)-(j <= 3)
            assert d[i,j]+d[j,i]+m*(w[i,j]+w[j,i]) <= 2*(b*s-c)
        print('PASS', rule, region, 'm b c', m, b, c)
