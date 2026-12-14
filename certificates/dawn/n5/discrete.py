"""Exact finite checks for the six-test one-alternative certificate."""
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path
from fractions import Fraction
from functools import lru_cache
import json

assert __debug__
SCALE = 48000
LIMIT = 288530
pairs = list(combinations(range(5), 2))
triples = list(combinations(range(5), 3))

@lru_cache(None)
def groups(case):
    def block(t):
        if case == 'M':
            same = t[:2] in ((0, 1), (2, 3))
            if len(t) == 2:
                return 2 if same else int(4 in t)
            return 2 if 4 not in t else int(same)
        return sum(i < (1 if case == 'Q' else 2) for i in t)
    def partition(items):
        return [[t for t in items if block(t) == k] for k in range(2 if case == 'Q' else 3)]
    E = partition(pairs)
    def orient(t):
        types = {e:block(e) for e in combinations(t, 2)}
        for e, v in types.items():
            if list(types.values()).count(v) == 1:
                return e + tuple(set(t) - set(e))
        assert len(set(types.values())) == 1
        return t
    T = [[orient(t) for t in g] for g in partition(triples)]
    return T, E

def expand(row):
    values = row['coef']
    n = len(values)
    assert all(type(x) is int and abs(x) <= 150000 for x in values)
    assert n in (28, 49, 84, 196)
    dim = 2 if n in (28, 49) else 3
    sym = {28:2, 49:1, 84:3, 196:2}[n]
    def canonical(t):
        return tuple(sorted(t[:sym])) + t[sym:]
    items = list(product(range(7), repeat=dim))
    table = dict(zip((t for t in items if canonical(t) == t), values, strict=True))
    return [table[canonical(t)] for t in items]

def geometry(entry):
    case = entry['case']
    assert case in ('P','M','D','T','Q')
    ds = entry['domains']
    expected = {
        'P': [[4,32],[2,32],ds[-1]], 'M':[[2,32],[2,32],[0,4]],
        'T': [[0,4],[2,32],ds[-1]], 'D':[[0,4],[0,32],[0,2]],
        'Q': [[0,6],[0,32]]}
    assert ds == expected[case]
    if case == 'P':
        assert 0 <= ds[2][0] < ds[2][1] <= 5
    if case == 'T':
        assert 2 <= ds[2][0] < ds[2][1] <= 32
    T, E = groups(case)
    N = len(T)
    parts = entry['parts']
    assert len(parts) == N * (1 + len(entry['gates']))
    def family(i, j):
        return next(k for k, g in enumerate(E) if tuple(sorted((i, j))) in g)
    for j, ts in enumerate(T):
        tri = parts[j]
        for i,k,t in ts:
            x,y = family(i,k),family(i,t)
            assert family(k,t) == y
            assert tri['bounds'] == ds[y] + ds[x]
            assert len(tri['coef']) == (84 if x == y else 196)
            assert tri['coef'][-1] == 0
            if x == y:
                assert tri['price'][0] == tri['price'][1]
            assert tri['mode'] in ({3} if x == y and case == 'Q' else
                                   {0,4} if x == y and case == 'T' else
                                   {0} if x == y else
                                   {1,2} if case == 'P' and j == 2 else {1})
    for j, g in enumerate(parts[N:]):
        assert g['bounds'] == ds[j%N]
        assert len(g['coef']) == (49 if j%N == 1 else 28)
    for j, p in enumerate(parts):
        assert len(p['price']) == (2 if j < N else 3)
        for a in p['price']:
            assert len(a) == 33 and all(type(x) is int and abs(x) <= (300000 if j<N else 150000) for x in a)
        assert type(p['goal']) is int
    return T, E

def transfers(entry,T,E):
    n = len(E)
    T0 = entry['parts'][:n]
    gates = [entry['parts'][i:i+n] for i in range(n,len(entry['parts']),n)]
    f = entry['lam']
    assert len(f) == 33 and sorted(f) == f and all(type(v) is int and v%3 == 0 for v in f)
    if T0[0]['mode'] == 3:
        correction = Fraction(3*f[2]+2*f[4]+f[6],6)
    elif T0[0]['mode'] == 4:
        correction = Fraction(2*f[2]+f[4],3)
    else:
        assert not any(f)
        correction = 0
    assert correction + sum(p['goal'] for p in entry['parts']) <= LIMIT
    for rows in gates:
        assert len({Fraction(q['K'],len(g)) for q,g in zip(rows,E)}) == 1
        assert all(type(q['K']) is int and q['K'] >= 0 for q in rows)
        for t in range(33):
            a = [0]*5
            for g,row in zip(E,rows):
                for e in g:
                    for u,j in enumerate(e):
                        a[j] += Fraction(row['price'][u+1][t],len(g))
            assert not any(a)
    for j, edges in enumerate(E):
        for e in edges:
            for k in range(33):
                credit = sum(Fraction(q[j]['price'][0][k],len(edges)) for q in gates)
                for g,(ts,p) in enumerate(zip(T,T0)):
                    for t in ts:
                        if set(e) <= set(t):
                            idx = int(set(e) == set(t[:2]))
                            x = p['price'][idx][k] - (f[k]//3 if g == 0 else 0)
                            credit -= Fraction(x,len(ts))
                assert credit == 0

def pointwise(entry,T,E):
    n = len(E)
    maps = list(map(expand,entry['parts']))
    def total(bins,blocks,values):
        amount = 0
        for g, price in zip(blocks,values,strict=True):
            assert 12%len(g) == 0
            for t in g:
                k = 0
                for j in t:
                    k = 7*k + bins[j]
                amount += price[k]*(12//len(g))
        return amount
    offset = [n*(j+1) for j in range(len(entry['gates']))]
    for b in product(range(7),repeat=5):
        c = total(b,T,maps[:n])
        w = [total(b,E,maps[t:t+n]) for t in offset]
        for y in range(7):
            r = max([0]+[j for j,z in enumerate(sorted(b+(y,)),1) if z<j])
            value = c + sum(u for u,(s,_,_) in zip(w,entry['gates']) if (y>=abs(s)) == (s>0))
            assert max(1,r)*value >= 12*SCALE*sum(z<r for z in b), (entry['tag'],b,y)

def coverage(entries):
    def points(s):
        v = sorted(set(s))
        return sorted([2*x for x in v]+[x+y for x,y in zip(v,v[1:])])
    for case in 'PMTDQ':
        rows = [e for e in entries if e['case']==case]
        assert rows
        angles = points(([0,5] if case=='P' else [2,32])+[x for e in rows for x in e['domains'][-1]]) if case in 'PT' else [0]
        endpoints = {0,120000}
        for e in rows:
            for s,a,b in e['gates']:
                assert abs(s) in (2,3) and 0 <= a < b <= 120000
                endpoints.update((a,b) if s>0 else (120000-a,120000-b))
        for angle in angles:
            for y,x in combinations_with_replacement(points(endpoints),2):
                def inside(e):
                    if case in 'PT' and not 2*e['domains'][-1][0] <= angle <= 2*e['domains'][-1][1]:
                        return False
                    return all(2*a <= {2:x,3:y,-2:240000-x,-3:240000-y}[s] <= 2*b for s,a,b in e['gates'])
                assert any(map(inside,rows)),(case,angle,x,y)

def inspect(entries):
    for entry in entries:
        T, E = geometry(entry)
        transfers(entry,T,E)
        pointwise(entry,T,E)
        print('PASS',entry['tag'],'states',7**6,flush=True)
    coverage(entries)
    print('PASS coverage, states',7**6*len(entries),'bound',Fraction(LIMIT,120*SCALE),flush=True)

if __name__=='__main__':
    inspect(json.loads(Path(__file__).with_name('prices.json').read_text()))
