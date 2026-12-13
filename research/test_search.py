"""Deterministic checks for the four-test search and the BH reference models."""
import unittest
from fractions import Fraction as F
from itertools import combinations_with_replacement, product

import numpy as np
from scipy.special import ndtr, ndtri

import search


def bh(p, n, q):
    """Direct BH, with the first n coordinates true. Return the exact FDP."""
    r = max([0] + [i for i, x in enumerate(sorted(p), 1) if x <= i*q/len(p)])
    return F(sum(int(x <= r*q/len(p)) for x in p[:n]), max(1, r))


class SearchChecks(unittest.TestCase):
    def test_reduction_at_thresholds_and_ties(self):
        q = F(1, 2)
        grid = [F(i, 16) for i in range(10)] + [F(1)]
        triples = list(combinations_with_replacement(grid, 3))
        b, s = search.true_events(np.array(triples, dtype=float) / float(q))
        for p, baseline, k in zip(triples, b, s):
            k = int(k)
            for alt in grid:
                fdp = F(k, k+1) if alt <= (k+1)*q/4 else F(int(baseline))
                self.assertEqual(fdp, bh((*p, alt), 3, q), (p, alt))

    def test_cut_optimizer_against_brute_force(self):
        q = 0.5
        rng = np.random.default_rng(19589)
        for _ in range(12):
            p = np.sort(rng.integers(0, 11, (14, 3)) / 16, axis=1)
            y = rng.integers(-2, 3, len(p)).astype(float)  # repeated latent values
            w = rng.integers(1, 9, len(p)) / 64
            b, s = search.true_events(p / q)
            score, cuts = search.optimize(y, w, b, s)

            def direct(c):
                # The first grid level passed by the alternative realizes its p-value.
                alts = [next((r*q/4 for r, u in enumerate(c, 2) if v <= u), 1)
                        for v in ndtr(y)]
                return sum(wi*float(bh((*t, a), 3, q)) for t, a, wi in zip(p, alts, w))

            levels = [0, *ndtr(np.unique(y))]
            best = max(direct(c) for c in combinations_with_replacement(levels, 3))
            self.assertEqual(cuts, sorted(cuts))
            self.assertAlmostEqual(score, best)
            self.assertAlmostEqual(direct(cuts), best)

    def test_conditioning_and_overlap_weights(self):
        # In two dimensions, condition along v and integrate over the perpendicular.
        rows = np.array([[.6, .8], [-.8, .6], [1., 0.], [0., 1.]])
        cube = np.array(list(product([.2, .7], [.25, .75])))
        q = .3
        p, y, w = search.tail_sample(rows, q, cube, 3)
        for i, v in enumerate(rows[:3]):
            z = np.outer(ndtri(q*cube[:, 0]), v)
            z += np.outer(ndtri(cube[:, 1]), [-v[1], v[0]])
            raw = ndtr(z @ rows[:3].T) / q
            weights = 1 / ((raw <= 1).sum(axis=1) * len(cube))
            start = i * len(cube)
            part = slice(start, start + len(cube))
            actual = np.column_stack((p[part], y[part], w[part]))
            ref = np.column_stack((np.sort(raw, axis=1), z[:, 1], weights))
            # A reflection can reverse the order of the two residuals.
            np.testing.assert_allclose(actual[actual[:, 3].argsort()],
                                       ref[ref[:, 3].argsort()], atol=1e-13)

    def test_independence(self):
        # At q=1/2 every BH threshold is a cell edge. Product quadrature is exact.
        cube = np.array(list(product((np.arange(8) + .5)/8, repeat=4)))
        for n in (3, 4):
            _, _, w = search.tail_sample(np.eye(4), .5, cube, n)
            self.assertAlmostEqual(w.sum(), (1 - .5**n) / .5)
        self.assertAlmostEqual(search.evaluate(np.eye(4), .5, cube, False)[0], 1.)
        for cuts in ([0., 0., 0.], [.125, .375, .875], [1., 1., 1.]):
            value, _ = search.evaluate(np.eye(4), .5, cube, True, cuts)
            self.assertAlmostEqual(value, .75)

    def test_rank_one(self):
        cube = ((np.arange(64) + .5)/64)[:, None]
        for q in (.25, .05, 1e-8):
            rows = np.array([[1.], [1.], [1.], [-1.]])
            value, cuts = search.evaluate(rows, q, cube, True)
            self.assertAlmostEqual(value, 15/16)
            self.assertAlmostEqual(search.evaluate(rows, q, cube, True, cuts)[0], 15/16)
            self.assertAlmostEqual(search.evaluate(np.ones((4, 1)), q, cube, False)[0], 1.)
        # At q=2/3 the two opposite pairs cover the entire probability space.
        pairs = np.array([[1.], [1.], [-1.], [-1.]])
        self.assertAlmostEqual(search.evaluate(pairs, 2/3, cube, False)[0], 1.5)

    def test_eight_test_construction(self):
        # Lyu and Wang, Proposition 6.1. Use rational arithmetic on all breakpoints.
        for q in (F(1, 20), F(2, 5)):
            h = q / 8
            level = 9*h/2
            edges = sorted({x for i in range(9) for x in (i*h, 1-i*h)})
            fdr = F(0)
            for left, right in zip(edges, edges[1:]):
                u = (left+right)/2
                p = [u]*3 + [1-u]*3 + [1 if u <= 3*h else level,
                                         1 if u >= 1-3*h else level]
                fdr += (right-left) * bh(p, 6, q)
            self.assertEqual(fdr, 21*q/20)

    def test_rank_one_extension(self):
        # Independently optimize one monotone alternative on the common partition.
        for k in range(1, 81):
            q = F(k, 120)
            h = q/4
            edges = sorted({x for i in range(5) for x in (i*h, 1-i*h)})
            split = 3*h + F(2, 3)*(min(3*h, 1-q)-2*h) + F(3, 4)*max(2*q-1, 0)
            for same, expected in [(True, 15*q/16), (False, split)]:
                scores = []
                for left, right in zip(edges, edges[1:]):
                    u = (left+right)/2
                    p = [u, u, u if same else 1-u]
                    scores.append([(right-left)*bh([*p, a], 3, q)
                                   for a in (0, 2*h, 3*h, 4*h, 1)])
                def maximum(sequence):
                    values = [F(0)]*5
                    for row in sequence:
                        values = [v+max(values[:i+1]) for i, v in enumerate(row)]
                    return max(values)
                self.assertEqual(max(maximum(scores), maximum(reversed(scores))), expected)


if __name__ == "__main__":
    unittest.main()
