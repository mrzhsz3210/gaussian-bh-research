# Release history

## v1.2.0 · 14 December 2026

[Release](https://github.com/mrzhsz3210/gaussian-bh-research/releases/tag/v1.2.0) · [Evidence](bounds/README.md) · [中文导读](bounds/README.zh-CN.md)

- Reconstruct the sharp four-test mixed value for levels through 10% with 875 fresh integer rows, including an equality analysis and separate near-diagonal check.
- Cover five one-sided tests from zero (excluded) through 5.0175%. Verify the 5% level independently with separate four-null prices and an exact-level replay of the three-null tables.
- Verify a six-test global-null lower bound and the upper bound for at most three true nulls throughout 4.9900% to 5.0117%. Keep the two missing mixed cases explicit.
- Supply ordinary single-shift examples at 20, 27 and 43 tests. For two-sided tests at 5%, prove a bound for the four-test mixed case and give a positive definite counterexample with 203 tests.
- Add 112-bit and 160-bit rechecks where documented, finite state tests, full price data and a new bilingual reader. Retain the earlier release manifests and signed receipts. No source ZIP from the new report or further Lean development is included.

## v1.1.0 · 14 December 2026

[Release](https://github.com/mrzhsz3210/gaussian-bh-research/releases/tag/v1.1.0) · [Evidence map](advances/README.md) · [中文导读](advances/README.zh-CN.md)

- Extend the seven-test working proof from $10^{-7}$ to $3\times10^{-7}$. Keep the stronger margin up to $2.5\times10^{-7}$ and distinguish the two endpoints from the asymptotic comparison.
- Add a one-signal Gaussian mean-shift construction for $K\ge45$ with a level-dependent mean and explicit range. Include the bounded-mean limitation.
- Verify a five-test all-null benchmark by a Fourier identity and two rigorous grid bounds. Add sufficient conditions for weakly and strongly correlated five-test configurations, the clipped eight-test example, regularization and supporting results.
- Correct a missing linear term in the radial chord reconstruction in two.py. At $(1,2,4,2)$ the earlier bound $1/2$ was too low. The corrected value is $3/5$. All 5,408 knots used to check 247 distinct calls now pass, with 29 changed bounds. Both affected comparison suites still pass.
- Supply the missing conditional-monotonicity argument in Section 31, equation (8). The original twenty-page PDF is retained for citation. Its correction appears in the updated text and the new Chinese supplement.
- Rerun the numerical workflows and the existing eight Lean modules. The scope of the formal development is unchanged. No all-level five-test claim or unrestricted six-test small-level claim is added.

## v1.0.0 · 13 December 2026

[First release](https://github.com/mrzhsz3210/gaussian-bh-research/releases/tag/v1.0.0) · [Archived revision](https://archive.softwareheritage.org/swh:1:rev:f07d52bab9391e3cff35862a14c5c44f761d171b/)

Initial research and review collections, including the four-test computer-assisted argument, dimension-uniform asymptotics, partial five- and six-test results, seven-test separation up to $10^{-7}$ and the selected Lean lemmas. The signed manifests and tag for the first release remain available unchanged.
