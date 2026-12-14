# Six tests with two pairs of identical true p-values

[中文导读](README.zh-CN.md) · [Offline reader](reader.html) · [Reproduction](../REPRODUCING.md) · [Credit and AI use](../CONTRIBUTORS.md)

These are computer-assisted arguments for independent review. This supplement addresses six one-sided Gaussian tests with four true nulls. The remaining two p-values are arbitrary nondecreasing Borel functions of their own Gaussian coordinates. Correlation matrices may be singular.

## Main results

- **Exact pairs at every level.** For true p-values $U,U,V,V$, the false discovery rate is at most the supremum of the six-test all-null rejection probability for every $0<q<1$. The correlation between the two pair directions is unrestricted. Read [the switch argument](pairs.md) before [the all-level comparison](all-levels.md).
- **Two nearly coincident pairs.** For $0.049900\le q\le0.050117$ and both within-pair correlations at least $0.999999$, the mixed rate is below $q+0.000136$. A [previous global-null witness](../bounds/six-null.md) exceeds $q+0.000144$. With exact duplicates the upper bound improves to $6.0042q/6$.
- **Remaining cases.** The proof does not give general upper bounds at 5% for four or five true nulls. Whether six tests allow separation at some level remains unsettled here.

## Checks

| Computation | Code | Logs |
|---|---|---|
| Direct rank counts and switch tests | [Finite audit](audit.py) | [117,649 cells and 25,921 path pairs](logs/audit.txt) |
| Exact and nearly coincident pairs near 5% | [Band checker](paired6.py) | [112 bits](logs/band.txt) · [160 bits](logs/band-fine.txt) |
| Initial interval through 1% | [Initial checker](initial.py) | [112 bits](logs/initial.txt) · [160 bits](logs/initial-fine.txt) |
| Middle interval through two thirds | [Level sweep](middle.py) | [112 bits](logs/middle.txt) · [160 bits](logs/middle-fine.txt) |

The [shared price checks](pair_tools.py) use exact finite comparisons. Angular enclosures reuse [the earlier bivariate integrals](../bounds/curves.py). Run `python -B pairs/run.py` from the root to reproduce these seven calculations. The [global-null lower bound](../bounds/check_six_band.py) has its own check.

## Provenance

The exact-pair result was reported in a project brief. We reconstructed a proof without access to that source archive, then estimated the cost of imperfect duplication. Generative AI contributed to the mathematical arguments, code and verification. The two numerical resolutions share reductions and software. No priority, peer review or complete formal verification is claimed.
