# What changed in v1.1.0

**Project contributors**  
Zhehan Tan · Di Wu · Xizhi Yang · Jialuo Zhang

14 December 2026 · Working research materials · [中文导读](README.zh-CN.md) · [Disclosure](../CONTRIBUTORS.md)

## Reconstructed and checked results

| Result | Evidence in this version | Boundary |
|---|---|---|
| Seven tests, $0<q\le 3\times10^{-7}$ | [New interval argument](seven-extension.md), [two integral evaluations](logs/endpoints.txt), [earlier regularity proof](seven-regularity.md) | The larger endpoint uses $x_q>4.9$ and a weaker margin. The full 5% question remains unsettled here. |
| One ordinary Gaussian location shift, $K\ge45$ | [English proof](one-signal.md), [longer Chinese proof](normal-shift.md), [received arithmetic](logs/received.txt) | A sufficient small-level range. The signal size can vary with the level. The example does not give a minimum dimension. |
| A five-test global-null example at $q=0.05$ | [Fourier reduction](five-null.md), [two grids and exact polynomial check](logs/five-null.txt) | The admissible matrix has all off-diagonal entries $-1/7$. Its value is a lower bound for the global-null maximum. |
| Five tests at 5% with either weak or near-perfect null correlations | [Analytic inequalities](../supplement/five_extension.md), [exact checks](../supplement/logs/check_five.txt) | All pairs must meet the same hypothesis. No unrestricted mixed upper bound is deduced. |
| Six tests, reduced two-pair case | [Corrected Section 31](../review/paper/notes.md), [343 bin checks](logs/six-bins.txt) | The missing extension to $6h$ follows by monotonicity. The covariance restrictions in Section 27 remain. |
| Auxiliary seven-test affine upper bound | [Corrected code](../research/next/seven/two.py), [proof](../research/next/seven/two.md), [regression log](logs/affine.txt) | 29 of 247 distinct calls change. The two affected comparison suites still pass. |
| Further supporting material | [Regularization, constrained eight-test example and auxiliary lemmas](../supplement/README.md), [two-sided bound](two-sided.md) | Statements at different levels or in different models cannot be combined without checking the assumptions. |

## A concrete correction

For $F(x)=c_0+c_\infty x+\sum_j c_j\min(x,x_j)$, a line of prescribed slope $c_\infty$ above all the chords needs intercept $\max_x(F(x)-c_\infty x)$ over the knots. The first release omitted the linear term when reconstructing $F$, then subtracted it again. For $(a,b,r,v)=(1,2,4,2)$ the old envelope was $1/2$ at $x=1$ while the profile there is $3/5$.

The [checker](check_affine.py) records the actual call sets in the two- and three-alternative programs and compares the corrected value with the radial profile at 5,408 original rational knots. The suites of 252 and 617 comparisons pass after correction. The two values used in the unequal-group program are unchanged. The four-test verifier and the seven-test counterexamples do not call this function. The unchanged aggregate logs alone would have missed the defect.

## Evidence and limits

The source material for this update consists of two shared research summaries and an integrated working archive. The public edition includes selected, edited mathematical notes, programs and fresh logs. It does not reproduce chat transcripts, private paths, the nested historical archives or the upstream article. The supplied archive contains 288 files. All 283 sibling entries in its root manifest matched. Four later review files were outside that list. We separately recorded their digests in the [input record](../record/supplement-input.json) and rechecked their mathematical content. The reconstructed public v1.0.0 archive in the supplied material matched the original published ZIP byte for byte.

The $2.5\times10^{-7}$ seven-test proof, the one-shift example, the correction to the affine routine, and the conditional monotonicity observation are drawn from the integrated archive. The $3\times10^{-7}$ target and the five-null matrix were identified in a separate progress summary. This edition supplies its own derivations for them. Agreement on these facts does not authenticate the other reported computations. The generated checks, translations and edits received substantial AI assistance.

**Claims not adopted in this release.** The progress summary also described a five-test all-level theorem, a six-test small-level theorem uniform over moving correlations, lower high-level thresholds of 0.63 and 0.68, geometric saturation thresholds, more Lean results and a sharper joint growth law. The supporting calculation files or complete arguments for these claims were not in the supplied package. The comparisons here retain the previous certified ranges where no replacement is established. In particular the five-test global-null benchmark cannot by itself certify all four-null, one-signal configurations.

## Reproduction

Run [run.py](run.py) from a clean Python environment as described in [REPRODUCING.md](../REPRODUCING.md). The arithmetic relies on stated identities and analytic inequalities. Integration checks share the Arb library. The four-test programs share mathematical reductions. Neither the numerical checks nor the Lean subset constitute an external peer review of the complete results.
