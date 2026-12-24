# Gaussian BH Research

**Gaussian Simes tests and the Benjamini–Hochberg false discovery rate**

**Project contributors**  
Zhehan Tan · Di Wu · Xizhi Yang · Jialuo Zhang

[中文说明](README.zh-CN.md) · [Contributions and AI use](CONTRIBUTORS.md) · [Reproduction](REPRODUCING.md) · [Timestamp evidence](record/README.md)

> **Research materials · 24 December 2026 · v1.5.0**
>
> These are AI-assisted working proofs, computational certificates and research software released for scrutiny. The mathematical claims await independent expert review. This release makes no claim of priority, journal acceptance or complete formal verification.

[Current release](https://github.com/mrzhsz3210/gaussian-bh-research/releases/tag/v1.5.0) · [Chinese continuation, 232 pages](https://github.com/mrzhsz3210/gaussian-bh-research/releases/download/v1.5.0/Gaussian-BH-Continuation-zh-CN-v1.5.0.pdf) · [Offline reader](https://github.com/mrzhsz3210/gaussian-bh-research/releases/download/v1.5.0/Gaussian-BH-Reader-zh-CN-v1.5.0.html) · [English papers, v1.4.0](https://github.com/mrzhsz3210/gaussian-bh-research/releases/download/v1.4.0/Gaussian-BH-Papers-v1.4.0.pdf) · [中文技术稿，v1.4.0](https://github.com/mrzhsz3210/gaussian-bh-research/releases/download/v1.4.0/Gaussian-BH-Technical-Note-zh-CN-v1.4.0.pdf) · [Research ZIP](https://github.com/mrzhsz3210/gaussian-bh-research/releases/download/v1.5.0/Gaussian-BH-Research-v1.5.0.zip)

## What changes in v1.5.0

At a nominal 5%, the first possible dimension where a mixture beats every global null is **7 or 8** on these arguments. The [new comparison](continuation/quartets/quadruples.md) gives a strict gap for every dimension from 8 through 84 throughout the interval $0<q\le0.05$. For 84 tests at 5%, a global-null upper bound is 7.242228% and a mixed lower bound is 7.258064%. These are conservative bounds on separate optimizations.

- [Research guide](continuation/README.md) · [中文进展与未决问题](continuation/PROGRESS.zh-CN.md) · [Reproduce the checks](REPRODUCING.md)
- For seven tests at 5%, [six true nulls with all their pairwise correlations at most $\cos(3\pi/16)$](continuation/sixtrue.md) give a mixed FDR below 5.0139264%. An explicit global-null example exceeds 5.01439490%. The unrestricted seven-test question remains open.
- For $K\to\infty$ and $q\downarrow0$ along any path, the [mixed supremum](continuation/sparse.md) has leading term $q\min\{\log K,\log(1/q)\}$. The [global-null excess](continuation/moving.md) has separate asymptotics.

## At a glance

In six one-sided Gaussian tests at nominal level 5%, a mixed configuration can exceed 5%. Yet **one global-null example exceeds every mixed configuration** on the bounds in this collection. All four-through-seven comparisons use the [model of Lyu and Wang](https://arxiv.org/abs/2611.19589v1). True nulls give $\Phi(X_i)$, each signal is a nondecreasing Borel function of its own Gaussian coordinate, and the two sides optimize their correlations separately. Singular matrices are allowed.

|Tests|Comparison with the global-null supremum|Proofs and checks|
|---:|---|---|
|4|The global null is least favorable for all levels. For $0<q\le0.10$ the exact mixed maximum is $15q/16$.|[All levels](research/round2/README.md) · [Short paper](certificates/dawn/tight/FourTests.pdf) · [664 Lean rows](certificates/logs/tables.txt)|
|5|All levels. Strict for $q<5/6$. From $5/6$ a mixed configuration can tie at one.|[Proof](certificates/five.md) · [Gap bounds](certificates/five-gap.md) · [Chinese proof](certificates/night/five.md) · [Slider](certificates/five-demo.html)|
|6|Strict for $0.049879\le q\le0.050134$. The global null is also least favorable for $q\ge0.6235$. The [explicit small-level comparison](continuation/sixlimit/endpoint.md) covers $0<q\le\exp\{-\exp(10^{191})\}$.|[Center](certificates/six.md) · [Interval](certificates/wider.md) · [High](certificates/dawn/high/proof.md) · [Small](certificates/night/small6.md)|
|7|A mixture strictly beats every global null for $0<q\le1.27\cdot10^{-6}$. The global null is least favorable for $q\ge0.68$. The 5% case remains open here.|[New interval](continuation/seven-tiny.md) · [Symmetric example](certificates/seven.md) · [Earlier example](advances/seven-extension.md) · [High levels](certificates/night/finite6/top/proof.md)|
|8 to 84|Strict separation on $0<q\le0.05$. The version with additional positivity, analyticity and pointwise constraints reaches 73 tests.|[8–50](continuation/crossings.md) · [51–60](continuation/through70/incidence.md) · [61–84](continuation/quartets/quadruples.md)|
|All $K\ge8$|The common interval is $0<q\le0.002$ in the general model and $0<q\le0.0018$ with the additional constraints.|[Dimension-free comparison](continuation/bridge.md) · [Original interval](research/next/general/separate.md)|

For seven tests, [two identical signal functions](certificates/seven.md) give strict separation through 0.00012% and a limiting lower bound above 0.00629 for the excess over the global-null supremum divided by the level. The earlier 0.00003% bound used a different signal rule.

The smallest dimension with strict separation at some freely chosen level is **six or seven** on the present proofs. The unrestricted all-level six-test question remains unresolved. [The exact duplicate-pair theorem](pairs/all-levels.md) covers all levels in a particular family.

## Earlier results from v1.4.0

The [proof collection](certificates/README.md) joins earlier and newly supplied proofs with additional calculations. For five tests with $d=\min(q,5/6-q)>0$, the gap between the global-null and mixed suprema is [at least $d/15000$ and at most $12d/5$](certificates/five-gap.md). In particular the gap is at least 0.003 percentage points from 5% to 61.4%.

At $q=0.05$ write $m_6$ for the supremum over mixed configurations and $s_6$ for its global-null counterpart. The central result is
$$
0.05000674928594084519411997<m_6
\le0.05005<0.05014534687<s_6.
$$

- The [received four-null upper bound](certificates/dawn/n4/center.md) was $180223/3600000$. [Six stricter goals](certificates/six.md) lower it to $1001/20000$. The [level interval](certificates/wider.md) extends the received band of $[0.049900,0.050117]$.
- A [full-rank witness](certificates/smooth.md) with two smooth increasing alternatives still has FDR above $0.05000147$. The examples use general monotone signal functions. Ordinary Gaussian shifts are treated separately.
- The supplied four-test table log stopped after 304 rows. All 664 have now been checked from row one, covering 415,000 labelled states. The [earlier 875-row proof](bounds/four-certificate.md) is a separate route. The [audit](certificates/audit.md) identifies which steps still depend on mathematical review.
- [Two-sided mean shifts](certificates/two-sided.md) give a different problem. The low-dimensional arguments cover three tests through 10% and four through 5%. With 203 tests, FDR can exceed 5% at nominal 5%. The [earlier 203-test example](bounds/two-sided-203.md) has a slightly stronger lower bound than the [new parameter choice](certificates/dawn/bridge/proof.md).

## Reading and reproducing

Download the [release ZIP](https://github.com/mrzhsz3210/gaussian-bh-research/releases/download/v1.5.0/Gaussian-BH-Research-v1.5.0.zip), extract it fully and open **index.html**. The [v1.5.0 continuation](continuation/index.html), [earlier bilingual reader](certificates/reader.html), [searchable proof index](certificates/library.html) and [interactive 49-cell example](certificates/six-demo.html) work offline. The proof index includes historical bounds and supporting notes. The table above states the current scope.

- [Reproduction guide](REPRODUCING.md) · [Recorded checks](certificates/logs/replay.txt) · [Input and public timestamps](record/README.md)
- [Research collection](research/next/README.md) · [Review collection](review/README.md) · [Corrections and extensions](advances/README.md) · [Earlier calculations](bounds/README.md) · [Duplicate pairs](pairs/README.md)
- The [asymptotics manuscript](research/next/manuscript.md) studies levels tending to zero while the number of tests can grow. This differs from holding the number of tests fixed.
- Please report suspected errors with the release, document, equation or code location and a reproducible calculation when available.

## The earlier seven-test comparison

The [first set of notes](research/next/seven/repeated.md) isolates a two-pair-plus-singleton configuration and gives an example with FDR $q-6q^2/49$. The [second set](review/paper/seven-short.md) changes the dependence and the alternative thresholds. The two examples share multiplicities but give different comparisons.

For the fixed-correlation witness at $q=10^{-7}$, the reported direct computation gives FDR divided by $q$ of approximately **1.000187015**. A separate argument bounds the same ratio for every global null by **1.0000021**. See [the direct integral](review/extension/direct_seven.py), [the lower bound](review/extension/verify_seven.py) and [the numerical log](review/logs/checks.txt). The moving-correlation argument in the English note is a separate asymptotic proof. The larger v1.1.0 endpoint uses a different parameter set and fresh bounds.

The starting problem is from [Chenxin Lyu and Ruodu Wang, arXiv:2611.19589v1](https://arxiv.org/abs/2611.19589v1). The uniform proof uses [Zijian Wei, arXiv:2611.40273v1](https://arxiv.org/abs/2611.40273v1). The two-sided notes discuss [Dobriban](https://arxiv.org/abs/2607.12208), [Zhang](https://arxiv.org/abs/2611.02513v1) and [Meng](https://hexagonmath.org/2612.00070v1). The source papers retain their own attribution and rights.

## Citation

Zhehan Tan, Di Wu, Xizhi Yang and Jialuo Zhang (project contributors). *Gaussian BH Research. Gaussian Simes tests and the Benjamini–Hochberg false discovery rate*. Research materials, v1.5.0, 24 December 2026. [Version record](https://github.com/mrzhsz3210/gaussian-bh-research/releases/tag/v1.5.0).

Use the version and commit when citing computations. The [citation file](CITATION.cff) describes this research bundle. Individual manuscript bylines are separate decisions.
