# Gaussian BH Research

**Gaussian Simes tests and the Benjamini–Hochberg false discovery rate**

**Project contributors**  
Zhehan Tan · Di Wu · Xizhi Yang · Jialuo Zhang

[中文说明](README.zh-CN.md) · [Contributions and AI use](CONTRIBUTORS.md) · [Reproduction](REPRODUCING.md) · [Timestamp evidence](record/README.md)

> **Research materials · 14 December 2026 · v1.3.0**
>
> These are AI-assisted working proofs, computational certificates and research software released for scrutiny. The mathematical claims await independent expert review. This release makes no claim of priority, journal acceptance or complete formal verification.

## New in v1.3.0 · Six tests with duplicate pairs

With four true p-values $U,U,V,V$ and two coordinatewise nondecreasing alternatives, the mixed false discovery rate cannot exceed the six-test global-null supremum at **any** level $0<q<1$. The two pair directions may have any correlation. At 5% the bound for this class is below 5.0035%. A second estimate permits within-pair correlations of at least 0.999999 over the band from 4.9900% to 5.0117%.

This is a result for a specific family. The general six-test comparison at 5% still requires upper bounds with four or five true nulls. Read the [scope and checks](pairs/README.md), [5% argument](pairs/pairs.md), [all-level proof](pairs/all-levels.md) or [中文补篇](pairs/README.zh-CN.md).

## Results from v1.2.0

- **Four one-sided tests.** For $0<q\le0.10$ the sharp mixed supremum is $15q/16$. A [reconstructed proof](bounds/four.md) and [875 new price records](bounds/four-certificate.md) include singular correlations and equality conditions.
- **Five one-sided tests.** The global null is least favorable throughout [$0<q\le0.050175$](bounds/five-range.md). A [separate 5% calculation](bounds/five.md) bounds the mixed FDR by 0.04999. A feasible global null exceeds 0.05014617. The all-level report remains unverified here.
- **Six one-sided tests.** On $0.049900\le q\le0.050117$, a [global-null example](bounds/six-null.md) beats $q+0.000144$, and [three or fewer true nulls](bounds/six-three.md) give FDR below $q$. The [pair supplement](pairs/README.md) now covers some four-null configurations.
- **Two-sided tests.** At 5%, [203 tests with two ordinary shifts](bounds/two-sided-203.md) yield FDR above 0.050001 with positive definite covariance. [Four tests with at least one signal](bounds/folded-four.md) obey the nominal bound. The all-null four-test case is outside that proof.
- **One shifted normal.** [Explicit examples](bounds/small-level.md) address 27 one-sided tests at $10^{-6}$ and 20 one-sided or 43 two-sided tests at much smaller levels.

[Earlier proofs and limits](bounds/README.md) · [中文导读](bounds/README.zh-CN.md) · [Earlier seven-test extension and corrections](advances/README.md) · [Release downloads](https://github.com/mrzhsz3210/gaussian-bh-research/releases/tag/v1.3.0)

## Two questions

**1. What happens as the level tends to zero if the number of tests can grow?**  
The [uniform asymptotics manuscript](research/next/manuscript.md) proposes a dimension-uniform first-order bound for Gaussian Simes tests, a harmonic asymptotic with unrestricted alternatives, and sharp leading growth of order $q\log(1/q)$ for the worst-case BH false discovery rate under coordinatewise monotone alternatives. The last construction uses step functions. Its scope does not extend automatically to Gaussian mean shifts.

**2. In a fixed dimension, can a mixture of nulls and alternatives be worse than every global null?**  
Write $s_K(q)$ for the supremum of the global-null rejection probability and $f_K(q)$ for the largest FDR over all configurations. Correlation matrices can be optimized separately. A mixed FDR above $q$ alone cannot settle this comparison.

| Tests | Claim in the working materials | Where to check it |
|---|---|---|
| 4 | Computer-assisted argument for equality at every level in $(0,1)$ | [Proof](research/round2/README.md) · [Second implementation](research/next/audit/audit.md) |
| 5 | Equality for $0<q\le0.050175$ and for $q\ge0.614$ | [Lower range](bounds/five-range.md) · [Upper range](research/next/large/proof.md) |
| 6 | Partial ranges, including a small-level result for a fixed true-null covariance and a high-level certificate for $q\ge0.645$ | [Paired case at every level](pairs/all-levels.md) · [Partial 5% comparison](bounds/six-three.md) · [High-level check](review/extension/verify_high.py) |
| 7 | Strict separation for $0<q\le3\times10^{-7}$ and equality for $q\ge0.696$. The 5% question remains open here. | [New proof](advances/seven-extension.md) · [Original asymptotic proof](review/paper/seven-short.md) |
| 8 and above | Strict separation on the common interval $0<q\le1/2500$ in the general monotone model | [Construction](research/next/general/highdim.md) · [Uniform interval](research/next/general/separate.md) |

These are sufficient ranges. Neither the lowest dimension of separation nor all transition levels are claimed.

## The earlier seven-test comparison

The [first set of notes](research/next/seven/repeated.md) isolates a two-pair-plus-singleton configuration and gives an example with FDR $q-6q^2/49$. The [second set](review/paper/seven-short.md) changes the dependence and the alternative thresholds. The two examples share multiplicities but give different comparisons.

For the fixed-correlation witness at $q=10^{-7}$, the reported direct computation gives FDR divided by $q$ of approximately **1.000187015**. A separate argument bounds the same ratio for every global null by **1.0000021**. See [the direct integral](review/extension/direct_seven.py), [the lower bound](review/extension/verify_seven.py) and [the numerical log](review/logs/checks.txt). The moving-correlation argument in the English note is a separate asymptotic proof. The larger v1.1.0 endpoint uses a different parameter set and fresh bounds.

## Reading and reproducing

- The [research collection](research/next/README.md) contains the first manuscript, the four-test proof, wider-dimensional analysis, code, logs and selected Lean lemmas.
- The [review collection](review/README.md) contains the second set of arguments, including the seven-test witness, independent computations and restricted positive results.
- For offline reading, download the tagged research bundle and open **index.html**. The [interactive four-test example](bounds/four-demo.html) is available in Chinese. The [pair reader](pairs/reader.html) and [v1.2.0 reader](bounds/reader.html) contain the new and earlier chapters. The [v1.1.0 reader](advances/reader.html) retains the earlier scope. The complete source and all certificates remain accessible without a website.
- Please report a suspected error with the release identifier, document, equation or code location and a reproducible calculation when available.

The starting problem is from [Chenxin Lyu and Ruodu Wang, arXiv:2611.19589v1](https://arxiv.org/abs/2611.19589v1). The uniform proof uses [Zijian Wei, arXiv:2611.40273v1](https://arxiv.org/abs/2611.40273v1). The two-sided notes discuss [Dobriban](https://arxiv.org/abs/2607.12208), [Zhang](https://arxiv.org/abs/2611.02513v1) and [Meng](https://hexagonmath.org/2612.00070v1). The source papers retain their own attribution and rights.

## Citation

Zhehan Tan, Di Wu, Xizhi Yang and Jialuo Zhang (project contributors). *Gaussian BH Research. Gaussian Simes tests and the Benjamini–Hochberg false discovery rate*. Research materials, v1.3.0, 14 December 2026. [Version record](https://github.com/mrzhsz3210/gaussian-bh-research/releases/tag/v1.3.0).

Use the version and commit when citing computations. The [citation file](CITATION.cff) describes this research bundle. Individual manuscript bylines are separate decisions.
