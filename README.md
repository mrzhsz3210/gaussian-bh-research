# Gaussian BH Research

**Gaussian Simes tests and the Benjamini–Hochberg false discovery rate**

**Project contributors**  
Zhehan Tan · Di Wu · Xizhi Yang · Jialuo Zhang

[中文说明](README.zh-CN.md) · [Contributions and AI use](CONTRIBUTORS.md) · [Reproduction](REPRODUCING.md) · [Timestamp evidence](record/README.md)

> **Research materials · 13 December 2026 · v1.0.0**  
> These are AI-assisted working proofs, computational certificates and research software released for scrutiny. The mathematical claims await independent expert review. This release makes no claim of priority, journal acceptance or complete formal verification.

## Two questions

**1. What happens as the level tends to zero if the number of tests can grow?**  
The [uniform asymptotics manuscript](research/next/manuscript.md) proposes a dimension-uniform first-order bound for Gaussian Simes tests, a harmonic asymptotic with unrestricted alternatives, and sharp leading growth of order $q\log(1/q)$ for the worst-case BH false discovery rate under coordinatewise monotone alternatives. The last construction uses step functions. Its scope does not extend automatically to Gaussian mean shifts.

**2. In a fixed dimension, can a mixture of nulls and alternatives be worse than every global null?**  
Write $s_K(q)$ for the supremum of the global-null rejection probability and $f_K(q)$ for the largest FDR over all configurations. Correlation matrices can be optimized separately. A mixed FDR above $q$ alone cannot settle this comparison.

| Tests | Claim in the working materials | Where to check it |
|---|---|---|
| 4 | Computer-assisted argument for equality at every level in $(0,1)$ | [Proof](research/round2/README.md) · [Second implementation](research/next/audit/audit.md) |
| 5 | Equality for sufficiently small levels, and for $q\ge0.614$. The full 5% question remains open here. | [Small levels](research/next/general/one5.md) · [Three true nulls](research/next/five/finite.md) |
| 6 | Partial ranges, including a small-level result for a fixed true-null covariance and a high-level certificate for $q\ge0.645$ | [Technical note, pp. 16–20](review/paper/BH-proof.pdf) · [High-level check](review/extension/verify_high.py) |
| 7 | A proposed rank-two counterexample for $0<q\le10^{-7}$. This does not settle the general case at 5%. | [English proof](review/paper/seven-short.md) · [Finite range, pp. 2–5 and 15](review/paper/BH-proof.pdf) |
| 8 and above | Strict separation on the common interval $0<q\le1/2500$ | [Construction](research/next/general/highdim.md) · [Uniform interval](research/next/general/separate.md) |

These are sufficient ranges. Neither the lowest dimension of separation nor all transition levels are claimed.

## The seven-test comparison

The [first set of notes](research/next/seven/repeated.md) isolates a two-pair-plus-singleton configuration and gives an example with FDR $q-6q^2/49$. The [second set](review/paper/seven-short.md) changes the dependence and the alternative thresholds. The two examples share multiplicities but give different comparisons.

For the fixed-correlation witness at $q=10^{-7}$, the reported direct computation gives FDR divided by $q$ of approximately **1.000187015**. A separate argument bounds the same ratio for every global null by **1.0000021**. See [the direct integral](review/extension/direct_seven.py), [the lower bound](review/extension/verify_seven.py) and [the numerical log](review/logs/checks.txt). The moving-correlation argument in the English note is a separate asymptotic proof.

## Reading and reproducing

- The [research collection](research/next/README.md) contains the first manuscript, the four-test proof, wider-dimensional analysis, code, logs and selected Lean lemmas.
- The [review collection](review/README.md) contains the second set of arguments, including the seven-test witness, independent computations and restricted positive results.
- For offline reading, download the tagged research bundle and open **index.html**. The complete source and all certificates remain accessible without a website.
- Please report a suspected error with the release identifier, document, equation or code location and a reproducible calculation when available.

The starting problem is from [Chenxin Lyu and Ruodu Wang, arXiv:2611.19589v1](https://arxiv.org/abs/2611.19589v1). The uniform proof uses [Zijian Wei, arXiv:2611.40273v1](https://arxiv.org/abs/2611.40273v1). The source papers retain their own attribution and rights.

## Citation

Zhehan Tan, Di Wu, Xizhi Yang and Jialuo Zhang (project contributors). *Gaussian BH Research. Gaussian Simes tests and the Benjamini–Hochberg false discovery rate*. Research materials, v1.0.0, 13 December 2026. [Version record](https://github.com/mrzhsz3210/gaussian-bh-research/releases/tag/v1.0.0).

Use the version and commit when citing computations. The [citation file](CITATION.cff) describes this research bundle. Individual manuscript bylines are separate decisions.
