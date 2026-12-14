# Four, five and six tests, and explicit shifted examples

**Working results · v1.2.0 · 14 December 2026**

Zhehan Tan · Di Wu · Xizhi Yang · Jialuo Zhang · Project contributors

[中文导读](README.zh-CN.md) · [Offline reader](reader.html) · [Reproduction](../REPRODUCING.md) · [Project credit and AI use](../CONTRIBUTORS.md)

These are computer-assisted working arguments for external review. Generative AI contributed substantially to the constructions, proofs, code and exposition. A successful program checks specific inequalities. The mathematical reductions, analytic estimates and implementation still require expert scrutiny.

## One-sided Gaussian tests

The question of [Lyu and Wang](https://arxiv.org/abs/2611.19589v1) compares the mixed false discovery rate with the supremum over all global-null correlation matrices. We allow the two sides to optimize separately. Each alternative is a nondecreasing Borel function of its own Gaussian coordinate unless a narrower model is specified.

| Tests | Scope verified by the present arguments | Evidence |
|---|---|---|
| 4 | For $0<q\le0.10$, the sharp supremum over configurations with at least one false null is $15q/16$. | [Argument](four.md) · [continuous certificate](four-certificate.md) · [prices](prices.json) |
| 5 | For $0<q\le0.050175$ every mixed configuration has FDR below $q$. The global null is least favorable. | [Full interval](five-range.md) · [range data](prices-five-range.json) |
| 5 | At 5%, four true nulls and one signal give FDR below 0.04995. With at least one false null the mixed bound is 0.04999. | [Separate fixed-level proof](five.md) · [prices](prices-five.json) · [three-null replay](check_three.py) |
| 6 | For $0.049900\le q\le0.050117$ a feasible global null exceeds $q+0.000144$. With at most three true nulls FDR is below $q$. | [Global null](six-null.md) · [mixed bound](six-three.md) · [prices](prices-six-three.json) |
| 20 and 27 | One ordinary mean shift suffices to beat every global null at the specified small levels. The example with 27 tests uses $q=10^{-6}$. | [Proof and parameters](small-level.md) · [finite example](check_27.py) |

The previous [seven-test comparison](../advances/seven-extension.md) and [result for every $K\ge45$](../advances/one-signal.md) have different quantifiers. The examples at 20 and 27 do not assert a theorem for every intervening dimension. The numerical cutoffs are sufficient conditions.

## Two-sided shifted Gaussians

All p-values here are $2\bar\Phi(|T_i|)$ with unit normal marginal variances. We ask whether FDR can exceed the nominal level.

- At $q=0.05$ and $K=4$, the [mixed configurations](folded-four.md) obey the nominal bound. A separate [price file](prices-folded.json) covers the case of three true nulls. The all-null case for $K=4$ is outside that proof.
- At $K=43$ the [one-signal family](small-level.md) gives an excess for every level in an extremely small explicit interval.
- At $K=203$ and $q=0.05$, two nonzero means and a positive definite covariance give [FDR above 0.050001](two-sided-203.md). See the [primary log](logs/two-sided-203.txt) and [second grid](logs/two-sided-203-fine.txt).

The lower endpoint 4 of the bracket $4\le K^*(0.05)\le203$ uses earlier work of [Zhang](https://arxiv.org/abs/2611.02513v1) and [Meng](https://hexagonmath.org/2612.00070v1). Meng reports 220 tests with two signals at the same level. See also [Dobriban](https://arxiv.org/abs/2607.12208) for an earlier large-dimensional result. No priority or minimality claim is made.

## Evidence and limitations

The new input was a supplied research brief with a rendered ten-page four-test paper and progress summaries. The underlying research archive, individual four-test price rows and other full proofs were unavailable to this review. We use the statement and main ideas in the four-test preview, with attribution in [the proof](four.md). The 875 integer-price records are newly computed. The original report listed 664. Checking its seven summary maxima is only an arithmetic consistency check. The displayed summary, raw correspondence and preview images are not included in this distribution.

For five tests we independently constructed four-null prices using the four-test method and combined them with the earlier [three-null work](../research/next/five/finite.md). For six tests we checked both decimal choices of the common correlation, built a band lower bound and reconstructed an upper bound for three or fewer true nulls. The shared brief's upper bounds for four or five true nulls among six still lack a complete supporting calculation here.

We have not verified the reported five-test comparison at all intermediate levels, the stronger unrestricted six-test claims, the full two-sided four-test global-null claim, the proposed lower endpoint 5 for the two-sided problem at 5%, or any extra formalization mentioned only in summaries. The original [formalization scope](../research/next/lean/README.md) is unchanged.

## How the numbers are checked

[The calculation note](calculation.md) derives the last-crossing identities and the Fourier and analytic quadrature bounds. [The finite tests](check_cells.py) use labelled assignments with rational masses, including signed examples. The grid calculations use python-flint. The [price checker](check_prices.py) tests all labelled cells and all elementary moves before interval bounds are applied. None of these verifiers needs the optimization programs used to search for prices. The data replace those untrusted search steps.

From the repository root, after following the [environment instructions](../REPRODUCING.md), run

~~~sh
python -B bounds/run.py --quick
python -B bounds/run.py --jobs 3
~~~

The second command includes the fine runs and the older three-null level sweeps. For the refined four- and five-test tables the code increases the angular subdivision parameter from 1024 to 1536, the number of short panels per dyadic interval from 16 to 32, and the Gaussian order from four to six, while retaining the conservative degree-seven bound. It uses 160 bits, double the matched grid counts or half the fixed-level cut tolerance. See [four tests](logs/prices-fine.txt), [five at 5%](logs/five-fine.txt) and [five over the range](logs/five-range-fine.txt). These runs share mathematical reductions and software.
