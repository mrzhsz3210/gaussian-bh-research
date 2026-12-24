# Gaussian BH continuation · v1.5.0

**Research draft · 24 December 2026.** This collection builds on [v1.4.0](https://github.com/mrzhsz3210/gaussian-bh-research/releases/tag/v1.4.0). The mathematical claims await independent review. OpenAI Codex contributed extensively to the derivations, searches, code, verification and writing.

Project contributors in family-name order are Zhehan Tan · Di Wu · Xizhi Yang · Jialuo Zhang. The credit line refers to the project. Individual paper authorship remains open.

[中文导读](README.zh-CN.md) · [Offline reader](index.html) · [Chinese technical note](Gaussian-BH-Continuation-zh-CN.pdf)

## Question and results

Use the [one-sided model of Lyu and Wang](https://arxiv.org/abs/2611.19589). True nulls are uniform transforms of jointly standard Gaussian coordinates. Each signal is a nondecreasing Borel function of its own Gaussian coordinate. Write $s_K(q)$ for the worst global-null FDR, $f_{n,K}(q)$ for the worst FDR with $n$ true nulls, and $f_K(q)$ for the largest over $n$. The matrices may differ in the two optimizations.

* For six tests, the [explicit endpoint](sixlimit/endpoint.md) quantifies the earlier small-level comparison on $0<q\le\exp\{-\exp(10^{191})\}$. The cutoff is too small for practical use. The all-level question remains open.
* For seven tests at 5% with six true nulls, a [three-coordinate comparison](sixtrue.md) gives FDR below 5.0139264% when all true-null correlations are at most $\cos(3\pi/16)$. The global-null [example](audit.md) exceeds 5.01439490%. The 852-task [record](sixtrue/continuous.txt) spans 99,511,128 angular boxes including subdivided parents.
* For every integer $8\le K\le50$ and $0<q\le0.05$, the draft gives $f_K(q)>s_K(q)+0.002q$. Up to 31 the guaranteed gap exceeds $0.008q$. The lower construction survives positive definite perturbations, strictly positive correlations among true nulls, and strictly increasing analytic signal functions pointwise below the null transform. See [pair integrals](global.md), [transition charges](crossings.md) and [block witnesses](blocks.md).
* [Partial layers](through70/incidence.md) cover 51–60 tests, and the [four-coordinate comparison](quartets/quadruples.md) covers 61–84. Together with the preceding results the gap exceeds $0.002q$ throughout $0<q\le0.05$ for 8–84 tests in the general model. The additional restrictions hold for 8–73. General witnesses above 50 can use negative correlations between groups.
* For **every** $K\ge8$ the [new comparison](bridge.md) gives $f_K(q)>s_K(q)+q/50$ throughout $0<q\le0.002$. With pointwise domination also required it gives the same gap through $q=0.0018$. The [dimension-free bound](uniform.md) uses [Wei, Theorem 2.1](https://arxiv.org/pdf/2611.40273v1#page=3) and the Gaussian isoperimetric inequality. A [shorter proof](all-dimensions.md) through $q=0.00088$ uses only Wei's Corollary 2.2 at the largest dimensions.
* For seven tests, the [new interval](seven-tiny.md) extends the earlier small-level counterexample through $q=1.27\times10^{-6}$. The earlier part of the interval uses the [published project proof](https://github.com/mrzhsz3210/gaussian-bh-research/blob/v1.4.0/certificates/seven.md).
* At five percent, the [three-null argument](three.md), [nonpositive case](nonpositive.md) and [spectral restriction](weak-positive.md) exclude several classes from a strict seven-test counterexample. A separate proof covers [two doubled nulls, a singleton and aligned signals](seven.md). The unrestricted seven-test comparison at five percent remains open. The all-level six-test problem remains open as well.
* If a seven-test mixture at 5% beats the all-null optimum, [at least one pair](compression.md) of true Gaussian coordinates must have correlation strictly between 0.01 and 0.9985. If all true correlations avoid this interval, group indices with correlation at least 0.9985. Only two doublets and a singleton can exceed the nominal level. Even that case is below 5.01277%. In particular the four-null mixture is below 5% if all six true correlations are at most 0.01. The argument covers [two distinct true values](two-groups.md), [tight clusters](clusters.md), [unrestricted signal directions with two doublets and a singleton](turns.md), and [the remaining multiplicities](families.md) when the representatives have nonpositive correlations.
* For **every joint limit** $K\to\infty,\ q\downarrow0$, write $L=\log(1/q)$ and $M=\min(\log K,L)$. The [two-regime proof](sparse.md) yields $M-O(\log M)\le g_K(q)/q\le f_K(q)/q\le M+O(1)$. Here $g_K$ restricts the mixtures to positive definite latent correlation matrices, strictly positive correlations between true nulls, and strictly increasing real analytic signal functions strictly between zero and their null transforms. The [single-scale proof](direct.md) gives the same leading term $qM$ with a larger error. For $K=\lceil q^{-a}\rceil$ with fixed $a>0$, division by $qL$ gives the limit $\min(a,1)$.
* For sufficiently small $q$ and $K\ge q^{-1} L^{10^{101}}$, the [multiple-projection construction](projection.md), [conditional estimates](occupancy.md) and [ordered-rank argument](schedule.md) give $g_K(q)/q\ge L-\log\log L-O(1)$. Every fixed power $K\ge q^{-1-\delta}$ with $\delta>0$ eventually suffices. The [tree version](hierarchy.md) gives a weaker bound by a shorter route. None of these asymptotic bounds certifies a specific value at 5%.

* The [sparse estimate](counting.md) and [two-stage construction](banks.md) improve the remainders. In particular $K\ge q^{-1}L^{67000}$ suffices for the previous lower bound when $q$ is sufficiently small.
* For the global null, see the [joint expansion](moving.md), [semidefinite correction](scale.md), [power growth](power.md), [saturation under nonpositive correlations across blocks](saturation.md), [finite-dimensional bound](recovery.md) and [extension to arbitrary alternatives](recovery-mixed.md). The growing-dimension and fixed-dimension claims have distinct hypotheses.

In particular, conditional on the earlier lower-dimensional proofs, the first possible strict failure at five percent is 7 or 8. If the level may vary, the existing alternatives are 6 or 7. These statements concern the general coordinatewise monotone model. They do not imply the same claims for fixed Gaussian mean shifts.

## Verification

Run in a Python 3.12 environment with the dependencies in [requirements.txt](requirements.txt).

~~~sh
python -m pip install -r requirements.txt
python -B reproduce.py --all
~~~

The full Python run includes 56 checks. The 852 continuous C++ jobs require a [separate build](../REPRODUCING.md) and the --exe option. The default launcher without flags runs one precision. Append --logs followed by the path of a new directory to retain the output. The verifier never requires an optimizer. The price search proposed tables, whose feasibility is checked independently of the search. The [audit](audit.md) explains which reductions are mathematical inputs. No new statement has been formalized end to end.

The embedded reader can be rebuilt with the [reader sources](reader/README.md). The reference logs contain finite verification output only. Their inclusion does not amount to external peer review.
