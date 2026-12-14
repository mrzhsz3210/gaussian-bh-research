# Gaussian BH research in four through seven dimensions

**Working proofs and computational certificates · 14 December 2026 · v1.4.0**

[中文导读](README.zh-CN.md) · [Offline reader](reader.html) · [Five-test slider](five-demo.html) · [Six-test grid](six-demo.html) · [Reproduction and scope](audit.md) · [Project home](../README.md)

**Project contributors**  
Zhehan Tan · Di Wu · Xizhi Yang · Jialuo Zhang

Generative AI contributed substantially to the mathematics, software, writing and checks. These materials are open for independent scrutiny. They carry no claim of publication priority, completed peer review or end-to-end formal verification. See the [credit statement](../CONTRIBUTORS.md).

## Main question

In the [one-sided Gaussian model](https://arxiv.org/abs/2611.19589v1) of Lyu and Wang, can a mixture of true and false nulls have higher false discovery rate than **every** global-null configuration? The two sides optimize their correlation matrices separately. Write $s_K(q)$ for the all-null supremum and $m_K(q)$ for the supremum with at least one alternative. The distinction between $m_K(q)>q$ and $m_K(q)>s_K(q)$ is central to the six-test calculation.

|Tests|What the proof collection supports|
|---:|---|
|4|[All levels](../research/round2/README.md). For $0<q\le0.10$, the exact mixed maximum is $15q/16$. [Ten-page paper](dawn/tight/FourTests.pdf) · [TeX](dawn/tight/FourTests.tex)|
|5|[All levels](five.md). A [quantitative gap](five-gap.md) for $0<q<5/6$, with a mixed tie at one from $5/6$ onward.|
|6|[Strict comparison near 5%](six.md) for arbitrary correlation. A [sufficient interval](wider.md) is $[0.049879,0.050134]$. There are separate [high-level](dawn/high/proof.md) and [small-level](night/small6.md) arguments. The unrestricted all-level question remains open here.|
|7|[Symmetric counterexample](seven.md) for $0<q\le1.2\cdot10^{-6}$. [Global-null comparison](night/finite6/top/proof.md) for $0.68\le q<1$. The small-level example gives no answer at $0.05$.|

For a freely chosen level the first possible dimension of strict separation is therefore six or seven on these proofs. The [six-test asymptotic argument](night/limit6.md) concerns sufficiently small levels and gives no explicit cutoff. The [earlier duplicate-pair theorem](../pairs/all-levels.md) covers all levels in a restricted family.

With five tests and $d=\min(q,5/6-q)>0$, the [new margin argument](five-gap.md) gives $d/15000\le s_5-m_5\le12d/5$. The gap is at least $0.000030$ throughout $[0.05,0.614]$.

## The central estimate and its scope

At nominal level five percent, the one-sided six-test mixed supremum satisfies
$$
 0.05000674928594084519411997 < m_6(0.05)
 \le 0.05005 < 0.05014534687 < s_6(0.05).
$$
The [lower example](six-demo.html) has two repeated true pairs. A [positive definite variant](smooth.md) with smooth, strictly increasing signal functions still exceeds $0.05000147$. These examples do not require the claim that the indicated all-null matrix is optimal.

The [received central proof](dawn/n4/center.md) gives $180223/3600000$ for four true nulls. This edition [lowers six integer targets](six.md), verifies them with the existing continuous kernels, and [reprices the loss on the left](wider.md) while refining the radial integration on the right. The band improves from $[0.049900,0.050117]$. See [the audit](audit.md) for the exact separation between inherited computations and additional work.

## A separate two-sided question

For ordinary Gaussian mean shifts with two-sided values $2\Phi(-|X|)$, [the low-dimensional arguments and finite examples](two-sided.md) bound the first possible nominal violation at $q=0.05$ between five and 203 tests. The [English proof for four tests](dawn/twoside/paper.md) comes with a [uniform extension](dawn/twoside/uniform.md) and [three-test appendix](dawn/twoside/three.md). The [203-test construction](dawn/bridge/proof.md) uses a different parameter choice from [our earlier example](../bounds/two-sided-203.md).

## Where to start checking

Start with the [source map](audit.md), then the [complete four-test table log](logs/tables.txt), the [five-test coverage proof](night/five.md) and the [six-test comparison](six.md). Technical notes inside `advance`, `night` and `dawn` describe successive stages. Their local bounds and open questions reflect the stage at which they were written. The overview above identifies the current claims. The analytic and numerical dependencies remain subject to external review.
