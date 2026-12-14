# Two-sided tests and ordinary mean shifts

This chapter separates two questions. In the two-sided model the statistic $X_i$ has variance one and Gaussian mean $\mu_i$. The reported value is $2\Phi(-|X_i|)$ and a true null has $\mu_i=0$. A **nominal violation** means $\mathrm{FDR}>q$. To show a **separation from the global null** one must also bound the supremum over all centered Gaussian laws. The two statements have different proof requirements.

## Low dimensions

The [four-test paper](dawn/twoside/paper.md), [uniform extension](dawn/twoside/uniform.md) and [three-test proof](dawn/twoside/three.md) give the following bounds, allowing positive semidefinite correlation matrices and arbitrary means.

|Number of tests|Interval|Result|
|---:|---|---|
|3|$0<q\le0.10$|$\mathrm{FDR}\le q$|
|4|$0<q\le0.05$|$\mathrm{FDR}\le q$|

Under the global null equality occurs for independent groups of identical absolute statistics, including singleton groups. The four-test mixed upper bounds with one, two and three true nulls are $25q/48$, $q-q^2/12$ and $0.984q$. The argument combines bounds for weak correlations with a reduction around repeated directions and a separate treatment of mixed means. The [weak-correlation check](dawn/audit/weak_all.md) and [contraction check](dawn/audit/contract_all.md) specify what has been verified.

The intervals above are sufficient. No claim is made that their upper endpoints are best possible. The distinction matters for interpreting the [small-level theorem of Zhang](https://arxiv.org/abs/2611.02513v1).

## Finite examples in higher dimensions

[Dobriban](https://arxiv.org/abs/2607.12208) and [Meng, Table 1](https://hexagonmath.org/pdf/2612.00070v1#page=12) give context for the two-sided problem. The present [finite constructions and bounds](dawn/bridge/proof.md) use positive definite Gaussian laws with strictly positive pairwise correlations. The two-signal construction introduces small independent residuals so the signal coordinates are distinct. The ratio bounds are strict.

|Tests|Nonzero means|Nominal $q$|Lower bound for $\mathrm{FDR}/q$|
|---:|---:|---:|---:|
|203|2|0.05|1.000019|
|210|1|0.05|1.000006|
|116|1|0.01|1.000037|
|83|1|0.001|1.000103|

The [computation](dawn/bridge/verify.py) conditions on the null average and controls changes at the signal gates. Its [output](dawn/bridge/verify.log) includes bounds on the omitted high ranks. A [finite cross-check](dawn/bridge/check.py) matches 336 conditional payoffs and 252 successive differences in small dimensions. The [Lean file](dawn/bridge/Bridge.lean) checks deterministic implications of a gate change. The probability integrals still depend on the analytic estimates.

At $q=0.05$ the 203-test row gives $\mathrm{FDR}>0.05000095$. A [different parameter choice in the previous collection](../bounds/two-sided-203.md) already gives $\mathrm{FDR}>0.050001$. We retain both and use the stronger older bound when quoting the size of the violation. Neither of these examples lowers the dimension below 203. Combining them with low-dimensional control puts the first possible dimension with a two-sided nominal violation at five percent in **[5, 203]**. For one test the bound is immediate. With two tests the centered case also follows by duplicating both coordinates in the four-test result, and the same duplication works for arbitrary means. Each original ordered value then appears twice and the BH last rank doubles.

## A different regime with one shifted mean

There is a separate distinction between an unrestricted Gaussian covariance and an exchangeable one-factor model with independent residuals.

* The [explicit constructions](dawn/shift/explicit.md) use one shifted coordinate. They give sufficient dimensions 20 for one-sided tests and 43 for two-sided tests at extremely small nominal levels. The displayed families use $z\ge10^6$ and $q=sK_0\bar\Phi(z)$, with $s=1$ or 2. These examples give no five-percent conclusion at dimensions 20 or 43.
* For the [specified one-factor family](dawn/window/proof.md), fix the dimension before taking $q$ to zero, and optimize over its parameters. The reported first dimensions with a strictly amplified limiting ratio are 21 and 44. These thresholds refer only to that family and asymptotic question.
* The [27-test calculation](dawn/shift/proof.md) gives an explicit one-sided mean-shift separation at $q=10^{-6}$. The [earlier check](../bounds/small-level.md) provides additional context.

The [smooth six-test witness](smooth.md) uses a different model again. A smooth nondecreasing transformation of a Gaussian coordinate has much more freedom than a mean shift with fixed variance.
