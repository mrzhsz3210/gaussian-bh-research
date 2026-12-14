# From the sharp four-test bound to the five-test comparison

## Definitions

Let $K$ marginally standard Gaussian coordinates have any positive semidefinite correlation matrix. True nulls give $P_i=\Phi(X_i)$. Each alternative is a nondecreasing Borel function of its own coordinate with values in $[0,1]$. The functions may be constant. At nominal level $q\in(0,1)$, put
$$
 R=\max\big(\{0\}\cup\{r:P_{(r)}\le rq/K\}\big),\qquad
 \mathrm{FDR}=\mathbb E[V/(R\vee1)],
$$
where $V$ counts the rejected true nulls. Write $f_{n,K}$ for the supremum with $n$ true nulls, $s_K=f_{K,K}$ and $m_K=\max_{0\le n<K} f_{n,K}$. Correlations on the two sides are optimized separately, and the model may depend on $q$. Under the global null, FDR is the probability of any rejection. Identical true coordinates always give $s_K(q)\ge q$.

The [one-sided question of Lyu and Wang](https://arxiv.org/abs/2611.19589v1) asks about the comparison $m_K\le s_K$. Even when this holds, $s_K$ can exceed $q$.

## Four tests

The [all-level proof](../research/round2/README.md) covers $K=4$. The additional sharp assertion for $0<q\le1/10$ is
$$
 m_4(q)=f_{3,4}(q)=15q/16.
$$
At $q=0.05$ this is $4.6875\%$. Here is one direct lower bound. Put $h=q/4$ and take three identical true nulls $U=\Phi(X)$. Let the signal be $A=\mathbf1_{\{U\le3h\}}$, a nondecreasing function of $-X$. If $U\le3h$, all three true nulls and no signal are rejected. For $3h<U\le4h$ all four are rejected. Outside these intervals no true null is rejected. The expectation is $3h+3h/4=15q/16$.

The rank-one value and construction have a precedent in [Lyu and Wang, Section 6](https://arxiv.org/abs/2611.19589v1). A global sharp bound requires excluding all higher-rank improvements. The [English proof](dawn/tight/FourTests.pdf), [Chinese proof](dawn/tight/proof.md) and [computational details](dawn/tight/verify.md) separate the following steps.

1. With one true null the maximum is $25q/48$. With two the bound $59q/64$ suffices. The [equality argument](dawn/audit/fewer.md) handles coincident triples. Up to relabelling and null sets, equality requires three identical true nulls and $\{A\le q\}=\{U>3h\}$ with opposite signal direction. Under positive definiteness the sharp value can be approached without attaining it.
2. For three true nulls, measure distance by the probability that their first-rank pass events disagree divided by $2h$. If all three pair distances are at most $0.02$, a separate analytic inequality is strict away from complete coincidence. This is essential at zero distance, where the exact value is attained.
3. Away from that case, 664 rows cover the remaining geometric and cutoff ranges. In units of $\mathrm{FDR}/h$ their largest reported integer bound is
$$
 \frac{22479186003241}{600000\cdot10^7}<\frac{15}{4}.
$$
The [continuous checker](dawn/tight/review.py) regenerates those bounds with the full option. The [labelled checker](dawn/tight/independent.py) tests $664\cdot5^4=415000$ states and reconstructs exported prices. The [Lean generator](dawn/tight/tables.py) evaluates the finite propositions for the same 664 rows including potential edges.

The input included a [partial Lean log](dawn/tight/tables-partial.log) through row 304. Running the generator from row one produced a [complete log](logs/tables.txt). The old output agrees with the initial portion. The 664 generated propositions report only `propext`. Separate support lemmas use other standard Lean axioms. This check does not certify the numerical integration or the translation from external tables to Lean constants. The [earlier 875-row route](../bounds/four-certificate.md) is a different calculation for the same upper bound. Its row count must be kept separate.

## Five tests at all levels

**Theorem.** In the one-sided model with $K=5$,
$$
 \max\{s_5(q),m_5(q)\}=s_5(q)\qquad(0<q<1).
$$
The mixed supremum is strictly smaller for $q<5/6$. From $5/6$ onward four true nulls can tie at one. Fewer true nulls remain strictly below one.

For $n\le2$, divide each true uniform value into bins of length $q/5$. If rejected from bin $r$, its contribution is at most $1/r$. Thus $f_{n,5}(q)\le137q/150<q$. For the two remaining counts the proof uses the following closed interfaces, with the open limit at zero.

|Levels|Three true nulls|Four true nulls|
|---|---|---|
|$0<q\le0.05$|[Finite and tail calculations](next/five/finite.md)|[Transport and bivariate bounds](night/low/proof.md)|
|$0.05\le q\le0.614$|[209 level intervals](advance/mid/proof.md)|[79 level intervals](night/mid/theory.md)|
|$0.61\le q\le5/7$|[High-level proof](night/finite6/top/proof.md)|[Same proof](night/finite6/top/proof.md)|
|$5/7\le q<1$|[Plateau criterion](night/plateau.md)|[Plateau and ties](night/five.md)|

The central and high sections overlap on $[0.61,0.614]$. A finite sample of levels would leave gaps. Here each interval comes with a bound between its endpoints, and the small-level argument includes the limiting endpoint after a change of variable.

### What controls the two lower sections

For three true nulls, $z=-\Phi^{-1}(q/5)$ separates a [tail](next/five/tail.md) with $z\ge10$ from 241 intervals for $2.325\le z\le10$. The tail has 58 intervals in the scaled variable. The resulting bound is $f_{3,5}\le0.9998q$. In the middle section the [integer audit](advance/mid/audit.txt) covers 209 intervals. The table construction rounds a scaled all-null lower value to within strictly less than one integer unit and then subtracts one. Even a weak comparison to that integer target leaves a strict gap to the lower value. The [main five-test note](night/five.md) explains the normalization.

For four true nulls, keep the Gaussian regression residuals fixed while moving a true coordinate between adjacent bins. The [transport bound](night/low/transport.md) charges the cost of moves in the adverse direction. A [crossing comparison](night/low/order.md) and [integration error bounds](night/low/integral.md) cover the small-level continuum, with 1,260 rows and 2,449,440 labelled checks. They give
$$
 f_{4,5}(q)\le\frac{29990667044214}{30000000000000}q<0.999689q .
$$
At $q=0.05$ the fraction gives $0.04998444507369$. All mixed cases are bounded above by $0.04999$, while [one all-null example](advance/strong/proof.md) exceeds $0.05014615$.

In the central section the [angular proof](night/mid/angles.md) and [interpolation argument](night/mid/theory.md) combine bounds on three-coordinate probabilities with pointwise inequalities on rank bins. The [continuous log](night/mid/audit.log) covers 80 endpoints, 3,980 rows and 170,560,273 angular boxes including subdivided parents. The [separate labelled check](night/audit/middle.txt) covers 60,054,048 inequalities. These are counts of deterministic checks, not numbers of random samples.

### Why the plateau and the tie start at different levels

For $q\ge5/7$, the all-null vector $(U,U,1-U,1-U,1-U)$ gives a rejection for every $U$. The events $U\le2q/5$, $1-q\le U\le q$ and $U\ge1-3q/5$ cover $[0,1]$. This proves $s_5(q)=1$ there.

For a mixed configuration with $n$ true nulls, consider whether those nulls alone would reject at level $nq/5$. If they would not, any nonempty full rejection must include a signal. On this event the proportion of false discoveries is at most $n/(n+1)$. Consequently
$$
 f_{n,5}(q)\le1-\frac{1-s_n(nq/5)}{n+1}.
$$
The [geometric criterion](night/plateau.md) gives $s_n(x)=1$ exactly at $x\ge n/(n+\lfloor n/2\rfloor)$ for $2\le n\le6$. For $n=4$ the resulting threshold is $5/6$. Take $(U,U,1-U,1-U,1)$ with a constant fifth signal. The signal is never rejected for $q<1$ and the first four always give a rejection from $5/6$ onward. For $n=3$ the required threshold exceeds 1.

For a quantitative version, [the margin proof](five-gap.md) gives
$$
 \frac{\min(q,5/6-q)}{15000}\le s_5(q)-m_5(q)
 \le\frac{12}{5}\min(q,5/6-q)
$$
for $0<q<5/6$. The lower bound uses stronger finite targets, a [second interpolation](interpolation.md) and a uniform estimate on the probability of no rejection.

The assembled proof and original computational lemmas are available in [Chinese](night/five.md). The [replay guide](audit.md) distinguishes finite enumeration, numerical enclosures and analytic arguments.
