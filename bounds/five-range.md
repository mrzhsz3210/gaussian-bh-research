# The five-test comparison up to 5.0175%

**Claim under review.** For five one-sided Gaussian tests and $0<q\le2007/40000=0.050175$, every mixed configuration has FDR strictly below $q$. Thus $f_5(q)=s_5(q)$ throughout this interval. We do not identify the maximizing global-null correlation matrix or claim a transition at this endpoint.

The supplied progress report stated an all-level result. The argument below establishes a specific initial interval. It uses new prices for four true nulls among five. For clarity the [exact 5% calculation](five.md) remains available separately. The two calculations at 5% share the price reduction but use different witnesses and different ways to bound the continuous parameters.

## 1. Which part is new

Let $h=q/5$ and use the model and bin convention of [the fixed-level note](five.md). With at most two true nulls, the marginal bound is $137h/30$. With three true nulls the previous [finite-level](../research/next/five/finite.md) and [tail](../research/next/five/tail.md) arguments give $\mathrm{FDR}\le4.999h$ for $q\le5\bar\Phi(2.325)$. The checker confirms $2007/40000<5\bar\Phi(2.325)$ with real balls. The two ranges join at $-\Phi^{-1}(h)=10$. The [finite](logs/three-finite.txt) and [tail](logs/three-tail.txt) checks were rerun for this release.

For four true nulls we use exactly the ten geometric regions, grouping, bin prices, telescoping potentials and reverse-move costs of [Sections 2–3 of the fixed-level note](five.md). The classification is by the first-bin distances at the **actual** level. The residual task is to prove that the total expected price divided by $S h$ is below 5 at every allowed level and decision cut. We take $S=6{,}000{,}000$ and work with the normalized cumulative probability $C(i,j)=\Pr(P_u\le ih,P_v\le jh)/h$ at scale $P=10^8$.

## 2. Matching the large square

For a true pair with nonnegative correlation, use $g=C(5,5)$. At a fixed feasible $g$, **each** $C(i,j)$, $1\le i,j\le5$, is nonincreasing in $h$. To see this, first match at $x=5$ with the second cut fixed at 5 in the [one-crossing comparison](four-certificate.md). Increasing $h$ lowers $C(i,5)$ for $i\le5$. By symmetry the match value $C(5,i)$ also decreases. Hold the second cut at $i$ and apply the same comparison at $x=5$ again, using monotonicity in the match value. This gives the claimed direction at $j\le5$. These arguments use only $5h<1$ and positive interior cut indices, so the comparison applies with reference 5.

For prescribed $g<25h$ extend by $ijg/25$, which joins the independence endpoint and remains constant as $h$ increases. The limiting table at zero is the $B_w$ table in [the four-test certificate](four-certificate.md). The new matching makes all the other entries lie on the same side of the reference.

On a level interval $l\le h\le r$ take a mesh of 10000 equal parts in $0\le g\le5$. Use the lower table at $r$ on the left edge of each mesh cell and the upper table at $l$ on the right. A cell can be omitted only when its $C(1,1)$ bounds are incompatible with the true-pair distance in the region. The singular endpoint and the full range of positive correlations are included.

## 3. Negative true-pair correlations

For $\rho\le0$ one has $C(1,1)\le h$. This eliminates this branch on every edge whose prescribed upper distance is less than 100 in our regions. In all other cases we retain the entire negative branch.

For $\rho<0$, $C(i,j)$ increases in both $h$ and $\rho$ by the derivative arguments of the [earlier certificate](four-certificate.md). A useful stronger fact is that $C(i,j)/h$ is nondecreasing in $h$ on this range. In fact this ratio is the integral, over $[0,i]\times[0,j]$, of the Gaussian copula density at $(hu,hv)$. In normal coordinates $x=\Phi^{-1}(hu)$, $y=\Phi^{-1}(hv)$, the partial derivative of its logarithm in $x$ is

$$
 \frac{\rho y-\rho^2 x}{1-\rho^2}\ge0 .
$$

The derivative in $y$ has the same sign. Both coordinates are negative since $5h<1/2$. Monotonicity and the claim follow by integration, with $\rho=-1$ by the limit.

If $l>10^{-8}$, set $T(i,j)=(r/h)C_{h,\rho}(i,j)$. On an angular cell with endpoints $\rho_0\le\rho_1$,

$$
 (r/l)C_{l,\rho_0}(i,j)\le T(i,j)\le C_{r,\rho_1}(i,j).
$$

A joint price in the $C$ entries is $h/r$ times the same linear form in $T$. Taking the larger of zero and the upper price in $T$ therefore suffices. Rounding the lower entries down and clipping at zero is valid. For $l\le10^{-8}$ the program simply uses the unscaled lower and upper endpoints for $C$. At $l=0$ the lower table is zero by comparison with independence.

## 4. The decision bit

For a finite cut segment $a\le t\le b$ use the integer $k$ nearest its midpoint, restricted to $1,\ldots,5$. For nonnegative correlation between the anchor and the negative of the alternative coordinate, match $g=C(k,t)$. The possible values obey

$$
 kla\le g\le\min(k,b).
$$

Divide $[0,k]$ into 4000 equal parts. At fixed $g$, entries $C(i,t)$ with $i<k$ decrease as $h,t$ increase, and entries with $i>k$ increase. The [matching proof and endpoint extensions](four-certificate.md) apply directly. Use opposite corners $(l,a)$ and $(r,b)$ with the appropriate orientation, then the outer ends of the $g$ cell. In the last segment the stored number 101 denotes infinity. The reference is then 5 and the lower line $ig/5$ is valid by concavity, while the upper table comes from $(l,a)$. This convention includes arbitrarily large normalized cuts as $h$ tends to zero.

On the negative branch the five bin probabilities of the bit are nondecreasing. Their cap is $\min(1,rb/(1-5r))$ by averaging the conditional probability over the mass beyond $5h$. Use one at infinity. The extreme points are zero and the five suffix vectors at that cap. The nonnegative extra price uses $\min(b,20)$ because four true nulls can contribute at most $20h$ to the union of active bins.

## 5. What the verifier tests

[The data](prices-five-range.json) consist of integer price sets, lists of internal cut points and records of the form `[region, lower h, upper h, cut-list index, price-set index]`. The indices start at zero. The [checker](check_five_range.py) reads rational endpoints exactly. It tests each distinct price set on all 7776 labelled states, verifies all required monotonic moves and computes the reverse charges. It disallows reuse of a price set in a different region.

For each region it sorts the level endpoints, includes zero and $2007/200000$, and checks that the cut intervals active throughout each successive closed level slab cover the entire required range. Region A needs no decision. All other regions need the full cut range from zero through infinity. No probability calculation is inferred from a grid of sampled points.

The program uses 96-bit balls for the angular integrals and the error and inversion safeguards of [the first certificate](four-certificate.md). With five coordinates the interpolation factors are bounded by $7P$ and their products fit in signed 64-bit integers. Products used to rescale negative-pair entries and all signed price dot products are also range checked. Totals are Python integers.

The [full run](logs/five-range.txt) checked 1030 closed boxes, 253 distinct price sets and 1967328 labelled states. The strict target numerator for $5SP$ is 3,000,000,000,000,000.

| Region | Boxes | Largest upper numerator | Margin to target |
|---|---:|---:|---:|
| A | 11 | 2,996,362,768,833,760 | 3,637,231,166,240 |
| B | 206 | 2,999,959,209,926,588 | 40,790,073,412 |
| C | 123 | 2,999,970,161,729,472 | 29,838,270,528 |
| D | 88 | 2,995,575,964,725,800 | 4,424,035,274,200 |
| E | 88 | 2,998,894,101,849,900 | 1,105,898,150,100 |
| F | 93 | 2,997,642,893,516,710 | 2,357,106,483,290 |
| G | 88 | 2,989,702,454,433,842 | 10,297,545,566,158 |
| H | 55 | 2,953,611,744,476,000 | 46,388,255,524,000 |
| N | 93 | 2,999,727,687,406,282 | 272,312,593,718 |
| P | 185 | 2,999,967,462,408,420 | 32,537,591,580 |


The same price inequality covers every point of a closed box. Hence the four-null FDR is strictly below $5h=q$ on the entire stated range. The other cases were bounded in Section 1, and five identical true values attain $q$. This proves the comparison subject to the indicated analytic reductions and interval computations. The calculation cannot be extrapolated across the remaining intermediate levels.
