# Five one-sided tests at a nominal level of 5%

**Result under review.** Set $K=5$, $q=1/20$ and $h=q/5=1/100$. For arbitrary Gaussian correlations and nondecreasing coordinatewise alternatives, the mixed FDR is at most $0.04999$. In contrast, a feasible global-null model has rejection probability above $0.05014617$. In particular the global null is least favorable after optimizing over correlations. This does not determine the optimal correlation matrix.

The supplied summaries asserted a comparison at every level but did not supply the corresponding proof archive here. We reconstruct the 5% comparison with a new calculation for **four true nulls and one alternative**. We also supply a separate check of the earlier three-null bound at the exact level. The reconstruction adapts the anchor argument of the [four-test working draft](four.md). The fixed-level computation below does not depend on the new range calculation.

## 1. Reduction to four true nulls

Use the one-sided model of [Lyu and Wang](https://arxiv.org/abs/2611.19589v1). All Gaussian coordinates have zero mean and unit variance, and singular matrices are allowed. A true value is $\Phi(X_i)$, while an alternative is any nondecreasing Borel function of its own coordinate into $[0,1]$. For a given $p$-value let $b$ count how many of $h,2h,\ldots,5h$ lie strictly below it. Thus $b$ is in $\{0,\ldots,5\}$.

A single true null in bin $k<5$ contributes at most $1/(k+1)$ to the false discovery proportion. Even with two true nulls this gives an expectation at most $2h\sum_{i=1}^5 1/i=137h/30<4.999h$. The zero-null case contributes nothing. The [earlier three-null certificate](../research/next/five/finite.md) gives the upper bound $4.999h$, including arbitrary dependence between the two alternatives. Section 5 explains a second evaluation of its angular input.

We prove an upper bound **strictly below** $4.995h$ with four true nulls. For comparison, when all five hypotheses are true, taking all five values equal yields $q$. The negative equicorrelation $-1/7$ improves the lower bound to [more than 0.05014617](../advances/five-null.md). Comparing this example with the mixed upper bound leaves more than $0.015617$ percentage points.

## 2. Covering the six distances

For a true pair use $C(i,j)=\Pr(P_u\le ih,P_v\le jh)/h$. Put $d_{uv}=100(1-C(1,1))$. This is 100 times the normalized symmetric-difference distance from [the four-test argument](four.md). It is in $[0,100]$ and satisfies the triangle inequality. Number the four true coordinates so that the groups below are consecutive. Write $D_j=\mathbf1\{P_5>jh\}=\mathbf1\{\Phi(-X_5)\le th\}$ almost surely, with a separate $t\in[0,100]$ for each chosen rank. We need just **one decision bit per region**.

| Region | Groups | First group | Between groups | Second group | Bit |
|---|---|---|---|---|---|
| A | 4 | $[0,62]$ | — | — | none |
| B | 4 | $[52,100]$ | — | — | $D_2$ |
| C | 2 + 2 | $[14,22]$ | $[14,100]$ | $[14,100]$ | $D_2$ |
| D | 2 + 2 | $[22,32]$ | $[22,100]$ | $[22,100]$ | $D_2$ |
| E | 2 + 2 | $[32,42]$ | $[32,100]$ | $[32,100]$ | $D_2$ |
| F | 2 + 2 | $[42,52]$ | $[42,100]$ | $[42,100]$ | $D_2$ |
| G | 3 + 1 | $[0,45]$ | $[17,100]$ | — | $D_2$ |
| H | 2 + 2 | $[0,14]$ | $[31,100]$ | $[0,37]$ | $D_3$ |
| N | 2 + 2 | $[0,14]$ | $[31,100]$ | $[31,60]$ | $D_3$ |
| P | 2 + 2 | $[0,14]$ | $[31,100]$ | $[60,100]$ | $D_2$ |

If the maximum is at most 62 use A. If the minimum is at least 52 use B. When the minimum lies between 14 and 52 choose a shortest pair as the first group and use C through F. Otherwise the shortest edge has length at most 14 and the longest exceeds 62. If a third vertex is within 31 of an endpoint of the shortest edge, the three form a group of diameter at most 45. The longest edge must then meet the fourth vertex, so its distances from the triple are at least $62-45=17$. This is G. In the remaining case take the shortest pair as the first group. All four edges to the other pair are at least 31, and H, N or P covers the remaining edge. No interchangeability of the actual Gaussian coordinates is assumed.

## 3. Integer witnesses

The [price data](prices-five.json) give one array per anchor role. Fix $S=6{,}000{,}000$. For an anchor $i$ in true bin $k<5$, let $c$ consist of the three companion true bins in increasing index order followed by the retained decision bit $D$. Its price is

$$
 A_{ik}+\sum_{j\ne i,\,j\le4}\sum_{l=0}^4
    W_{ikjl}\mathbf1\{b_j\le l\}
   +W^D_{ik}D+U_{i,k-1}(c)-U_{i,k}(c).
$$

Set the price to zero for bin 5 and the outer potentials $U_{i,-1},U_{i,4}$ to zero. The five constant prices, the five rows of 16 weights, the $4\cdot6^3\cdot2$ potential values and the nonnegative surcharge $\nu_i$ are the four stored fields for a role. In each weight row the first 15 coordinates correspond to the three companions, five thresholds each. The bit is last and varies fastest in the stored potential array.

For $E=\{\min_{i\le4}b_i<5\}$, [the checker](check_five.py) tests every one of the $6^5$ labelled states, including the exact BH rank, against

$$
 S\,\mathrm{FDP}\le\sum_i\mathrm{price}_i+\mathbf1_E D\sum_i\nu_i .
$$

It also checks all forward elementary moves of the potentials. Use the conditional coupling in [Section 5 of the four-test proof](four.md), now over five equal bins. With one indicator threshold $v$ and $c_k=C(k+1,v)-C(k,v)$, its expected contribution divided by $h$ is bounded by

$$
 \sum_{k=0}^4 W_kc_k+\mathbf1\{\rho<0\}
       \sum_{k=0}^3 B_k(c_{k+1}-c_k)
$$

where $B_k$ is the maximum checked drop at this threshold. This holds also for the bit with $v=t$ and correlation against $-X_5$. Use $\Pr(E,D=1)/h\le\min(20,t)$ for the surcharge. Combining both directions of each true pair by symmetry gives a linear form in its 15 cumulative probabilities. Each bit price is a linear form in five probabilities plus the surcharge. All bounds then add. No joint attainability of the separate maxima is required.

## 4. Enclosures at the exact level

The [table routine](five_boxes.py) uses the [angular integral and chord error](four-certificate.md) with $h=1/100$ at 112 bits and probability scale $P=10^8$. Within a fixed sign of correlation, the same angle parametrizes all entries in a price. A linear combination of their chords takes its maximum at an endpoint. Use upper ordinates there for positive coefficients and lower ones for negative coefficients. These ordinates already include the error between the integral and the chord. A true-pair panel is discarded only if its $C(1,1)$ interval cannot meet the specified distance range. For the negative decision branch use the identity $C_{h,-\rho}(i,t)=i-C_{h,\rho}(i,100-t)$.

It remains to enclose a continuum of decision cuts. At fixed nonnegative correlation let $g(t)=C_{h,\rho}(i,t)$ and $z_t=-\Phi^{-1}(ht)$. The function $g$ is increasing and 1-Lipschitz because the decision marginal is uniform. Its chord error over width $\Delta$ is at most $\Delta/4$. Indeed at fraction $u$ of a panel the positive deviation is at most $(1-u)u\Delta$, by comparison with the left endpoint, and the negative deviation follows from the right endpoint.

For a sharper bound consider a panel $[a,b]\subset(0,100)$ avoiding $i$, and $\rho<1$. With $s=\sqrt{1-\rho^2}$, conditional normal differentiation gives

$$
 |g''(t)|=\frac{h\rho}{s\phi(z_t)}
             \phi\!\left(\frac{z_i-\rho z_t}{s}\right).
$$

Let $\delta$ be the distance of $z_i$ to $[z_b,z_a]$ and let $Z=\max(|z_a|,|z_b|)$. Since $1-\rho\le s^2$, if $s^2 Z\le\delta/2$ the numerator inside the density has magnitude at least $\delta/2$. In this case maximize $x\phi(x)$ at 1. Otherwise $1/s<\sqrt{2Z/\delta}$. Thus

$$
 |g''|\le\frac{h}{\phi(Z)}
 \max\left\{\frac{2\phi(1)}{\delta},\,
             \phi(0)\sqrt{\frac{2Z}{\delta}}\right\}.
$$

Multiply by $\Delta^2/8$ for the chord error. At $\rho=1$ the function is $\min(i,t)$ and linear on the specified panel. Panels with an endpoint at 0 or 100, or containing $i$, may always use the Lipschitz bound. The negative branch uses the reflected panel. Bisect until every error is at most 6000 units of $1/P$. The program splits at 20 for the surcharge. At each end of a cut interval bound the whole signed price over angle, then use the larger bound plus the sum of absolute coefficients times the cut errors. This is valid because both endpoint prices bound the same fixed correlation during interpolation.

The [complete calculation](logs/five.txt) uses 115 rows, 894240 labelled tests and 2355 cut intervals. The strict threshold for $4.995h$ in these units is $4.995SP=2{,}997{,}000{,}000{,}000{,}000$. All maxima fall below it.

| Region | Rows | Largest upper numerator | Margin to target |
|---|---:|---:|---:|
| A | 1 | 2,932,873,338,745,016 | 64,126,661,254,984 |
| B | 13 | 2,988,145,397,824,128 | 8,854,602,175,872 |
| C | 15 | 2,995,381,227,686,996 | 1,618,772,313,004 |
| D | 13 | 2,969,518,240,650,698 | 27,481,759,349,302 |
| E | 12 | 2,954,123,756,034,610 | 42,876,243,965,390 |
| F | 13 | 2,965,259,670,690,370 | 31,740,329,309,630 |
| G | 12 | 2,921,613,806,340,857 | 75,386,193,659,143 |
| H | 12 | 2,889,546,477,492,344 | 107,453,522,507,656 |
| N | 12 | 2,971,868,561,213,328 | 25,131,438,786,672 |
| P | 12 | 2,988,916,084,841,298 | 8,083,915,158,702 |

## 5. Independent angular input for three true nulls

The [original method](../research/next/five/k5.md) couples three conditional bins, bounds possible switches of the two alternatives and uses 64 sets of integer weights. The [finite-level comparison](../research/next/five/finite.md) also recovers slack from lower bounds on triple cells. Its [level sweep](logs/three-finite.txt) covers $2.325\le-\Phi^{-1}(h)\le10$, and its [tail calculation](logs/three-tail.txt) covers the remaining smaller levels. Both were rerun.

At $q=0.05$ the [exact-level replay](check_three.py) replaces the original bivariate quadrature and interpolation in the level. For each of 8192 intervals in $\theta/\pi$, evaluate positive-pair angular chords at $\tan(\theta/2)$, or reflected negative-pair chords at $\tan((\pi-\theta)/2)$. The proposed chord is checked to contain the required argument with ball arithmetic. The interpolation weight is then rounded outward to a grid of $10^{-14}$. Monotonicity in correlation bounds each entire angle interval by its endpoints. Convert these values to the earlier scale of $10^7$ with outward rounding.

This replay retains the original switch bounds, integer weights, triple-cell routine and C++ brancher. It checks the result with a different input table and no interpolation in $q$. Its [log](logs/three.txt) records 7720 true-angle boxes and 1439564 direction boxes. It is not an independent proof of the underlying coupling inequalities. The three-null argument and the four-null prices are both needed for the mixed comparison.
