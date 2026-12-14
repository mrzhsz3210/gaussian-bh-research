# Six one-sided Gaussian tests with two close null pairs

**Research note.** This calculation was completed after v1.2.0, whose original files remain available. It reconstructs part of a question raised in the December project brief, which reported a wider result for coincident pairs. The extension to nearly coincident pairs is a separate estimate. Generative AI contributed substantially to the argument, implementation and presentation. Expert review is pending.

## 1. Scope

Take six jointly standard Gaussian coordinates with arbitrary correlations, including singular cases. The four true p-values are $\Phi(X_i)$ and the other two p-values are arbitrary nondecreasing Borel functions of their own coordinates. Write $q=6h$ and assume

$$
 0.049900\le q\le0.050117.
$$

We establish the following bounds subject to the verified computations below.

* If the four true values are $U,U,V,V$, with no restriction on the correlation between the two directions, then $\mathrm{FDR}<6.0042h$. At $q=0.05$ this gives $\mathrm{FDR}<0.050035$.
* If the four true coordinates admit a pairing such that both within-pair correlations are at least $0.999999$, then $\mathrm{FDR}<q+0.000136$.

The [six-null lower bound](../bounds/six-null.md) exceeds $q+0.000144$ at each level in this band. Thus neither class can beat the global-null supremum. A [companion proof](all-levels.md) treats exact duplicates at every level. The arbitrary four-null and five-null upper bounds remain outside this note.

## 2. The cost of two switches

First take the duplicate pairs. A bin index is the first rank $k\le6$ at which a p-value is at most $kh$, or 7 if no such rank exists. Write $i,j$ for the indices of the two true pairs. Maximize the false discovery proportion (FDP) over the two signal bins to obtain $H(i,j)$. Set $s=(1,1,2/3,1/2,0,0,0)$ and $M_{ij}=30(H(i,j)-s_i-s_j)$. On $i,j\le6$ one has $H(i,j)=\max(s_{\min(i,j)},4/\max(4,i,j))$. The matrix $M$ vanishes on its seventh row and column. For the other entries the checker uses exhaustive enumeration of $7^4$ cells.

Take $U$ as anchor. Sample its conditional distributions in bins $k=2,3,4$ with the same uniform within-bin displacement and the same Gaussian regression residuals for all other coordinates. Let $I$ mean that the second pair has bin 7 in all three samples. On $I$ at most four p-values can be rejected. In each sample define $T_k$ to be 4 if both signals pass $4h$, 3 if this fails but at least one passes $3h$, and 2 otherwise. Then the oracle equals $s_k$ and the actual FDP equals $(2/T_k)\mathbf1\{T_k\ge k\}$. On this event six times the sum of the three losses equals

$$
 L=13-\sum_{k=2}^4 (12/T_k)\mathbf1\{T_k\ge k\}.
$$

Represent a signal by the first rank among 3 and 4 which it passes, using 5 for failure. Each signal's three symbols are monotone, with either orientation allowed. The checker tests all $17^2$ ordered path pairs. Write $J=\{L=0\}$ and $R=\{T_2\ne4,\ T_4=4\}$, defined by the same formulas even when $I$ fails. Then

$$
 L\ge 1-\mathbf1_J+2(1-\mathbf1_R).
$$

Indeed $L=0$ requires exactly $(2,3,4)$ and outside $R$ the loss is at least 3. For $J$ one signal changes from failure to success at rank 3 between bins 2 and 3. A distinct signal must make this change at rank 4 between bins 3 and 4. On $R$ at least one signal changes from failure to success at rank 4 between bins 2 and 4.

Let $d$ be the angle between the true anchor and the **negative** signal coordinate, represented by unit vectors in a Gaussian factorization. When $d\ge\pi/2$ an adverse change is impossible. For $0<d<\pi/2$, conditional on the anchor displacements a change requires a standard normal regression noise to fall in an interval of length equal to the anchor increment times $\cot d$. The bound by length times $\phi(0)$ is uniform over threshold locations, also when the signal has jumps. The mean total increment from bin 2 to bin 4 is

$$
 \delta=\{\phi(z_2)-\phi(z_1)+\phi(z_3)-\phi(z_4)\}/h,
 \qquad z_j=\Phi^{-1}(jh).
$$

It increases in $h$ since $\partial_{\log h}\Phi^{-1}(uh)=\Phi(x)/\phi(x)$ at $x=\Phi^{-1}(uh)$ increases in $u$. The latter follows by differentiating $\Phi(x)/\phi(x)=\int_0^\infty e^{xt-t^2/2}dt$. Evaluation at the upper endpoint gives $\phi(0)\delta<0.142$. Define

$$
 G(d)=\min(1,0.142\cot d)\qquad(0<d<\pi/2)
$$

with value one at zero and zero at nonacute angles. The sum of the two adjacent switch bounds for the two distinct ranks uses the same $\delta$. For the two signals put $x=G(d_1)$, $y=G(d_2)$. Thus $\Pr(J)\le\min(x,y)$ and $\Pr(R)\le x+y$. No independence between signals is needed.

Put $p=\Pr(I)$. Multiplying the path inequality by $\mathbf1_I$ and taking expectations gives

$$
 \mathbb E[\mathbf1_I L]\ge p-\min(x,y)+2[p-x-y]_+.
$$

Use the analogous construction anchored at $V$. In actual samples the two isolated regions are disjoint. Contributions to $H-\mathrm{FDP}$ elsewhere are nonnegative. The three conditional samples each have weight $h$, so the sum of both displayed lower bounds, divided by six, is a lower bound on $\mathbb E[H-\mathrm{FDP}]/h$.

## 3. The angle and level intervals

Let $\alpha$ be the angle between the two true directions and $\rho=\cos\alpha$. Write $C(r,s)=\Pr(U\le rh,V\le sh)/h$. The auxiliary cost $e=1-p$ is identical at either anchor. It is $C(k,6)-C(k-1,6)$ with $k=2$ for $\rho\ge0$ and $k=4$ for $\rho<0$, since the other pair is monotone along the three conditional samples. At zero either formula works.

Use units of $\pi/512$ for $\alpha$. For $0\le\alpha\le180$ in these units the oracle alone suffices. On the remaining bands the program checks $e\le0.3$ and uses $p\ge0.7$ inside the positive part. For a left endpoint $\alpha_0$ define the cost function

$$
 F(x,y)=\min(x,y)-2[0.7-x-y]_+.
$$

We need an upper bound $D$ on the sum of $F$ at both anchors. For each signal the two angles have sum at least $\alpha_0$ by the triangle inequality. We may replace them by $u$ and $\alpha_0-u$ for some $0\le u\le\alpha_0$, decreasing neither of the two $G$ bounds. This is valid because $F$ increases in either argument. On a grid interval $[a,b]$ use $G(a)$ and $G(\alpha_0-b)$, rounding upward. Enumerate the two signals' grid choices jointly. The mesh is $\pi/512$ in the first run and $\pi/1024$ in the second.

The resulting upper bound is the smaller of the oracle and

$$
 \frac{\mathbb E H}h-\frac{2(1-e)-D}{6}.
$$

Here $\mathbb E H/h=19/3+\mathbb E M_{ij}/(30h)$. Mixed forward differences of the matrix, extended by zero, express the second term in the normalized $C$ entries. Combining the linear $e$ term before taking upper bounds avoids a separate maximization over the angle.

For $i\le j$, conditioning on $U=hu$ gives

$$
 C(i,j)=\int_0^i\Phi\!\left(\frac{\Phi^{-1}(jh)-\rho\Phi^{-1}(uh)}
                                      {\sqrt{1-\rho^2}}\right)du .
$$

The numerator is nondecreasing in $h$ by the same reciprocal-hazard derivative used in Section 2. Symmetry covers $j<i$, and continuity covers the singular cases. Each positive coefficient therefore uses a table at the upper level of its slab, each negative one a table at the lower level. Use the [angular chords and their error bounds](../bounds/four-certificate.md) with $i,j\le6$. All entries use the same half-angle argument, reflected on the negative branch. Selecting both ends of every intersecting panel includes the whole angle band because the total price on a chord is linear. The short segment before the first node is included in the quadrature padding.

The computations have probability scale $10^8$. Integer product and angle checks are in the program. Rounded **up** at that scale, the respective bounds for $\mathrm{FDR}/h$ are 600414055 and 600399023. They cover one slab with 37 angle bands at 112 bits and two slabs with 72 angle bands each at 160 bits. Both are below 600420000. These runs use common code and mathematical reductions.

## 4. Passing from duplicates to nearly coincident pairs

For fixed bins of the other four coordinates, write $F_0(i,j)$ for the FDP as the two labelled true values in one designated pair vary. Replace both by the first value or both by the second, averaging the two choices. The pointwise excess of the original over this average is zero at a tie. On adjacent bins $i,i+1$ it is at most $c_i$, where

$$
 120(c_1,c_2,c_3,c_4,c_5,c_6)=(0,0,0,15,24,20).
$$

The program verifies these maxima over $6\cdot 7^4$ cases. The universal bound one suffices on larger gaps. Each replacement preserves the Gaussian marginal assumptions. Applying the comparison to one pair and then to the other leaves an average over four exactly duplicated models.

For a within-pair angle at most $\theta=\arccos(1-10^{-6})$, the chance of disagreement at threshold $ih$ is at most $2\phi(0)\phi(z_i)\theta$ by integrating the Gaussian rectangle derivative starting from correlation one. The exponential factor in this angle integral never exceeds one. The upper endpoint of the level range maximizes these density bounds.

A gap of at least two bins requires a difference of the underlying Gaussian coordinates exceeding the distance between two adjacent thresholds. The latter is at least $h_-/\phi(\Phi^{-1}(6h_+))$ with $h_-,h_+$ the level endpoints divided by six. This is over 50 standard deviations of the Gaussian difference since its variance is at most $2\cdot10^{-6}$. A degenerate difference never causes such a gap. A standard two-tail bound gives at most $2e^{-1250}$ per pair. The total charge for both pairs is at most

$$
 4\phi(0)\theta\sum_{i=1}^6 c_i\phi(\Phi^{-1}(ih_+))+4e^{-1250}.
$$

The checked upper expression is below $0.000100126$. Adding $0.0042h_+$ gives less than $0.000136$. This gives the asserted comparison with the published six-null benchmark.

## 5. Reproduction

Use [the project environment](../REPRODUCING.md). The [checker](paired6.py) imports functions from the unchanged [rectangle code](../bounds/curves.py) and [six-test program](../bounds/check_six_three.py). In the pairs directory run

~~~sh
python -B paired6.py --verbose
python -B paired6.py --fine --parts 2 --verbose
~~~

See the [main output](logs/band.txt) and [finer output](logs/band-fine.txt). The global-null comparison also uses the [six-null checker](../bounds/check_six_band.py). No all-level assertion for imperfect duplicates, priority claim, peer review or complete formalization is implied.
