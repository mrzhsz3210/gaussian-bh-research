# The sharp mixed bound for four one-sided tests

**Claim under review.** For $0<q\le 1/10$, the supremum of the Benjamini–Hochberg false discovery rate over configurations with at least one false null is exactly $15q/16$. At $q=0.05$ it is $0.046875$. Taking four identical true nulls gives $q$, so the global-null supremum is higher by at least $q/16$. This does not calculate that supremum.

The statement, the short-distance argument, the matching principle and the price idea come from the supplied preview of *The sharp mixed-null false discovery rate for four one-sided Gaussian tests* (14 December 2026). That draft credits [Lyu and Wang](https://arxiv.org/abs/2611.19589v1) for the rank-one value and construction. We give a reconstruction with **different integer prices, interval subdivisions, a modified two-cut estimate and a separate integration method**. The [continuous verification](four-certificate.md) is part of the proof. This release cannot check the original 664 rows.

## 1. Model and equality example

Let $X$ be a centered Gaussian vector with unit variances, allowing singular covariance. True nulls give $P_i=\Phi(X_i)$. Each alternative is a Borel nondecreasing map of its own coordinate into $[0,1]$. Write $h=q/4$, and let $b$ be the number of thresholds $h,2h,3h,4h$ strictly below a given $p$-value. Thus a value exactly on a threshold passes it. The rejection rank $R$ is the largest $j$ with at least $j$ bins below $j$, or zero if none exists. The false discovery proportion (FDP) is the number of true bins below $R$ divided by $\max(1,R)$. Its expectation is the FDR.

For three equal true values $U=\Phi(X_1)$ and an alternative $A$, put $D=\{A>4h\}$. If $U\le3h$, the proportion is $1$ on $D$ and $3/4$ otherwise. If $3h<U\le4h$, it is $3/4$ only off $D$. Consequently

$$
 \mathrm{FDR}=\frac{15q}{16}
 -\frac14\Pr(U\le3h,D^c)-\frac34\Pr(3h<U\le4h,D).
$$

Both losses vanish for $X_4=-X_1$ and $A=\Phi(X_4-\mu)$, where $\mu=-\Phi^{-1}(3h)-\Phi^{-1}(4h)>0$. Conversely $D$ is a Gaussian upper half-line up to null events. Neither a constant decision nor a nonsingular pair can give zero losses. With $X_4=X_1$ the upper half-line has the wrong orientation. With $X_4=-X_1$, the only admissible final decision at equality is $D=\{U<3h\}$ almost surely.

Replacing every coordinate by $\sqrt{1-\epsilon}X_i+\sqrt{\epsilon}G_i$ with independent standard normal noises, also independent of $X$, yields positive definite correlations. All threshold decisions of this mean-shift example converge almost surely as $\epsilon\downarrow0$. Thus even with positive definite correlations and a single ordinary shift the same supremum is approached. The strict bounds below show why positive definite matrices cannot attain it.

## 2. Fewer true nulls

There is no false discovery with zero true nulls. For a single true null in bin $k<4$ use $1/(k+1)$, giving at most $25q/48$. For two, let $p_{ij}$ denote the probability of the ordered pair of bins $(i,j)$. For each bin pair the maximum of six times the FDP over both other bins is

$$
 \begin{pmatrix}
 6&6&6&6&6\\
 6&6&4&3&3\\
 6&4&4&3&2\\
 6&3&3&3&0\\
 6&3&2&0&0
 \end{pmatrix}.
$$

Subtract $(6,3,2,0,0)$ on each axis, retain the $-6$ at the origin and drop all remaining negative entries. Symmetry gives

$$
 6\,\mathrm{FDR}\le22h-6p_{00}+2p_{23}+3p_{33}.
$$

For nonnegative correlation $\rho$, the mass of an equal-width diagonal square $(u,u+h]^2$ decreases as $u$ increases in the lower half. To see this, write $a=\Phi^{-1}(u)$, $b=\Phi^{-1}(u+h)$ and $c=(a+b)/2$. The derivative in $u$ is twice the difference of the probabilities of $[a,b]$ under normals of means $\rho b$ and $\rho a$ with common variance $1-\rho^2$. Its sign is nonpositive since

$$
 (\rho b-c)^2-(\rho a-c)^2=\rho(b-a)(\rho-1)(a+b)\ge0.
$$

Limits handle endpoints. A common Gaussian factor makes the two coordinates conditionally independent with identical conditional laws, so Cauchy–Schwarz gives $p_{23}\le\sqrt{p_{22}p_{33}}\le p_{00}$. For negative correlation, given a negative first coordinate, the second has nonnegative mean and standard deviation $s\le1$. At $y\le-1$ its density is at most $\phi(y/s)/s\le\phi(y)$, with the degenerate endpoint immediate. Since $4h<\Phi(-1)$, this gives $p_{23},p_{33}\le h^2$. In either case the FDR is at most $11q/12+5q^2/96\le59q/64<15q/16$.

## 3. Three nearly coincident true values

For two marginally standard normal coordinates of correlation $\rho$ use

$$
 C_{h,\rho}(i,j)=h^{-1}\Pr\{\Phi(X)\le ih,\ \Phi(Y)\le jh\}.
$$

For each true pair let $d=1-C(1,1)$. This is the symmetric-difference probability of the two first-bin events divided by $2h$, so the three distances obey the triangle inequality. Distance zero means equal Gaussian coordinates. Suppose every distance is at most $1/50$.

Assign prices $(8,8,8,6,0)$ to each true bin. Subtract 3 for each true pair in bins $\{3,4\}$, and add 24 for each pair separated by at least two bins. [Direct enumeration](check_four.py) bounds $24\,\mathrm{FDP}$ by this sum on all $5^4$ cells. Before adjustments its expectation is $90h$. We show that every positive-distance pair makes a strictly negative expected adjustment.

Write $z_i=-\Phi^{-1}(ih)$, $z=z_1$, $m=h/\phi(z)$ and $\theta=\arccos\rho$. The Gaussian rectangle derivative with respect to correlation is the bivariate density at its upper corner. This follows by differentiating that density and using $\partial_\rho f=\partial_x\partial_y f$ under the integral. In angle coordinates it gives

$$
 d=\frac{\phi(0)}m\int_0^\theta e^{-z^2\tan^2(v/2)/2}\,dv.
$$

Here $z>1.9$, $zm<1$ by the usual normal tail bound, and $\tan(v/2)\le v$ for $0\le v\le m/16$. At $\theta=m/16$ the right side is at least $\phi(0)e^{-1/512}/16>1/50$. Hence $\theta<m/16$. The integral for $4-C(4,4)$ has the prefactor $\phi(z_4)/(h\sqrt{2\pi})$ and exponent with $z_4$ in place of $z$, so it is at least $d$.

Let $B$ be the probability of a bin gap of at least two. Put $a_i=\phi(z_i)/\phi(z)\le i$, using that the normal hazard increases in its argument. For $j=i+1\le4$, the integral for $i-C(i,j)$ has prefactor $\phi(0)\sqrt{a_i a_j}/m$ and exponential factor

$$
 \exp\left\{-\frac{(z_i+z_j)^2\tan^2(v/2)+(z_i-z_j)^2\cot^2(v/2)}8\right\}.
$$

The reciprocal hazard at $z_i$ increases with $i$. Integration against $d\log i$ gives $z_i-z_{i+1}\ge m\log(4/3)$. Also $v\cot(v/2)\ge2-v^2/4>1.99$ from the sine and cosine bounds at zero. Since $0.995\log(4/3)>0.28$, comparison with the integral for $d$ yields

$$
 B\le2h\sum_{i=1}^3(i-C(i,i+1))
 \le 2hd\cdot12\exp\{1/512-(16\cdot0.28)^2/2\}<2hd/10 .
$$

Crossing $4h$ in different directions has total mass $2h(4-C(4,4))$ for the two orientations. Removing bin gaps of at least two leaves mass at least $2hd-B$ for $\{3,4\}$. The adjustment is at most $27B-6hd<0$ when $d>0$. For $d=0$ it vanishes. This settles the small-distance case including equality.

## 4. Geometry elsewhere

Let $x\le y\le z'$ be the three distances multiplied by 100. When $2\le z'\le48$ we mark a longest edge. For $z'\ge48$ and $x\ge60$ no edge is distinguished. Otherwise mark a shortest edge. If its length is in $[a,b]$, the other two lengths are at least $\max(a,48-b)$ by the triangle inequality. Relabel the marked pair as $(1,2)$.

Put $D_j=\mathbf1\{A>jh\}$. As $A$ is nondecreasing, $D_j=\mathbf1\{\Phi(-X_4)\le ht_j\}$ almost surely, with $0\le t_3\le t_2\le1/h$. The table specifies which one of these bits to retain in the price. Endpoints can use either adjoining case.

| Region | Marked edge | Other edges | Retained bit |
|---|---|---|---|
| A | $[2,48]$ | $[0,48]$ | none |
| B | none | all $[60,100]$ | $D_2$ |
| C | $[6,15]$ | $[33,100]$ | $D_2$ |
| D | $[15,30]$ | $[18,100]$ | $D_2$ |
| E | $[30,44]$ | $[30,100]$ | $D_2$ |
| F | $[0,6]$ | $[42,100]$ | $D_2$ when $t_2\le3$ |
| X | $[0,6]$ | $[42,100]$ | $D_3$ when $t_2\ge3$ |
| G | $[44,60]$ | $[44,100]$ | $D_2$ |

In X only, take $P=P_3$, let $b_3$ denote its bin and define the correction

$$
 J=\tfrac12 D_2(\mathbf1\{b_3=0\}-\mathbf1\{b_3=1\})
      -\eta D_3\mathbf1\{b_3=0\}.
$$

The nonnegative rational coefficient $\eta$ is stored as `mu` in each row. Set $J=0$ in the other regions. The next part bounds $\mathbb E J/h$ uniformly over each row.

## 5. Turning deterministic prices into expectations

Use $S=600000$ as price scale. For each true anchor $i$ in bin $k<4$, write $c$ for the two other true bins in increasing index order and the retained bit $D$. An inactive anchor in bin 4 contributes zero. The active price is

$$
 A_{ik}+\sum_{j\ne i,\,j\le3}\sum_{\ell=0}^3 W_{ikj\ell}\mathbf1\{b_j\le\ell\}
 +W^D_{ik}D+U_{i,k-1}(c)-U_{i,k}(c),
$$

where the potentials with indices $-1,3$ are zero. Let $E$ be the event that at least one true bin is active. [The checker](check_prices.py) verifies, **for all 625 labelled states in every row**, that

$$
 S(\mathrm{FDP}-J)\le\sum_i\mathrm{price}_i+
                 \mathbf1_E D\sum_{i=1}^3\nu_i,\qquad \nu_i\ge0 .
$$

A forward move increases one true bin by one, or changes $D$ from 1 to 0. Each $U$ is checked to be nonincreasing on every such move. Record its maximum drop $B$ for each coordinate and crossed threshold, over all values of the remaining coordinates.

Condition successively on the four bins of the anchor. Use the same uniform $V$ and the same Gaussian regression residuals in all four conditions, with anchor coordinate $\Phi^{-1}((k+V)h)$. Regression residuals may be singular. For nonnegative correlation with the anchor, a companion moves forward or stays fixed. For the decision bit the companion coordinate is $-X_4$. With negative correlation the direction is reversed. In expectation, divided by $h$, the two potential terms telescope to

$$
 \sum_{k=0}^2 \mathbb E[U_{i,k}(c^{k+1})-U_{i,k}(c^k)].
$$

Forward moves never increase these terms. For reverse moves bound each threshold passage by its maximum price drop. Any simultaneous changes can be processed one coordinate at a time. For a true threshold take $v=\ell+1$, and for the bit take $v=t$. Its conditional success probabilities are $c_k=C(k+1,v)-C(k,v)$. A reverse crossing has probability $c_{k+1}-c_k$. Hence the cost for this threshold, in units of $h$, is at most

$$
 \sum_{k=0}^3 W_k c_k+\mathbf1\{\rho<0\}
                       \sum_{k=0}^2 B_k(c_{k+1}-c_k).
$$

The extra nonnegative price uses $\Pr(E,D=1)/h\le\min(12,t)$. Add the four constant prices for each anchor, and combine both directions of each true pair before taking upper bounds. Different pairs may have different maximizing correlations. In A there are no decision costs. The [second part](four-certificate.md) shows that the resulting total including the correction, divided by $S$, is strictly below $15/4$ in units of $h$. Together with Sections 1–3 this proves the claim subject to the stated computation.
