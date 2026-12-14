# Two duplicate null pairs at every level

**Statement under review.** Consider six one-sided Gaussian tests. The four true p-values are $U,U,V,V$, where $U=\Phi(X)$, $V=\Phi(Y)$ and $X,Y$ are standard Gaussian with any correlation $\rho$. The other two p-values are arbitrary nondecreasing Borel functions of their own standard Gaussian coordinates. All four underlying coordinates are jointly Gaussian, possibly singular. Then

$$
 \mathrm{FDR}\le s_6(q)\qquad(0<q<1),
$$

where $s_6(q)$ is the supremum of the six-test all-null rejection probability over Gaussian correlation matrices. The comparison allows different matrices on the two sides. No assertion that $\mathrm{FDR}\le q$ is required.

A supplied research brief reported the all-level result for the two-pair case without the underlying proof files. This argument was reconstructed using the [band analysis](pairs.md), rank comparisons in the project and new bounds on joint switches. It does not verify any inaccessible original computation. The problem of comparing mixed and all-null configurations is studied in [Lyu and Wang](https://arxiv.org/abs/2611.19589v1). The two true directions may differ. All levels are handled under one fixed pair-multiplicity assumption, without fixing the correlation as the level changes.

## 1. Pointwise scores and the comparison budget

Use the bins, conditional coupling and notation of [the band proof](pairs.md). Put $h=q/6$, $\alpha=\arccos\rho$, and

$$
 C(i,j)=\Pr(U\le ih,V\le jh)/h,\qquad
 p_{ij}=\Pr(U\text{ in bin }i,V\text{ in bin }j)/h .
$$

We use $1\le i,j\le6$ and write $\langle W\rangle=\sum_{ij}W_{ij}p_{ij}$. Let $g=C(6,6)$, $I_k(i,j)=\mathbf1_{\{i=k\}}+\mathbf1_{\{j=k\}}$. Write $e$ for the failure probability of simultaneous isolation at one anchor. Then $\langle I_k\rangle=2e$ for $k=2$ on the nonnegative branch and $k=4$ on the negative branch. At $\rho=0$ either choice works.

An all-null witness uses three copies of $U$ and three of $V$. Either one is at most $3h$, or both are at most $6h$. Its rejection probability divided by $h$ is

$$
 6+C(6,6)-2C(3,6)=6+\langle B\rangle,\qquad
 B_{ij}=1-\mathbf1_{\{i\le3\}}-\mathbf1_{\{j\le3\}}.
$$

Independence gives 6 in the same units. Define $T=0$ for $\rho\ge0$ and $T=B$ otherwise. The following finite inequalities hold for $q\le1/2$.

$$
 \langle M+13I_k-30T\rangle\le0,\qquad
 \langle M+10I_k-30T\rangle\le -g. \tag{1}
$$

For $\rho\ge0$ we also have $\langle M\rangle\le-13g/3$.

For nonnegative correlation, $\sum_{j\le t}p_{ij}$ is nonincreasing in $i$ for each $t$ by conditional normal monotonicity. Write $D_{it}$ for the matrix with $+1$ on row $i+1$ through column $t$, $-1$ on row $i$ through column $t$, zero elsewhere. For each of the three prices in question, [the price checker](pair_tools.py) verifies that a nonnegative combination of these $D_{it}$, averaged with its transpose, dominates the price entrywise. The coefficients are listed in `costs`. The constant price 1 has expectation $g$. These positive-branch inequalities also hold for larger $q$.

For $-1<\rho<0$ the joint copula density is nondecreasing in both arguments on $[0,1/2]^2$. In normal coordinates $x,y\le0$ the derivative of its log in $x$ is $(\rho y-\rho^2x)/(1-\rho^2)\ge0$. Thus the array $p$ is nondecreasing along rows and columns. It is a nonnegative combination of upper-set indicators, by decomposing it at successive heights. The checker sums each signed price on every one of the $\binom{12}{6}=924$ upper sets. Each sum is nonpositive. Degenerate cases follow by continuity.

For each anchor let $L$ be the integer loss over coupled bins 2, 3 and 4 and $I$ the simultaneous isolation event. In both calculations the other true pair is removed when defining $L$. The bound from the band proof is

$$
 \frac{\mathrm{FDR}}h
 \le\frac{19}{3}+\frac{\langle M\rangle}{30}
       -\frac16\sum_{\text{anchors}}\mathbb E[L\mathbf1_I]. \tag{2}
$$

For $q\le1/2$ either of the following lower bounds on the sum suffices, by (1).

$$
 2-\frac{26}5e,\qquad 2-4e-\frac g5. \tag{3}
$$

Indeed the first leaves $\langle M+13I_k\rangle/30$ above 6. The second leaves $\langle M+10I_k\rangle/30+g/30$.

## 2. Three switch estimates

Write $d$ for the angle between a true direction and the **negative** signal direction. Set $\gamma=\phi(0)\delta$ for the bin-2 to bin-4 mean increment $\delta$ of the band proof. Write $G(d)=\min(1,\gamma\cot d)$ on acute angles, with $G(0)=1$ and $G(d)=0$ for $d\ge\pi/2$. At one anchor let $x,y$ be the two $G$ values, $J=\{L=0\}$ and $R=\{T_2\ne4,\ T_4=4\}$. We have $\Pr(J)\le\min(x,y)$ and $\Pr(R)\le x+y$.

Define $F_{c,p}(x,y)=\min(x,y)-c[p-x-y]_+$. For any $p\le1-e$ we have

$$
 \mathbb E[L\mathbf1_I]\ge1-e-F_{2,p}(x,y). \tag{4}
$$

Also for $0\le c\le2$, cap $L$ at $1+c$. The pointwise inequality for $L$ survives with coefficient $c$ on $\mathbf1_{R^c}$. Reinstating isolation costs at most $(1+c)e$ for this capped loss. Thus

$$
 \mathbb E[L\mathbf1_I]\ge1-(1+c)e-F_{c,1}(x,y). \tag{5}
$$

The third estimate uses a chosen signal. Let $E$ mean that it passes rank 3 in sample 2. Then $T_2\ge3$, which alone gives $L\ge2$. Capping at 2 gives

$$
 \mathbb E[L\mathbf1_I]\ge1-2e-\Pr(J)+\Pr(E). \tag{6}
$$

All three estimates retain the dependence between signals. A regression noise shared across bins may be dependent on every other regression noise.

## 3. Levels through one percent

Write $z_j=-\Phi^{-1}(jh)$ in this note, $b=z_3>5/2$, $\lambda(z)=\phi(z)/\bar\Phi(z)$ and $u=b\tan(\alpha/2)$. The case $\alpha=\pi$ uses the nonacute-angle conventions below. We need

$$
 \gamma\le\frac{\phi(0)\log(64/27)}{\lambda(z_4)}
 <\frac{0.345}{\lambda(z_6)},\qquad \gamma<\frac{0.35}{b}. \tag{7}
$$

The normal quantile derivative in log probability is the reciprocal hazard. It is bounded above by $1/\lambda(z_4)$ between the two coupled bins. Integrating $\log((t+2)/t)$ for $1\le t\le2$ gives $\log(64/27)$. In addition $z_4>2$ and

$$
 b-z_4\le\frac{\log(4/3)}{\lambda(z_4)},\qquad
 \lambda(z_4)(\lambda(z_4)-z_4)>\frac23.
$$

For the latter use $\lambda(z)>z+z/(z^2+2)$ for $z>0$. Indeed $r=(z^2+2)/(z(z^2+3))$ satisfies $r'-zr+1=-6/(z^2(z^2+3)^2)$, so $r>\bar\Phi(z)/\phi(z)$ by integration to infinity after multiplying by $e^{-z^2/2}$. These inequalities imply $\lambda(z_4)>b$.

### 3.1. Close true directions, $u<7/4$

Here $\rho>0$. Differentiating the equal-cut normal rectangle in its cut gives

$$
 g=\frac2h\int_{z_6}^\infty\phi(t)\bar\Phi(t\tan(\alpha/2))\,dt
 \ge12\bar\Phi(\lambda(z_6)\tan(\alpha/2))
$$

by convexity on the nonnegative half-line. Since $\lambda(z_6)\le\lambda(b)<b+1/b$ by the normal tail bounds, $g\ge12\bar\Phi(2.03)>1/4$. If $g\ge30/13$, the oracle alone gives at most 6 by Section 1.

For the remaining range use $i/100\le g\le(i+1)/100=g_1$ for $25\le i\le230$. For a signal let the two angles be $d_1,d_2$. Set $v_j=\lambda(z_6)\tan d_j$ for acute angles and $+\infty$ for nonacute ones. Since $d_1+d_2\ge\alpha$, convexity and the last display give

$$
 v_1+v_2\ge 2\lambda(z_6)\tan(\alpha/2)\ge2\bar\Phi^{-1}(g_1/12).
$$

Thus the two switch bounds can be replaced by $\min(1,0.345/v_j)$ with the sum of $v_j$ fixed at the lower bound. Decreasing either $v$ only enlarges the cost. Divide that lower bound into 256 equal parts, using the lower endpoint for each coordinate, and maximize jointly over the two signals. The finer run uses 512 parts. In (4) take $p=\max(0,1-g_1/2)$ since the first two row sums together are at least $2e$.

The [initial checker](initial.py) compares two upper prices for $30(\mathrm{FDR}/h-6)$, taking the smaller. With $D_1$ the upper bound on the sum of $F_{1,1}$ and $D_2$ the bound on the sum of $F_{2,p}$ they are

$$
 \min\{\langle M+10I_2\rangle,-g\}+5D_1,\qquad
 \langle M+5I_2\rangle+5D_2. \tag{8}
$$

At fixed $g=C(6,6)$ all other $C(i,j)$ are nonincreasing in $h$ by the [two-step matching argument](../bounds/five-range.md), with 6 in place of 5. In detail, match first at $C(6,6)$ to decrease $C(i,6)$ as $h$ increases. By symmetry match next at $C(6,i)$, which itself decreases. The same ordering to the left of 6 and monotonicity in the match value give the claim for $C(j,i)$. The [limiting curves at zero and the padded angular quadrature](../bounds/four-certificate.md) apply unchanged. The independence endpoint is $36h\le0.06$, below this entire matched range.

Use level endpoints $0,10^{-8},10^{-5},10^{-4},1/2000,1/1000,1/600$ for $h$. On fine match intervals of width $10^{-4}$ bound each rectangle from below at the higher $h$ and lower $g$, and from above at the opposite corner. Mixed differences of the price arrays express their expectations by signed cumulative masses. Integer arithmetic at scale $P=10^8$ gives a largest upper numerator in (8) of $-32801972$. Bisecting both meshes gives $-37097748$. Only the signs of the two bounds enter the comparison.

### 3.2. Separated true directions, $u\ge7/4$

For a signal define $w_j=b\tan d_j$, using infinity at nonacute angles. We have $w_1+w_2\ge2u$ and $G(d_j)\le\min(1,0.35/w_j)$. Call the signal close to anchor $j$ if $w_j<3/5$. It cannot be close to both. At the opposite anchor of a close signal, $G\le s=7/58$ since $2u-3/5\ge2.9$. A signal close to neither has sum of its two $G$ values at most $t=7/12+s$ by convexity of the reciprocal on $[3/5,2u-3/5]$ and the same bound outside.

Unless one signal is close to each anchor, the sum of the two $F_{8/5,1}$ terms is nonpositive. Indeed the upper bounds for both close to one, just one close, and neither close, respectively, are

$$
 1+s-\tfrac85(1-2s),\qquad
 \tfrac85 t+s-\tfrac85(1-s),\qquad
 t-\tfrac85(2-2t).
$$

For the middle bound, charge the minimum at the close anchor to the other signal, and at the opposite anchor to $s$. For the last bound use the average in place of each minimum. All three bounds are negative. Formula (5) now gives the first bound of (3).

### 3.3. One close signal per anchor

For each anchor choose its **far** signal in (6). If $u>1.3b$, the far angle is at least $2\arctan(1.3)-\arctan(0.24)>\pi/2$, so $J$ is impossible at either anchor. Otherwise $7/4\le u\le1.3b$. We prove

$$
 \sum_{\text{anchors}}\{\Pr(J)-\Pr(E)\}\le4\bar\Phi(1.5u)\le g/5. \tag{9}
$$

Fix one of the two signals. Passing rank 3 is a threshold event $Y\ge s_0$ for its negative Gaussian coordinate. Constants are allowed by limits. Let $p_{n3}$ denote its pass probability at the near anchor in bin 3, and $p_{f2},p_{f3}$ those at the far anchor in bins 2 and 3. The signal is responsible for the rank-3 switch on a perfect path at the near anchor with probability at most $\min(7/58,p_{n3})$, since the other signal must switch at rank 4 there. At the far anchor its switch probability is at most $[p_{f3}-p_{f2}]_+$ by the coupling. Its early success at the far anchor pays $p_{f2}$ in (6). Consequently its net charge is at most

$$
 \min(7/58,p_{n3})+[p_{f3}-p_{f2}]_+-p_{f2}. \tag{10}
$$

Put $K=0.18+0.9u$. If $s_0\le-b+K/b$, then $p_{f2}\ge\Phi(0.18)>(1+7/58)/2$ by the estimate below. Expression (10) is nonpositive.

Suppose instead $s_0>-b+K/b$. The near angle has tangent at most $0.6/b$. In bin 3 the conditional mean of the negative signal coordinate is at most $-b\cos d_n$. As $1-\cos d_n\le 0.18/b^2$ and $\sin d_n\le 0.6/b$, we get $p_{n3}\le\bar\Phi(1.5u)$. A zero conditional variance also gives this bound.

For a nonacute far angle the switch probability vanishes. For an acute one, couple equal relative positions in bins 2 and 3 by $t,t+1$, $1\le t\le2$, in units of $h$. The two conditional pass probabilities are of the form $\bar\Phi(z)$ in bin 3 and $\bar\Phi(z+\Delta)$ in bin 2. The reciprocal-hazard bound gives

$$
 0\le\Delta\le\log(2)\frac{\cot d_f}{b}
             \le D=\frac{\log2}{2u-0.6}.
$$

By differentiation $\bar\Phi(z)-2\bar\Phi(z+D)$ has maximum at $z_*=\log(2)/D-D/2\ge1.5u$. Its maximum is at most $\bar\Phi(1.5u)$. This bounds $p_{f3}-2p_{f2}$ after integration and proves the first inequality of (9), by summing (10) over the two signals.

For $\rho\ge0$ conditioning on $U\le6h$ gives $g\ge6\bar\Phi(u)$. For $\rho<0$ condition on $3h<U\le6h$ and use $z_6\le b$ to get $g\ge3\bar\Phi(u)$. Finally $\bar\Phi(1.5u)/\bar\Phi(u)\le e^{-5u^2/8}$ by translating the tail integral, and $4e^{-245/128}<3/5$. This proves (9). Equations (6) and (3) finish this sector.

### 3.4. Early success estimate used in (10)

Suppose $s_0\le-b+K/b$. The right side is less than $-0.18$ for $b\ge2.5$, $u\le1.3b$. At a nonacute far angle the mean in bin 2 is nonnegative and the standard deviation at most one. For an acute far angle $d$, use $z_1\le b+\log(3)/b$. It suffices to show

$$
 b^2(1-\cos d)\ge K+1.1\cos d+0.18 b\sin d .
$$

Write $w=b\tan(d/2)$. Since $d\ge\alpha-\arctan(0.6/b)$,

$$
 w\ge\frac{u-0.3}{1+0.3u/b^2}.
$$

The required inequality is $[2+(1.1-K)/b^2]w^2-0.36w-K-1.1\ge0$. The quadratic is increasing on the indicated range $w>1$. For $7/4\le u\le13/4$ use $1/b^2\le4/25$ in the coefficient and in the lower bound on $w$. Clearing the squared denominator gives a cubic with positive Bernstein coefficients. For $u\ge13/4$ use the lower coefficient $1.532$ and $w\ge(u-0.3)/1.156$. The resulting quadratic is positive and increasing from $13/4$. Both rational checks are implemented in `constants` of [initial.py](initial.py).

## 4. Remaining levels

### 4.1. Propagating the lower bound across a slab

The [level checker](middle.py) handles $1/100\le q\le2/3$. Take consecutive endpoints $a,b$ in units of **q**, splitting at $1/2$. At $a$ maximize the lower bounds for the three-plus-three witness over negative-correlation table knots and include independence. Denote the resulting lower bound, in units of $h=a/6$, by $W$.

When $b\le1/2$, $W$ remains valid throughout. To see this, for fixed $-1<\rho<0$ write $x_t=\Phi^{-1}(th)$ and $D_h(t)=\Phi((x_6-\rho x_t)/\sqrt{1-\rho^2})$. The normalized excess is $\int_0^3[D_h(t+3)-D_h(t)]\,dt$. The derivative of $D_h(t)$ in $t$ is

$$
 \frac{-\rho}{\sqrt{1-\rho^2}}\,
 \phi\!\left(\frac{x_6-\rho x_t}{\sqrt{1-\rho^2}}\right)
 \frac{h}{\phi(x_t)} .
$$

It is nondecreasing in $h$ since $x_6-\rho x_t\le0$ increases, and $h/\phi(x_t)$ increases by the reciprocal-hazard identity. Integrating the derivative proves the assertion, with limits for degenerate cases. For $a\ge1/2$ use $aW/b$ instead, by ordinary monotonicity of the unnormalized all-null event.

### 4.2. Propagating the upper bound

First try the oracle. Each $C(i,j)$ is nondecreasing in $h$ at fixed correlation by the conditional formula in [the band proof](pairs.md). Use the upper or lower level endpoint according to the sign of its coefficient. An alternative valid bound takes the whole normalized oracle at $b$ and multiplies it by $b/a$, since the unnormalized oracle is nondecreasing when the true bins improve. Use the smaller bound.

When $a\ge1/2$ the oracle suffices. Otherwise, in every remaining angle band apply (4). The isolation cost $e$ is nondecreasing with $h$ since the same conditional formula integrates over $[k-1,k]$ against the fixed second threshold index 6. Bound it above at $b$. Use this in $p$ and the bound on $\gamma$ at $b$ to maximize the sum $D$ of the two $F_{2,p}$ terms on the direction grid. This gives

$$
 \frac{\mathrm{FDR}}h\le 6+\frac{\langle M+5I_k\rangle+5D}{30}.
$$

If $D\le0$, inequality (1) also implies the comparison directly. All columns of a given price are evaluated at a common angle. The orientation giving the largest all-null lower bound may differ from the one giving a mixed upper bound. On the negative branch above $q=1/2$, the starting value at correlation $-1$ for the angular integral is $\max(0,i+j-1/h)$. This constant is added with outward rounding. Other details of the chords, their coverage and their error terms are as in the [four-test computation](../bounds/four-certificate.md).

The [112-bit sweep](logs/middle.txt) checks 269 closed slabs. The [160-bit sweep](logs/middle-fine.txt) checks 300 with different endpoints and denser angle grids. Each log lists the upper bound on the excess in units of $h$ after multiplication by $10^8$ and upward rounding. The largest rounded values are $-25082$ and $-2552$ respectively. They are conservative margins for this comparison, not estimates of the actual gap.

### 4.3. Last interval and scope

When $q\ge2/3$, take the two triples with $V=1-U$. If neither value is at most $q/2$, both are at most $1-q/2\le q$. This gives $s_6(q)=1$. The initial interval, level slabs and last interval cover every $0<q<1$.

The claim concerns two exact pairs. The [nearly coincident extension](pairs.md) uses a strict numerical margin on a narrower band and is not part of the all-level assertion. See the [check list and logs](README.md) for the precise computational record. The numerical checks require the mathematical reductions and implementation assumptions above. This work is not a full formal verification.
