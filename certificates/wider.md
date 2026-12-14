# Extending the six-test interval

**Theorem.** Under the one-sided Gaussian model of the [six-test comparison](six.md), with arbitrary positive semidefinite correlation and coordinatewise nondecreasing Borel alternatives, put $m_6(q)=\max_{0\le n<6} f_{n,6}(q)$. Then
$$
\boxed{m_6(q)<s_6(q)\quad(0.049879\le q\le0.050134).}
$$
This is a sufficient closed interval. The methods below extend the [dilation argument](dawn/n5/dilation.md) on the left and refine the [radial bound](dawn/n5/radial.md) on the right. The main change on the left is to charge whole lists of losses for each possible sign pattern.

## Endpoints and dependencies

Use the exact constants
$$
 Q=0.05,\quad L=0.049879,\quad H=0.050134,\quad
 B=0.05014534687,\quad U=0.05005.
$$
The [central calculation](six.md) gives $f_{4,6}(Q)\le U$. Write $G(q)$ for the all-null rejection probability with equicorrelation $-68207/500000$. We use the [Hermite enclosure](dawn/audit/hermite.md) and the [slope certificate](dawn/audit/slope.md), giving
$$
 s_6(q)\ge G(q),\qquad G(Q)>B,\qquad
 1.0065<G'(q)<1.00667
$$
on the required interval. We do not need to maximize over all-null correlations.

It suffices to handle four true nulls here. For five, the [five-null radial calculation](dawn/n5/radial.md) covers $[0.049794,0.050284]$. For three, [three_band.py](three_band.py) runs the [earlier argument](../bounds/six-three.md) with the two new endpoints divided by six. Its [log](logs/three-band.txt) bounds $\mathrm{FDR}/(q/6)$ by $5.99545019$ uniformly. For two or fewer, the per-null harmonic bound gives at most $49q/60$. All-null identical coordinates attain $q$.

## Moving from the left endpoint of a comparison

Fix any $q_*\in[L,Q]$ and any admissible model there. Represent the Gaussian coordinates by unit directions. Condition on the component perpendicular to the span of the four null directions. The remaining signal coordinates are affine functions of projections. Absorb their offsets and nonnegative lengths into the signal functions, with constants allowed for length zero. Pad the span with independent coordinates to dimension four.

Work first with pairwise nonparallel directions. Arbitrary configurations are limits of these within dimension four. At a fixed level there are only six rank cutoffs per signal. The boundary of each nonconstant half-line has Gaussian measure zero, including when the original signal function has jumps or flat regions. This justifies the limiting step at $q_*$. The upper bound will be uniform in the conditioned data, so averaging removes the conditioning.

Write $Z$ for a standard four-dimensional Gaussian and $D$ for the false discovery proportion. With $\alpha=153/1000$ and $\lambda=(q/q_*)^{-\alpha}$, replace each signal function $A$ on the path $q_*\le q\le Q$ by
$$
 A_q(y)=\min\{1,(q/q_*)A(y/\lambda)\}.
$$
Each rank threshold for a signal is dilated by $\lambda$. The cap at one does not change the pass condition at any rank because $q<1$. Thus we have an admissible path with expectation $F(q)=\mathbb E D$ and $F(Q)\le U$. We differentiate this path, without differentiating the supremum over models.

Let $z_k=-\Phi^{-1}(kq/6)$, let $\phi$ be the standard normal density, and set
$$
 v_k(q)=1-\alpha\,\frac{6 z_k\phi(z_k)}{kq}.
$$
At $X_i=-z_k$, switch just the rank-$k$ test of truth $i$ from fail to pass, keeping its statuses at the other ranks. Denote the resulting change in $D$ by $\Delta_{ik}$. Its expectation below is conditional on this face. Substitution $Z=\lambda W$ freezes the signal cutoffs. The density derivative and the moving true faces give [formula (1)](dawn/n5/dilation.md)
$$
 F'(q)=\frac{\alpha}{q}\mathbb E[(\|Z\|^2-4)D]
       +\frac16\sum_{i=1}^4\sum_{k=1}^6 k v_k(q)\mathbb E\Delta_{ik}.
$$
Indeed the log-level derivative of the density factor is $\alpha(\|\lambda W\|^2-4)$. The speed of the true cutoff $-z_k/\lambda$ in log-level is $(\Phi(-z_k)/\phi(z_k)-\alpha z_k)/\lambda$. Its marginal density there is $\lambda\phi(z_k)$. Intersections of distinct moving faces have zero conditional mass. The density derivative is integrable.

With $c=4.45$ we use
$$
 \frac1q\mathbb E[(\|Z\|^2-4)D]\ \ge\ c F(q)/q-1.77 .
$$
To see the numerical input, condition on a true value $tq/6$ for $0<t\le6$. The centered radius has law $Y_t=z_t(q)^2+\chi^2_3-4$. The contribution of that truth to $D$ lies between $\mathbf1_{\{t\le1\}}/6$ and $1/\lceil t\rceil$. A valid penalty is therefore
$$
 \frac46\left(\int_0^6\frac{\mathbb E(c-Y_t)_+}{\lceil t\rceil}\,dt
 -\frac16\int_0^1\mathbb E(Y_t-c)_+\,dt\right)
$$
at $q=Q$. Both signed terms are nondecreasing in $q$ and, inside each unit bin, in $t$. The right-endpoint sums in [dilation.py](dawn/n5/dilation.py) use the truncated chi-square moments and give an upper bound below $1.77$ with either 2,048 or 4,096 subdivisions per unit.

## Losses across several ranks

Fix an anchor $i$. For its three true companions and the two signals, use the **same** regression residual vector on all six faces. A companion with correlation $\rho$ to the anchor then has latent value $-\rho z_k+\sqrt{1-\rho^2}\,T$ on face $k$, with $V=\Phi(T)$ uniform. Call the companion negative if $\rho<0$ and nonnegative otherwise. Count zero correlations in the latter class. No independence of these residuals is assumed.

Only an effective crossing changes $D$. In this case the new rank is $k$, its list has exactly $k$ members including the anchor, and the old list is a subset. For a negative change let the old list have $s$ true companions and $a$ signals, $r=s+a$. Let the new list include $g$ signals. Necessarily
$$
 1\le s\le3,\quad 1\le g\le2,\quad 0\le a\le g,\quad
 s+1+g\le k\le4+g,\quad
 k(-\Delta_{ik})=g-ka/r>0 .
$$
An empty old list cannot cause a loss. The old anchor was absent, since it failed at rank $k$ and at every lower rank.

Suppose $j$ negative companions occur in the new list. Put $d=g+j$ and $i_+=k-1-d$. Along effective crossings ordered by $k$, **$d$ strictly increases**. Indeed, for $l>k$ the $l-1-d_l$ nonnegative companions passing at rank $l$ on face $l$ also pass at rank $l$ on face $k$. Add the anchor and the $d_k$ other members carried forward from rank $k$. If $d_k\ge d_l$ this gives at least $l$ passes, contradicting maximality of $k$. This is the [effective-rank argument](dawn/n5/change.md), applied to the loss subsequence.

The following upper cuts on $V$ are necessary. Use $z_u(Q)$ in the table.

|Companion|In new list at $k$|In old list at $r$|
|---|---:|---:|
|Nonnegative|$1/2$|$\Phi(-\sqrt{z_r(Q)^2-z_k(Q)^2})$|
|Negative|$k/120$|$r/120$|

For a nonnegative correlation the old-list requirement follows from
$$
 \frac{z_r(q)-\rho z_k(q)}{\sqrt{1-\rho^2}}
 \ \ge\ \sqrt{z_r(q)^2-z_k(q)^2}.
$$
Squaring reduces it to $(\rho z_r-z_k)^2\ge0$. The difference of squares on the right decreases with $q$, since $x\Phi(-x)/\phi(x)$ increases for $x>0$. For example substitute $u=xt$ in the Mills integral to obtain $\int_0^\infty e^{-u-u^2/(2x^2)}du$. A negative correlation raises the conditional mean, giving the last row directly. Also $z_k/\{\Phi(-z_k)/\phi(z_k)\}$ increases with $z_k>0$, so $v_k(q)$ increases with $q$. At $L$ every speed is positive. At $Q$ their ceilings in millionths are
$$
 (1376,\ 190223,\ 298953,\ 375140,\ 433598,\ 480893).
$$

## Integer majorants for the losses

Round each residual cut up to a multiple of $10^{-5}$, add the endpoint 1 and index a bin by its right endpoint. A weak comparison with a rounded cut cannot exclude a possible event. The nonnegative and negative grids in units of $10^{-5}$ are
$$
\begin{aligned}
 P={}&(4099,4917,6193,8462,8848,10807,\\
 &14019,14326,17930,20869,50000,100000),\\
 N={}&(834,1667,2500,3334,4167,5000,100000).
\end{aligned}
$$
Let $b$ be the number of negative companions. For fixed bins, require enough new-list candidates of each sign to supply $i_+,j$. If $p_0,n_0$ count the companions under the respective old-list cuts, also require
$$
 \min(i_+,p_0)+\min(j,n_0)\ \ge\ s .
$$
Dropping further restrictions can only increase the bound. For every feasible step use cost $(g-ka/r)\widehat v_k$, with $\widehat v_k$ the upper speed. Maximize their sum over chains strictly increasing in both $k$ and $d$. The empty chain costs zero. [wider.py](wider.py) processes each rank once, using for each extension only states from earlier ranks with smaller $d$.

In [left-prices.json](left-prices.json) integer prices are in units of $10^{-6}$. For $b=0$ use one symmetric pair table in lexicographic order of unordered bin pairs with repetition. Sum the prices of the three pairs. For $b=1,2$ use the nonnegative grid prices followed by the negative grid prices, and for $b=3$ only the negative prices. Sum these single-companion prices. Each sum majorizes the chain maximum by exact rational arithmetic.

There are 364, 546, 336 and 84 sorted states. A separate [labelled check](loss_labels.py) visits all $19^3=6859$ assignments of signs and bins, enumerates absent, new-only and old-and-new list memberships for all five other items, and tries all chains explicitly. Its [output](logs/loss-labels.txt) gives strictly positive minimum slacks even after the upward rounding. This checks the finite inequalities independently of the dynamic program.

## Taking expectations without choosing a correlation

For $b\ge1$ multiply each single-bin price by the bin width, using only uniform marginals. For $b=0$ a pair has an arbitrary Gaussian copula with correlation $\cos(\pi t)$, $0\le t\le1$. Denote its bin price by $w$ and its expectation by $J(t)$. At $t=0$, $J$ is the sum of diagonal prices times the widths. For interior cuts $a,b'$ let $a^+,b'^+$ be their successors and put
$$
 D_{ab'}=w(a,b')-w(a^+,b')-w(a,b'^+)+w(a^+,b'^+).
$$
By rectangular differencing, $J(t)-J(0)$ is the sum of $D_{ab'}$ times the changes in the lower-rectangle probabilities. Terms involving a fixed marginal disappear. Put $x=-\Phi^{-1}(a)$, $y=-\Phi^{-1}(b')$. Differentiating the bivariate normal rectangle probability in its correlation gives the density at the corner. Equivalently, differentiate the density under the integral and integrate its mixed spatial derivative. In angle coordinates the derivative is
$$
 -\frac12\exp\left\{
 -\frac{(x+y)^2}{4(1+\cos(\pi t))}
 -\frac{(x-y)^2}{4(1-\cos(\pi t))}
 \right\}.
$$
For identical cuts the second numerator is exactly zero. Integrate over the interior and use continuity at singular endpoints. The absolute derivative is unimodal since the negative log apart from a constant is convex in $\cos(\pi t)$. Its height is at most $1/2$ and total variation at most 1. On a mesh of $M$ intervals, midpoint integration to any mesh node has error at most $1/(2M)$ for each rectangle. On each half panel the error is bounded by its length times its variation. A point lies within $1/(2M)$ of a node, adding at most $1/(4M)$. Thus add $3\sum |D_{ab'}|/(4M)$ to the maximum computed node value, counting off-diagonal terms twice when summed over the upper triangle. All values are divided by the price scale.

Multiply by $4/6$ for the anchors and, for $b=0$, by three pairs. With $M=32768$, upward rounded bounds are as follows. [Doubling the mesh](logs/wider-fine.txt) gives the same conclusion.

|Negative companions|Total coefficient bounded above by|
|---:|---:|
|0|0.188542|
|1|0.190098|
|2|0.117154|
|3|0.074792|

We used the maximum over sign counts to cover each anchor. Hence $0.191$ bounds the total loss coefficient, including all four anchors.

## Integrating the two inequalities

On the left $F'\ge\alpha cF/q-\alpha(1.77)-0.191$. Integrate with factor $q^{-\alpha c}$, use $0<\alpha c<1$, and bound the integral weight $(q_*/q)^{\alpha c}$ by one. Concavity gives $(1-\delta/Q)^{\alpha c}\le1-\alpha c\delta/Q$. For $\delta=Q-q_*$,
$$
\begin{aligned}
G(q_*)-f_{4,6}(q_*)>{}&B-U\\
&-\delta[1.00667+0.191+\alpha(1.77-cU/Q)].
\end{aligned}
$$
At $\delta=0.000121$ the right side is $2520457/20000000000000>1.2\cdot10^{-7}$.

On the right use [the radial argument, equations (5)–(7)](dawn/n5/radial.md) unchanged with $c_+=0.71$. Its integer prices for $(4,+1,710)$ cover the full original displacement of $0.0003$. Rechecking the 30,870 labels and refining the six integrals to 3,072 subdivisions per bin gives a cost below $C=1.00626$. A second run uses 4,608. For $\delta=q_*-Q$ this yields
$$
\begin{aligned}
G(q_*)-f_{4,6}(q_*)>{}&B-U\\
&-\delta[c_+U/Q-1.0065+C(1+c_+\delta/(2Q))].
\end{aligned}
$$
At $\delta=0.000134$ the right side is $1950540953/125000000000000000>1.5\cdot10^{-8}$. Both loss bounds are largest at the outer endpoint. This proves the stated interval, conditional on the central certificates and the cited continuous estimates.

The [standard run](logs/wider.txt) and [refined run](logs/wider-fine.txt) use real-ball arithmetic for integration and exact fractions for the final comparisons. Neither uses an optimization solver. These calculations do not give the exact supremum, and the interval endpoints are not asserted to be sharp.
