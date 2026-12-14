# A six-test bound with at most three true nulls

**Result under review.** In the one-sided model with arbitrary Gaussian correlations and nondecreasing Borel alternatives, suppose $0.049900\le q\le0.050117$ and $K=6$. With at most three true nulls we get $\mathrm{FDR}<q$ on the entire interval. The [global-null example](six-null.md) exceeds $q$ throughout. The cases of four and five true nulls are separate.

We give a reconstruction using the isolated-bin method of the [five-test work](../research/next/five/k5.md). Here three alternative coordinates can change. Their decisions at ranks 2, 3 and 4 are checked together, including the order in which a single alternative can cross several thresholds.

## 1. The score before and after isolation

Let $h=q/6$. **In this note the bins start at 1.** The bin $b$ is the first $j$ with $P\le jh$, and is 7 if none exists. If at most two true nulls are present, the marginal bound $2h\sum_{j=1}^6 1/j=4.9h$ suffices. Suppose there are three true nulls, with sorted bins $b_{(j)}$. Define

$$
 H(b)=\max\left(\{0\}\cup
 \left\{\frac{j}{\max(j,b_{(j)})}:1\le j\le3,\ b_{(j)}\le j+3\right\}\right).
$$

If $j$ true nulls and $m$ alternatives are rejected, $b_{(j)}\le j+m$ and $m\le3$, proving $\mathrm{FDP}\le H$. Let $L=H-\mathrm{FDP}$.

For a true anchor $i$, let $C_i$ mean that both other true bins exceed 5 and at least one is 7. On $C_i$ and $b_i=k\le4$, ranks 5 and 6 cannot pass. Also $H=1/k$. Set

$$
 T=\max\{r\in\{1,2,3,4\}:\text{at least }r-1
                      \text{ alternatives pass }rh\}.
$$

The actual FDP there is $\mathbf1\{T\ge k\}/T$. These isolated events are disjoint over the anchors.

Couple the four conditional samples $b_i=k$ with the same uniform relative position in the bin and the same Gaussian regression residuals of all other coordinates, as in [the four-test proof](four.md). Let $I_i$ be the event that $C_i$ holds in all four samples, and write $p_i=\Pr(I_i)$. Record each alternative by the first passing rank among 2, 3, 4, using 5 if it fails all three. As $k$ increases its four symbols form a nondecreasing or nonincreasing path. There are 66 such paths, allowing equality throughout.

## 2. A finite switch inequality

Write $M_{a,k,r}$ for the event that alternative $a$ changes from failing $rh$ to passing it between samples $k$ and $k+1$. Let $T_k$ be the value of $T$ in sample $k$. For each row of the table, $w$ consists of three successive triples of weights for $r=2,3,4$, and $c$ is the common row sum of these triples.

| $t$ | $6w$ at step 1 | $6w$ at step 2 | $6w$ at step 3 | $6c$ |
|---:|---:|---:|---:|---:|
| 0 | 0, 0, 0 | 0, 0, 0 | 0, 0, 0 | 0 |
| $3/2$ | 3, 0, 0 | 0, 3, 0 | 0, 0, 3 | 3 |
| $7/2$ | 9, 0, 0 | 0, 3, 6 | 0, 0, 9 | 9 |
| 4 | 10, 1, 0 | 0, 3, 8 | 0, 0, 11 | 11 |

The [verifier](check_six_three.py) checks the following on all $66^3=287496$ labelled triples.

$$
 25-\sum_{k=1}^4\frac{12}{T_k}\mathbf1\{T_k\ge k\}
 \ge t-\sum_{a,k,r}w_{kr}\mathbf1_{M_{a,k,r}}.
$$

The left side is 12 times the sum of the isolated losses since $12\sum_{k=1}^4 1/k=25$. The program also verifies that one path can incur total switch charge at most $c$. Multiply by $\mathbf1_{I_i}$, take expectations, and drop that indicator on the nonnegative charges. Equal bin lengths and disjointness give

$$
 \frac{\mathbb E L}{h}\ge
 \frac1{12}\sum_{i=1}^3(t p_i-\text{expected switch charge at }i).
$$

## 3. Two geometric bounds

**Isolation.** Put $B_i=\mathbf1\{b_i=1,\ C_i^c\}$. The probability of $C_i$ in sample 1 is $1-\mathbb E B_i/h$. A nonnegatively correlated true neighbour can only move to larger bins. For a negatively correlated neighbour, loss of $C_i$ requires crossing threshold 5 or 6 in the adverse direction. With normalized true rectangles $C^{ij}(r,s)=\Pr(P_i\le rh,P_j\le sh)/h$ set

$$
 \Delta_{ij}=\mathbf1\{\rho_{ij}<0\}\sum_{s=5}^6
  [C^{ij}(4,s)-C^{ij}(3,s)-C^{ij}(1,s)] .
$$

Each difference is a conditional probability in sample 4 minus that in sample 1, and the coupling is monotone. The union bound yields $p_i\ge1-\mathbb E B_i/h-\sum_{j\ne i}\Delta_{ij}$. Each pair occurs twice with equal cost.

**Alternative directions.** Represent the Gaussian coordinates by unit vectors, valid also when the joint matrix is singular. Use the angle $d$ between an anchor vector and the negative of the alternative vector. For $d\ge\pi/2$ there is no adverse switch. For $0<d<\pi/2$ a switch at a particular threshold requires a standard normal regression noise to fall in an interval whose length equals the coupled anchor increment times $\cot d$. An interval of length $u$ contains mass at most $\operatorname{erf}(u/\sqrt8)$. This is concave for $u\ge0$, so we can use the mean anchor increment.

Let $z_k=\Phi^{-1}(kh)$ and $\phi(z_0)=0$. The increment from bin $k$ to $k+1$ has mean

$$
 \delta_k=\{2\phi(z_k)-\phi(z_{k-1})-\phi(z_{k+1})\}/h .
$$

It increases with $h$ here. Indeed the derivative of $\Phi^{-1}(hu)$ in $\log h$ is $\Phi(x)/\phi(x)$ at $x=\Phi^{-1}(hu)$, increasing in $u$. Bound all increments at the largest level. Define

$$
 G(d)=\min\left(1,\sum_{k=1}^3
  \operatorname{erf}(\delta_k\cot d/\sqrt8)\right)
$$

in the acute range, taking 1 at zero and zero for nonacute angles. The common step sum and the single-path cap bound the expected charge from this signal at this anchor by $cG(d)$.

Suppose the minimum true-pair angle is at least $\alpha$. For one alternative take the closest true direction at angle $u$. If $u\ge\pi/2$ all charges vanish. Otherwise each remaining angle is at least $\max(u,\alpha-u)$ by the triangle inequality. The sum of expected charges over three signals and three anchors is at most $3c\Omega(\alpha)$, where

$$
 \Omega(\alpha)=\sup_{0\le u\le\pi/2}
       [G(u)+2G(\max(u,\alpha-u))].
$$

The program divides this interval in steps of $\pi/16384$. In $[a,b]$ it takes $G(a)+2G(\max(a,\alpha-b))$ with each $G$ rounded up. This includes the perfectly aligned and orthogonal cases.

## 4. Simultaneous control of the level and the correlations

Write $h_-=499/60000$ and $h_+=50117/6000000$. Set $\gamma=h_+/h_-$. Both $H$ and every $B_i$ are nondecreasing in the level at a fixed sample. For $B_i$ the first event is $P_i\le h$ and the other condition is a union of increasing threshold events. Thus

$$
 \frac{\mathrm{FDR}}h\le
 \gamma\frac{\mathbb E_{h_+}(H+(t/12)\sum_i B_i)}{h_+}
 -\frac t4+\frac t6\sum_{i<j}\Delta_{ij}+\frac c4\Omega(\alpha).
$$

Here the subscript indicates where to evaluate the true-bin functions. The alternative functions do not occur in those functions. Their switch costs have already been bounded at the upper endpoint.

Use units $S=120000$. The [ten integer witnesses](prices-six-three.json) cover consecutive bands of the smallest true-pair angle in units of $\pi/512$. Mark a closest pair as $(1,2)$, with the other two angles at least the left endpoint of the band. The first two fields are the band endpoints and the third is $2t$. The last field lists three price matrices for $12,23,13$ in that order, extended by zero on bin 7. For all $7^3$ labelled bins per row the checker requires

$$
 S\left(H+\frac t{12}\sum_i B_i-\sum_i\frac{\mathbf1\{b_i\le4\}}{b_i}\right)
 \le\sum_{ij} W^{ij}_{b_i b_j}.
$$

The removed single-coordinate terms give $25/4$ after expectation and division by $h_+$. Take the mixed first differences of the matrices to turn bin masses into signed prices on the cumulative tables.

On nonnegative correlations the correction $\Delta$ vanishes. The table generator uses the [padded angular chords](four-certificate.md) at $h_+$ and the appropriate half-angle band. At a band endpoint, a numerical guess for the interpolation panel is accepted only after an interval comparison proves containment. The signed price on the joint chords is bounded by its endpoint values with outward rounding. The omitted short initial segment is included in the padding.

On negative correlations each $C(r,s)$ increases with $h$ by the convexity calculation in that same certificate, now with $r,s\le6$. Bound positive terms in $\Delta$ at $h_+$ and negative terms at $h_-$. Use the same angular coordinate for both tables and the signed price. The bound is a linear expression plus the positive part of a linear expression, so its maximum on the chords occurs at an endpoint. The program allows the full negative branch whenever the band requires it. Maximizing each edge separately can only raise the upper bound.

[The run](logs/six-three.txt) gives a largest rounded upper bound of $5.99044150$ for $\mathrm{FDR}/h$, below 6. The computation uses 112-bit balls, probability scale $10^8$, integer checks and rational final comparisons. This is an upper bound for the stated configurations only.
