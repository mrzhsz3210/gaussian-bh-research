# Four two-sided tests with at least one signal

**Statement under review.** At $q=1/20$, take four jointly Gaussian statistics of unit variance with arbitrary correlations, possibly singular. Report two-sided values $2\bar\Phi(|X_i+\mu_i|)$, where the $X_i$ are centered. For configurations with at most three true nulls ($\mu_i=0$), the FDR is strictly below $q$. The proof below does not cover the all-null event.

[Zhang, Theorem 3.1](https://arxiv.org/pdf/2611.02513v1#page=7) addresses three two-sided Gaussian nulls at $q=1/20$. [Meng, Proposition 3 and the finite-dimensional bounds](https://hexagonmath.org/2612.00070v1) gives control with exactly two true nulls and derives the lower endpoint 4 for the first possible dimension of failure at this level. Together with [our 203-test calculation](two-sided-203.md) this gives the bracket $4\le K^*(0.05)\le203$. Under the stated model, a four-test violation would now have to be all-null. The stronger lower endpoint 5 in the supplied summary is not established here.

## 1. A conditional loss from one switch

Let $h=1/80$. In this note each bin is the first passing rank in $\{1,2,3,4\}$, or 5 for none. For $n$ true values define

$$
 H_n(b)=\max\left(\{0\}\cup\left\{
 \frac{j}{\max(j,b_{(j)})}:1\le j\le n,\ b_{(j)}\le j+4-n\right\}\right).
$$

The FDP is at most this oracle score since rejecting $j$ true nulls can involve at most $4-n$ alternatives. For zero or one true null the bound is at most $h\sum_{j=1}^4 1/j<q$ in expectation.

For three true nulls, let $C_i$ be the event that both other true bins exceed 3 and at least one is 5. Write $B_i=\mathbf1\{b_i=1,C_i^c\}$. On $C_i$ with $b_i\le2$ no rank above 2 can pass. In bin 1 the oracle loss $H_3-\mathrm{FDP}$ is $1/2$ if the signal passes $2h$ and zero otherwise. In bin 2 it is $1/2$ if the signal fails $2h$ and zero otherwise. These isolated regions are disjoint over the true anchors.

For anchor $i$ couple the two conditional samples using the same sign, uniform relative bin position and Gaussian regression residuals of all companions. The sign is fair and independent of the absolute coordinate. Let $p_i$ be the probability that $C_i$ holds in both samples. Denote by $e_i$ the chance that the signal changes from failure to success at $2h$. On simultaneous isolation, unless this adverse switch occurs, at least one of the two losses is $1/2$. For any $0\le t_i\le1$,

$$
 \frac{\mathrm{FDR}}h\le
 \frac{\mathbb E H_3}h-\frac12\sum_i t_i(p_i-e_i).
$$

## 2. Pair probabilities and adverse directions

Write $C_{\rho}(r,s)$ for the one-sided normalized rectangle at **step $h/2$** and let $a=|\rho_{ij}|$. The absolute-value pair rectangle, normalized by $h$, is $C_{a}(r,s)+C_{-a}(r,s)$ by summing the four sign quadrants. In the coupled samples orient the neighbour by an overall sign so its conditional mean is $a|X_i|$. This mean decreases as the anchor goes from bin 1 to bin 2. A new absolute-value exceedance can then occur only through the opposite tail. The probability of crossing that tail at threshold $sh$ is $C_{-a}(2,s)-2C_{-a}(1,s)$, the difference between the two conditional probabilities. Consequently

$$
 p_i\ge1-\frac{\mathbb E B_i}h-\sum_{j\ne i}\Delta_{ij},
 \qquad \Delta_{ij}=\sum_{s=3}^4[C_{-a}(2,s)-2C_{-a}(1,s)] .
$$

For the signal reverse its statistic if necessary to make its mean $\mu$ positive, and let $d_i=\arccos|\rho_{i4}|$. The two conditional mean paths are $\mu\pm|\rho_{i4}||X_i|$. On the plus path the mean is nonnegative and decreasing. A new rejection requires reaching the negative tail in sample 2. Because the conditional standard deviation is at most one, the probability is at most $h$. On the minus path the mean increases and only the positive tail can be newly reached. Use the interval length estimate of [the six-test argument](six-three.md). With $z_j=-\Phi^{-1}(jh/2)$ put

$$
 w=\frac{2\phi(z_1)-\phi(z_2)}{h/2},\qquad
 G(d)=\operatorname{erf}(w\cot d/\sqrt8).
$$

At zero take $G=1$ and at $\pi/2$ take zero. Averaging the signs gives $e_i\le(h+G(d_i))/2$.

Angles $\arccos|\rho_{ij}|$ are distances between unoriented lines in the Gaussian vector representation. They satisfy the triangle inequality by choosing signs to minimize both distances to the middle vector. If the smallest true angle is at least $\alpha$, at most one $d_i$ can be below $\alpha/2$. Thus, writing $T=\sum_i t_i$ and $t_*=\max_i t_i$,

$$
 \frac12\sum_i t_i e_i\le
 \frac14\{hT+t_*+(T-t_*)G(\alpha/2)\}.
$$

## 3. The finite comparison

[The five rows](prices-folded.json) mark pair 12 as a closest pair. The two first entries are the endpoints of its angle interval in units of $\pi/512$. Other angles can range from the left endpoint through $\pi/2$. After these endpoints come the three isolation weights, three bivariate prices in order $12,23,13$ and 12 additional single-coordinate prices. All prices and weights use scale $S=120000$. With weights converted to $t_i$ and the prices $W,c$ still in integer units, check every labelled triple against

$$
 \begin{aligned}
 S\left(H_3-\sum_i\frac{\mathbf1\{b_i\le2\}}{b_i}
             +\tfrac12\sum_i t_i B_i\right)
 \le\sum_i c_{i,b_i}+\sum_{i<j}W^{ij}_{b_i b_j}.
 \end{aligned}
$$

Prices involving bin 5 are zero. The three removed singleton terms have total mean $4.5h$. Add the normalized expectations of the displayed prices, subtract $T/2$, then add the signal bound and $\sum_{i<j}(t_i+t_j)\Delta_{ij}/2$.

For two true nulls use $H_2$ directly. Subtract each singleton score $\mathbf1\{b_i\le3\}/b_i$ and take the remaining bivariate function as the pair price. The two removed terms have mean $11h/3$. No restriction on the alternatives is used in this case.

[The checker](check_folded.py) converts each bivariate price into cumulative coefficients. It takes the two sign branches at the same half-angle, incorporates the correction into the negative branch and maximizes a linear combination of [padded chords](four-certificate.md) on each applicable band. The maximum of the chords occurs at an endpoint. All ball calculations use 112 bits. The [log](logs/folded.txt) gives upper bounds on FDR divided by $h$ of 3.63961624 for two true nulls and 3.96994104 for three, both below four.
