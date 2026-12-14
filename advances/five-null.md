# A certified five-test global-null benchmark at 5%

**Scope.** For five one-sided Gaussian nulls take $q=1/20$ and every off-diagonal correlation equal to $-1/7$. Write $p_*$ for the probability of at least one BH rejection under this particular matrix. Two quadrature grids with explicit error bounds give

$$
 0.050146173694832666 < p_* < 0.050146173694832667 .
$$

In particular $s_5(0.05)\ge p_*>0.05014617$. A proof that every mixed configuration has FDR at most $0.05014617$ would settle the comparison at this level. This calculation supplies only the global-null side. The proposed matrix and a lower target of $0.05014615$ were reported in a supplied progress summary. We reconstruct the calculation here without its missing certificate.

## 1. Turn a negative correlation into a Fourier integral

Let $B$ be the event that some rank $j$ passes $j/100$. The covariance is $\Sigma=(8I-\mathbf1\mathbf1^\top)/7$, with eigenvalues $3/7$ and $8/7$. Put $\sigma^2=8/7$. Relative to five independent standard normals $Y_1,\ldots,Y_5$, the density of $X/\sigma$ has ratio

$$
 L(y)=\sqrt{8/3}\exp\left(-\frac{(\sum_i y_i)^2}{6}\right).
$$

Indeed the scaled covariance is $I-\mathbf1\mathbf1^\top/8$, its determinant is $3/8$ and its inverse is $I+\mathbf1\mathbf1^\top/3$. In the independent model evaluate $B$ with $p_i=\Phi(\sigma Y_i)$. Set $W=\sum_i Y_i/\sqrt 3$ and $c=\sqrt{8/3}$. The Gaussian characteristic function gives

$$
 p_*=c\,\mathbb E[\mathbf1_B e^{-W^2/2}]
 =\frac c{\sqrt{2\pi}}\int_{\mathbb R} e^{-t^2/2}
       \mathbb E[\mathbf1_B e^{itW}]\,dt .
$$

The integral is absolutely convergent. We next compute its integrand without any multivariate normal CDF.

## 2. Last-crossing recursion

For fixed real $t$ let $w=t/\sqrt3$, $M=e^{-w^2/2}$, and $a_j=\Phi^{-1}(j/100)/\sigma$. With the complex measure $\phi(y)e^{iwy}\,dy$, the mass below $a_j$ is

$$
 F_j=M\Phi(a_j-iw).
$$

Here $\Phi$ is its entire extension. Differentiation in $a_j$ and the limit at $-\infty$ give the identity. For $k=0,\ldots,5$, let $R_k$ be the complex mass of $5-k$ independent entries for which the $l$-th sorted entry exceeds $a_{k+l}$ for every $1\le l\le 5-k$. Partition according to the last crossing to get

$$
 R_5=1,\qquad
 R_k=M^{5-k}-\sum_{j=k+1}^5
    \binom{5-k}{j-k}F_j^{j-k}R_j .
$$

At last crossing $j$, exactly $j-k$ of the remaining entries are at most $a_j$. All others miss their subsequent thresholds. This argument is an identity of finite sums over disjoint events, so signed or complex weights cause no problem. The desired expectation is $M^5-R_0$. The checker also compares the resulting polynomial with all $6^5=7776$ labelled bin assignments, coefficient by coefficient.

## 3. Rigorous grid error

Take spacing $\delta=1/d$ and nodes $t=j\delta$ with $|j|\le N$. For fixed real $u$, periodizing the standard normal density gives the absolutely convergent Fourier series

$$
 \frac{\delta}{\sqrt{2\pi}}\sum_{j\in\mathbb Z}
 e^{-(j\delta)^2/2} e^{ij\delta u}
 =\sum_{k\in\mathbb Z}e^{-(u+2\pi k/\delta)^2/2}.
$$

To see the normalization, the period on the right is $2\pi/\delta$. Its $j$-th coefficient is the integral over the real line of the unperiodized Gaussian against $e^{-ij\delta u}$ divided by that period. This gives the coefficient on the left.

The nonzero shifts are nonnegative. After multiplying by $c\mathbf1_B$ and averaging, drop the indicator to bound their sum. Since $W\sim N(0,5/3)$, the contribution of shift $k$ is then $e^{-3(2\pi kd)^2/16}$. Thus the aliasing error is at most $2r/(1-r)$ for $r=e^{-3(2\pi d)^2/16}$. The discarded grid tail has absolute value at most $2c\,\bar\Phi(N/d)$ by monotonicity on the positive half-line and $|\mathbb E[\mathbf1_B e^{itW}]|\le1$.

The [checker](check_five_null.py) evaluates the retained nodes with Arb real and complex balls and widens the result by both errors. Conjugate nodes are combined before summation. The grids $(d,N)=(4,40)$ and $(5,53)$ agree. Their respective discarded-term bounds are less than $2.49\times10^{-23}$ and $4.87\times10^{-26}$. See [the rerun log](logs/five-null.txt).

This benchmark is not asserted to maximize $s_5$ and leaves the four-null, one-alternative upper bound to be checked separately.
