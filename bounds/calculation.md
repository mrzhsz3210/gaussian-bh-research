# Last crossings and negative Gaussian correlation

We use a common calculation for [six global nulls](six-null.md), [one shifted coordinate](small-level.md) and [203 two-sided tests](two-sided-203.md). This note records the identities and the error estimates used by the programs. No sampling error or stochastic confidence bound enters these calculations.

## 1. A deterministic rank calculation

For $K$ tests and level $q$, write $h=q/K$. A value passes rank $j$ when it is at most $jh$. Let $R$ be the last passing rank of the sorted values, or zero if none exists. The false discovery proportion is the number of rejected true nulls divided by $R\vee1$. Its expectation is the FDR.

Suppose $n$ null coordinates are independent with the same cumulative bin masses $c_j$ through ranks $1,\ldots,L$. The remaining $m=K-n$ coordinates are fixed at a common first passing rank $g$, with $g=L+1$ denoting absence from the retained ranks. We use $m=0,1,2$. Put $M=L-m$ and $b_j=j-m\mathbf1\{j\ge g\}$. With $N_j$ the number of nulls passing rank $j$, consider the following bounded score.

1. Give zero if $N_L>M$.
2. Otherwise take the last $j\le L$ for which $N_j\ge b_j$ and score $N_j/j$, or zero if no crossing occurs.

At a last crossing, $N_j=b_j$. A larger count forces another crossing at $j+1$, and at the cap it contradicts $N_L\le M\le b_L$. For $L=K$ the discard condition never occurs and the score is the full FDP. In [the truncated application](two-sided-203.md) an extra comparison controls the difference from the full FDP.

Let $U_b$ be the mass on which at most $M-b$ of $n-b$ further nulls pass rank $L$. Write $p=c_L$. Then

$$
 U_M=(1-p)^{n-M},\qquad
 U_b=U_{b+1}+\binom{n-b-1}{M-b}p^{M-b}(1-p)^{n-M}.
$$

Conditioning on one further entry proves this recursion. In the unrestricted case $U_b=1$. Write $H_j$ for the mass on the remaining $n-b_j$ entries with the cap respected and no later crossing, given that $b_j$ fixed entries already pass $j$. Start from $U_{b_j}$ and subtract the cases with a later last crossing $l$. The extra $b_l-b_j$ entries may be chosen in $\binom{n-b_j}{b_l-b_j}$ ways and must pass $l$. The condition of no still later crossing, including the cap, excludes additional entries at or below $l$. Therefore

$$
 H_j=U_{b_j}-
  \sum_{\substack{l>j\\b_l\ge b_j}}
  \binom{n-b_j}{b_l-b_j} c_l^{b_l-b_j} H_l,
 \qquad
 T=\sum_j\frac{b_j}{j}\binom n{b_j} c_j^{b_j}H_j .
$$

For the expected score $T$ only $1\le b_j\le M$ need be retained. A zero-null crossing cannot be the last after a positive number of nulls has already passed. For a global null one can equivalently subtract the no-crossing mass from one. The [six-test program](check_six_null.py) does this before normalizing individual masses.

A second implementation eliminates earlier rows instead. Using $\binom n{b_r}\binom{n-b_r}{b_j-b_r}=\binom n{b_j}\binom{b_j}{b_r}$ gives

$$
 D_j=\frac{b_j}j c_j^{b_j}
 -\sum_{\substack{r<j\\b_r\le b_j}}
 \binom{b_j}{b_r}D_r c_j^{b_j-b_r},\qquad
 T=\sum_j\binom n{b_j}D_j U_{b_j}.
$$

All identities are finite partitions and polynomial identities. They remain valid for unit-mass signed or complex measures. [Exact checks](check_cells.py) compare both versions against labelled outcomes for small sizes, every gate, signed masses and truncated ranks. They also check the average of two gate choices used below.

## 2. An auxiliary Fourier variable

Let $E$ have standard normal margins and common correlation $\rho<0$, with $\lambda=1+(n-1)\rho>0$. Define

$$
 \beta^2=-\rho/\lambda,\qquad \gamma^2=1+n\beta^2=(1-\rho)/\lambda.
$$

Against independent standard normals $Y_i$, the law of $E/\sqrt{1-\rho}$ has density ratio

$$
 \gamma\exp\{-\tfrac12\beta^2(\textstyle\sum_iY_i)^2\}.
$$

Indeed the scaled covariance equals $I+\rho\mathbf1\mathbf1^\top/(1-\rho)$, with determinant $\gamma^{-2}$ and inverse $I+\beta^2\mathbf1\mathbf1^\top$. Use $W=\beta\sum_iY_i$. For a score $0\le F(Y)\le1$ evaluated at the appropriately rescaled bins,

$$
 \gamma\mathbb E[F(Y)e^{-W^2/2}]
 =\frac{\gamma}{\sqrt{2\pi}}\int_{\mathbb R}e^{-t^2/2}
            \mathbb E[F(Y)e^{itW}]\,dt .
$$

The integral is absolutely convergent. For frequency $\omega=\beta t$, the one-coordinate measure $\phi(y)e^{i\omega y}dy$ has mass $M_\omega=e^{-\omega^2/2}$ and lower-tail mass $M_\omega\Phi(x-i\omega)$ at $x$. Differentiate in the real endpoint and use the limit at minus infinity to check this identity. Here $\Phi$ is the entire normal CDF. Upper tails use $M_\omega\Phi(-x+i\omega)$. Taking out $M_\omega^n$ changes the Gaussian factor to $\exp(-\gamma^2t^2/2)$ and leaves unit-mass inputs for Section 1. Negative and positive frequencies are conjugate.

## 3. Error of the equally spaced sum

Take spacing $\delta=1/d$. Periodizing a Gaussian gives

$$
 \frac{\delta}{\sqrt{2\pi}}\sum_{j\in\mathbb Z}
 e^{-(j\delta)^2/2}e^{ij\delta u}
 =\sum_{k\in\mathbb Z}e^{-(u+2\pi kd)^2/2}.
$$

Integrating one period against the $j$th exponential gives the Fourier coefficient on the left. Both series converge absolutely. Use $u=W$, multiply by $\gamma F$ and average. The $k=0$ term is the desired integral. Dropping the score bounds each other shift by $\exp(-(2\pi kd)^2/(2\gamma^2))$, since $W$ is normal of variance $\gamma^2-1$. The total error from the extra shifts is at most

$$
 \frac{2r}{1-r},\qquad r=e^{-2\pi^2d^2/\gamma^2}.
$$

The discarded nodes $|j|>N$ cost at most $2\gamma\bar\Phi(N/d)$ by monotonicity of the Gaussian density and $|\mathbb E[F e^{itW}]|\le1$. The [203-test calculation](two-sided-203.md) rescales the frequency and improves this last bound using the small active mass of a bin.

## 4. Enclosing an outer integral

Suppose the integrand of a panel centered at $c$ has an analytic extension of modulus at most $B$ on the disk of radius $R$, with panel half-width $w<R$. A positive $m$-node Gauss–Legendre rule is exact through degree $2m-1$. On the panel the Taylor remainder is at most $B(w/R)^{2m}/(1-w/R)$ by Cauchy's estimate. Both the integral and the rule have mass $2w$, giving error at most

$$
 4wB\frac{(w/R)^{2m}}{1-w/R}.
$$

Even at a gate change one uses the analytic continuation from the interior of that panel, keeping the gate fixed. No smoothness across gates is required. For a Gaussian density translated with slope vector $u$ and covariance $V$, a complex displacement $i y$ multiplies its absolute integral by $\exp(y^2 u^\top V^{-1}u/2)$. Completing the square proves this bound for any fixed real score between zero and one. Integrable domination on compact disks justifies the analytic extension.

The [small-level program](check_small.py) bounds the analytic **exact** integrand and pays the Fourier error at every real node with its positive weight. The [203-test program](check_203.py) bounds the analytic **finite sum** and pays a uniform Fourier error after integration. These two error budgets are different. Numerical enclosures use real and complex balls, including the Gauss nodes and weights, through python-flint.
