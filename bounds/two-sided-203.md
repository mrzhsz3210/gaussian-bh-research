# A positive definite two-sided example at 5%

**Result under review.** For 203 correlated Gaussian tests at $q=1/20$, two nonzero means suffice to give $\mathrm{FDR}>0.050001$, or **more than 5.0001%**. The covariance is positive definite, with strictly positive off-diagonal entries. The bound concerns expected false discoveries as a fraction of all discoveries. It gives a small excess in a specific mathematical example and does not estimate the size of the problem in applications.

[Dobriban](https://arxiv.org/abs/2607.12208) gives large-dimensional two-sided examples. [Meng, Theorem 1 and Table 1](https://hexagonmath.org/pdf/2612.00070v1#page=5) gives finite examples including 220 tests at this level with two signals. The 203-test target was reported in the supplied December research brief. We reconstruct it with the following explicit parameters and error estimates. We make no assertion of minimality or priority.

## 1. The model

Take $K=203$, $n=201$ and independent $Z,G_1,G_2\sim N(0,1)$. Independently let $E$ be a Gaussian vector of $n$ standard normals with common correlation $\rho$. Set

$$
 a=\frac{697}{2500},\quad \rho=-\frac{499}{100000},\quad
 \mu=\frac{91051}{20000},\quad \epsilon=10^{-16}.
$$

Use two-sided values $2\bar\Phi(|T_i|)$ with statistics

$$
 \begin{aligned}
 T_i&=aZ+\sqrt{1-a^2}\,E_i&& (1\le i\le n),\\
 T_{n+l}&=\mu+\sqrt{1-\epsilon^2}\,Z+\epsilon G_l&& (l=1,2).
 \end{aligned}
$$

The residual eigenvalue $\lambda=1+200\rho=0.002$ is positive. The other residual eigenvalue is $1-\rho$. The null correlations are $a^2+(1-a^2)\rho>0$. Both signal noises have independent positive variance, which together with the nonsingular residual covariance proves strict positive definiteness.

First set $\epsilon=0$ so both signals are $\mu+Z$. Restoring the noise costs less than $10^{-12}$ in FDR. In fact, outside an event of probability at most $6\bar\Phi(12)$ the three scalar normals have absolute value at most 12. Then each signal changes by at most $12(\epsilon+\epsilon^2)<13\epsilon$. A changed decision requires the common unperturbed value to be within $13\epsilon$ of one of the $2K$ signed thresholds. Its density is at most $1/\sqrt{2\pi}$. Thus the total change is bounded by

$$
 6\bar\Phi(12)+\frac{4K\cdot13\epsilon}{\sqrt{2\pi}} .
$$

## 2. Fold the factor and cap the rank

Write $x_j=-\Phi^{-1}(jq/(2K))$. Integrate $y=|Z|$ only on $[0,11/2]$. Use the **sum** of the two conditional scores times $\phi(y)$, since the positive and negative portions each have that density. Dropping the rest can only lower the target integral. Reflection gives the same conditional null law for the two signs as far as absolute values are concerned.

On the positive side $\mu+y>x_1$ so both signals pass all ranks. On the negative side $\mu-y$ can pass rank $j$ on the retained interval only when $y\le\mu-x_j$. Indeed $|\,\mu-11/2\,|<x_K$ and $\mu>0$. For $y\ge2.7$ on the negative side both signals fail all ranks through the end of the integration interval, as can be checked at its two endpoints.

For speed use the score of [the calculation note](calculation.md) with $L=26$ and $M=24$. Discard cells with more than 24 nulls passing rank 26. For the other cells take the last crossing through 26. Signal gates 1, 2 and 3 give identical scores. Whenever at least one null is selected at rank 1 or 2 with gate at most 3, rank 3 must also pass. With no selected null the score is zero. Thus it suffices to split the interval at $\mu-x_j$ for $3\le j\le26$.

This truncated score can overstate the full score only at a later crossing $j\ge27$. When the signals already pass every rank, $1-2/j$ increases in $j$. When they fail every rank, any rejection has proportion one. It is enough to pay for the negative orientation with $0\le y\le2.7$. Any overstatement there is at most $2/27$.

In the independent reference law of the Fourier calculation put

$$
 s=\sqrt{(1-a^2)(1-\rho)},\quad
 \gamma=\sqrt{(1-\rho)/\lambda},\quad
 p_j(y)=\bar\Phi((x_j-ay)/s)+\bar\Phi((x_j+ay)/s).
$$

Here $p_j(y)$ increases for $y\ge0$ by differentiation. The correlated law has density ratio at most $\gamma$. A rank $j$ crossing requires at least $j-2$ true nulls inside that rank. A union over subsets and ranks bounds the cost by

$$
 \frac{2\gamma}{27}\sum_{j=27}^{203}\binom{201}{j-2} p_j(2.7)^{j-2}
 <1.4\cdot10^{-10}.
$$

This even omits the favorable factor from the probability of the specified range of $Z$.

## 3. The auxiliary frequency

Use $v=\gamma t$ in [the Fourier integral](calculation.md), so $\omega=\beta'v$ with $\beta'=\sqrt{-\rho/(1-\rho)}$. The normalized cumulative masses in the two-tail score are

$$
 c_j(v,y)=\Phi((ay-x_j)/s+i\omega)+
                 \Phi((-ay-x_j)/s-i\omega).
$$

The rescaled density factor is $\exp(-v^2/2)/\sqrt{2\pi}$. With $v=k/D$ and $|k|\le N$ the alias bound is $2r/(1-r)$ for $r=e^{-2\pi^2D^2}$. A sharper discarded-frequency estimate is needed because $\gamma$ is large.

Return to the **unnormalized** single-coordinate masses for this estimate. The sum of their absolute values over all bins through $L$ is at most $p_L(y)$ by the triangle inequality. The remaining bin is the total mass $e^{-\omega^2/2}$ minus the active masses, so its absolute value is at most $e^{-\omega^2/2}+p_L(y)$. Thus the sum of absolute masses of one coordinate at any omitted frequency is bounded by

$$
 b=\exp\left(-\frac{\beta'^2(N+1)^2}{2D^2}\right)+2p_L(11/2)<3/4 .
$$

For $n$ independent coordinates and a score between zero and one this becomes $b^n$. The remaining Gaussian factor before mass normalization is $e^{-v^2/(2\gamma^2)}$. The omitted positive and negative sums with spacing $1/D$, divided by $\sqrt{2\pi}$, are at most $\gamma$ by comparison with the integral from zero. Hence the frequency tail costs at most $\gamma b^n$. Both errors are per orientation. Since $2\int_0^{11/2}\phi(y)\,dy\le1$, their sum also bounds the integrated error.

## 4. The outer integral and the comparison

The finite frequency sum, with the two opposite frequencies paired, is analytic in the factor on each fixed gate piece. For its complex continuation use the sum of both frequencies, with agreement with the real-part computation on the real axis. Set $H=a/s$. On a complex disk of radius $R$ centered on the real axis, the total absolute integral of one normalized complex Gaussian density is at most $\exp((|\beta'v|+HR)^2/2)$. This follows by translating the Gaussian mean on the fixed real bin sets. Multiply over the $n$ coordinates and use $n\beta'^2<1$ to cancel the quadratic frequency term against the Gaussian weight. Including $\phi(y)$, both orientations and the sum of $2N+1$ nodes gives the bound

$$
 B=\frac{2(2N+1)}{2\pi D}
  \exp\left(\frac{(1+nH^2)R^2}{2}+\frac{nH\beta' NR}D\right).
$$

Use the Gauss–Legendre estimate from [the calculation note](calculation.md) on subpanels of half-width at most $R/3$.

| Check | $(D,N,R)$ | Outer nodes | Lower expression after deductions, rounded down |
|---|---|---:|---:|
| [176 bits](logs/two-sided-203.txt) | $(5/4,19,3/10)$ | 769 | 0.05000101773197 |
| [224 bits](logs/two-sided-203-fine.txt) | $(3/2,23,1/4)$ | 836 | 0.05000101773108 |

The two lower expressions need not coincide because the deducted error budgets differ. [The program](check_203.py) includes the cost of late crossings, frequency aliasing and truncation, outer integration and the positive definite perturbation. Both results are strictly above $0.050001$. Together with the lower-bound argument in [the mixed four-test note](folded-four.md), this places the first possible dimension of failure at 5% between 4 and 203 inclusive. The all-null four-test case remains necessary to raise that lower endpoint.
