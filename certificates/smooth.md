# A full-rank six-test example with smooth alternatives

**Proposition.** With six tests, four true nulls and nominal level $q=0.05$, there is a positive definite Gaussian model in which both signal functions are real analytic, strictly increasing and map the real line onto $(0,1)$, and
$$
 \mathrm{FDR}>0.05000147 .
$$
This construction uses the freedom of general monotone alternatives. The ordinary normal mean-shift model is a separate question. The covariance is nonsingular and very close to singular. The example exceeds the nominal level and still lies below the worst all-null value.

## Construction

Start with the [two-pair example](six.md) at $h=1/120$. In its notation set
$$
 Z=(X,X,Y,Y,-X,-Y),\quad
 \operatorname{corr}(X,Y)=-465724564989442865/10^{18}.
$$
Let $\xi$ consist of six independent standard normals independent of $Z$. Take $\epsilon=4\cdot10^{-6}$ and form
$$
 Z'=\sqrt{1-\epsilon^2}\, Z+\epsilon\xi .
$$
The covariance of $Z'$ has unit diagonal and minimum eigenvalue $\epsilon^2=1.6\cdot10^{-11}$, since the original covariance has rank two. The four nulls give $\Phi(Z'_i)$. For each of the last two coordinates $t=Z'_i$ take
$$
 \begin{aligned}
 c&=\Phi^{-1}(59/60),\qquad \tau=10^{-8},\\
 A(t)&=\frac{7\Phi(t+12)+6\Phi(2(t-c)/\tau)+227\Phi(t-12)}{240}.
 \end{aligned}
$$
The three positive coefficients sum to one after division by 240. Every derivative of order one in this sum is strictly positive. The limits at infinity are zero and one.

## Preserve the rank decisions

First apply the original step function to the perturbed signal coordinates. In terms of a reversed coordinate $t$ it equals $4h$ below $c$ and 1 above it. Equality has probability zero. To pass exactly the same BH cutoffs, a smooth signal need only lie in $(3h,4h]$ on the first side and in $(6h,1)$ on the second.

On $|t|\le6$ with $t\le c-\tau$ we have
$$
 3h<\frac{7\Phi(6)}{240}\le A(t)
 \le \frac{7+6\Phi(-2)+227\Phi(-6)}{240}<4h.
$$
On $|t|\le6$ with $t\ge c+\tau$ we have
$$
 A(t)\ge \frac{7\Phi(6)+6\Phi(2)}{240}>6h.
$$
For two signals the exceptional probability is at most $4\Phi(-6)+4\tau<4.4\cdot10^{-8}$ by the union bound and the normal density bound of one.

## Bound the effect of the independent noise

For two standard normal coordinates having correlation $\cos\theta$ with $0\le\theta<\pi/2$, the probability that they are on opposite sides of a fixed cutoff $x$ is
$$
 \frac1\pi\int_0^\theta
 \exp\left(-\frac{x^2}{1+\cos t}\right)dt
 \ \le\ \frac{\theta}{\pi}e^{-x^2/2}.
$$
Indeed, differentiate the bivariate lower rectangle with two identical cutoffs in the correlation parameter, integrate to correlation one, and double the one-direction crossing probability. This is the equal-cut case of the [rectangle identity](six.md).

Here $\theta=\arcsin\epsilon$ for each coordinate and its perturbed copy. Take $x_k=\Phi^{-1}(k/120)$. There are six cutoffs per true coordinate and one switch per signal, the latter at $c=-x_2$. The probability of any change in these decisions is at most
$$
 \frac{\arcsin\epsilon}{\pi}
 \left(4\sum_{k=1}^6 e^{-x_k^2/2}+2e^{-x_2^2/2}\right)
 <5.2314\cdot10^{-6}.
$$
Outside the union of the two exceptional events the BH rejection count and number of rejected true nulls are unchanged. The false discovery proportion always lies in $[0,1]$, so the total decrease in its expectation cannot exceed the sum of the two bounds. The [original enclosure](logs/rectangles.txt) now gives
$$
\begin{aligned}
 \mathrm{FDR}
 &>0.05000674928594084519411997\\
 &\quad-0.0000052314-0.000000044\\
 &>0.05000147 .
\end{aligned}
$$
The [real-ball check](smooth_six.py) and [output at two precisions](logs/smooth.txt) verify the scalar comparisons. The argument requires no simulation and no assumption of independence among the threshold-crossing events. It gives a sufficient perturbation size only.
