# One Gaussian mean shift can beat every global null

**Working proof for external review.** We give an English presentation of the [supplied derivation](normal-shift.md) and a second computation of its endpoint. Let $s_K(q)$ denote the largest probability of any BH rejection when all $K$ tests are null and the latent normal correlation matrix is arbitrary. Write $\bar\Phi=1-\Phi$ and $x_p=-\Phi^{-1}(p)$.

## 1. Statement

For each $K\ge45$ put $L=\sqrt{\log K/\log45}$. At each level

$$
 0<q\le K\bar\Phi(10L)
$$

there is a configuration with $K-1$ nulls and one ordinary Gaussian location shift such that

$$
 \mathrm{FDR}>s_K(q)+0.019\,q/K .
$$

The covariance is positive definite. Every pair of nulls has positive correlation and the signal is negatively correlated with every null. The mean and the covariance are chosen before observing data but may change with $q$. No minimal dimension is asserted. At $K=45$ the sufficient upper endpoint is only about $3.43\times10^{-22}$.

## 2. Construction and gain

Set $n=K-1$, $h=q/K$, $z=x_h$, $d=7L$, $\sigma=d/z$, $a=\sqrt{1-\sigma^2}$. With independent standard normals $Z,E_1,\ldots,E_n$, use

$$
 X_i=-aZ+\sigma E_i,\quad P_i=\Phi(X_i),\qquad
 A=\Phi(Z-\mu),\quad \mu=az+x_{2h}.
$$

This is a standard one-sided signal of unit variance and positive mean $\mu$ in the right-tail convention. The linear transformation between the independent inputs and $(Z,X_1,\ldots,X_n)$ is invertible because $\sigma>0$.

Keep $P_i,A$ and set all other $p$-values to one without changing the thresholds. The FDP $F_i$ in this experiment equals $\mathbf1_{\{P_i\le2h\}}/2$ if $A\le2h$ and $\mathbf1_{\{P_i\le h\}}$ otherwise. Conditional on $P_i=ht$, the probability of $A\le2h$ is

$$
 g(t)=\Phi\!\left(\frac{az}{d}(z-x_{ht})\right)
$$

by regression of $Z$ on $X_i$. Thus $\mathbb EF_i/h=1+G$, where

$$
 G=\tfrac12\int_0^1[g(t+1)-g(t)]\,dt
 =\tfrac12\int_0^2\min(t,2-t)g'(t)\,dt .
$$

For $\lambda(x)=\phi(x)/\bar\Phi(x)$, the normal tail bounds give $x<\lambda(x)<x+1/x$ for $x>0$ and $dx_{ht}/d\log t=-1/\lambda(x_{ht})$. For $1/16\le t\le2$ this implies

$$
 z^2-2\log2\le x_{ht}^2\le z^2+2\log16,\qquad
 x_{ht}>0.99z,\qquad \lambda(x_{ht})<1.04z .
$$

The argument of $\Phi$ in $g$ is bounded in magnitude by $\log(16)/(0.99d)<0.41$. Since $z\ge10L$, one has $a\ge\sqrt{0.51}$. Consequently

$$
 t g'(t)\ge\frac{\sqrt{0.51}\,\phi(0.41)}{1.04d}>\frac1{4d},
 \qquad G>\frac{2\log 2-1/16}{8d}>\frac{0.165}{d}.
$$

Here the integral of $\min(t,2-t)/t$ from $1/16$ to $2$ equals $2\log 2-1/16$. The function $(K-1)/\sqrt{\log K}$ increases on this range, giving $nG>44(0.165)/7>1.037$.

## 3. Paying for overlaps

If at most one null $p$-value is at most $q$, the true FDP equals $\sum_i F_i$. Otherwise every nonzero $F_i$ can be charged to an ordered pair with $P_i\le2h$, $P_j\le q$. Hence

$$
 \mathrm{FDP}\ge\sum_i F_i-\sum_{i\ne j}\mathbf1_{\{P_i\le2h,\ P_j\le q\}}.
$$

Let $C(u,v)$ be the joint CDF of two nulls. They are iid given $Z$, so Cauchy-Schwarz gives $C(u,v)^2\le C(u,u)C(v,v)$. By splitting the upper-tail integral according to the smaller of the sign-reversed normals, with $\rho=a^2$,

$$
 C(p,p)=2\int_{x_p}^{\infty}\phi(x)\bar\Phi\left(x\sqrt{\frac{1-\rho}{1+\rho}}\right)\,dx .
$$

For $p\le q$, $x_p^2\ge x_q^2\ge z^2-2\log K\ge z^2-d^2/2$. Thus the argument in the tail is at least $d/\sqrt2$. Writing $B=2\bar\Phi(d/\sqrt2)$ gives

$$
 C(2h,q)\le\sqrt{2hq}\,B,\quad
 B<\frac{2e^{-d^2/4}}{d\sqrt\pi}
 <8\times10^{-7}(45/K)^3 ,
$$

where $49/(4\log45)>3$. The ordered-pair loss divided by $h$ is below $45^2\sqrt{90}(8\times10^{-7})<0.016$. Therefore $\mathrm{FDR}/h>K+0.020$. By [negative-pair deletion](../review/paper/seven-short.md),

$$
 s_K(q)/h\le K+K^3 q/2\le K+45^4e^{-50}/2<K+0.001 .
$$

The middle inequality uses $q\le K\exp(-50L^2)$ and $50/\log45>4$. Subtraction proves the claim.

## 4. What the numerical check establishes

At $K=45$, $z=10$, choose $a=\sqrt{0.51}$ and the exact $\mu$ from Section 2. The [supplied checker](verify_received.py) integrates in the correlation parameter. Our [second checker](check_endpoints.py) integrates in the Gaussian observation and controls the omitted normal tail. They enclose the lower bound

$$
 \frac{44(1+G)-44\cdot43\,C(2h,q)/h}{45}
 >1.00473>1+990q\ge s_{45}(q)/q .
$$

The value $1.00473024038\ldots$ is a lower bound for one configuration. The exact FDR and its optimum can both be higher.

## 5. Why a bounded mean changes the conclusion

Suppose $K,n$ are fixed, each signal is $\Phi(Y_j-\mu_j)$ and all $\mu_j\le M$ uniformly in $q$. Delete negatively correlated neighbours separately for each null as above. The retained contributions have total expectation at most $nh$. The omitted events require one rejected null and one deleted neighbour both below $q$. Negative regression bounds their probabilities by $q^2$ for null pairs and $q\Phi(M-x_q)$ for null-signal pairs. Since the total FDP never exceeds one,

$$
 \mathrm{FDR}/q\le n/K+\binom n2q+n(K-n)\Phi(M-x_q).
$$

Independence achieves $n/K$ for the ratio. Thus the supremum over all admissible correlations tends to $n/K$, and the bound is eventually below one whenever $n<K$. The counterexample in Section 2 uses a diverging mean.

## 6. A growing dimension close to independence

Here is a different regime of the same construction. Let $q\downarrow0$, take $K=\lceil\log^2(1/q)\rceil$ and redefine $a=10z/K$, $\sigma=\sqrt{1-a^2}$. Keep $\mu=az+x_{2h}$ and the linear model of Section 2. Since $z^2\sim2\log(1/q)$, eventually $0<a<1$. The null off-diagonal block and the signal cross-block give

$$
 \|\Sigma-I\|_{\rm op}\le(n-1)a^2+\sqrt n\,a=o(1).
$$

The gain formula holds with $az/d$ replaced by $a/\sigma$. Uniformly on $1/2\le t\le2$, we have $x_{ht}=z+O(1/z)$ and $\lambda(x_{ht})/z\to1$, so $Kt g'(t)\to10\phi(0)$. Retaining only this interval in the nonnegative integral yields

$$
 \liminf nG\ge5\phi(0)(2\log2-1/2)>1.7 .
$$

If two nulls are at most $q$, the sum of their sign-reversed coordinates is at least $2x_q$. A one-dimensional tail bound and integration of $\lambda(x)\ge x$ give

$$
 \frac{C(q,q)}q\le
 \frac{\bar\Phi(x_q\sqrt{2/(1+a^2)})}{\bar\Phi(x_q)}
 \le\exp\left(-\frac{x_q^2(1-a^2)}{2(1+a^2)}\right)
 =q^{1+o(1)}.
$$

The ordered-pair loss in units of $h$ is at most $K^3 q^{1+o(1)}=o(1)$. The global-null excess in the same units is also $o(1)$. The gap therefore exceeds $0.6q/K$ for all sufficiently small levels, even though the full covariance approaches the identity. For fixed $t>0$, $g(t)\to1/2$, so $G\to0$ by bounded convergence. Outside the overlap event the score equals the sum of the isolated scores, and the probability of overlap is $o(h)$. Hence the achieved FDR divided by $q$ tends to one. No nonvanishing relative excess is asserted.
