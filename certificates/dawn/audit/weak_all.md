# Weak absolute correlations at every level up to 0.05

For four centered unit-variance Gaussian coordinates write $J$ for the event that BH rejects at least once for two-sided $p$-values. Set $h=q/4$, $z_l=\bar\Phi^{-1}(lq/8)$, $z=z_4$, $S=\sum_{i\ne j}\rho_{ij}^2$. The sum is over ordered pairs. Assume $0<q\le1/20$ and $|\rho_{ij}|\le R=1/10$ for every distinct pair. We prove
$$
 \frac{q-\Pr(J)}{h}\ \ge\ 0.04\,\frac{q z_2^2}{8}\, S .
$$
Thus the comparison is strict except at independence. In this range the covariance matrix is automatically positive definite by strict diagonal dominance. The argument extends [Sections 2 and 4 of the four-test paper](../twoside/paper.md).

## Densities and normalization

Use the forced-anchor path there with $p=8\bar\Phi(x)/q$ and $x=x(p)\ge z$. Write $w_s(p)=\max(0,\min(p/(s(s-1)),1-p/s))$, $W_{1,l}=\sum_{s=2}^l w_s$. For $r=|\rho_{ij}|$ and $\sigma=\sqrt{1-r^2}$ the oriented edge densities are $D_l^\pm=(r/\sigma)\phi((z_l\mp rx)/\sigma)$. By the path identity the deficit in units of $h$ is the sum over ordered edges, $l=2,3,4$ and $2\le s\le l$, of the integrals on $z\le x<\infty$ of

$$
 w_s[(D_l^+-D_l^-)P^+ +D_l^-(P^+-P^-)] .
$$

Here $P^\pm$ is the conditional probability that the status of the partner at threshold $l$ decides whether the forced rank is at least $s$, given anchor $x$ and partner $\pm z_l$. The event in the two other coordinates is the same for either sign and is centrally symmetric.

Let $M(x)=\bar\Phi(x)/\phi(x)$. For positive arguments, $M(x)$ decreases and $x M(x)$ increases to 1, as follows from the two integral representations in [the near-copy comparison](contract_all.md). At fixed $p$ the derivative of $x(p)$ with respect to $z$ is $M(x)/M(z)\in(0,1]$. Hence $x(p)-z_l$ is nonincreasing with $z$ for $p\le l$. Also $z_l/z_2$ is nondecreasing for $l\ge2$ since $z'_l\ge z'_2>0$.

Use $\Lambda=q z_2^2/8$. On $0<p\le l$, with integration in increasing $p$,
$$
 \frac{\phi(z_l)xz_l\,|dx|}{\Lambda}
 =l\left(\frac{z_l}{z_2}\right)^2
 \frac{x M(x)}{z_l M(z_l)}\,\frac{dp}{p},\qquad
 1\le\frac{x M(x)}{z_l M(z_l)}\le\frac1{z_l M(z_l)}.
 \tag{1}
$$
The weight satisfies $\int_0^l W_{1,l}(p)\,dp/p=\log l$, obtained by splitting at 1.

## Positive contribution

The term with $D_l^+-D_l^-$ is nonnegative. Retain only $l=s=2$ and $p_0\le p\le2$, where $a=3.75$ and $p_0=160\bar\Phi(a)<1$. Use superscript $0$ for $q=1/20$, so $x^0(p_0)=a$. Given the anchor $x$ and partner $+z_2$, each remaining conditional mean is bounded in magnitude by
$$
 m(z)=(x(p_0)+z_2)R/(1-R).
$$
Indeed both regression coefficients have magnitude at most $R/(1-R)$. Each conditional variance is at most one. The two remaining coordinates being below $z$ in absolute value suffices for a decisive crossing. Since $0<m'(z)\le2R/(1-R)<1$, both $z\pm m(z)$ increase. At $z^0$ we have $m^0<z^0$. Thus the folded normal tail bound and the union bound give
$$
 P^+\ge P_0=1-2\{\bar\Phi(z^0-m^0)+\bar\Phi(z^0+m^0)\}.
$$

Factoring the density difference gives
$$
 D_2^+-D_2^-=
 \frac r\sigma \phi(z_2)e^{-r^2(x-z_2)^2/(2\sigma^2)}
 \{e^{rxz_2/(1+r)}-e^{-rxz_2/(1-r)}\}.
$$
The braces are at least $2rxz_2/(1+r)$ by the hyperbolic sine inequality. The exponent uses $0\le x-z_2\le a-z_2^0$. Apply (1) at $l=2$, where $W_{1,2}=w_2$ and the omitted integral over $(0,p_0)$ equals $p_0/2$. Summing the retained terms gives a lower bound $\Lambda S G$, with
$$
 G=\frac{4P_0}{1+R}\exp\!\left[-\frac{R^2(a-z_2^0)^2}{2(1-R^2)}\right]
       (\log 2-p_0/2)>1.96 .
$$

## Error contribution

Partition the covariance into two diagonal $2\times2$ blocks $A,B$ and the off-diagonal block $F$, with $A$ for the anchor and its partner. Both $A,B$ have least eigenvalue at least $1-R$. The conditional covariance of the other two coordinates is $C=B-F^\top A^{-1}F$. Since $\|F\|_F^2\le4R^2$, its least eigenvalue is at least
$$
 C_0=1-R-\frac{4R^2}{1-R}>0.
$$
Write the conditional means as $ux\pm v z_l$, so $\|u\|^2+\|v\|^2\le \|F\|_F^2/(1-R)^2$. After whitening, the shifted probability of the pivotal set is even and its Hessian has operator norm at most $2\phi(1)$. This follows by integrating the positive and negative parts of the second Gaussian derivative along a unit direction. Integrating the mixed derivative over the rectangle of shifts $\pm C^{-1/2}ux,\pm C^{-1/2}v z_l$ gives
$$
 |P^+-P^-|\le 4\phi(1)xz_l\|C^{-1/2}u\|\,\|C^{-1/2}v\|
 \le \frac{2\phi(1)xz_l\|F\|_F^2}{C_0(1-R)^2}.
$$
Summing $\|F\|_F^2=\sum_{k\notin\{i,j\}}(\rho_{ik}^2+\rho_{jk}^2)$ over ordered pairs gives $4S$.

Split $z$ into $[z^0,2.3]$ and $[2.3,\infty)$ with left endpoints $Z$. On the support of $W_{1,l}$, $x\ge z_l\ge z$, so
$$
 D_l^-\le\phi(z_l)\frac{r}{\sigma} e^{-r z^2/(1-r)}
 \le \phi(z_l)\frac{R}{\sqrt{1-R^2}}e^{-R Z^2/(1-R)} .
$$
For the second inequality first replace $z$ by $Z$, then use monotonicity of $r e^{-r Z^2/(1-r)}$ up to $R$ since $R(2.3)^2<(1-R)^2$.

Let $t_l=z_l|_{z=Z}$ and let $b_l$ be $z_l/z_2$ at the right endpoint of the first interval, or 1 in the second interval. Thus in (1) we may use $z_l/z_2\le b_l$ and $z_l M(z_l)\ge t_l M(t_l)$. The sum of all error terms in absolute value is at most $\Lambda S E_Z$ with
$$
 E_Z=
 \frac{8\phi(1)R\,e^{-R Z^2/(1-R)}}{\sqrt{1-R^2}(1-R)^2 C_0}
 \sum_{l=2}^4 \frac{l b_l^2\log l}{t_l M(t_l)} .
$$
The bounds from [weak_all.py](weak_all.py), using 128-bit Arb arithmetic, are $G>1.96261$, $E_{z^0}<1.90929$, and $E_{2.3}<1.82122$. In particular both errors are below $1.92$. Subtraction gives the announced inequality. The verification uses Python 3.11 and python-flint 0.9.0 with assertions enabled.
