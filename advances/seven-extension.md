# Seven Gaussian tests up to three parts in ten million

**Research note, 14 December 2026.** The supplied [regularity note](seven-regularity.md) gives a quantitative comparison up to $2.5\times10^{-7}$. A separate progress summary reports a $3\times10^{-7}$ endpoint without the associated verifier in the supplied files. We recover the latter bound here from the former construction, using a weaker quantile cutoff and fresh endpoint enclosures. The argument below does not certify the missing implementation.

## 1. Statements and model

Take $h=q/7$. A true null has $p$-value $\Phi(X_i)$, with standard normal latent variables jointly Gaussian. A signal can be any nondecreasing Borel function of its own latent variable. Parameters may depend on $q$ and are chosen before observing data. Write $s_7(q)$ for the maximum global-null rejection probability over all correlations. For each $0<q\le3\times10^{-7}$ there is a mixed configuration with

$$
 \mathrm{FDR}-s_7(q)>5\times10^{-7}\,q .
$$

For $0<q\le2.5\times10^{-7}$ the right side can be strengthened to $2\times10^{-5}\,q$. Both comparisons allow a positive definite full correlation matrix, strictly positive null-null correlations and smooth strictly increasing signal functions below $\Phi$ pointwise. They concern a single level at a time. A fixed rank-two matrix with level-dependent step functions also yields strict separation throughout the larger interval if the extra regularity restrictions are dropped. No assertion is made at $q=0.05$.

## 2. Reduction to three bivariate margins

For the global null, $s_7(q)\le q+21q^2$ by the negative-pair deletion argument in the [short proof](../review/paper/seven-short.md). For the mixed model put $a=2/5$, $b=1/8$, $T=7/10$. Let $Y,H,Z$ be independent standard normals, $X=aY+bH+\sqrt{1-a^2-b^2}Z$ and $(U,V,W)=(\Phi(X),\Phi(Y),\Phi(H))$. Take five nulls $U,U,V,V,W$ and signals on $-X,-Y$. Start with

$$
 A(u)=\begin{cases}1&u\le 2h,\\4h&2h<u\le T,\\2h&u>T,\end{cases}
 \qquad B(v)=\begin{cases}1&v\le 2h,\\4h&v>2h.\end{cases}
$$

Then replace the signals by $\min(A(U),1-U)$ and $\min(B(V),1-V)$. A change of FDP requires either $U\ge1-q$ with $\min(V,W)\le q$, or $V\ge1-q$ with $\min(U,W)\le q$. The four opposite-tail probabilities are each at most $q^2$ by nonnegative null correlation and conditional monotonicity.

Let $C_\rho(s,t)$ be the Gaussian copula with latent correlation $\rho$, $C_{ij}=C_a(ih,jh)$ and

$$
 D=\frac{C_b(h,T)-C_b(2h,T)/2}{q},
 \qquad L=\frac{2h-C_a(2h,T)}{3q}.
$$

Before clipping, let $G$ be FDP with $W$ set to one and $J=\mathbf1_{\{U\le T,W\le h\}}+\tfrac12\mathbf1_{\{U>T,W\le2h\}}$. Directly $\mathbb EJ=h+qD$. The [finite checker](../review/extension/verify_seven.py) recomputes BH by sorting all $9^3$ endpoint cells at the new parameters and telescopes the table for $G$ by mixed differences. It gives

$$
 \mathbb EG=6h-qL+C_{22}/15-2C_{52}/5-C_{62}/3-C_{64}+2C_{66}/3.
$$

The same cell check bounds the shortfall from $G+J$ by twice the count of the events $U,W\le q$ and $V,W\le q$. The second costs $2q^2$ by independence. Clipping and the global-null allowance add $4q^2$ and $21q^2$.

For $a>0$, conditional monotonicity implies $C_{22}\ge(2/5)C_{52}$. Conditional independence given a common factor of loading $\sqrt a$ and Cauchy-Schwarz give $C_{64}^2\le C_{66}C_{44}$. Write $x_v=-\Phi^{-1}(v)$ and $\lambda(x)=\phi(x)/\bar\Phi(x)$. The diagonal log-slope of $C_a(v,v)$ is at least $2x_v/((1+a)\lambda(x_v))$, by the translation argument below. Since $x_v>4.9$ for $v\le q$, this exceeds $4/3$. Consequently $C_{66}/C_{64}\ge\sqrt{C_{66}/C_{44}}>(3/2)^{2/3}>1.31$. Combining these estimates gives

$$
 \frac{\mathrm{FDR}-s_7(q)}q\ge D-E,
$$
$$
 E=L+\frac{(28/75)C_{52}+C_{62}/3+(13/100)C_{64}+2C_b(q,q)}q+27q.
$$

For a **rank-two** version, use independent $X,Z$ and set $Y=aX+\sqrt{1-a^2}Z$, $H=bX-\sqrt{1-b^2}Z$. Drop clipping. The $XY$ and $XH$ margins stay the same, while $Y,H$ are negatively correlated, so their same-tail probability is at most $q^2$. The same bound holds with room to spare. The null sign restriction belongs only to the first construction.

## 3. An interval argument with $x_q>4.9$

The cutoff $x_q>5$ used for the earlier endpoint would fail at $3\times10^{-7}$. We use $\bar\Phi(4.9)>4.79\times10^{-7}$ and $x<\lambda(x)<x+1/x$ for positive $x$. Put $c=\Phi^{-1}(T)$, so $0<c<0.6$. Define $g(p)=\bar\Phi((c+bx_p)/\sqrt{1-b^2})$. Subtraction and integration over the two bins give

$$
 D=\frac h{14}\int_0^2\min(t,2-t)g'(ht)\,dt,\qquad
 L=\frac1{21}\int_0^2\bar\Phi\left(\frac{c+ax_{ht}}{\sqrt{1-a^2}}\right)\,dt .
$$

For $t>0$ in this range write $x=x_{ht}$. The log-slope of $h g'(ht)$ in $h$ is

$$
 1-\frac{62}{63}\frac x{\lambda(x)}+\frac{8c}{63\lambda(x)}
 \le 1-\frac{62}{63}\frac{4.9^2}{1+4.9^2}+\frac{8(0.6)}{63(4.9)}
 <\frac3{40}.
$$

The integrand of $L$ has log-slope at least $a^2 x/((1-a^2)\lambda(x))>1/6$. These pointwise bounds can be integrated in log-level first, so no interchange of a derivative with a singular endpoint is needed.

For $P=C_\rho(ih,jh)$ put $u=x_{ih}$ and $v=x_{jh}$. Let $S,T'$ be a standard normal pair with correlation $\rho$. Translate the upper quadrant to a fixed positive orthant and differentiate the Gaussian density. On compact level intervals away from zero a polynomial times a Gaussian dominates the derivative. This yields

$$
 \frac{d\log P}{d\log q}=\frac{1}{1-\rho^2}
 \mathbb E\left[
 \frac{S-\rho T'}{\lambda(u)}+\frac{T'-\rho S}{\lambda(v)}
 \,\middle|\, S\ge u,\ T'\ge v\right].
$$

The ratio of the two thresholds and its reciprocal are at most $1+\log(3)/4.9^2<1.05$ by integrating $d x_p/d\log p=-1/\lambda(x_p)$. Also $\lambda(x)<1.042x$. For $\rho=a,b$ these bounds make the two linear coefficients positive. Substitution of the lower thresholds gives a log-slope at least $2(1-1.05\rho)/(1.042(1-\rho^2))>7/6$. Hence each cost divided by $q$ in the display for $E$ has log-slope greater than $1/6$.

## 4. Enclosures, margins and smoothing

For $r=q/Q\le1$ the preceding arguments give $D(q)\ge D(Q)r^{3/40}$ and $E(q)\le E(Q)r^{1/6}$. The following are outward comparisons in units of $10^{-6}$. The test uses the strict inequalities shown in the table.

| $Q$ | $10^6 D(Q)$ exceeds | $10^6 E(Q)$ is below | Guaranteed gap divided by $q$ on the joined interval |
|---|---:|---:|---:|
| $2.5\times10^{-7}$ | 416 | 392 | $2\times10^{-5}$ |
| $3\times10^{-7}$ | 421.1 | 420.6 | $5\times10^{-7}$ |

For each bivariate probability the [checker](check_endpoints.py) integrates the conditional normal formula from $x_u$ to 18 with Arb complex-ball quadrature. The integrand $\phi(x)\bar\Phi((x_v-\rho x)/\sqrt{1-\rho^2})$ is entire in $x$. The omitted tail is at most $\phi(18)/18$. A second computation integrates Plackett's derivative from independence. Both use the same Arb library. See the [log](logs/endpoints.txt) and the [supplied endpoint check](verify_received.py).

For $7\bar\Phi(10)\le q\le Q$, both rows have $r\ge10^{-17}$. If $\ell,u$ are the two constants in the row, $\ell r^{3/40}-u r^{1/6}$ is concave as a function of $r^{3/40}$, so its minimum occurs at an endpoint. The script checks the resulting inequalities. For smaller levels the [moving-parameter argument](../supplement/seven_monotone.md) gives a margin above $0.001q$ before clipping, whose cost is at most $4q^2$. This proves the two joined bounds. The strict sign for the fixed construction alone holds all the way to zero by the distinct powers.

Finally, [regularization](../supplement/smooth_seven.md) moves the signal values into the interiors of their BH bins, preserving pointwise domination by taking the minimum with $\Phi$. The Gaussian vector is perturbed with independent positive definite noise with positive off-diagonal correlations. A smooth minimum and a monotone convolution then preserve all threshold decisions in the limit outside a null set. Bounded convergence preserves each strict margin for sufficiently small perturbations. This assertion is pointwise in $q$ and does not imply a seven-test mean-shift example.
