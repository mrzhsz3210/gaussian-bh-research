# Two-sided Gaussian BH can exceed 5% with 203 tests

**Research draft, 14 December 2026.** We give finite Gaussian counterexamples with strictly positive correlations and a positive definite covariance matrix. At a nominal level of $0.05$ the number of tests is 203 with two signals, or 210 with one. The main device is to keep the null law fixed and increase the correlation between a signal and the standardized average null statistic. A complex Gaussian integral computes the change using only the signal thresholds.

## 1. Examples and context

Let $K=n+m$ denote the total number of tests, $m$ the number of nonzero means. With $Z,E,E_j,\epsilon_i$ mutually independent standard normals, define
$$
 X_i=bZ+\sigma\epsilon_i,\quad 1\le i\le n,\qquad
 \sigma=\sqrt{1-b^2},\quad B=\sqrt{b^2+\sigma^2/n},\qquad
 U=\frac{1}{nB}\sum_{i=1}^n X_i .
$$
Set
$$
 d=\frac{996}{1000}(B/b-1),\qquad
 \gamma=(1+d)b/B,\qquad Y=\gamma U+\sqrt{1-\gamma^2}\,E .
$$
Each signal statistic is
$$
 T_j=\mu+\sqrt{1-\varepsilon^2}Y+\varepsilon E_j,\qquad 1\le j\le m,
 \tag{1}
$$
where $\varepsilon=10^{-12}$ if $m=2$, zero if $m=1$. The independent residuals and $\gamma<1$ imply positive definiteness. All off-diagonal correlations are strictly positive. Use the two-sided values $2\bar\Phi(|X_i|)$ and $2\bar\Phi(|T_j|)$. For the BH last rank $R=\max(\{0\}\cup\{j:P_{(j)}\le jq/K\})$ and the number $V$ of rejected true nulls, let $\mathrm{FDR}=\mathbb E[V/(R\vee1)]$.

**Theorem.** In each row the FDR divided by $q$ strictly exceeds the last column. All terminating decimals specifying the models are exact. The integer $L$ is a computational cutoff, not a change to the BH procedure.

|$K$|$m$|$q$|$b$|$\mu$|$L$|Lower bound|
|---:|---:|---:|---:|---:|---:|---:|
|203|2|0.05|0.271|4.550|32|1.000019|
|210|1|0.05|0.232|4.615|24|1.000006|
|116|1|0.01|0.329|5.153|19|1.000037|
|83|1|0.001|0.442|6.240|16|1.000103|

[Meng, Table 1 and Open Problem 2](https://hexagonmath.org/pdf/2612.00070v1#page=12) reports witnesses with 220, 237, 124 and 86 tests respectively in a one-factor family. We used those examples as starting points. In (1) the signal is allowed to depend on the average of the independent null residuals. This changes the admissible model. In particular the last row does not contradict [He’s sharp half-window bound](https://doi.org/10.5281/zenodo.24799171) at level $0.001$, which assumes conditional independence from the nulls given the common factor. Combining the first row with the [four-test theorem](../twoside/three.md) gives
$$
 5\le K^*(0.05,\mathcal G)\le203
$$
in the unrestricted two-sided Gaussian class. We claim no minimality of the examples. The comparison here is with the nominal level. It does not compare with the worst global-null FDR in dimension 203.

## 2. A bounded statistic with finitely many thresholds

First put $\varepsilon=0$. Interpolate the signal correlation using $r\in[1,1+d]$ in place of $1+d$ in $\gamma$, and write $Y_r$ for the resulting standard normal. Thus $\operatorname{cov}(X_i,Y_r)=rb$. At $r=1$ the joint law is the same as with $Y_1=Z$. Set
$$
 z_j=\bar\Phi^{-1}(qj/(2K)),\qquad c_j=z_j-\mu,\qquad
 N_j=\#\{i\le n:|X_i|\ge z_j\}.
$$
Approximate a signal's rank-$j$ criterion by $Y_r\ge c_j$, paying at most $\bar\Phi(z_K+\mu)$ in expected FDP for the discarded negative arm. Only $j>m$ matters. Let $R_1$ be the last rank if all signals always pass, and $R_0$ that if none passes. Then $R_1\ge m$ and $N_{R_1}=R_1-m$. If the signal passes at $R_1$, the rank is $R_1$. Otherwise the FDP is the indicator of $R_0>0$, with only nulls rejected. Indeed in the latter case the signal cannot pass at any smaller rank. When $R_1=m$ the FDP is zero either way.

For computation only, set the payoff to zero when $N_L>L-m$. Otherwise use the same rule with both ranks restricted to $j\le L$. Call the bounded result $f$. Whenever $R_1\le L$ this rule is exact for the positive arm, and always $0\le f\le1$. Its expected error is at most
$$
 \Pr(R_1>L)\le\sum_{j=L+1}^K\Pr(N_j=j-m).
 \tag{2}
$$
We bound the probability of the union conditionally on $Z=y$. Put
$$
 p_j(y)=\bar\Phi((z_j-by)/\sigma)+\bar\Phi((z_j+by)/\sigma).
$$
This is even and nondecreasing on $y\ge0$. On each interval $[i/20,(i+1)/20]$, $0\le i<140$, bound the conditional binomial mass for $j$ by clipping $(j-m)/n$ to the interval of values of $p_j$. Cap the sum at one, multiply by the Gaussian mass of the interval and double for the two signs. Add $2\bar\Phi(7)$ for the remaining tail. Denote the result by $P_{\rm hi}$.

## 3. The conditional polynomials at the starting correlation

Here conditional nulls given $Y_1=y$ are independent $N(by,\sigma^2)$ variables. We suppress $y$ in $p_j$. Put $M=L-m$. For $k=M,\ldots,1$, define
$$
 H_k=\sum_{u=0}^{M-k}\binom{n-k}{u}p_L^u(1-p_L)^{n-k-u}
       -\sum_{l=k+1}^M\binom{n-k}{l-k}p_{l+m}^{l-k}H_l .
 \tag{3}
$$
Given $k$ specified passing nulls at rank $k+m$, $H_k$ is the probability, for the remaining $n-k$ nulls, of respecting the cap on $N_L$ and failing to trigger a larger rank up to $L$. To see the recursion, from the cap probability subtract cases classified by the largest larger feasible rank $l+m$. Exactly $l-k$ of the remaining nulls then pass at $l+m$, by failure of the next rank or by the cap at $L$. In particular, when the capped rank is $k+m$, exactly $k$ true nulls pass there. No additional null p-value is at most that rank's p-value cutoff, including when $k=M$.

For $k$ independent uniforms let $T_k(u)$ be the probability that their maximum is at most $u$ and each of their order statistics exceeds its corresponding $p_j$, $1\le j\le k$. For $u\ge p_k$, integration over the maximum gives $T'_k(u)=kT_{k-1}(u)$ and $T_k(p_k)=0$. Consequently
$$
 a_0=1,\quad a_k=-\sum_{j<k}\binom kj a_j p_k^{k-j},\qquad
 T_k(u)=\sum_{j=0}^k\binom kj a_j u^{k-j}.
$$
The uniform coordinates stand for conditional probability transforms of the two-sided values. At capped rank $j=k+m$, failure of the pure-null rule depends only on these $k$ passing nulls. The contribution of this rank conditional on $Y_1=y$, with the signal passing or failing there respectively, is
$$
 \binom nk H_k
 \begin{cases}
 (k/j)p_j^k,&\text{pass},\\
 p_j^k-T_k(p_j),&\text{fail}.
 \end{cases}
$$
Let $g_j(y)$ denote the first quantity minus the second. It is the conditional expectation of a function $D_j(X)\in[-1,1]$ of the true vector alone. Thus $f$ is a term depending only on $X$ whose expectation is independent of $r$ plus $\sum_{j=m+1}^L D_j(X)\mathbf1_{\{Y_r\ge c_j\}}$. Equations (3) and the polynomials compute $g_j$ also for complex $y$ by analytic continuation.

For the base integral at $r=1$ split $[-7,7]$ at the $c_j$, using the corresponding pass or fail terms. The omitted contribution is nonnegative. Write $A=nb^2/\sigma^2$. For any fixed function of the true vector bounded in modulus by one, its conditional expectation at $y+it$ has modulus at most $e^{At^2/2}$, by integrating the absolute values of the translated Gaussian densities. The continuation is entire by local domination. This applies to each $g_j$ and to the entire conditional payoff with fixed signal bin. Including the density of $Y_1$, the modulus on each disk of radius one about the real line is bounded by $e^{(A+1)/2}$. With subinterval length $l<0.46$ (equality also allowed), 19-point Gauss–Legendre quadrature and the degree-37 Taylor polynomial give the error bound
$$
 2l\, e^{(A+1)/2}(l/2)^{38}/(1-l/2).
$$
This uses positive weights and exactness on that polynomial. The [shared quadrature routine](../shift/audit.py) uses each actual subinterval length. Write $P_0$ for the resulting enclosed truncated integral.

## 4. Varying the signal correlation with the null law fixed

For $c=c_j$ the change in the expected contribution is
$$
 \phi(c)\int_1^{1+d}\int_{\mathbb R}
        g'_j(rc+i\sqrt{r^2-1}\,t)\phi(t)\,dt\,dr .
 \tag{4}
$$
We give the justification because differentiating a conditional probability under a changing covariance requires care.

Conditional on $Y_r=y$, $X$ has mean $rby\,\mathbf1$ and covariance $\sigma^2 I-b^2(r^2-1)\mathbf1\mathbf1^\top$. Thus the conditional expectation of $D_j$ equals
$$
 h(r,y)=\int g_j(ry+i\sqrt{r^2-1}\,t)\phi(t)\,dt .
$$
Indeed the integral of the complex product densities is absolutely convergent since $A(r^2-1)<0.997$. Taking its Fourier transform in the observation vector gives the ordinary characteristic function with exactly the stated mean and covariance. The rank-one subtraction in the covariance comes from averaging a real exponential in $t$. Uniqueness of Fourier transforms of finite measures gives the identity. Derivatives under the integral are justified by the same bound with polynomial factors, obtained by differentiating Gaussian densities. For $r>1$ Gaussian integration by parts in $t$ gives
$$
 \partial_r h=y\,\mathbb E g'_j(ry+i\sqrt{r^2-1}\,T)
              -r\,\mathbb E g''_j(ry+i\sqrt{r^2-1}\,T),\qquad T\sim N(0,1).
$$
This extends continuously from the right at $r=1$. Integrating against $\phi(y)$ on $[c,\infty)$ leaves precisely the boundary term in (4).

### 4.1. Tail of the complex integral

Set $\xi^2=A(r^2-1)$ and $\lambda=\xi t/\sqrt n$. Conditional on a real value $rc$, put $p=p_L((1+d)c)$, an upper bound on $p_L(rc)$ since $c<0$. The sum of the absolute bin masses of one complex translated normal, over the bins determined by ranks up to $L$, is bounded by
$$
 e^{\lambda^2/2}(e^{-\lambda^2/2}+2p).
$$
In fact the bins that pass at $L$ have total absolute mass at most $p e^{\lambda^2/2}$, while the remaining bin has mass one minus their sum. The sum of absolute differentiated masses is at most $(b/\sigma)(1+|\lambda|)e^{\lambda^2/2}$ by the normal score identity. Since $D_j$ is bounded by one and depends only on bins up to $L$, the product rule bounds the integrand in (4), before multiplication by $\phi(c)$, by
$$
 \frac{nb}{\sigma\sqrt{2\pi}}(1+|t|/\sqrt n)
 e^{-(1-\xi^2)t^2/2}(e^{-\xi^2t^2/(2n)}+2p)^{n-1}.
$$
The product of the last two factors is nondecreasing in $\xi^2$ by logarithmic differentiation. Use $\xi^2=0.997$, then on $|t|\ge10$ replace the exponential inside the parentheses by $e^{-49.85/n}$. Integrating the other factors over the whole line gives the bound
$$
 B_j=\frac{2nb}{\sigma\sqrt{2\pi}}
 (e^{-49.85/n}+2p)^{n-1}
 \left[\sqrt{\frac{\pi}{2h}}+\frac1{\sqrt n\,h}\right],\qquad h=0.003 .
$$
It is checked that $B_j<10^{-8}$ for each use. The actual, smaller bound is retained.

### 4.2. An enclosed contour computation on the compact part

Set $u=r-1$, $w=uc+i\sqrt{2u+u^2}\,t$, $a=10.1/\sqrt A$, $b_*=22.5/\sqrt A$, $x=a/b_*$, $C=\exp(Ab_*^2/2)$, $N=512$. On $|t|\le10$, the verifier checks $|w|<a$. On the larger circle the modulus of $g_j(c+w)$ is at most $C$. Use the discrete Fourier transform of its $N$ values on $w=a e^{2\pi i l/N}$ to approximate the Taylor coefficients of degrees $0,\ldots,N-1$, dividing transform component $k$ by $Na^k$. For a coefficient of degree $k$, higher coefficients of degrees $k+hN$ contribute an error at most $C b_*^{-k} x^N/(1-x^N)$ by Cauchy's estimate. Conjugate symmetry allows half of the samples to be reused. Coefficients are real, and the enclosures of their imaginary parts are required to contain zero.

Differentiate the resulting polynomial. Summing coefficient errors with weights $k a^{k-1}$ and separately bounding the omitted Taylor tail shows that its derivative approximates $g'_j(c+w)$ with error at most
$$
 B_*=\frac C{b_*}\frac{x^{N-1}(N+2)}{(1-x)^2(1-x^N)}<10^{-40}.
$$
For each degree $k\ge1$ the multiplier for its coefficient in (4), before $\phi(c)$, is
$$
 k\sum_{l=0}^{\lfloor(k-1)/2\rfloor}
 \binom{k-1}{2l}(-1)^l c^{k-1-2l}
 \frac{2^l\gamma(l+1/2,50)}{\sqrt\pi}
 \int_0^d u^{k-1-l}(2+u)^l\,du.
$$
This follows from the even moments on $|t|\le10$, where $\gamma$ is the lower incomplete gamma function. The power integrals satisfy $I_{p,l}=2I_{p,l-1}+I_{p+1,l-1}$ and $I_{p,0}=d^{p+1}/(p+1)$. Add the symmetric uncertainty $d(B_j+B_*)$ before multiplication by $\phi(c)$. Write $P_1$ for the sum of (4).

## 5. Error balance and reproducibility

For identical signals a lower bound on FDR is
$$
 P_0+P_1-P_{\rm hi}-\bar\Phi(z_K+\mu).
$$
The interval below encloses **this expression divided by $q$**, not the exact ratio. Each displayed central number has absolute uncertainty below $10^{-11}$.

|$K$|Lower estimate before perturbation|
|---:|---:|
|203|1.000019342331|
|210|1.000006202872|
|116|1.000037616580|
|83|1.000104002431|

For $m=2$ perturb by (1). For either sign and each threshold the probability of a changed decision on that side is at most $\arcsin(\varepsilon)/\pi\le\varepsilon/2$. Indeed condition on the length in the plane of $Y,E_j$. The angle is uniform, and a fixed threshold picks an arc whose symmetric difference under rotation has length at most twice the rotation angle. For all signal decisions the expected FDP loss is at most $mK\varepsilon$. Subtracting this amount establishes the table in Section 1. The construction with $m=1$ is already positive definite.

Run `py -3.11 -B verify.py` in this directory with python-flint and assertions enabled. The [verifier](verify.py) checks the complex and real evaluations with 224-bit ball arithmetic. Its [log](verify.log) records intermediate values, including the ranks at which the correlation correction is concentrated. The cutoff, model parameters and constants were chosen using exploratory numerical calculations. Only the enclosed inequalities enter the theorem. This proof has not undergone external peer review or end-to-end proof-assistant verification.

### 5.1. Additional checks

The [exact small-dimensional enumeration](check.py) compares the rank polynomials with BH on all bin multisets for $1\le n\le7$, $1\le m\le3$, each allowed cutoff and one rational mass vector per cutoff. The [log](check.log) gives 336 matched conditional payoffs and 252 successive differences. These examples exercise the formulas and do not replace the argument for arbitrary $n$.

The [Lean 4 file](Bridge.lean) proves the deterministic gate switch, count identity at a valid cap, agreement below the cutoff and the necessary count event above the cutoff for any finite list. It imports the repeated-bin identities in [Contraction](../audit/Contraction.lean). See the [axiom log](Bridge.log) and the [reproduction instructions](../audit/verification.md). Probability, analytic continuation, quadrature and the numerical inequalities are outside that formalization.
