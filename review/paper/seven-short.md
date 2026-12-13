# A rank-two separation for seven one-sided Gaussian tests

**Project contributors**  
Zhehan Tan · Di Wu · Xizhi Yang · Jialuo Zhang

*Public research draft · 13 December 2026 · Not peer-reviewed.* Substantial generative AI assistance was used for mathematical reasoning, writing, programming and verification. This credit identifies project participants. See the project statement on [contributions and AI use](../../CONTRIBUTORS.md).

AI-assisted working note, 13 December 2026. For independent mathematical checking. No authorship, priority or publication claim is made.

The model and question are those of [C. Lyu and R. Wang, arXiv:2611.19589v1, Sections 2, 5 and 6](https://arxiv.org/abs/2611.19589v1). This self-contained argument uses a moving covariance matrix. It requires no numerical integration. The separate Chinese note gives explicit finite ranges and an example with fixed covariance.

## Statement

For BH with $K$ tests at level $q\in(0,1)$, let $h=q/K$. A true-null p-value is $\Phi(X_i)$, where the latent variables are jointly standard normal with an arbitrary correlation matrix. At a false null, any nondecreasing Borel map of its own latent coordinate into $[0,1]$ is allowed. Singular matrices and maps depending on $q$ are allowed. Let $s_K(q)$ be the largest possible global-null rejection probability. Let $f_K(q)$ be the supremum of FDR over all configurations, with zero FDP on no rejection.

For $K=7$, the following bound holds in that model.

$$\liminf_{q\downarrow 0}\frac{f_7(q)-s_7(q)}q>0.0026.$$

The example has five true nulls and two step-function alternatives. It does not address the narrower family of Gaussian mean shifts. The rank-one threshold result in the cited paper is unaffected.

## An upper bound for every global null

In fact $s_K(q)\le q+\binom K2 q^2$. For each true index $i$ in a global null, replace the p-values of its negatively correlated neighbours by 1, retaining all $K$ thresholds. Further setting $P_i$ to zero gives a rejection count $R_i\ge1$. The BH identity for the contribution of $i$ in the reduced procedure, before setting it to zero, is

$$D_i=\mathbf 1\{P_i\le hR_i\}/R_i.$$

Lowering an already rejected p-value cannot create a new crossing at a higher rank. Conversely, increasing the zero to any value at most $hR_i$ retains the crossing at $R_i$.

Condition on the joint regression residuals after projecting the retained coordinates on $X_i$. Then $u=P_i$ is uniform and $R_i(u)$ is nonincreasing. The set $u\le hR_i(u)$ is an initial interval. If the minimum count there is $r$, its length is at most $hr$, so $\mathbb E D_i\le h$.

Unless two negatively correlated p-values are both at most $q$, every rejected index retains all original rejections in its reduced procedure. In this case $\sum_i D_i\ge\mathbf1_{\{R>0\}}$. For negative correlation, $\Pr(P_j\le q\mid P_i=u)$ is nondecreasing in $u$, so its average on $[0,q]$ is at most $q$. A union bound proves the claim, including degenerate correlations.

## Construction

Write $h=q/7=\bar\Phi(z)$, where $\bar\Phi=1-\Phi$, and take $z\ge10$. Put

$$a=1-32/z^2,\qquad b=1-60/z^2,\qquad T=\Phi(-bz).$$

For independent standard normals $X,Z$, let $Y=aX+\sqrt{1-a^2}Z$, $H=bX-\sqrt{1-b^2}Z$ and $(U,V,W)=(\Phi(X),\Phi(Y),\Phi(H))$. Use the seven p-values

$$(U,U,V,V,W,A(U),B(V)),$$

where the first five are true nulls and

$$ A(u)=\begin{cases}1&u\le2h,\\4h&2h<u\le T,\\2h&u>T,\end{cases}
\qquad B(v)=\begin{cases}1&v\le2h,\\4h&v>2h.\end{cases}$$

The last two latent coordinates are $-X,-Y$. Both maps are nondecreasing in these coordinates. All variables lie in a two-dimensional Gaussian span.

Write $x_p=-\Phi^{-1}(p)$. The normal hazard $\lambda(x)=\phi(x)/\bar\Phi(x)$ satisfies $x<\lambda(x)<x+1/x$ for positive $x$. Hence $x_{2h}\ge z-1/z$, $x_q\ge z-2/z$ by integrating the lower bound. In particular $T>q$.

## Single-block gains and overlap losses

Define $d(u)=\mathbf1_{\{u\le2h\}}+\tfrac12\mathbf1_{\{2h<u\le4h\}}$ and

$$J=\mathbf1_{\{U\le T,W\le h\}}+\tfrac12\mathbf1_{\{U>T,W\le2h\}}.$$

If at most one of $U,V,W$ is at most $q$, direct inspection of the BH ranks gives FDP equal to $d(U)+d(V)+J-\tfrac13\mathbf1_{\{V\le2h,U>T\}}$. In particular the last subtraction occurs when a pair of true nulls is joined by one alternative. If exactly two are small, the sum of the first three terms is at most two. If all three are small it is at most three. Consequently, on every outcome,

$$\mathrm{FDP}\ge d(U)+d(V)+J-\tfrac13\mathbf1_{\{V\le2h,U>T\}}
-2\sum_{\{P,Q\}\subset\{U,V,W\}}\mathbf1_{\{P\le q,Q\le q\}}.$$

The two $d$ terms have expectation $6h$. Let $g(w)=\Pr(U>T\mid W=w)=\Phi(\kappa(z-x_w))$, $\kappa=b/\sqrt{1-b^2}$. The excess of $\mathbb E J$ over $h$, divided by $q$, is

$$D_z=\frac1{14}\int_0^1\big[g(h(t+1))-g(ht)\big]\,dt.$$

For fixed $t>0$, $z(z-x_{ht})\to\log t$ by the hazard bounds. Also $\kappa/z\to1/\sqrt{120}$. Dominated convergence gives the limit of $D_z$ with $g(ht)$ replaced by $\Phi(\log(t)/\sqrt{120})$. For $t\in[1/16,1]$ both limiting arguments lie in $[-0.26,0.26]$, on which $\phi>0.38$. The integrand is nonnegative on the omitted interval. Thus

$$\lim D_z\ge\frac{0.38}{14\sqrt{120}}\int_{1/16}^1\log(1+1/t)\,dt
>\frac{0.38\cdot1.14}{14\sqrt{120}}>0.00282.$$

Given $V\le2h$, the probability of $U>T$ is at most $\bar\Phi((a x_{2h}-bz)/\sqrt{1-a^2})\le\bar\Phi(27/8)$. For two normal coordinates of correlation $\rho$, conditioning on the smaller of the sign-reversed coordinates in their joint upper tail gives

$$\frac{\Pr(P\le q,Q\le q)}{q}
=\frac2q\int_{x_q}^\infty\phi(x)\bar\Phi\left(x\sqrt{\frac{1-\rho}{1+\rho}}\right)dx
\le2\bar\Phi\left(x_q\sqrt{\frac{1-\rho}{1+\rho}}\right).$$

One correlation is $a$. The other two are at most $b$. The last arguments are at least $4,\sqrt{30},\sqrt{30}$, using $(1-2/z^2)^2\ge1-c/(2z^2)$ for $c=32,60$. Hence all relative costs, including the global-null allowance $21q$, are at most

$$\tfrac2{21}\bar\Phi(27/8)+4\bar\Phi(4)+8\bar\Phi(5)+147e^{-50}<0.00018.$$

The last comparison follows from $\bar\Phi(x)<\phi(x)/x$. Subtraction proves the stated bound. For each fixed $q$ with strict separation, a sufficiently small positive-definite perturbation preserves it, since all step boundaries in latent coordinates and all true-null threshold boundaries have probability zero.

This limiting argument supplies no numerical cutoff for the bound $0.0026$. Page 15 of the Chinese note uses finite inequalities to obtain the smaller coefficient $0.001$ for every $z\ge10$. The fixed-parameter argument on pages 2–5 separately covers all $0<q\le10^{-7}$ with a strict separation.
