# Uniform small-level asymptotics for Gaussian Simes tests and the Benjamini–Hochberg procedure

**Project contributors**  
Zhehan Tan · Di Wu · Xizhi Yang · Jialuo Zhang

*Public research draft · 13 December 2026 · Not peer-reviewed.* Substantial generative AI assistance was used for mathematical reasoning, writing, programming and verification. This credit identifies project participants. See the project statement on [contributions and AI use](../../CONTRIBUTORS.md).

**Research draft for independent review · 13 December 2026**

## Abstract

Let $S$ be the Simes statistic of an arbitrary finite collection of jointly Gaussian null tests. We obtain
$$
 \Pr(S\le q)\le q\{1+O((q\log^2(1/q))^{1/3})\}
$$
uniformly in dimension, covariance, and any prespecified combination of one- and two-sided tests. The proof uses a dimension-free bound of Wei, Gaussian isoperimetry, and a coupling of conditional samples across thresholds. Positive correlations limit the range of scales over which a given coordinate can contribute. A single residual maximal statistic controls the accumulated loss from negative correlations. Two consequences concern the false discovery rate of the Benjamini–Hochberg procedure. With unrestricted alternatives we obtain a uniform harmonic asymptotic for all numbers of nulls and alternatives. With coordinatewise monotone alternatives in a jointly Gaussian model we construct examples attaining $q\log(1/q)$ to first order.

## 1. Setting and results

Let $n\ge1$, $s\ge0$ and $0<q<1$, with $n$ and $s$ integers. Let $X_i=\langle a_i,G\rangle$, $1\le i\le n$, where $G$ is standard Gaussian in a finite-dimensional Euclidean space and $\|a_i\|=1$. We permit singular covariance. Before observing $G$, choose for each $i$ either $P_i=\bar\Phi(X_i)$ or $P_i=2\bar\Phi(|X_i|)$, where $\bar\Phi=1-\Phi$. This allows arbitrary orientations of the one-sided tests. Write $S=\min_{1\le k\le n}nP_{(k)}/k$.

**Theorem 1.** As $q\downarrow0$,
$$
 \sup_{n,(a_i),\text{test types}}\Pr(S\le q)
 =q\left(1+O\left((q\log^2(1/q))^{1/3}\right)\right).
 \tag{1}
$$

Lyu and Wang [1] proved the first-order statement for fixed dimension and one-sided tests. Zhang [2] proved a stronger exact small-level inequality for two-sided tests in each fixed dimension. Wei [3, Theorem S2.2] obtained first-order validity under $\log^2(n+1)=o(\log(1/q))$. Wei's Corollary 2.2 gives $eq$ for two-sided tests in arbitrary dimension. We use that bound twice. Theorem 1 concerns the leading term as the level tends to zero. It leaves open the finite-level exact two-sided question.

Add $s$ alternatives, set $K=n+s$, and let $R=\max(\{0\}\cup\{k:P_{(k)}\le kq/K\})$ for the combined vector. Write $V$ for the number of true nulls rejected at threshold $Rq/K$. The false discovery rate (FDR) is the expectation of the false discovery proportion $\mathrm{FDP}=V/(R\vee1)$.

**Theorem 2.** Let $W_{n,s}(q)$ be the supremum of the FDR over Gaussian nulls as above and unrestricted alternatives, which may depend on all nulls. Put $a=nq/K$, $m=\lfloor\min(s+1,1/a)\rfloor$ and $H_m=\sum_{j=1}^m j^{-1}$. Uniformly as $a\downarrow0$,
$$
 W_{n,s}(q)=aH_m\{1+O(1/\log(1/a))\}. \tag{2}
$$
The result holds with any fixed assignment of test types. For earlier bounds, the independent case and sharp asymptotics under dimension or correlation restrictions, see [3, Theorems S2.1, S2.2 and S4.1].

**Theorem 3.** In the one-sided model of [1], all latent variables are jointly Gaussian with standard normal margins. Each alternative is a nondecreasing Borel function of its own latent coordinate. Let $f_K(q)$ be the supremum of the FDR over this class, including the choice of the number of nulls. Then
$$
 \sup_K f_K(q)\sim q\log(1/q).
 \tag{3}
$$
In fact $f_K(q)\sim q\log(1/q)$ whenever $\liminf\log K/\log(1/q)\ge2$. Our lower bound uses step functions and does not establish the same behavior for Gaussian mean shifts.

## 2. Proof of Theorem 1

**Scores.** Replace each two-sided test by its two oriented directions $a_i,-a_i$, with coefficient $c_r=2$ for each. Retain one direction with $c_r=1$ for each one-sided test. Denote these unit vectors by $v_r$ and put $x_r=\langle v_r,G\rangle$, $p_r=c_r\bar\Phi(x_r)$. A directional value may exceed 1. We have $\sum_r1/c_r=n$. Define
$$
 M=\sup_{t>0}\frac{\#\{r:p_r\le t\}}{nt}.
$$
For $t<1/2$, at most one direction per test contributes, and its corresponding two-sided value is at most $2t$. For $t\ge1/2$ the ratio is at most 4. Wei's Corollary 2.2 therefore gives $\Pr(M>y)\le 2e/y$. For any nonnegative nonincreasing integrable $g$, integration of its level sets yields
$$
 \frac{1}{nt}\sum_r g(p_r/t)\le M\int_0^\infty g(v)\,dv . \tag{4}
$$

Let $L=\log(1/q)$, $\delta=(qL^2)^{1/3}$, $\kappa=1/\delta$ and take $q$ small enough that $\delta\le1/8$. Set
$$
 f(v)=\min(v^{-\delta},v^{-\kappa}),\quad
 D(t)=\frac{1}{nt}\sum_r f(p_r/t),\quad
 C_f=\int_0^\infty f(v)\,dv=\frac{1+\delta}{1-\delta}.
$$
The score continues to increase after a direction crosses its threshold. Set $t_j=q e^{-j\delta}$ for $0\le j\le\lceil\log(n)/\delta\rceil$ and $z_j=\bar\Phi^{-1}(t_j)$. If $S\le q$, round a witnessing threshold $kq/n$ up to the nearest grid point. This yields $\max_j D(t_j)\ge B=e^{-\delta}/q$. Put $A=e^{-2\delta}/q$. For $u\in[A,B]$, let $E_j(u)$ be the event that the first $j$ for which $D(t_j)\ge u$ occurs at index $j$.

**Effective directions.** At a grid point abbreviate $t=t_j$, $z=z_j$, $w_r=f(p_r/t)$ and $h=ntA$. Let $I$ consist of the directions with $-z^2/4\le\log(t/p_r)\le z^2$. A direction $r\in I$ is effective when
$$
 J_r=\sum_{k\in I}\langle v_r,v_k\rangle_+ w_k\ge qh/z^2. \tag{5}
$$
We claim that, outside one event of probability $O(q\delta)$, every grid point with $D(t)\ge A$ has effective weight at least $(1-3\delta)h$.

Indeed, the inverse Mills ratio $\lambda(x)=\phi(x)/\bar\Phi(x)$ is increasing and at least $x$. Integrating this inequality shows $z/2\le x_r\le2z$ on $I$ for small $q$. Also $z^2\ge z_0^2\ge3L/2$ by the normal tail bounds. Directions below the lower cutoff have total weight at most $2n e^{-\kappa z^2/4}\le\delta h$, using $1/\bar\Phi(z)=O((1+z)e^{z^2/2})$. Above the upper cutoff the weight is at most $e^{-(3/4-\delta)z_0^2}(t/p_r)^{3/4}$. Apply (4) to $g(v)=v^{-3/4}\mathbf1_{0<v\le1}$, of integral 4. The probability that this part ever exceeds $\delta h$ is $O(q^{1+15/16}/\delta)=O(q\delta)$.

Suppose at some grid point the ineffective directions in $I$ have weight $W\ge\delta h$. For any subset $T$ of them,
$$
 \left\|\sum_{r\in T}w_r v_r\right\|^2\le \sum_{r\in T}w_r J_r\le qhW/z^2 .
$$
A perturbation of $G$ by a vector of norm less than $r_*=\sqrt{\delta/q}/4$ can decrease projections by more than $1/z$ on a set of weight at most $W/4$. This follows by taking $T$ to be that set and applying Cauchy–Schwarz. For the remaining directions the $p_r$ increase by at most a factor $e^3$ because $\lambda(2z)\le2z+1/(2z)$. At the perturbed point $D(e^3t)\ge3\delta A/(4e^3)$. Thus the entire $r_*$-neighborhood of the event in question lies in $\{M\ge3\delta A/(4e^3 C_f)\}$, a set of Gaussian measure $O(q/\delta)<1/2$. Gaussian isoperimetry [4] bounds the original probability by $\Phi(-r_*)=O(q\delta)$. This proves the claim with no union bound over grid points.

**Coupling.** The first-crossing argument is inspired by Wei [3, Theorem 2.1]. For each $u\in[A,B]$ the claim gives
$$
 (1-3\delta)A\{\Pr(S\le q)-O(q\delta)\}
 \le \frac1n\sum_r\sum_j
 \mathbb E\left[\frac{f(p_r/t_j)}{t_j}\mathbf1_{E_j(u)}
 \mathbf1_{\{r\ {\rm effective\ at}\ j\}}\right]. \tag{6}
$$
For fixed $r$ change variables $p_r=t_j v$. The density of $p_r$ is $1/c_r$ on $(0,c_r)$. For each $v>0$, use the same Gaussian regression residuals in all conditional samples,
$$
 x_k(\xi)=\rho_k\xi+\epsilon_k,\qquad
 \rho_k=\langle v_k,v_r\rangle,\qquad
 \xi_j=\bar\Phi^{-1}(t_jv/c_r).
$$
Skip indices where $t_jv\ge c_r$. Write $D_l(\xi)$ for the score at $t_l$ in the sample indexed by $\xi$. For fixed residuals, let $I_j$ be the heights $u\in[A,B]$ for which $r$ is effective and $E_j(u)$ holds in sample $\xi_j$. The integral of the right side of (6) over $u$ is
$$
 \frac1n\sum_r\frac1{c_r}\int_0^\infty f(v)\,\mathbb E\sum_j |I_j|\,dv. \tag{7}
$$

**Controlling overlap.** Order the indices with $|I_j|>0$. Within this list denote consecutive indices by $l\to j$. Set $T(x)=\min(B,\max(A,x))$. The first interval has length at most $T(D_j(\xi_j))-A$. Each subsequent interval has length at most $T(D_j(\xi_j))-T(D_l(\xi_j))$, because the previous threshold must be below $u$ in the current sample. The part $D_l^+$ from $\rho_k\ge0$ increases, while the part $D_l^-$ from $\rho_k<0$ decreases. For $0\le P\le Q$ and $x\ge y\ge0$, $T(P+x)-T(Q+y)\le\min(B,x)-\min(B,y)$ by clipping. Telescoping gives
$$
 \sum_j |I_j|\le B-A+\sum_{l\to j}
 [\min(B,D_l^-(\xi_l))-\min(B,D_l^-(\xi_j))]. \tag{8}
$$
If the list has at most one member the sum on the right is empty.

Let $l$ and $j$ be the first and last retained indices when there are at least two. Effectiveness implies $\xi_l\ge z_l/2$. For all $\xi\ge\xi_l$, directions in the central set at $l$ with $\rho_k>0$ have projections at least $z_l/2$ and weights at least their initial weights. As the logarithmic slope of $f$ in the variable $-\log v$ is at least $\delta$, (5) implies almost everywhere
$$
 (D_l^+)'(\xi)\ge\frac{\delta z_l}{2nt_l}J_r\ge\frac{\delta q A}{2z_l}.
$$
Since $D_l(\xi_j)<B$, the ratio $\xi_j/\xi_l$ is at most $1+4B/(\delta qA)$. Thus the consecutive intervals $[\xi_l,\xi_j]$ in (8) have disjoint interiors and total logarithmic length $O(L)$.

**Residual bound.** Each original test has at most one direction with $\rho_k<0$. For that direction set $Y_k=\epsilon_k/\sqrt{1-\rho_k^2}$ and use independent standard normal fillers for missing or degenerate cases. Define $M_*$ from the $n$ values $\bar\Phi(|Y_k|)$ as in (4). Then $\Pr(M_*>y)\le2e/y$. Write $x=x_k(\xi)=\epsilon_k-d_k\xi$, $d_k=-\rho_k>0$. For $\xi>0$, $|Y_k|\ge x+d_k\xi$. With $g(v)=\min(v^{-1/2},v^{-2})$, we have $g\ge f$, $\int g=3$, and
$$
 g(\bar\Phi(|Y_k|)/t_l)\ge f(c_k\bar\Phi(x)/t_l)\exp(d_k\xi\lambda(x)/2).
$$
This follows by integrating the increasing $\lambda$ from $x$ to $|Y_k|$ and using the lower logarithmic slope $1/2$ of $g$. For $D=D_l^-(\xi)$, Jensen's inequality for the logarithm with weights proportional to the current scores gives
$$
 -D'\le\frac{\kappa}{nt_l}\sum_{\rho_k<0} f(p_k/t_l)d_k\lambda(x_k)
 \le\frac{2\kappa D}{\xi}\log(3M_*/D).
$$
Here (4) bounds the total comparison score. Interpret the expression at $D=0$ by continuity. All scores are locally absolutely continuous. For the derivative of $\min(B,D)$ it suffices to consider $D\le B$. Then $D\log(y/D)\le J(y)=\min(y,B)+B\log_+(y/B)$ for $y\ge D$. The weak tail bound gives $\mathbb E J(3M_*)=O(1+\log B)$. The same $M_*$ works on every interval of (8), so integration over their total logarithmic length yields
$$
 \mathbb E\sum_j|I_j|\le B-A+O(\kappa L^2).
$$
This bound is uniform in $v,r,n$ and the covariance. Substituting into (7), using $B-A\asymp\delta/q$ and $\sum_r1/c_r=n$, gives
$$
 \Pr(S\le q)\le O(q\delta)+\frac{C_f}{(1-3\delta)A}
 \big(1+O(qL^2/\delta^2)\big)=q(1+O(\delta)).
$$
One null gives equality at $q$ in the lower bound for the supremum. This proves Theorem 1.

## 3. Arbitrary alternatives

Write $F$ for the distribution function of $S$ computed on the $n$ true nulls. Put $b=\min(1,a(s+1))$. On $V>0$, Su's comparison [5] gives $S\le aR/V$. Since $R-V\le s$, we also have $\mathrm{FDP}\ge1/(s+1)$ as in [3, Section S2.3]. Integration of $\min(1,a/S)\mathbf1_{\{S\le b\}}$ yields
$$
 \mathrm{FDR}\le \frac{a}{b}F(b)+a\int_a^b F(t)\frac{dt}{t^2}
 \le a\log(b/a)+O(a).
$$
The first term is at most $2ea$ by [3]. The error integral is bounded uniformly because $t^{-2/3}\log^{2/3}(1/t)$ is integrable at zero, by (1).

For a lower bound we recall the independent-null construction of [3, Section S2.3], following [5]. If the minimum null value belongs to $((j-1)a/n,ja/n]$ for $1\le j\le m$, set $j-1$ alternatives to zero and the rest to one. Otherwise set all alternatives to one. The FDP in the indicated interval is at least $1/j$, since any further rejections are true nulls. The density of the minimum there is at least $n(1-ja)$. Consequently $W_{n,s}(q)\ge aH_m-a^2m$.

**Random multiplicities.** To recover the leading term for bounded $s$, draw positive integer multiplicities $C_i$ independently of the data and one another, with $\Pr(C_i\ge j)=1/j$ for $1\le j\le s+1$ and $C_i\le s+1$. Let $N=\sum_i C_i$ and $S_C$ be the Simes statistic of the list containing $C_i$ copies of null $i$. Pointwise in the data,
$$
 \mathrm{FDP}\le\Pr_C(S_C\le Nq/K). \tag{9}
$$
Indeed, suppose $k\ge1$ nulls and $d$ alternatives are rejected. If any rejected null has multiplicity at least $d+1$, at least $k+d$ copies pass threshold $(k+d)q/K$. The probability of this event is $1-(d/(d+1))^k\ge k/(k+d)$ by Bernoulli's inequality, with $d=0$ immediate. This argument uses replication as in [1, Theorems 5.3 and A.5] with a random total and compensating random level.

For $s+1\le a^{-1/2}$ the random level is at most $\sqrt a$. Conditional on multiplicities the list is an admissible singular Gaussian null model. By (1) and $\mathbb E(Nq/K)=aH_{s+1}$, the upper bound is $aH_{s+1}(1+O(a^{1/6}\log^{2/3}(1/a)))$. The lower bound loses a relative $O(\sqrt a)$. For $s+1>a^{-1/2}$ the previous integral bound and construction give $W_{n,s}(q)=aH_m+O(a)$ with $H_m\ge\frac12\log(1/a)$. This proves Theorem 2.

## 4. Coordinatewise monotone alternatives

The preceding integral bound implies $\mathrm{FDR}\le q\log(1/q)+O(q)$ uniformly for small $q$ since $a\le q$. We describe a matching construction with monotone alternatives. It extends the two-block mechanism in [1, Appendix E].

Choose positive integers $r,n,m$ and use $K=r(n+m)$, $h=q/K$. In this section $n$ denotes the number of true nulls per block. For each block $i$ take an independent standard Gaussian $Z_i$ and $U_i=\Phi(Z_i)$. Assign $n$ copies of $U_i$ and $m$ alternatives to this block. With $k_j=n+jr$, put
$$
 P_{i,j}=\begin{cases}
 k_jh,&U_i> k_{j-1}h,\\
 1,&U_i\le k_{j-1}h,
 \end{cases}\qquad 1\le j\le m .
$$
Each alternative is nondecreasing in the single latent variable $-Z_i$. The null correlations are 0 or 1.

Require $U_l>q$ for every $l\ne i$. For $U_i\le nh$ let $j=0$, and for $k_{j-1}h<U_i\le k_jh$ take that $j$. Precisely the first $j$ layers have all $r$ alternatives active, so rank $k_j$ is feasible. At any higher rank $v$ let $d$ be the last layer with $k_d\le v$. At most $k_j+(d-j)(r-1)$ entries pass. This is less than $v$ because it equals $k_j$ for $d=j$ and is strictly below $k_d$ otherwise. Thus $R=k_j$ and $V=n$. Integrating over these disjoint events gives
$$
 \frac{\mathrm{FDR}}q\ge
 (1-q)^{r-1}\frac n{n+m}\left(1+\sum_{j=1}^m\frac r{n+jr}\right).
 \tag{10}
$$
Taking $r=n=\lfloor1/(q\log(1/q))\rfloor$ and $m=\lfloor n/\log n\rfloor$ for small $q$ makes the bracket $H_{m+1}\sim\log(1/q)$, with both prefactors tending to 1.

For a prescribed growing $K$ set $T=\min(\frac12\log K,\log(1/q))$, $r=n=\lfloor\exp(T-\sqrt T)\rfloor$ and $m=\lfloor n/\log n\rfloor$. Then $D=r(n+m)=o(K)$ and $rq\to0$. Copy every coordinate of this $D$-dimensional model $\lfloor K/D\rfloor$ times and fill the remaining slots with constant alternatives equal to one. The last copy in any group is the easiest rank to cross, so the FDP is the same as in the original model with level $q'=qD\lfloor K/D\rfloor/K\sim q$. Set the alternative thresholds using $q'$. By (10) the FDR is at least $(1-o(1))qT$. This proves Theorem 3.

## 5. Scope and sources

Theorem 1 uses the weak bound of [3] and the neighborhood form of Gaussian isoperimetry [4]. Equation (9) compares different dimensions and levels. It does not determine the same-level least favorable configuration at a fixed dimension. Equation (10) gives a lower bound within the monotone model of [1]. The unrestricted alternative construction used in Section 3 has a larger information set. The bounds above have undergone internal checks and await independent peer review.

1. C. Lyu and R. Wang. [On the false discovery rate of one-sided p-values under Gaussian dependence](https://arxiv.org/abs/2611.19589v1). 2026.
2. X. Zhang. [Exact Simes inequalities for two-sided Gaussian tests](https://arxiv.org/abs/2611.02513v1). 2026.
3. Z. Wei. [Uniform FDR consistency of the Benjamini–Hochberg procedure under Gaussian dependence](https://arxiv.org/abs/2611.40273v1). 2026.
4. C. Borell. [The Brunn–Minkowski inequality in Gauss space](https://doi.org/10.1007/BF01425510). Inventiones Mathematicae 30, 207–216, 1975.
5. W. J. Su. [The FDR-linking theorem](https://arxiv.org/abs/1812.08965). 2018.


