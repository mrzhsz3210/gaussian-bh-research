# Sharp joint asymptotics for the Benjamini–Hochberg procedure under Gaussian dependence

**Research draft for independent review · 13 December 2026**

## Abstract

Consider one-sided Gaussian null tests and alternatives that are nondecreasing functions of their own Gaussian coordinates. Allow the correlation matrix and the functions to depend on the dimension $K$ and the level $q$. We obtain the worst-case false discovery rate
$$
 (1+o(1))\,q\,\min\{\log K,\log(1/q)\}
$$
along every path with $K\to\infty$ and $q\to0$. Even positive definite latent correlations, strictly positive correlations among the nulls, and strictly increasing real analytic alternatives below the null transform attain this leading term in the supremum. With prescribed counts we obtain a finer result under a growth condition. The lower bound represents each null by a tuple of letters. In the initial construction, each threshold alternative uses one Gaussian score shared by all tuples with the same letter in one position. The mean of the matching scores recovers the tested coordinate exactly. A separate uniform Simes bound supplies the upper estimate under arbitrary Gaussian correlations.

## 1. Model and results

Let $n$ denote the number of true nulls, $s$ the number of alternatives and $K=n+s$. Let all latent coordinates be jointly Gaussian with standard normal margins, allowing singularity. Null $p$-values are $\Phi(X_i)$ and alternatives are $a_i(Y_i)$ for nondecreasing Borel functions from the real line to $[0,1]$, as in Lyu and Wang [1]. Write $\Phi,\phi$ for the standard normal distribution function and density, and $\bar\Phi=1-\Phi$. Set $h=q/K$, $0<q<1$. Rank $r\ge1$ is feasible if at least $r$ values are at most $rh$. The Benjamini–Hochberg (BH) procedure takes the largest feasible rank $R$, or zero if there is none. Let $V$ be the number of rejected nulls. The false discovery rate (FDR) is the expectation of $\mathrm{FDP}=V/(1\vee R)$.

Write $f_{n,K}(q)$ for the supremum of the FDR and $f_K(q)=\max_{0\le n\le K}f_{n,K}(q)$. For mixed configurations write $g_{n,K}(q)$ and $g_K(q)$ for the analogous suprema under the additional restrictions that the whole latent correlation matrix is positive definite, all correlations between distinct true nulls are strictly positive, and all $a_i$ are strictly increasing and real analytic with $0<a_i(y)<\Phi(y)$ for every $y$. Negative correlations between nulls and alternatives are allowed. All logarithms are natural.

**Theorem 1 (joint growth).** Along every sequence $K\to\infty$ and $q\downarrow0$,
$$
 g_K(q)\sim f_K(q)\sim q\min\{\log K,\log(1/q)\}.
$$

**Theorem 2 (prescribed counts).** Let $n,s\ge1$, $a=nh$ and $M=\min(s,1/a)$. Suppose $M\to\infty$ and $n/s\le M^C$ eventually for some fixed $C\ge0$. Then
$$
 f_{n,K}(q)\sim a\log M .
$$
If $\log(1/(1-q))=o(\log M)$, the same equivalence holds for $g_{n,K}$. In particular, if $n/K\to\pi_0\in(0,1)$ and $q\to0$ as $K\to\infty$, both suprema are asymptotic to $\pi_0 q\min\{\log K,\log(1/q)\}$.

The factor in Theorem 1 also occurs in He's result [6] for full-vector weak negative dependence. The construction here establishes attainability in the Gaussian model of [1], with one latent coordinate per alternative. It uses general monotone transforms. Restriction to Gaussian mean shifts would be a separate problem. The small-level Simes input below uses the dimension-free inequality of Wei [3]. For the subclass with nonnegative null correlations, the ordinary Simes inequality suffices instead. Readers interested in the lower bound can proceed to Section 3.

## 2. An upper bound uniform in dimension

**Lemma.** Consider $n$ true nulls only. For this lemma write $X_i=\langle a_i,G\rangle$ with $G$ standard Gaussian in a finite-dimensional Euclidean space and $\|a_i\|=1$. Use $P_i=\bar\Phi(X_i)$ or $2\bar\Phi(|X_i|)$ as prespecified for each $i$. The upper-tail convention allows a sign change for a lower-tail test. Put $S=\min_{1\le k\le n}nP_{(k)}/k$. Then, uniformly in $n$, the test types and the covariance,
$$
 \Pr(S\le q)\le q\{1+O((q\log^2(1/q))^{1/3})\}. \tag{1}
$$

Lyu and Wang [1] obtained first-order validity in fixed dimension for one-sided tests. Zhang [2] proves an exact small-level inequality for fixed-dimensional two-sided tests. Wei [3, Corollary 2.2] gives the bound $eq$ for two-sided tests in arbitrary dimension. We use that estimate twice.

**Scores.** Replace each two-sided test by its two oriented directions $a_i,-a_i$, with coefficient $c_r=2$ for each. Retain one direction with $c_r=1$ for each one-sided test. Denote these unit vectors by $v_r$ and put $x_r=\langle v_r,G\rangle$, $p_r=c_r\bar\Phi(x_r)$. A directional value may exceed 1. We have $\sum_r1/c_r=n$. Define
$$
 M=\sup_{t>0}\frac{\#\{r:p_r\le t\}}{nt}.\tag{2}
$$
For $t<1/2$, at most one direction per test contributes, and its corresponding two-sided value is at most $2t$. For $t\ge1/2$ the ratio is at most 4. Wei's Corollary 2.2 therefore gives
$$
 \Pr(M>y)\le 2e/y . \tag{3}
$$
For any nonnegative nonincreasing integrable $g$, integration of its level sets yields
$$
 \frac{1}{nt}\sum_r g(p_r/t)\le M\int_0^\infty g(v)\,dv . \tag{4}
$$

Let $L=\log(1/q)$, $\delta=(qL^2)^{1/3}$, $\kappa=1/\delta$ and take $q$ small enough that $\delta\le1/8$. Set
$$
 f(v)=\min(v^{-\delta},v^{-\kappa}),\quad
 D(t)=\frac{1}{nt}\sum_r f(p_r/t),\quad
 C_f=\int_0^\infty f(v)\,dv=\frac{1+\delta}{1-\delta}.
$$
The score continues to increase after a direction crosses its threshold. Set $t_j=q e^{-j\delta}$ for $0\le j\le\lceil\log(n)/\delta\rceil$ and $z_j=\bar\Phi^{-1}(t_j)$. If $S\le q$, round a witnessing threshold $kq/n$ up to the nearest grid point. This yields $\max_j D(t_j)\ge B=e^{-\delta}/q$. Put $A=e^{-2\delta}/q$. For $u\in[A,B]$, let $E_j(u)$ be the event $D(t_j)\ge u$ and $D(t_l)<u$ for all $l<j$.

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

**Residual bound.** Each original test has at most one direction with $\rho_k<0$. For that direction set $Y_k=\epsilon_k/\sqrt{1-\rho_k^2}$ and use independent standard normal fillers for missing or degenerate cases. Define $M_*=\sup_{t>0}\#\{k:\bar\Phi(|Y_k|)\le t\}/(nt)$ using these $n$ residuals. Then $\Pr(M_*>y)\le2e/y$. Write $x=x_k(\xi)=\epsilon_k-d_k\xi$, $d_k=-\rho_k>0$. For $\xi>0$, $|Y_k|\ge x+d_k\xi$. With $g(v)=\min(v^{-1/2},v^{-2})$, we have $g\ge f$, $\int g=3$, and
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

**Application to the FDR.** For $n=0$ the FDR is zero. Take $n\ge1$ and restore the notation $a=nh$ and $M=\min(s,1/a)$ from Theorem 2. Write $F$ for the distribution function of $S$ computed on the $n$ true nulls. Put $b=\min(1,a(s+1))$. On $V>0$, Su's comparison [5] gives $S\le aR/V$. Since $R-V\le s$, we also have $\mathrm{FDP}\ge1/(s+1)$ as in [3, Section S2.3]. Integration of $\min(1,a/S)\mathbf1_{\{S\le b\}}$ yields
$$
 \mathrm{FDR}\le \frac{a}{b}F(b)+a\int_a^b F(t)\frac{dt}{t^2}
 \le a\log(b/a)+O(a). \tag{9}
$$
The first term is at most $2ea$ by [3]. The error integral is bounded uniformly because $t^{-2/3}\log^{2/3}(1/t)$ is integrable at zero, by (1).
Since $M\le b/a\le M+1$, the upper bound in Theorem 2 follows, including when $q$ stays away from zero. For Theorem 1, $a\le q$ gives an upper bound $q\{\log(1/q)+O(1)\}$ as $q\downarrow0$. Also, a rejected null with value in $((j-1)h,jh]$ contributes at most $1/j$. Summing over the $K$ bins gives the Benjamini–Yekutieli bound [7] $qH_K=q(\log K+O(1))$, where $H_K=\sum_{j=1}^K1/j$. Taking the smaller of these bounds proves the upper estimate.

## 3. A Gaussian construction for prescribed counts

Assume first that $n\le M^D$ for a fixed $D>0$. The goal is to reject a null with value $th$ at rank close to $t$ for most of the logarithmic range from 1 to $M$. We need this property conditionally on each possible designated null. We will also control all later feasible ranks.

### 3.1. Encoding the nulls

Fix $0<\theta,\delta<1/4$ and let $L=\log M$, $R_*=M^{1-\theta}$, $z_t=-\Phi^{-1}(th)$ for $1\le t\le R_*$, and
$$
 b=z_{R_*},\qquad B=\sqrt{2\log n+\theta L},\qquad \eta=B/b.
$$
Since $R_*h\le M^{-\theta}/n$, Mills bounds at $M^{-\theta}/n$ give $b^2\ge2\log n+2\theta L-O_{D,\theta}(\log L)>B^2$. There is no upper bound imposed on $b$. Put $T(t)=b(b-z_t)$. Integrating the inequality $\lambda(x)=\phi(x)/\bar\Phi(x)\ge x$ gives $z_t^2\le b^2+2L$. The bounds $x\le\lambda(x)\le x+1/x$ for $x>0$ give, eventually,
$$
 \kappa:=\tfrac12\sqrt{\theta/(\theta+2)}
 \le \frac{dT}{d\log t}=\frac{b}{\lambda(z_t)}\le1,\qquad -L\le T(t)\le0 . \tag{10}
$$

Choose an integer $d>16(D+1)/\delta$ and $N=\lceil n^{1/d}\rceil$. Give the $n$ nulls distinct indices $\sigma\in\{1,\ldots,N\}^d$. For independent standard Gaussians $Z,G_{ij}$, $1\le i\le d,1\le j\le N$, set
$$
 X_\sigma=\sqrt{1-\eta^2}\,Z+\frac{\eta}{\sqrt d}\sum_iG_{i,\sigma_i},
 \qquad Y_{ij}=\sqrt{1-\eta^2}\,Z+\eta\sqrt d\,G_{ij}.
$$
The $X_\sigma$ have unit variance and pairwise correlations at least $1-\eta^2>0$. The null values are $U_\sigma=\Phi(X_\sigma)$. All threshold alternatives below use coordinates $-Y_{ij}/\tau$ where $\tau^2=1+(d-1)\eta^2$. With $A_{ij}=b(Y_{ij}+b)$, the matching scores satisfy
$$
 \frac1d\sum_i A_{i,\sigma_i}=b(X_\sigma+b). \tag{11}
$$

### 3.2. Conditional separation

Condition on $X_\sigma=-z_t$, so that $U_\sigma=th$, and put $u=\log(t)/L\in[\delta,1-\theta]$. The following conclusions hold simultaneously with probability $1-o(1)$, uniformly in the designated null and $t$.

1. Every matching score satisfies $A_{i,\sigma_i}=T(t)+O_{D,d}(L^{3/4})$. Their mean is precisely $T(t)$.
2. Each remaining score satisfies $A_{ij}\ge T(t)+\theta L/5$. In particular, $U_\sigma$ is the unique minimum null. All $Y_{ij}$ are less than $\tau b$.
3. For each $v\in[u,1-\theta]$ in a fixed finite set, the number of other nulls at or below $M^v h$ is at most $M^{v-\delta/2}$.

Indeed, each matching $G$ has conditional mean $-\eta z_t/\sqrt d$ and standard deviation at most 1. Restrict all $d$ deviations to be at most $L^{1/4}$. Taking differences with $X_\sigma$ and using $b\eta=B$ proves the first assertion. All unmatched $G$ are independent of the variables used in $X_\sigma$. With conditional probability at least $1-4dM^{-\theta/(4d)}$ they satisfy $|\sqrt d G|\le B_0=\sqrt{2\log n+\theta L/2}$. Thus
$$
 A_{ij}-T(t)\ge B(B-B_0)-O_d(BL^{1/4})\ge(\theta/4-o(1))L
$$
for the unmatched scores. Each replacement of a letter increases the underlying $G$ strictly. Also $Y_{ij}\le-(1-\eta^2)z_t+\eta B_0+O_d(\eta L^{1/4})<b$ for unmatched letters, as $b-B_0\ge B-B_0$ is at least a positive constant times $\sqrt L$. The first assertion implies the required upper bound for matching letters.

For the third assertion fix the matching variables within the indicated deviations and fix $Z$, leaving unmatched variables unrestricted. A competitor differing in $k=xd\ge1$ positions can pass at $M^v h$ only if
$$
 \frac1{\sqrt d}\sum_{i:\sigma'_i\ne\sigma_i}G_{i,\sigma'_i}
 \le -x\eta z_t +\frac{z_t-z_{M^v}}\eta+O_d(L^{1/4})
 \le -xB+(v-u)L/B+O_d(L^{1/4}).
$$
The sum has law $N(0,x)$. There are $O_d(n^x)$ choices. For $l=(v-u)L$ use
$$
 x\log n-\frac{(xB-l/B)_+^2}{2x}\le x\log n-xB^2/2+l\le l .
$$
Thus the conditional expected count is at most $M^{v-u+o(1)}$. Apply Markov's inequality and a union bound over the finite set of $v$. No independence between the competing tuples is required.

### 3.3. Alternatives and feasible ranks

Divide $[\delta,1-\theta]$ into $J$ equal intervals of length $w<\min(\delta/10,\theta/100)$, with $J$ fixed. Fix $0<\gamma<w/4$. For an interval $[\alpha,\beta]$ write
$$
 r_j=\lceil M^\alpha\rceil,\quad m_j=\lceil M^{\alpha-\delta/4}\rceil,\quad
 H_j=T(M^\beta)+\kappa\gamma L/3,\quad \Delta=1/L.
$$
Starting at $H_j$, descend in steps of $\Delta$ until the first grid point at or below $T(M^\alpha)-\kappa\gamma L/3$, including both ends. For **every** position and letter and each grid point $l$, take $m_j$ copies of the alternative
$$
 \begin{cases}
 1,& A_{ik}\le l,\\
 r_j h,& A_{ik}>l .
 \end{cases} \tag{12}
$$
This is nondecreasing in its own coordinate $-Y_{ik}/\tau$. It can first pass at rank $r_j$. The whole group costs $O_d(NL^2m_j)=o(M^\alpha)$ slots. The sum of these costs is $o(R_*)$.

For $r_1\le r\le\lfloor R_*\rfloor$, let $j$ be the last group with $r_j\le r$, and let $A(r)$ count all threshold alternatives in groups up to and including $j$. Define
$$
 F_r=\left\lfloor m_jd\left[\frac{H_j-T(r)}{\Delta}+4\right]\right\rfloor,
 \qquad C_r=r-1-A(r)+F_r.
$$
Here $A(r)=o(M^\alpha)$, $F_r=O_d(m_jL^2)$, so $C_r\ge0$. Within the interval $F_r$ decreases by at most one per step, since $m_jdL/r=o(1)$ by (10). Hence $C_r$ is nondecreasing within each interval. To allow jumps at boundaries put
$$
 C'_r=\min_{r\le l\le\lfloor R_*\rfloor} C_l,\qquad
 r_1\le r\le R_0:=\lfloor R_*/L^2\rfloor .
$$
Set $C'_r=0$ for smaller ranks, and freeze the count at $C'_{R_0}$ for larger ones. The resulting sequence is nondecreasing and bounded by $C_r$ wherever the latter is defined. Include $C'_r-C'_{r-1}$ constant alternatives equal to $rh$ at each step. These and (12) consume $o(R_*)$ slots in total. Fill all remaining alternative slots with ones.

If $u\in[\alpha+\gamma,\beta-\gamma]$, then $r=\lceil t\rceil$ belongs to this interval, $r<R_0$, and $C'_r=C_r$. Indeed $C_r$ is nondecreasing up to the next boundary, and at subsequent ranks in later intervals $C_l\ge(1-o(1))l$ with $l\ge M^\beta$, whereas $C_r=o(M^\beta)$.

### 3.4. The last crossing

Fix such an interior $u$ and the event in Section 3.2, with the interval right endpoints as the finite set. For $t\le r\le R_*$ let $D(r)$ count the alternatives in the first $j$ groups of (12) that output one, and let $N(r)$ count the other true nulls passing at $rh$. Feasibility requires
$$
 D(r)\le F_r+N(r), \tag{13}
$$
since the total number passing is $1+N(r)+A(r)-D(r)+C'_r$. When $C'_r=C_r$ this condition suffices as well.

For $r$ in the interval containing $t$, all earlier groups pass by (10) and the interior margin. All unmatched letters in the current group pass as $H_j-T(t)\le(w+\kappa\gamma/3)L<\theta L/5$. Every matching score is inside the current grid. Counting the points above or at each score and applying (11) gives
$$
 m_jd\,\frac{H_j-T(t)}{\Delta}\le D(r)
 \le m_jd\left[\frac{H_j-T(t)}{\Delta}+1\right]. \tag{14}
$$
Since $(T(\lceil t\rceil)-T(t))/\Delta\le L/t=o(1)$, the rank $\lceil t\rceil$ is feasible. For any interval containing a candidate rank $r\ge t$, Section 3.2 gives $N(r)\le M^{\beta-\delta/2}=o(m_j)$, using that interval's own $\beta,j$. Thus in the current interval (13) and (14) require $r\le t\exp(5/(\kappa L))$. In each later interval all matching letters are below its lowest grid point by (10). Their failures alone exceed $F_r$ by at least $m_jd[\kappa\gamma L/(3\Delta)-4]$, contradicting (13). This excludes even the ranks beyond the frozen count up to $R_*$.

If any $r>R_*$ is feasible, at least $r/2$ nulls pass since only $o(R_*)$ alternatives can pass. The null Simes statistic is then at most $2a$. This event has probability at most $2a$ by nonnegative null correlations and the Simes inequality [7]. Equivalently the lemma's estimate (1) gives $O(a)$, which suffices. On the conditional events above, assign a provisional contribution $e^{-5/(\kappa L)}/t$ to the designated null. The unique minimum property makes the sum of all provisional contributions at most one on every sample. Removing the large-rank event therefore costs at most $2a$ in total. Integrating in $U_\sigma=th$ yields
$$
 \mathrm{FDR}\ge (1-o(1))aL(1-\theta-\delta-2J\gamma)-2a .
$$
First take the limit in $M$ with all other parameters fixed. Then take $\gamma$, $\delta$ and $\theta$ arbitrarily small. This proves the lower estimate for $n\le M^D$.

### 3.5. Prescribed counts and replication

Suppose $n/s\le M^C$. If $s\le M^2$, then $n\le M^{C+2}$, which was just handled. Otherwise $M=1/a$. Put
$$
 r=\lfloor s/M^2\rfloor,\quad n'=\lfloor n/r\rfloor,\quad s'=\lfloor s/r\rfloor,
 \qquad q'=qr(n'+s')/K .
$$
We have $s/n\le M$, so $n/r\ge M$, $s/r\in[M^2,2M^2]$, and $n'\le2M^{C+2}$. Consequently $a'=rn'q/K\sim a$ and $M'=\min(s',1/a')\sim M$. In particular $n'\le (M')^{C+3}$ eventually. Use the preceding construction for $n',s',q'$ and repeat every value $r$ times. Take the remaining nulls to be copies of one additional independent uniform and the remaining alternatives equal to one. Any feasible rank has threshold at most
$$
 (q/K)\{n+r\cdot o((M')^{1-\theta})\}=a+o(1)
$$
since $r/K\le M^{-2}$. With probability $1-o(1)$ the independent uniform exceeds this deterministic bound. Then every feasible rank can be rounded up to a multiple of $r$, and at multiples of $r$ the thresholds are precisely the original ones. Hence the FDP is unchanged on this independent event. The claim follows since $a'\sim a$ and $\log M'\sim\log M$.

### 3.6. Strictly increasing analytic alternatives

Suppose $\log(1/(1-q))=o(\log M)$. Cap each value in (12) by $\Phi(-Y_{ik}/\tau)$. On the conditional events in Section 3.2 the latter exceeds $R_*h$, preserving all relevant rank decisions through $R_*$. The total number of threshold alternatives remains $o(R_*)$. Cap all constant alternatives by $W=\Phi(-Z)$, using the common Gaussian component. Given $X_\sigma=-z_t$, the conditional law of $-Z$ has variance $\eta^2\le1$ and mean
$$
 \sqrt{1-\eta^2}\,z_t\ge\sqrt{b^2-B^2}
 \ge \sqrt{\theta L-O_{D,\theta}(\log L)} .
$$
As $\max(0,\Phi^{-1}(q))=o(\sqrt L)$, we may include $W>q$ in the conditional event at cost $o(1)$ uniformly. The large-rank argument is needed only on that event, where the constant decisions are unchanged. For replication, use the capped model at level $q'$ before smoothing. Require $W>q$ even in the base model, since $q'\le q$ and $\log M'\sim\log M$. Take any extra alternatives equal to $W$, and the extra nulls equal to the independent uniform of Section 3.5. Its deterministic threshold bound still holds on the retained events.

All alternative maps, as functions of their own uniform inputs, are now nondecreasing piecewise linear functions $m$ with possible jumps and $0\le m(u)\le u$. Use the Bernstein polynomial $B_jm$ and set
$$
 m_j(u)=(1-j^{-1/4})B_jm(u)+j^{-1/2}u,\qquad j>1 .
$$
Monotonicity and reproduction of the identity by $B_j$ give strict increase and $0<m_j(u)<u$ on $(0,1)$. At points away from the finite break set $B_jm(u)-m(u)=O_u(j^{-1/2})$, by the binomial variance bound and the Lipschitz property on a neighborhood. Thus equality at any positive BH threshold is eventually approached from the passing side. Composing with $\Phi$ gives analytic transforms, and bounded convergence gives convergence of the FDR for each fixed model. Finally replace the entire latent Gaussian vector $X$ by
$$
 \sqrt{1-2v}\,X+\sqrt v\,Z_0\mathbf1+\sqrt v\,G_0
$$
for independent standard Gaussian scalar and vector $Z_0,G_0$, independent of $X$, with $v\downarrow0$. This gives positive definiteness and strictly positive null correlations. With the transforms fixed and strictly increasing all boundaries have probability zero. This proves the asserted result for $g_{n,K}$.

The extra condition on $q$ for this subclass is consequential. If $n=1$, $s=K-1$ and $q=1-K^{-4}$, every coordinate exceeds $q$ with probability at most $K^{-4}$. With probability at least $1-K^{-3}$ all $K$ are rejected, so $g_{1,K}\le1/K+K^{-3}=o(a\log M)$.

## 4. Optimizing the counts

For Theorem 1 take $D=\min(K,1/q)$ and $s=\lfloor K/\log D\rfloor$, $n=K-s$. Then $a\sim q$, $n/s\sim\log D$ and $\log M\sim\log D$. Indeed $M\ge(1-o(1))D/\log D$ and $M\le(1+o(1))D$. The conditions of Theorem 2 hold. The lower bound for $g_{n,K}$ and the upper bound in Section 2 now agree to first order.

The proofs above leave open the fixed-dimensional comparison across all levels and the case where $n/s$ grows faster than any power of $M$. These statements are asymptotic. This draft has undergone internal mathematical checks and awaits external review.

## References

1. C. Lyu and R. Wang. [On the false discovery rate of one-sided p-values under Gaussian dependence](https://arxiv.org/abs/2611.19589v1). 2026.
2. X. Zhang. [Exact Simes inequalities for two-sided Gaussian tests](https://arxiv.org/abs/2611.02513v1). 2026.
3. Z. Wei. [Uniform FDR consistency of the Benjamini–Hochberg procedure under Gaussian dependence](https://arxiv.org/abs/2611.40273v1). 2026.
4. C. Borell. [The Brunn–Minkowski inequality in Gauss space](https://doi.org/10.1007/BF01425510). Inventiones Mathematicae 30, 207–216, 1975.
5. W. J. Su. [The FDR-linking theorem](https://arxiv.org/abs/1812.08965). 2018.
6. Z. He. [Joint asymptotic sharpness of the Benjamini–Hochberg false discovery rate bound under full-vector weak negative dependence](https://doi.org/10.5281/zenodo.24793467). 2026. Comparison based on the registered abstract.
7. Y. Benjamini and D. Yekutieli. [The control of the false discovery rate in multiple testing under dependency](https://doi.org/10.1214/aos/1013699998). Annals of Statistics 29, 1165–1188, 2001.
