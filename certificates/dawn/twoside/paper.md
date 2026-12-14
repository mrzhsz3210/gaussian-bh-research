# The two-sided Gaussian Simes inequality in dimension four at level 0.05

**Research draft · 14 December 2026 · computer-assisted proof**

## Abstract

For four centered Gaussian statistics with unit variances and any correlation matrix, including singular matrices, we prove that the two-sided Simes rejection probability is at most $0.05$ at nominal level $0.05$. Equality holds precisely for independent blocks of identical absolute statistics. Together with bounds on configurations containing nonzero means, the result gives Benjamini–Hochberg FDR control for four two-sided Gaussian tests at this level. The proof combines a decomposition along Gaussian regression paths, an inequality on triples of correlations, and a comparison with exact copies. All finite inequalities are enclosed by ball arithmetic or integer operations. The argument addresses the lower endpoint in Open Problem 2 of Meng (2026). It gives no uniform cutoff in arbitrary dimension.

## 1. Statement and context

Write $\phi$ for the standard normal density and $\bar\Phi$ for its survival function. Let $(X_1,X_2,X_3,X_4)$ have a joint Gaussian law with means $\mu_i$ and marginal variances one. Let
$$
 q=1/20,\qquad h=q/4=1/80,\qquad
 P_i=2\bar\Phi(|X_i|),\qquad z_j=\bar\Phi^{-1}(jh/2).
$$
The Benjamini–Hochberg (BH) rank is $R=\max(\{0\}\cup\{r:P_{(r)}\le rh\})$. A null is true if $\mu_i=0$. Let $V$ count rejected true nulls, and write $\mathrm{FDR}=\mathbb E[V/(1\vee R)]$.

**Theorem 1.** Under the global null, $\Pr(R>0)\le q$. Equality holds if and only if the four coordinates split into independent groups within each of which all absolute values coincide almost surely.

**Corollary 2.** With arbitrary means and the same covariance assumptions, $\mathrm{FDR}\le q$. With at least one nonzero mean we have the uniform bound $\mathrm{FDR}\le239q/240$.

Zhang [1, Theorems 2.1 and 3.1] obtained validity at all sufficiently small levels for each fixed dimension, and a certified result at $0.05$ for three tests. The equality cases and contraction at near copies are important in that work. Meng [2, p. 12] asks to narrow the range of possible first failure dimensions at $0.05$ with arbitrary covariance. Corollary 2 raises the lower endpoint from four to five, using the earlier results in lower dimensions as specified in Section 8. The original one-sided least-favourable-configuration problem [3] uses a different model. The two-sided comparison here controls the nominal level itself.

Throughout, the words positive and negative boundary refer to the chosen orientation relative to the current anchor. Such orientations need not be consistent across anchors.

## 2. Credits and debits on a regression path

We first take the global null and a positive definite covariance. Force $P_i$ to zero and denote the resulting rank by $R_i$. The usual step-up identity is
$$
 \{i\text{ rejected}\}=\{P_i\le hR_i\},
 \qquad R=R_i \ \text{on this event}.
$$
Indeed if $i$ is rejected, changing it to zero creates no new feasible higher rank. Conversely its restoration preserves the forced rank whenever $P_i\le hR_i$.

Condition on the absolute anchor $x=|X_i|$. By joint sign symmetry take $X_i=x$. Orient every other coordinate $j$ so that
$$
 X_j=r_j x+\sqrt{1-r_j^2}\,U_j,\qquad r_j=|\rho_{ij}|,
$$
with the same joint Gaussian residuals $U_j$ used along the whole path. Each $U_j$ is standard normal. Set $p=p(x)=160\bar\Phi(x)$. In units of $h$ the expected rejection share of $i$ is the expectation of
$$
 I_i=\int_0^4\frac{\mathbf1_{\{p\le R_i(x(p))\}}}{R_i(x(p))}\,dp.
$$
For $l=2,3,4$ set
$$
 w_l(x)=\max\left(0,\min\left(\frac{p}{l(l-1)},1-\frac p l\right)\right),
 \quad W_{a,b}(x)=\sum_{l=a+1}^b w_l(x)
 =\left(1-\frac p b\right)_+-\left(1-\frac p a\right)_+ .
$$
When $x$ increases and $R_i$ jumps from $a$ to $b>a$, count a credit $W_{a,b}(x)$. At a drop $b\to a$ count a debit of the same size. Then
$$
 \frac{q-\Pr(R>0)}h=\sum_i\mathbb E(1-I_i)
 =\sum_i\mathbb E(\text{credits}-\text{debits}). \tag{1}
$$
For a direct proof, integrate the difference between the rank $l$ and rank $l-1$ integrands from zero to $p$. The result is $-w_l(x)$. Starting from constant rank one, telescope the indicators $\mathbf1_{\{R_i\ge l\}}$ over the finitely many jumps in order of increasing $x$, which is decreasing $p$. This proves the identity including jumps of more than one rank. There are almost surely no simultaneous raw crossings by different coordinates. At $r_j=0$ no raw crossing is possible.

For the oriented edge $i\to j$, write $r=r_j$, $\sigma=\sqrt{1-r^2}$. The intensity for crossing $+z_l$ or $-z_l$, respectively, is
$$
 D_l^\pm(r,x)=\frac r\sigma\phi\!\left(\frac{z_l\mp rx}{\sigma}\right).
$$
This is the density from the change of variable $U_j=(\pm z_l-rx)/\sigma$. At this crossing, only feasibility of rank $l$ can change. If the rank changes, it moves between $l$ and some $a<l$. The weight is bounded by $W_{1,l}(x)$. In particular the total expected debit on this edge is at most
$$
 B(r)=\sum_{l=2}^4\int_{z_4}^\infty W_{1,l}(x)D_l^-(r,x)\,dx.
$$
We use the following enclosures throughout,
$$
 B(r)<0.00325\quad(0\le r<1),\qquad B(r)<0.00002\quad(5/8\le r<1). \tag{2}
$$
The check on $[0,5/8]$ is in [table.py](table.py), including an upper bound on its last cell. For $r\ge5/8$ the density $D_l^-$ decreases in $r$, since $r(z_l+rx)(x+rz_l)>1-r^2$ on $x\ge z_4$. To bound tails, use
$$
 D_l^-(r,x)\le\phi(z_l)\frac{r}{1-r}
       e^{-z_l x r/(1-r)}\le\frac{\phi(z_l)}{e z_l x}.
$$
This follows by expanding the square and using $x^2+z_l^2\ge 2xz_l$. Also $W_{1,l}\le p$. The omitted part above $x=6$ costs less than $10^{-8}$ per ordered edge.

## 3. One sufficiently strong edge

Suppose at least one absolute correlation lies in
$$
 [5/8,\ 1997/2000].
$$
Select this unordered pair. We show that in each direction it guarantees expected credits exceeding $0.0163$, regardless of the remaining correlations. These credits may occur at raw crossings of other coordinates. We use only one selected partner per anchor, avoiding any reuse. By (2), both directions together more than cover all twelve debits since $2(0.0163)>10(0.00325)+2(0.00002)$.

Fix the oriented pair and a residual $U_j=v$. For $r>0$ put
$$
 x_l(v)=\frac{z_l-\sigma v}{r}.
$$
Consider $v<(1-r)z_4/\sigma$. Then $x_l>z_l$ for every $l$. At $x=z_4$ the partner cannot already be rejected on its positive side. For sufficiently large $x$ it must be rejected on that side. Its first such entry occurs at an upward rank jump $k\to l$, at some $x$ satisfying
$$
 x_l(v)\le x\le x_{k+1}(v).
$$
Indeed at entry the partner passes rank $l$. Before entry the $k$ previous rejections together with a partner passing rank $k+1$ would have made that larger rank feasible. The partner cannot enter on the positive side without a rise, since when the rank is fixed the number passing at that rank equals the rank, and different raw crossings do not coincide.

Since $p(x_l)<l$, the credit divided by $l-k$ is at least
$$
 \min\left(\frac{1-p(x_l)/l}{l-k},\frac{p(x_{k+1})}{kl}\right).
$$
Thus one may use the minimum over the following six quantities for the whole jump,
$$
 \frac{1-p(x_l)/l}{l-1}\quad(2\le l\le4),\qquad
 \frac{p(x_{k+1})}{4k}\quad(1\le k\le3). \tag{3}
$$
The bound is nonnegative. [path.py](path.py) integrates this minimum from $v=-4$ up to the last full mesh cell below the cutoff, discarding other positive contributions. On a rectangle $a\le r\le b$, $u\le v\le w<(1-b)z_4/\sqrt{1-b^2}$, $x_l$ decreases in each variable. For $r$ the derivative is $(v/\sigma-z_l)/r^2<0$. Hence opposite corners furnish lower bounds for the two groups in (3). Using cells of width $1/200$ in $v$ and bisection in $r$, the certified lower bound exceeds $0.01652$. This proves strictness in the claimed range.

## 4. Small correlations

Let $R_*=\max_{i<j}|\rho_{ij}|$. Suppose $R_*\le A=0.09$. We show a strict deficit unless $R_*=0$. For each possible crossing at $z_l$, and each $s=2,\ldots,l$, let the pivotal event be that changing the partner's status at rank $l$ changes $\mathbf1_{\{R_i\ge s\}}$. The partner passes the higher ranks and fails the lower ranks at such a crossing. The event is therefore a fixed sign-symmetric set in the remaining two coordinates. It is the same set at either sign of $z_l$. Write its conditional probabilities as $P^\pm$, keeping the indices implicit. Its contribution to (1) has density
$$
 w_s[(D_l^+-D_l^-)P^+ +D_l^-(P^+-P^-)].
$$
The first part is nonnegative. Keep it only at $l=s=2$ and $x\le a=4.3$. Given $X_i=x$ and $X_j=z_2$, each remaining conditional mean has absolute value at most $M=(a+z_2)A/(1-A)$ and its variance is at most one. If both remaining absolute values are below $z_4$, the crossing is pivotal. Thus
$$
 P^+\ge 1-2[\bar\Phi(z_4-M)+\bar\Phi(z_4+M)].
$$
Here $M<z_4$ and the folded normal tail increases in the magnitude of the mean and in the standard deviation on this range. Expanding the two densities and using $\sinh u\ge u$ for $u\ge0$ gives
$$
 D_2^+-D_2^-\ge 2r^2xz_2\phi(z_2)
 \exp\!\left[-\frac{A^2(a^2+z_2^2)}{2(1-A^2)}\right].
$$
The integrated retained part exceeds $0.064r^2$ for $r>0$.

For the error, the remaining Gaussian vector has conditional means $ux\pm v z_l$, with two-dimensional regression coefficient vectors $u,v$, and covariance $C$ independent of the signs. The least eigenvalue of $C$ is at least $1-3A$, by minimizing the full quadratic form over the two conditioning coordinates. Also
$$
 \|u\|^2+\|v\|^2\le
 \frac{\sum_{k\ne i,j}(\rho_{ik}^2+\rho_{jk}^2)}{(1-A)^2}.
$$
The matrix inverted in the regression has least eigenvalue at least $1-A$. For any measurable set, the probability of a standard Gaussian shifted by $y$ falling in that set has Hessian of operator norm at most $2\phi(1)$. Indeed, any unit directional second derivative is an integral against $(Z^2-1)$ for standard normal $Z$, whose positive and negative parts each have expectation $2\phi(1)$. Whiten the remaining vector and use the evenness of the probability in its shift. Integrate the mixed second derivative over the rectangle of shifts $\pm C^{-1/2}ux,\ \pm C^{-1/2}vz_l$ and divide by two. It follows that
$$
 |P^+-P^-|\le 4\phi(1)xz_l\|C^{-1/2}u\|\|C^{-1/2}v\|.
$$
Use $2ab\le a^2+b^2$, and
$$
 D_l^-\le \phi(z_l) A e^{-A z_4^2}/\sqrt{1-A^2},
$$
since $r e^{-r z_4^2}$ increases up to $A$. In summing over all ordered edges, the sum of $\sum_{k\ne i,j}(\rho_{ik}^2+\rho_{jk}^2)$ is four times the sum of $r^2$. Thus the total error divided by $\sum_{i\ne j}\rho_{ij}^2$ is bounded by
$$
 \frac{8\phi(1)A e^{-A z_4^2}}{\sqrt{1-A^2}(1-A)^2(1-3A)}
 \sum_{l=2}^4 z_l\phi(z_l)\int_{z_4}^\infty xW_{1,l}(x)\,dx <0.058.
$$
Both constants are verified in [weak.py](weak.py). Beyond 6 we use $x\bar\Phi(x)\le\phi(x)$. The strict deficit follows.


## 5. Intermediate correlations via triples

Suppose $0.09\le R_*\le5/8$. For each ordered triple of distinct coordinates $(i,j,k)$, orient $j,k$ to have nonnegative correlation with $i$. Write $r=\rho_{ij}$, $\alpha=\rho_{ik}$, $\beta=\rho_{jk}$ in these orientations. Set
$$
 Q^\pm_{l,t}=\Pr(|X_k|\ge z_t\mid X_i=x,X_j=\pm z_l).
$$
Its conditional mean and variance are
$$
 ux\pm v z_l,\qquad 1-\alpha u-\beta v,\qquad
 u=\frac{\alpha-r\beta}{1-r^2},\quad v=\frac{\beta-r\alpha}{1-r^2}.
$$
Give this triple the integral $T_{ij,k}$ over $z_4\le x\le6$ of
$$
 \frac12 w_2(D_2^+-D_2^-)
 -\frac12 w_2 D_2^+(Q^+_{2,3}+Q^+_{2,4})
 -W_{1,3}D_3^- Q^-_{3,3}
 -\frac12 W_{1,4}D_4^- Q^-_{4,4}. \tag{4}
$$
Summing over the two choices of $k$ gives a lower bound for the contribution of the ordered edge up to 6. To see this, retain credits only at $+z_2$. This crossing changes the rank from one to two unless at least one of the remaining two coordinates passes rank three or both pass rank four. The exceptional indicator is bounded by half the sum over these two coordinates of their rank-three and rank-four flags. At $-z_2$ use the full debit bound. A debit at $-z_3$ requires at least one remaining coordinate passing rank three. At $-z_4$ both must pass rank four. This proves (4) after averaging. No independence between the two remaining coordinates is used.

For an unordered triple let $T$ be the sum over its six orderings. The following two bounds are verified in [triangles.py](triangles.py).
$$
 \begin{array}{c|c}
 \text{largest absolute correlation in the triple}&\text{lower bound on }T\\ \hline
 [0,0.09]&-0.00018\\
 [0.09,0.625]&0.00020
 \end{array} \tag{5}
$$
At least two of the four triples contain a largest edge. Hence (1) is at least $2(0.00020-0.00018)-12\cdot10^{-8}>0$.

**Details of the enclosure.** Both signs of the triple product are checked. For each ordering the first two correlations $r,\alpha$ are nonnegative and the sign of $\beta$ is the product sign, with arbitrary choices allowed at zeros. Absolute correlations are in units of $1/800$. A box with edges ranging over grid cells with indices $L,\ldots,H-1$ covers the closed interval $[L/800,H/800]$. Sort the three magnitudes in decreasing order. Cells that cannot have sorted indices are skipped. At a shared endpoint one may assign the same cell to equal magnitudes, so these skips preserve coverage, including endpoints. Bisect a longest index interval until the bound follows. Invalid covariance triples need not be identified, as the bounds need only hold for valid members of a box.

The one-dimensional tables are constructed with 96-bit Arb ball arithmetic. For each correlation cell, subdivide $[1.95,6]$ in steps of $1/200$, inserting all four $z_l$, and discard the part below $z_4$. On these intervals $w_l$ is affine in $p$. Its integral is evaluated using the primitive $160(x\bar\Phi(x)-\phi(x))$ of $p$. Multiply the exact weight integrals by extrema bounds for the density factors. For $r\in[a,b]$, $x\in[X,Y]$, enclose $z_2-rx$ by $[z_2-bY,z_2-aX]$ and divide absolute-value bounds by the appropriate extrema of $\sqrt{1-r^2}$. For $D_l^-$ use the smallest numerator $z_l+aX$ and the largest denominator in the argument of $\phi$. Bound $r/\sigma$ by its endpoint values. In the first term of (4) use
$$
 D_2^+-D_2^-=D_2^+(1-e^{-2rxz_2/(1-r^2)}).
$$
Aggregate the resulting lower bound for the net term and upper bounds for the other terms on the 19 larger intervals specified by the list of endpoints in [table.py](table.py). Round the bounds outwards to multiples of $10^{-12}$. For a union of correlation cells take componentwise extremes.

For clarity, the tail bounds in the integer loop are described here. Bound $|ux\pm vz_l|$ by $M$ via interval multiplication on the numerators of $u,v$ and division by the smallest $1-r^2$. Use the lower endpoint $z$ of a $10^{-4}$ enclosure of the relevant threshold. When $M\le z$, use $\bar\Phi(z-M)+\bar\Phi(z+M)$. When $M>z$, use 1 unless the whole box has conditional variance at least $1/4$, in which case one may use
$$
 \min\{1,\ \Phi(2(M-z))+\bar\Phi(z+M)\}.
$$
For fixed variance the tail of the absolute normal is nondecreasing in the absolute mean. At mean $M>z$ the two tails are then bounded using the smallest and largest standard deviations respectively. The variance test checks $4(\alpha^2+\beta^2-2r\alpha\beta)\le3(1-r^2)$ by interval endpoints. Normal tails on the mesh of $10^{-4}$ up to 4 are tabulated upward to within $2\cdot10^{-12}$, with the opposite endpoint used after complementation. Upper tails beyond the grid can use the value at 4. The scaled sum tested in the program is $2\cdot10^{24}T$.

## 6. Contracting near copies

The only remaining case has all correlations in absolute value either below $5/8$ or above $1997/2000$. Call two coordinates close in the latter case. This is an equivalence relation. Two directions close to a third can be oriented to have inner product at least $2(1997/2000)^2-1>5/8$ with each other. Thus each class can be oriented with all its internal correlations positive and above $1997/2000$.

Choose a class $C$ of size $c\ge2$. Replace its members by copies of a uniformly chosen member, leaving the other coordinates unchanged. The comparison below is with the average rejection probability over these $c$ possible covariance matrices. It is strict if the class contains any nonidentical pair.

On the original sample denote the rejection indicator by $J$ and the average after replacement by $J^*$. For ordered pairs $i,j$ of distinct class members introduce
$$
 A_{ij}=\{|X_i|\ge z_c>|X_j|,\ |X_k|<z_4\text{ for all }k\notin C\},
 \quad B_{ij,l}=\{|X_i|\ge z_l,\ |X_j|<z_{l+1}\},\qquad 1\le l\le3.
$$
We have the deterministic inequality
$$
 c(J^*-J)\ \ge\
 \sum_{i\ne j\in C}\left[\frac{\mathbf1_{A_{ij}}}{c-1}
                  -2\sum_{l=1}^3\mathbf1_{B_{ij,l}}\right]. \tag{6}
$$
If $J=0$, a member above $z_c$ guarantees rejection upon selection and is counted as the first index of at most $c-1$ events $A$. If $J=1$, each representative $j$ leading to failure after replacement must have some $B_{ij,l}$. Indeed, at the original final rank $l$ at least one class member $i$ passes and at least one fails. If none or all of the class passed, replacement would preserve that rank. Thus $l\le3$. If $j$ passed at rank $l+1$, after replication this higher rank would be feasible. This proves the first charge. Furthermore, for each $j$ counted as a second index by an $A$ event, no external member can pass, so the original final rank is $l<c$ and some class member passes rank $l$, while $|X_j|<z_c\le z_{l+1}$. Thus a second charge covers all the positive terms in (6).

Here are details of the probability estimates used to take expectations in (6). Let
$$
 d=\sqrt{2(1-\rho_{ij})},\qquad d_0=\sqrt{3/1000},
 \qquad s=\sqrt{1-d^2/4},\qquad s_0=\sqrt{1-d_0^2/4}.
$$
For $d=0$ all terms for the pair vanish. Otherwise
$$
 H=(X_i+X_j)/(2s),\qquad U=(X_i-X_j)/d
$$
are independent standard normals. For $X_i\ge z_l$, $|X_j|<z_{l+1}$, one must have $U>v_l=(z_l-z_{l+1})/d_0$. Given $U=u$, the allowed interval of $sH$ has length at most $d(u-v_l)_+$ and lower endpoint at least $z_l-du/2$. Its density there and above is bounded by
$$
 \frac{\phi(z_l)}{s_0}\exp(b_lu),\qquad b_l=z_l d_0/2.
$$
For a positive lower endpoint this follows from the Gaussian density formula. Otherwise the displayed bound dominates even the density at zero. By sign symmetry and completion of a square,
$$
 \sum_l\Pr(B_{ij,l})/(2d)\le
 B_*=\sum_l\frac{\phi(z_l)}{s_0} e^{b_l^2/2}
       [\phi(v_l-b_l)-(v_l-b_l)\bar\Phi(v_l-b_l)] <0.000285. \tag{7}
$$

For a lower bound on $A$, consider $U=u\in(0,2]$ and $sH$ within $du/2$ of $z_c$. Up to null endpoints this gives $X_i\ge z_c>X_j>0$. In a mesh cell $u\in[u_0,u_1]$, the density of $sH$ there is at least $\phi(x_*)$, where $x_*=(z_c+d_0u_1/2)/s_0$. For each external coordinate, choose its sign so its coefficient on $H$ is $a'\ge0$. It has a representation
$$
 a'H+b'U+\sqrt{1-(a')^2-(b')^2}\,E,\qquad
 a'\le a=\frac{5}{8s_0},
$$
where $E$ is standard normal independent of $H,U$. Set $t_*=(z_4-a x_*)/\sqrt{1-a^2}$. We use only cells with $t_*>u_1$ and $u_1<z_4$ when external coordinates exist. The probability of reaching $z_4$ on the positive side, conditional on the displayed range of $H,U$, is at most $\bar\Phi(\sqrt{t_*^2-u_1^2})$. Indeed $(z_4-a'x_*)/\sqrt{1-(a')^2}$ decreases on $[0,a]$, and $(t_*-\lambda u_1)/\sqrt{1-\lambda^2}\ge\sqrt{t_*^2-u_1^2}$ for $0\le\lambda<1$. Use $\lambda=|b'|/\sqrt{1-(a')^2}$, with zero residual variance handled by continuity or directly. The negative tail is at most $\bar\Phi(z_4-u_1)$.

Subtract the union bound for the $4-c$ external coordinates from one to obtain a lower bound $p_*$, taking $p_*=1$ for $c=4$. Retain only positive bounds. Each retained cell contributes at least
$$
 [\phi(u_0)-\phi(u_1)]\,\phi(x_*)p_*
$$
to $\Pr(A_{ij})/(2d)$ after using both signs. [contract.py](contract.py) uses cells of width $0.01$ and verifies that $\Pr(A_{ij})/[2d(c-1)]$ exceeds $0.000638$, $0.00160$, $0.00633$ for $c=2,3,4$ respectively. Each exceeds $2B_*$. Thus (6) proves the strict comparison for any class containing a nonidentical pair. All estimates allow singular covariance matrices.

## 7. Exact copies and conclusion of the global proof

Sections 2–5 extend from positive definite to singular covariance matrices by mixing with the identity and taking limits. Each univariate marginal is continuous, so hitting any prescribed threshold has probability zero. For an edge exactly at the lower endpoint $5/8$ in Section 3 with other correlations above the interval, approximate by positive definite matrices with that edge just *inside* the interval. For example mix with a positive definite matrix having just that pair correlated, in the same orientation and with magnitude $3/4$. At the upper endpoint ordinary mixing with the identity suffices. All strict bounds used in these extensions have a uniform margin locally when $R_*>0$. Sections 4–5 cover the shared endpoint $0.09$.

In Section 6, contracting one nonidentical class preserves the separation from all other classes. A finite number of contractions leaves only exact copies within classes. There are then these possibilities.

* Four distinct classes are covered by Sections 4–5.
* Three classes have multiplicities $2,1,1$. We prove the needed bound below in Appendix A.
* Two classes are handled by the bivariate calculation in Appendix B. It gives strictness for a nonzero correlation of magnitude below one.
* In a single class all absolute values agree and the rejection probability is $q$.

If distinct classes are independent, the rejection probability is exactly $q$. Force each class in turn to zero. The resulting rank is independent of its own uniform value, so a class of size $a$ contributes exactly $ah$ to the expected total rejection share. This also proves the equality assertion, since nontrivial contractions and all nonindependent residual cases were strict.

## 8. Nonzero means and the dimension question

Appendix B proves the bounds $25q/48$, $239q/240$, and $0.984q$ for one, two and three true nulls, respectively. This proves Corollary 2. In total dimensions two or three with just one true null, the same elementary harmonic bound gives $qH_K/K\le q$. With two true nulls in dimension three the two replications of sizes $(1,2)$ and $(2,1)$ give the same comparison as in Appendix B. The all-null cases through dimension three follow from the bivariate argument and Zhang's theorem [1]. Thus in Meng's unrestricted Gaussian mean model the least possible dimension for failure at $0.05$ is at least five. The certified example at 220 in [2] is an upper bound from that work. A [separate construction with 203 tests](../bridge/proof.md) in this collection further reduces the upper bound.

### Computational scope

The run uses Python 3.11 and python-flint 0.9.0. From the directory containing this draft, run the following commands with assertions enabled.

~~~text
python weak.py
python triangles.py
python path.py
python contract.py
python ../mixed4/repeated.py
python ../mixed4/mixed.py
~~~

The scripts use neither simulation nor external optimizer output. All logarithmic or Gaussian approximations used to select constants are replaced by the stated inequalities in the verification. The conclusions rely on the mathematical reductions and the correctness of the arithmetic libraries. These are internal checks. Independent external review and an end-to-end proof-assistant verification remain outstanding.

### References

1. Xianyang Zhang. [Exact Simes inequalities for two-sided Gaussian tests](https://arxiv.org/abs/2611.02513), arXiv:2611.02513v1 (2026).
2. Wentao Meng. [Finite-Dimensional Counterexamples to FDR Control of the Benjamini–Hochberg Procedure under Two-Sided Gaussian Dependence](https://hexagonmath.org/pdf/2612.00070v1), Hexagon 2612.00070v1 (2026).
3. Chenxin Lyu and Ruodu Wang. [On the false discovery rate of one-sided p-values under Gaussian dependence](https://arxiv.org/abs/2611.19589), arXiv:2611.19589 (2026).
4. Y. Benjamini and Y. Hochberg. Controlling the false discovery rate. A practical and powerful approach to multiple testing. *Journal of the Royal Statistical Society B* **57** (1995), 289–300.


## Appendix A. One pair of copies and two singletons

Here we reproduce the argument of the [three-representative note](../mixed4/repeated.md) in the notation of Section 2. Write the three multiplicities as $c_i$, with values $2,1,1$. Orient the edge $i\to j$ as before and let $k$ be the third representative. Use $r,\alpha,\beta,u,v$ as in Section 5 and put $\tau^2=1-\alpha u-\beta v$. Assume first that the three-representative covariance is positive definite. Write
$$
 a=c_i,\quad b=a+c_j,\quad d=a+c_k,\quad
 F_t(m)=\Pr(|m+\tau Z|\ge z_t),\qquad Z\sim N(0,1).
$$
Force all $a$ copies of the anchor to zero. Its deficit in units of $h$ is calculated as in (1), multiplying all jump weights by $a$. At the partner crossing $z_b$, the rank changes from $a$ to $b$ if $|X_k|<z_4$, and does not change otherwise. At $z_4$, a change occurs only if $|X_k|\ge z_4$, and the rank moves from $d$ or $a$ to 4 according as $|X_k|\ge z_d$ or not. There are no other effective crossings. Thus set
$$
 G_b(m)=a W_{a,b}(1-F_4(m)),\qquad
 G_4(m)=a W_{a,4} F_4(m)-a(W_{a,4}-W_{d,4})F_d(m).
$$
The full contribution of this ordered edge is
$$
 T_{ij}=\int_{z_4}^\infty\sum_{l\in\{b,4\}}
 [D_l^+G_l(ux+v z_l)-D_l^-G_l(ux-v z_l)]\,dx . \tag{8}
$$

For $M<z_4$ write $H(M)=\bar\Phi(z_4-M)+\bar\Phi(z_4+M)$, taking $H(M)=1$ for $M\ge z_4$. Let $R_*$ now denote the largest absolute correlation among the three representatives. If $R_*\le c=1/20$, put $s_0^2=1-c^2$, $\tau_0^2=1-2c^2/(1-c)$. Then $\tau^2\ge\tau_0^2$, and $|uv|\le(\alpha^2+\beta^2)/(2(1-c)^2)$. As in Section 4, split (8) into its density difference at a common mean and its mean difference. The estimate
$$
 |F_t(L+M)-F_t(L-M)|\le4\phi(1)|LM|/\tau^2
$$
follows from evenness and the second derivative bound. Since $D_b^+-D_b^-\ge 2r^2xz_b\phi((z_b+cx)/s_0)$ and $D_l^-\le r\phi(z_l)/s_0$, we obtain
$$
 T_{ij}\ge r^2 \mathcal P_{ab}- r(\alpha^2+\beta^2)\mathcal N_{ab}/2 ,
$$
where
$$
 \mathcal P_{ab}=\int_{z_b}^\infty a W_{a,b}\,2xz_b\phi((z_b+cx)/s_0)
 \{1-H(c(x+z_b)/(1-c))\}\,dx ,
$$
$$
 \mathcal N_{ab}=\frac{4\phi(1)}{s_0(1-c)^2\tau_0^2}
 \int_{z_4}^\infty ax[W_{a,b}z_b\phi(z_b)+2W_{a,4}z_4\phi(z_4)]\,dx .
$$
For $(a,b)=(1,2),(1,3),(2,3)$, [repeated.py](../mixed4/repeated.py) verifies $\mathcal P_{ab}>1/20$ and $\mathcal N_{ab}<1/2$. Summing the six directed edges gives a lower bound of $\sum_{i\ne j}\rho_{ij}^2/40$.

For $1/20\le R_*\le5/8$, take $U\ge R_*$. At $x\ge z_b$ the bound on $|ux+v z_b|$ obtained by expanding $u,v$ is
$$
 M_b=U\max\{(x+z_b)/(1+r),(x-z_b)/(1-r)\}.
$$
For $|ux-v z_4|$ one can use $M_4=U(x+z_4)/(1-r)$. Consequently
$$
 T_{ij}\ge\int_{z_4}^\infty
 a\{W_{a,b}[D_b^+(1-H(M_b))-D_b^-]-W_{a,4}D_4^-H(M_4)\}\,dx .
$$
The three cases for $(a,b)$ give lower bounds $L_{12},L_{13},L_{23}$. For each unordered edge the lower bound is $\min(2L_{12},L_{13}+L_{23})$. Divide the range of $R_*$ at
$$
 (50,80,140,220,320,420,500,560,625)/1000 ,
$$
and take $U$ equal to the right endpoint. Within each range, cover $[0,U]$ for $r$ using steps $(2,5,10,10,10,10,10,10)/1000$, shortening the last step if needed. At least one edge attains the maximum. The bound for a largest edge plus twice the bound for any edge exceeds $0.000135$ throughout.

The script subdivides each interval between consecutive points in $(z_4,z_3,z_2,z_1,3,4,6)$ into 16 parts. Each weight is monotone on a part and the density arguments are bounded by interval endpoints. The tail estimates use $\int_6^\infty xp(x)\,dx\le160\bar\Phi(6)$ and $\int_6^\infty p(x)\,dx\le160\bar\Phi(6)/6$. These bounds persist on approaching singular laws by identity mixing in the three-dimensional representation. This proves strictness for $R_*>0$.

## Appendix B. The mixed configurations

The verification below is also available [in Chinese](../mixed4/mixed.md). With one true null the weight assigned to its $j$th bin is at most $1/j$, giving $hH_4=25q/48$.

With two true nulls, call the corresponding uniform values $U,V$. Compare with the three all-null samples consisting of $c$ copies of $U$ and $4-c$ copies of $V$ for $c=1,2,3$. If both are at most $q$, all three samples reject. If just the smaller is at most $q$, the mixed FDP is zero unless that smaller value falls in bin $j\le3$, and then is at most $1/j$. At least a fraction $(4-j)/3\ge1/j$ of the replicated samples reject. The same comparison is immediate when neither value passes.

Write $a=ch$, $b=(4-c)h$, and $C(s,t)=\Pr(U\le s,V\le t)$. The probability of rejection in each replication is
$$
 a+b+C(q,q)-C(a,q)-C(q,b).
$$
Given the first absolute normal value $x$, the other has law $|r x+\sqrt{1-r^2}Z|$, $r$ the absolute correlation. Its upper tail is nondecreasing in $x$. Thus $C(a,q)\ge a C(q,q)/q$, and symmetrically $C(q,b)\ge b C(q,q)/q$. This proves the bound $q$. The conditional tail is strictly increasing for $x>0$ when $0<r<1$, giving the strictness used in Section 7.

There is a uniform saving for two true nulls. When both $U,V$ are in $(q/2,q]$, every replication rejects and the mixed FDP is at most $2/3$, since any true rejection needs rank at least three. After orienting the two nulls to have correlation $r\ge0$, they admit the representation $\sqrt r Z+\sqrt{1-r}E_i$ with independent standard normals $Z,E_1,E_2$. Conditional on $Z$ their absolute values are independent and identically distributed. Jensen's inequality bounds the probability of this joint event below by $(q/2)^2$. Consequently $\mathrm{FDR}\le q-q^2/12=239q/240$, even if the two other values are arbitrary.

Suppose now there are three true nulls. Fix a true anchor $i$ and take its sign $S$ uniformly in $\{-1,1\}$ independently of the regression residuals. Use the path
$$
 X_i=Sx,\qquad X_j=\mu_j+\rho_{ij}Sx+\varepsilon_j,\qquad
 x=\bar\Phi^{-1}(hp/2),\quad 0<p\le4.
$$
In units of $h$ the anchor share is $\mathbb E I_i$ as in Section 2, and always $I_i\le H_4=25/12$. Orient each true companion to have value $r x+E$, $r=|\rho_{ij}|$, $E$ centered normal of variance $1-r^2$ for either fixed sign. Except on $D_j=\{rz_4+E\le-z_4\}$, its flags are nonincreasing in $p$ at every rank. The probability for $r<1$ is
$$
 \Pr(D_j)=\bar\Phi\left(z_4\sqrt{(1+r)/(1-r)}\right).
$$

Given the residuals, at least one anchor sign makes the signal's absolute value equal to $|\mu_j+\varepsilon_j|+|\rho_{ij}|x$. Select one such sign by a fixed tie rule. It has conditional probability one half. On this sign and outside both exceptions $D_j$, the forced rank is nonincreasing in $p$. Its integral is at most one. Indeed the interval where $p\le R_i$ starts at zero, and its length is no larger than $R_i$ anywhere in its interior.

For the other sign allow the signal to vary arbitrarily. Outside the exceptions let $a(p),b(p)$ be the forced ranks with signal value respectively one and zero on the $p$-value scale. Both are nonincreasing. The actual rank is one of these two. The signal either passes rank $b(p)$ or fails at every attainable rank. Let $A,B$ be the lengths of the initial intervals where $p\le a(p)$ and $p\le b(p)$, so $1\le A\le B\le4$. Then
$$
 I_i\le A/\lceil A\rceil+1-A/B.
$$
Before $A$ the rank is at least $\lceil A\rceil$, and between $A$ and $B$ only $b(p)$ contributes and is at least $B$. This bound is at most $3/2$ unless $A=1$ and $B>2$, in which case it is at most $7/4$. The exceptional case entails $a(p)=1$ for $p>1$ and $b(2)\ge3$. Thus by continuity at least one true companion satisfies
$$
 H_j=\{z_4-rz_2\le E\le z_2-rz_1\}.
$$
Indeed, $a(p)=1$ just above one implies that neither companion can have absolute statistic strictly above $z_2$ at $p=1$. At least one must pass the fourth-rank threshold at $p=2$. Neither $D_j$ nor $H_j$ occurs for $r=1$.

Averaging over both signs, with no independence assumption on these exceptional events, gives
$$
 \mathbb E I_i\le\frac54+\sum_{j\ne i,\ \mu_j=0}
 \left(\frac{13}{12}\Pr(D_j)+\frac14\Pr(H_j)\right).
$$
Here $13/12$ covers the difference between $25/12$ and the smaller baseline one. [mixed.py](../mixed4/mixed.py) encloses the quantity in parentheses by $0.031$ on 256 equal cells of $[0,1]$. For $H_j$ it uses the difference of two Gaussian CDF values with outward endpoint bounds on the standardized endpoints, taking the positive part. The last cell may drop the subtracted term. Therefore $\mathrm{FDR}/q\le(3/4)\max_i\mathbb E I_i<0.984$. This completes the proof.
