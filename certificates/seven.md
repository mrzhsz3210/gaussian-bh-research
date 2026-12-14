# Seven tests with two identical signal functions

**Result.** In the [one-sided Gaussian model](five.md) of [Lyu and Wang](https://arxiv.org/abs/2611.19589v1), write
$$
 \Delta(q)=\frac{f_{5,7}(q)-s_7(q)}{q}.
$$
We obtain the following lower bounds, allowing the mixed configuration to depend on $q$.

|Range|Strict lower bound on $\Delta(q)$|
|---|---:|
|$0<q\le4.5\cdot10^{-7}$|$0.000170$|
|$0<q\le10^{-6}$|$0.000040$|
|$0<q\le1.2\cdot10^{-6}$|$0.000004$|

The same bounds hold with a positive definite correlation matrix, strictly positive correlations between distinct true coordinates, and real analytic strictly increasing signal functions lying strictly below $\Phi$. One fixed rank-three latent model with level-dependent steps suffices for strict separation throughout the largest range if these extra requirements are dropped. We also prove
$$
 \liminf_{q\downarrow0}\Delta(q)>0.00629.
$$
The last assertion allows the correlation matrix to vary with the level.

The endpoint is **0.00012%**, four times the [earlier endpoint](../advances/seven-extension.md). It gives no answer at 5%. The [source construction](advance/rank2/proof.md) uses two repeated pairs, a singleton, and a single early switch. Its [combined bounds](advance/rank2/margin.md) include a ratio above $0.00017$ through $10^{-7}$. Here both signals can switch early. Their joint effect on the singleton needs a three-variable correction. The new calculation keeps the earlier two-pair correction and charges the remaining losses by two small tables.

## A bound for all global nulls

Let $\phi$ be the standard normal density, $\Phi$ its distribution function, $Q=1-\Phi$ and $M=Q/\phi$. Set $h=q/7$, $z=Q^{-1}(h)$ and $x_t=Q^{-1}(th)$. The [earlier project bound, Section 1](../research/next/general/highdim.md) implies that for $0<q\le1.2\cdot10^{-6}$,
$$
 s_7(q)-q\ \le\ \frac{6q^2}{7e\,x_7^2}\sum_{l=2}^7 l\log l
 \ <\ \frac23 q^2. \tag{1}
$$
Indeed $x_7>4.7$. Here is a derivation to make the normalization explicit.

For a true index $i$ let $R_i$ be the BH rank after forcing its value to zero. Its contribution before forcing is $\mathbf1_{\{P_i\le hR_i\}}/R_i$. Conditioning on the possible ranks and telescoping gives
$$
 h+h\sum_{k=2}^7\big[
 \Pr(R_i\ge k\mid P_i\le kh)-
 \Pr(R_i\ge k\mid P_i\le(k-1)h)\big].
$$
Couple the two conditional models with $P_i=khT$ and $P_i=(k-1)hT$ for a common uniform $T$, retaining all regression residuals. A positive change requires some newly passing companion at a rank $l\ge k$. Only a negatively correlated companion can do this. For correlation $-1$ the event is impossible. Otherwise put $\beta=|\rho|/\sqrt{1-\rho^2}$. Given $P_i=u$, the pass probability for $lh$ equals $Q(x_l\sqrt{1+\beta^2}+\beta v)$, where $v=Q^{-1}(u)\ge x_l$. The derivative in $\log u$ is at most
$$
 \beta\phi(x_l)e^{-\beta x_l^2}M(x_l)\le\frac{lh}{e x_l^2},
$$
using the decrease of $M$. With common residuals the crossing probability is the difference of these conditional probabilities. Summing over $2\le k\le l$ gives total log length $\log l$. Sum over ranks and at most $7\cdot6$ ordered pairs to get (1). This step uses no independence of the residuals.

## The symmetric construction

Let $(X,Y,Z)$ be standard normals with correlations $a$ between $X,Y$ and $b$ between each of them and $Z$. Put $U=\Phi(X)$, $V=\Phi(Y)$, $W=\Phi(Z)$. The true values are $U,U,V,V,W$. Use the latent coordinates $-X,-Y$ for the two signals. Their values are $A(U),A(V)$, where
$$
 A(u)=\begin{cases}
 1 & u\le2h,\\
 4h & 2h<u\le c,\\
 2h & c<u .
 \end{cases}
$$
The function is nondecreasing in the corresponding reversed Gaussian coordinate. For the fixed construction take
$$
 a=0.404,\qquad b=0.138,\qquad d=0.658,\qquad c=\Phi(d).
$$
Since $0<a<1$ and $1+a>2b^2$, the underlying three-variable correlation matrix is positive definite. The seven-coordinate vector has rank three.

### A pointwise lower bound

Assign bin labels $1,\ldots,7$ to the successive intervals of length $h$. Label $(q,c]$ by 8 and $(c,1]$ by 9 for $U,V$. For $W$ give everything above $q$ label 8. Write $i,j,k$ for these three labels and $F(i,j,k)$ for the actual false discovery proportion. Put $I=\mathbf1_{\{i=9\}}$, $J=\mathbf1_{\{j=9\}}$. With $W$ inactive we have
$$
\begin{aligned}
 F(i,j,8)={}&g(i)+g(j)+H(i,j)\\
 &-\tfrac13(I\mathbf1_{\{j\le2\}}+J\mathbf1_{\{i\le2\}}),\\
 g(i)={}&(\mathbf1_{\{i\le2\}}+\mathbf1_{\{i\le4\}})/2 .
\end{aligned}
$$
Here $H(i,j)=\sum w_{rs}\mathbf1_{\{i\le r,j\le s\}}/60$ uses the earlier integer triples $(r,s,w_{rs})$,
$$
\begin{aligned}
 &(2,2,4),\ (2,5,-12),\ (5,2,-12),\ (2,6,-10),\\
 &(6,2,-10),\ (4,6,-30),\ (6,4,-30),\ (6,6,40).
\end{aligned}
$$
When only the singleton can be a rejected truth, its contribution is
$$
 D(i,j,k)=\frac{\mathbf1_{\{k\le1+I+J\}}}{1+I+J}.
$$
Account for overlaps by the inequality
$$
 F(i,j,k)\ge F(i,j,8)+D(i,j,k)-P(i,k)-P(j,k). \tag{2}
$$
The entries of $120P$ are as follows, zero outside the table.

|$i$ and $k$|1|2|3|4|5|6|7|
|---|---:|---:|---:|---:|---:|---:|---:|
|1 or 2|150|50|30|30|10|10|0|
|3 or 4|108|48|−2|−2|−2|0|0|
|5|58|−2|−2|−2|−2|0|0|
|6|70|10|10|10|10|10|0|
|7|75|15|15|15|0|0|0|

To generate $P(i,k)$ for $i,k\le7$, maximize $F(i,j,8)+D(i,j,k)-F(i,j,k)$ over $j$, first dividing that expression by two whenever $j\le7$. If both pair labels are small, each charge covers at least half the loss by symmetry. With neither small, (2) is an equality. Some entries are negative. Both [the generator](seven_sym.py) and [a separate rank scan](seven_check.py) verify all $9^2\cdot8=648$ cells.

### Taking expectations

Define the following normalized probabilities,
$$
\begin{aligned}
 S_r(t)&=\Pr(X>d,\,\Phi(Y_r)\le th)/q,\quad
                   \operatorname{corr}(X,Y_r)=r,\\
 T(t)&=\Pr(X>d,Y>d,W\le th)/q,\\
 C_r(i,j)&=\Pr(\Phi(X)\le ih,\Phi(Y_r)\le jh)/q .
\end{aligned}
$$
Here $(X,Y_r)$ is a standard Gaussian pair. Let $\partial P_{ik}=P(i,k)-P(i+1,k)-P(i,k+1)+P(i+1,k+1)$. Summing (2) gives a lower bound on $(\mathrm{FDR}-q)/q$,
$$
\begin{aligned}
 B(q)={}&S_b(2)-2S_b(1)+T(1)-T(2)+T(3)/3\\
 &-2S_a(2)/3 + \sum_{i,j}w_{ij}C_a(i,j)/60\\
 &-2\sum_{i,k}\partial P_{ik}C_b(i,k). \tag{3}
\end{aligned}
$$
To see the first line, expand $D$ in $1,I,J,IJ$. The constant is $\mathbf1_{\{W\le h\}}$. The coefficient of either single switch is $\mathbf1_{\{W\le2h\}}/2-\mathbf1_{\{W\le h\}}$. The joint coefficient is $\mathbf1_{\{W\le h\}}-\mathbf1_{\{W\le2h\}}+\mathbf1_{\{W\le3h\}}/3$. The constant contributes $h$ and the two $g$ terms contribute $6h$.

## A continuous level certificate

Every normalized probability in (3) is nondecreasing in $q$ for fixed $a,b,d$. For $S$ or $T$ condition on the small value $ht$ and integrate in $t$, with factor $1/7$. Increasing $q$ increases the conditional means of the other coordinates and leaves their conditional covariance fixed. For $C_r(i,j)$ take $i\le j$ by symmetry and integrate $\Phi((r x_t-x_j)/\sqrt{1-r^2})/7$ from $0$ to $i$. Differentiating the numerator in $\log q$ gives $M(x_j)-rM(x_t)\ge0$.

Write $B=B_+-B_-$ with both sums using nonnegative coefficients. On a closed interval $[l,r]$ a valid lower bound on the gap ratio is
$$
 B_+(l)-B_-(r)-2r/3. \tag{4}
$$
Each input probability can therefore be computed at point arguments. Continuity between nodes follows from the preceding bounds, without relying on the apparent shape of the difference.

### Correlation integrals

For a Gaussian pair, start with independent tails and integrate the joint density at the corner in the correlation parameter. This follows by differentiating the density in that parameter and integrating the mixed derivative in the two coordinates. For $T(i)$ reverse the third coordinate and integrate both correlations with it from zero to $-b$, keeping $a$ fixed. The initial unnormalized quantity is $ih\Pr(X>d,Y>d)$. The derivative at common correlation $s$ is
$$
 2\phi_2(d,x_i;s)
 Q\left(\frac{\sqrt{1-a}\,(d-s x_i)}
             {\sqrt{(1-s^2)(1+a-2s^2)}}\right).
$$
Indeed each of the two differentiated pairs leaves the conditional upper tail of the remaining variable. Its variance is $(1-a)(1+a-2s^2)/(1-s^2)$. The integration paths are positive definite. Complex ball integration checks analyticity of each square root.

|Run|Intervals|First range|Second range|Third range|
|---|---:|---:|---:|---:|
|[120 bits](logs/seven-sym.txt)|278|172|51|55|
|[192 bits](logs/seven-sym-fine.txt)|272|166|51|55|

The three bands start at $4\cdot10^{-15}$, $4.5\cdot10^{-7}$ and $10^{-6}$, and end at the next start or $1.2\cdot10^{-6}$. Each run proves lower bounds strictly above $171,41,5$ respectively in units of $10^{-6}$. The second run begins with a different subdivision.

### Independent conditional moments

The [second implementation](seven_check.py) recovers the coefficients by differencing rank scores. For the probabilities it conditions on a standard normal score $y\ge x_i$ and integrates in $y$. The bivariate conditional tail is $Q((v-\rho y)/\sqrt{1-\rho^2})$ for the appropriate signed $\rho$ and cutoff $v$. For $T(i)$ the conditional integrand apart from $\phi(y)$ is $D_\eta((d+by)/\sqrt{1-b^2})$, with
$$
 \eta=\frac{a-b^2}{1-b^2},\qquad
 D_\eta(t)=\Pr(N_1>t,N_2>t),\quad\operatorname{corr}(N_1,N_2)=\eta.
$$
By the angular quadrant formula and differentiation on the two faces,
$$
 D_\eta(0)=\tfrac14+\frac{\arcsin\eta}{2\pi},\qquad
 D_\eta'(t)=-2\phi(t)Q\left(t\sqrt{\frac{1-\eta}{1+\eta}}\right).
$$
The quadrant formula follows by taking the angular fraction of an isotropic normal pair in the intersection of two half-planes.

Cut the $y$ integral off at 14, charging $Q(14)$. Expand the single tail in its argument around the value at $y=8$ and the double tail around zero. Keep powers 0 through 207. The real displacements are below 3. In the complex disk of radius 6, the single tail has modulus at most $1+6\phi(0)e^{18}$ by integrating vertically from the real axis. The derivative formula then bounds the double tail on its disk by $10^{18}$. Cauchy's coefficient bound makes $2\cdot10^{18}2^{-208}$ sufficient for either remainder.

For an affine base $u+vy$ write $M_j=\int_l^{14}(u+vy)^j\phi(y)\,dy$. Integration by parts gives $M_0=Q(l)-Q(14)$ and
$$
\begin{aligned}
 M_j={}&uM_{j-1}+(j-1)v^2 M_{j-2}\\
 &+v\big[(u+vl)^{j-1}\phi(l)-(u+14v)^{j-1}\phi(14)\big].
\end{aligned}
$$
Drop the term with $M_{-1}$ at $j=1$. Using 1,024-bit balls gives the [same downward-rounded lower bounds](logs/seven-check.txt) in units of $10^{-12}$ at all 550 intervals across the two runs, using 465 distinct nodes.

## The unbounded tail with the same three directions

For $z\ge8$ the fixed construction still separates. The two calculations overlap since $7Q(8)>4\cdot10^{-15}$. We include the argument to avoid requiring correlations to change in order to get strict separation.

At $W=ht$ put $y(t)=(d+b x_t)/\sqrt{1-b^2}$, $S(t)=Q(y(t))$ and $T_*(t)=D_\eta(y(t))$. These are conditional switch probabilities. Write
$$
 K(t)=\max(0,\min(t,2-t)),\qquad
 L(t)=t/3-(t-1)_++(t-2)_+\quad(0\le t\le3).
$$
Integrating the coefficients of $I+J$ and $IJ$ in (2) by parts gives
$$
 \mathbb E D/h-1=\int_0^3[K(t)S'(t)-L(t)T_*'(t)]\,dt .
$$
Both weights vanish at the endpoints. Since $y(t)>0$, $0\le T_*'/S'\le1$. The positive part of $L$ is bounded by $K/3$. The integral is thus at least two thirds of $\int_0^2 K S'$. Here
$$
 S'(t)=\frac{b\,\phi(y(t)) M(x_t)}{t\sqrt{1-b^2}} .
$$
The Mills inequalities $x<1/M(x)<x+1/x$ imply $x_7\ge z-2/z$, $x_2\ge z-1/z$ and $x_{1/4}\le z+2/z$ by integrating the log-tail derivative. On $[1/4,2]$, we have $y(t)<0.23z$ and $M(x_t)\ge1/(z+3/z)$. As the integral of $K(t)/t$ there is $2\log 2-1/4$, the gain exceeds $0.095\phi(0.23z)/z$.

The two single-switch costs with the opposite pair total at most $4hQ(0.43z)/3$. For two uniform normal transforms with correlation $r$, the probability both are at most $q$ is at most $2q Q(x_7\sqrt{(1-r)/(1+r)})$. Condition on the larger uniform value and sum over the two orders. The threshold inside $Q$ is at least $0.62z$ for $a$ and $0.83z$ for $b$. Charge at most 2 on the $U,V$ overlap and $5/4$ on each of the other two overlaps by (2). Including (1), the total cost divided by $h$ is bounded by
$$
 \tfrac43 Q(0.43z)+28Q(0.62z)+35Q(0.83z)+\tfrac{98}{3}Q(z).
$$
This is below $0.050\phi(0.23z)/z$ by $Q(x)<\phi(x)/x$ and the decreasing exponential ratios, checked at 8. The strict tail comparison follows. For the uniform ratio as $q$ tends to zero we use [the earlier moving construction](advance/rank2/margin.md) below $10^{-7}$, or the limiting calculation below for sufficiently small levels.

## Explicit regularity on the new range

On $[10^{-7},1.2\cdot10^{-6}]$, a single positive definite matrix works with the following level-dependent functions. Multiply the seven latent coordinates by $\sqrt{1-\sigma^2}$ and add independent standard normals times $\sigma=10^{-16}$. The new correlation matrix has least eigenvalue $\sigma^2$ and retains strictly positive correlations between the true coordinates. Define
$$
\begin{aligned}
 A_*(y)={}&1.5h+2h\Phi((y+d)/\sigma)\\
          &+(1-3.5h)\Phi((y-x_2)/\sigma),\\
 B_*(y)={}&\frac{A_*(y)\Phi(y)}{A_*(y)+\Phi(y)} .
\end{aligned}
$$
Use $B_*$ on each signal's perturbed coordinate. It is real analytic, strictly increasing and strictly below $\Phi$ for finite inputs.

Exclude cases where one of the three original Gaussian scores or seven new noises exceeds 10 in magnitude. Also exclude any original true coordinate within $21\sigma$ of one of its seven cutoffs or either original signal coordinate within $21\sigma$ of one of its two switches. The total probability is at most
$$
 20Q(10)+39\cdot42\sigma\cdot0.4 <7\cdot10^{-14}.
$$
Outside this set the displacement is below $11\sigma$. All true ranks are preserved. Each smoothed switch is within $Q(10)$ of its intended value of zero or one. On the middle step $3.4h<A_*<3.6h$ and $\Phi(y)>0.2$, giving $3h<B_*<4h$. On the high step $B_*>q$. On the early step $B_*<2h$. A possible additional pass at rank one cannot change the false discovery proportion. Ranks two and higher are unchanged, and with at most one rejection a true single rejection and an eligible early signal would already force rank two. The [separate rank scan](logs/seven-check.txt) also checks all 800 choices including this case.

A [Lean kernel check](SevenSym.lean) covers (2) and equality when the singleton is inactive. It assigns bins 9 and 10 to the two possible early passes, uses the [BH rank recursion](next/lean/BH.lean), scales by 120 and shifts each price by two to avoid signed arithmetic. It then multiplies by the positive rank denominator. The [axiom report](logs/seven-formal.txt) lists no axioms for this finite proposition. It has no scope over the model reduction, continuous estimates or translation of the table.

The loss divided by $q$ is below $7\cdot10^{-7}$. This leaves the three stated lower bounds. For smaller levels the [prior bound](advance/rank2/margin.md) supplies the first line. The positive definite matrix is extremely close to singular. These signals are not ordinary Gaussian mean shifts.

## A larger limiting ratio

Now set $a=1-\alpha^2/(2z^2)$, $b=1-\beta^2/(2z^2)$ and $c=e^\ell h$ with
$$
 \alpha=6.60,\qquad\beta=9.07,\qquad\ell=42.38 .
$$
The matrix is positive definite for large $z$ since $\alpha<2\beta$. Use $d=\Phi^{-1}(c)$. For fixed $t>0$ the Mills bounds give $x_t=z-\log(t)/z+o(1/z)$. For a pair of correlation $1-r^2/(2z^2)$ the joint probability of values below $ih,jh$, divided by $h$, converges to
$$
 C^*_r(i,j)=iQ\left(r/2+\log(i/j)/r\right)
           +jQ\left(r/2+\log(j/i)/r\right).
$$
This follows by conditioning on the first uniform value $ht$, applying bounded convergence and integrating in $t$ as in [the moving construction](advance/rank2/proof.md).

At $W=ht$ the conditional standardized switch threshold tends to $y=(\ell-\beta^2/2-\log t)/\beta$ and the conditional correlation tends to $\eta_*=1-\alpha^2/(2\beta^2)$. Take the limit in the bounded conditional probabilities before integrating by parts. The limiting singleton gain per $h$ is
$$
 I_*=\int_{y(3)}^\infty \phi(y)
 \left[K(t)-2L(t)Q\left(y\sqrt{\frac{1-\eta_*}{1+\eta_*}}\right)\right]\,dy,
 \quad t=e^{\ell-\beta^2/2-\beta y}.
$$
The same integration by parts applies since both weights vanish at 0 and 3. On $y\ge y(1)$, $K=t$ and $L=t/3$, so truncating the upper tail gives a lower bound. The [numerical check](seven_limit.py) first integrates the three analytic pieces up to 14. It then uses 16,384 real interval panels per piece, ending the third at $y(1)+2$. Both [lower bounds](logs/seven-limit.txt) give
$$
\begin{aligned}
 7\liminf_{q\downarrow0}\Delta(q)\ \ge\ 
 & I_*-\tfrac23\{2-C^*_\alpha(2,e^\ell)\}\\
 &+\sum w_{ij} C^*_\alpha(i,j)/60
 -2\sum\partial P_{ik}C^*_\beta(i,k)\\
 &>7\cdot0.00629 .
\end{aligned}
$$
Here (1) contributes zero in the limit. For sufficiently small fixed $q$, $1-c>0.2$ and $x_2>0$. Letting $\sigma$ decrease to zero in the regular construction preserves the rank comparisons almost surely except for the harmless rank-one change. Bounded convergence allows an arbitrarily small FDR loss at each level, hence also a loss of order $o(q)$ along the limit. This transfers the limiting bound to the regular class. The calculation proves a lower bound and makes no optimality claim.
