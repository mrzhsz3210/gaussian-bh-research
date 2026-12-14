# Three two-sided tests through 10% and two uniform appendices for four tests

**Supplement · 14 December 2026.** We use the [four-test paper](paper.md) and [its uniform extension](uniform.md). Appendix C gives a new three-test calculation together with the remaining three-representative case for four tests. Appendix D supplies the uniform four-test mixed estimate. All coordinates have variance one, $P_i=2\bar\Phi(|X_i|)$, and the Gaussian covariance is arbitrary.

**Theorem.** For three tests at any $0<q\le1/10$, BH has FDR at most $q$, uniformly over all Gaussian means and covariances. Under the global null equality holds exactly for independent groups of identical absolute statistics. The global-null supremum is thus least favourable. With four tests the same results hold for $0<q\le1/20$.

For three tests [Zhang, Theorems 2.1 and 3.1](https://arxiv.org/abs/2611.02513) give a sufficiently small interval and a separate neighborhood of $0.05$. We cover the whole explicit interval through $0.10$ in a single calculation. No optimality of the endpoint is claimed. The four-test cutoff in this work remains $0.05$.

## Appendix C. Three representatives

### C.1. Path identity

Take three centered representatives with multiplicities $c=(1,1,1)$ or $(2,1,1)$. Put $K=\sum c_i$, $q_0=1/10$ or $1/20$ respectively, $h=q/K$, $\eta=q/(2K)$, $z_l=\bar\Phi^{-1}(l\eta)$, $z=z_K$. At $q_0$ write $Z_l$ for $z_l$ and $N=1/\eta_0$ equal to $60$ or $160$. For $0<p\le K$ put $x=\bar\Phi^{-1}(p\eta)$, $X=\bar\Phi^{-1}(p/N)$. Let $R_*=\max_{i<j}|\rho_{ij}|$ and denote rejection probability by $G$. Start with a positive definite covariance of the three representatives.

Force all copies of anchor $i$ to zero. Their share in units of $h$ is the path integral of Section 2 of the paper multiplied by $c_i$, since on rejection all copies are included. On an oriented edge $i\to j$, let $k$ be the remaining index and write
$$
 a=c_i,\quad b=c_i+c_j,\quad d=c_i+c_k,\quad r=|\rho_{ij}|,\quad s=\sqrt{1-r^2}.
$$
Orient $j$ to have correlation $r$ with $i$, then write $\alpha=\rho_{ik},\ \beta=\rho_{jk}$. Given $X_i=x$ and $X_j=\pm z_l$ the remaining coordinate has mean $ux\pm v z_l$ and variance $\tau^2$, where
$$
 u=\frac{\alpha-r\beta}{1-r^2},\quad v=\frac{\beta-r\alpha}{1-r^2},\qquad
 \tau^2=1-\alpha u-\beta v .
$$
Use $f_t(m)=\Pr(|m+\tau Z|\ge t)$ for standard normal $Z$, and
$$
 W_{l,j}=a[\min(1,p/l)-\min(1,p/j)],\qquad W_b=W_{a,b},\quad W_K=W_{a,K}.
$$
Only at ranks $b,K$ can $j$ change the forced rank. At $b$ this requires $k$ to fail at $K$. At $K$, representative $k$ must pass at $K$, and the lower rank is $d$ instead of $a$ if it already passed at $d$. The weight averaged over $k$ is thus
$$
 F_b(m)=W_b[1-f_z(m)],\quad F_K(m)=W_K f_z(m)-(W_K-W_{d,K})f_{z_d}(m).
$$
In particular $0\le F_l\le W_l$. Using $|dx|=\eta\,dp/\phi(x)$ in the path formula gives
$$
 \frac{q-G}{h}=\sum_{i\ne j}T_{ij},\qquad
 \frac{T_{ij}}\eta=\frac r s\sum_{l=b,K}\int_0^l
 [D_+(l) F_l(ux+v z_l)-D_-(l) F_l(ux-v z_l)]\,dp,\qquad
 D_\pm(l)=\frac{\phi((z_l\mp rx)/s)}{\phi(x)}. \tag{C1}
$$

### C.2. Uniform bounds on the factors

Write $m(x)=\bar\Phi(x)/\phi(x)$. As $q$ decreases with $p\le l$ fixed, $x-z_l$, $x/z_l$ and $z_l/z$ are nonincreasing by the Mills comparisons of [Section 2 of the uniform extension](uniform.md). Consequently
$$
 D_\pm(l)=\frac l p K_l\exp\left(\frac{\pm r x z_l}{1\pm r}\right),\quad
 K_l=\frac{m(x)}{m(z_l)}e^{-r^2(x-z_l)^2/(2s^2)},\qquad
 \frac{Z_l}X e^{-r^2(X-Z_l)^2/(2s^2)}\le K_l\le1 .
$$
Here $V_l=(l/p)W_l=\max(0,\min(l-a,a(l/p-1)))$ is nondecreasing in $X$ and bounded by $l-a$. Define
$$
 H_z(M)=\begin{cases}\bar\Phi(z-M)+\bar\Phi(z+M),&0\le M<z,\\1,&M\ge z.\end{cases}
$$
For $|m|\le M$, $f_z(m)\le H_z(M)$ because $\tau\le1$. If $z-M$ is nondecreasing as $q$ decreases then $H_z(M)\le H_{Z_K}(M_0)$ at the reference parameters. This follows by monotonicity if $M\le M_0$. Otherwise both tail arguments are at least their reference values when $M_0<Z_K$.

### C.3. Small correlations

Suppose $R_*\le c_*$, where $c_*=0.09$ for $K=3$ and $0.05$ for $K=4$. Put $s_0=\sqrt{1-c_*^2}$, $\tau_0^2=1-2c_*^2/(1-c_*)$. Then
$$
 |uv|\le\frac{\alpha^2+\beta^2}{2(1-c_*)^2},\quad
 \tau^2\ge\tau_0^2,\quad
 |f_t(ux+v z_l)-f_t(ux-v z_l)|\le4\phi(1)xz_l |uv|/\tau_0^2 .
$$
The first two follow from the smaller eigenvalue $1-r$ of the two-coordinate covariance. The last follows by integrating the mixed derivative over a rectangle of sides $2|ux|,2|v z_l|$, using evenness and $|f_t''|\le2\phi(1)/\tau_0^2$.

Split the integrand in (C1) into $(D_+-D_-)F_l(ux+v z_l)$ and $D_-$ times the difference of the two $F_l$ values. Keep the first term only at $b$. There $|ux+v z_b|\le c_*(x+z_b)/(1-c_*)$, increasing by at most the increase in $z$ since $2c_*<1-c_*$. Use the exponential difference at least $2rxz_b/(1+r)$ and $m(x)/m(z_b)\ge z_b/x$. For the second term the coefficients of the tails have total absolute value at most $W_b$ or $2W_K$. Use $D_-\le l/p$, $xz_l/z^2\le XZ_l/Z_K^2$, and $\int_0^l X\,dp=N\phi(Z_l)$. This gives
$$
 \frac{T_{ij}}{\eta z^2}\ge r^2 P_{ab}-r\,\frac{\alpha^2+\beta^2}2 B_{ab},
$$
$$
 P_{ab}=\int_0^b V_b\frac2{1+c_*}
 e^{-c_*^2(X-Z_b)^2/(2s_0^2)}
 \left[1-H_{Z_K}\left(\frac{c_*(X+Z_b)}{1-c_*}\right)\right]dp,
$$
$$
 B_{ab}=\frac{4\phi(1)N}{s_0(1-c_*)^2\tau_0^2 Z_K^2}
 [(b-a)Z_b\phi(Z_b)+2(K-a)Z_K\phi(Z_K)] .
$$
For $K=3$ only $(a,b)=(1,2)$ occurs, with $P_{12}-0.09 B_{12}>0.24$. For $K=4$ the pairs $(1,2),(1,3),(2,3)$ satisfy $P_{ab}>2.2,\ B_{ab}<40$. Summing over the six directed edges uses $\sum(\alpha^2+\beta^2)/2=\sum r^2$. This proves strictness for $R_*>0$ in these ranges.

### C.4. Intermediate correlations

Let $U\ge R_*$. Bound the absolute means at $+z_b$ and $-z$ by
$$
 M_b=U\max\left\{\frac{x+z_b}{1+r},\frac{x-z_b}{1-r}\right\},
 \qquad M_K=U\frac{x+z}{1-r}.
$$
For the first bound maximize the absolute linear form in $\alpha,\beta$ over their box. Use $C=1-H_{Z_K}(M_{b,0})$ if $2U<1+r$, and zero otherwise. This lower bounds $1-f_z$ because the increase of the first term in $M_b$ is at most that of $z$ and the second term decreases. Use $D=H_{Z_K}(M_{K,0})$ if $2U<1-r$, and one otherwise. Dropping the positive term at $K$ gives
$$
 \frac{T_{ij}}\eta\ge\frac r s\left[
 \int_0^b V_b K_b\{C e^{r X Z_b/(1+r)}-e^{-r X Z_b/(1-r)}\}\,dp
 -\int_0^K V_K D e^{-r X Z_K/(1-r)}\,dp\right].\tag{C2}
$$

For $K=3$ split each interval between consecutive entries of $(Z_3,Z_2,Z_1,3,4,6)$ into 32 parts. For $K=4$ start at $Z_4$ and take 16 parts. On $[X_0,X_1]$ the mass is $N(\bar\Phi(X_0)-\bar\Phi(X_1))$. For $P_{ab}$ take the lower bounds of the nonnegative factors and discard $X>6$. For (C2) and $r\in[l,t]$ bound the two terms of $M_{b,0}$ from above using $X_1,l$ and $X_1,t$ respectively. Use $X_1,t$ for $M_{K,0}$ and check the strict conditions for $C,D$ on the entire interval. Evaluate both exponentials in braces and the final exponential at $l,X_0$. The braces may be negative. Multiply in turn by $K_b$, $V_b$ and finally by $r/s$ using the lesser of the endpoint products each time. For $K_b$ the endpoints are its displayed lower bound at $X_1,t$ and one. For $X>6$ use $-N\bar\Phi(6)(b-a+K-a)$ before the outside factor $r/s$.

For $K=3$ the consecutive endpoints for $R_*$ in units of $1/1000$ are
$$
 90,100,120,160,200,240,280,320,360,400,440,480,520,560,580,600.
$$
For each band $[a_0,b_0]$ take $U=b_0$ and split $[0,U]$ into cells of width $0.005$. One edge attains $R_*$ and the others may range over $[0,U]$. For one orientation per edge the sum of these three lower bounds exceeds $0.01$, as checked in [three.py](three.py). Both orientations satisfy the same bounds. For $K=4$ the endpoints in the same units are $50,80,140,220,320,420,500,560,625$. Cell widths are $0.002,0.005$ for the first two bands and $0.01$ thereafter, truncating the last cell when necessary. For each unordered edge take the lesser of the doubled $(1,2)$ bound and the sum for $(1,3),(2,3)$. The sum of three bounds exceeds $0.013$ by [repeated.py](../mix4/repeated.py). These bounds are in units of $T/\eta$. This finishes the three-representative step for four tests.

### C.5. A strong correlation for three tests

From now on $K=3$ and $q_0=1/10$. Put $d_0=0.08$, $r_0=1-d_0^2/2$, $\Delta=(1-r_0)Z_3^2$, $r_*(z)=1-\Delta/z^2$. Suppose some absolute correlation lies in $[0.6,r_*(z)]$. We apply the first-entry argument of Section 3 of the paper with three ranks.

For each directed edge the expected total debit is at most
$$
 \eta \frac r{\sqrt{1-r^2}}e^{-r z^2/(1-r)}(2\log2+3\log3),
$$
because $D_-(l)\le(l/p)e^{-r z^2/(1-r)}$ and $\int_0^l V_l\,dp=l\log l$ for $a=1$. Write $u=r/(1-r)$ and use $r/\sqrt{1-r^2}\le u$. The maximum of $u e^{-u Z_3^2}$ is $1/(e Z_3^2)$, and for $r\ge0.6$ use $1.5 e^{-1.5 Z_3^2}$. Thus the six directions together cost less than $2(0.0233)q/q_0$ using the stronger bound for both directions of our selected edge.

At the reference level and $r\in[0.6,r_0]$, let $x_l(v)=(Z_l-\sqrt{1-r^2}\,v)/r$ and $p_l=60\bar\Phi(x_l(v))$. The selected partner's entry gives a credit at least
$$
 \min\left(1-p_2/2,\ (1-p_3/3)/2,\ p_2/3,\ p_3/6\right)
$$
for $v<(1-r)Z_3/\sqrt{1-r^2}$. In this range $\partial_r x_l=(v/\sqrt{1-r^2}-Z_l)/r^2<0$ since $v/\sqrt{1-r^2}<Z_3/(1+r)$. This is the jump bound (3) of the paper with three ranks. Integrate against $\phi(v)$ on cells of width $1/200$ beginning at $-4$ and ending below the cutoff for the whole $r$ interval. The first two terms take lower bounds from the upper endpoints of $r,v$, the last two from the lower endpoints. Bisection in $r$ certifies $0.024$ per direction. At $r_0$ this also holds using just $-4\le v\le0$.

The level transfer of [Section 3 of the uniform extension](uniform.md) applies with $K=3$ in place of four, $L=\log(q_0/q)$ and $Z_3 m(Z_3)>0.79$. For fixed $r$, set $t=\log(\bar\Phi(z)/\bar\Phi(x_3))$ with the current quantiles. The first group minimum is $(1-e^{-t})/2$ and the second group consists of $e^{-t-F_{k+1}}/k$ for $k=1,2$, with upper limit $\log(3/l)$ in the definition of $F_l$. The minima are nondecreasing with $z$ at fixed $t,r$. The residual density on the $t$ scale retains at least $e^{-0.41L}$ of its reference value since $1-2(0.6)(0.79)/1.6<0.41$.

For the moving endpoint $r_*(z)$ use fixed $-4\le v\le0$ as in the same section. Now
$$
 d=z(x_3-z)\le(\Delta+4\sqrt{2\Delta})/r_0<0.55,
 \quad 0.55(1+2(1-r_0)/r_0)< Z_3^2,
 \quad (1+2(1-r_0)/r_0)/Z_3^2<0.38 .
$$
Consequently $t$ decreases but retains at least $e^{-0.38L}$ of its initial value. The first group retains at least this fraction by concavity and the second group increases. For $r>r_0$ start at the moving endpoint where $z'=\sqrt{\Delta/(1-r)}$, then apply the fixed-$r$ comparison. Thus in either direction the selected edge gives at least $0.024 e^{-0.41L}$, strictly more than the required $0.0233 e^{-L}$.

### C.6. Near copies and the conclusion in dimension three

If an edge lies above $r_*(z)$ while no edge lies in $[0.6,r_*(z)]$, the close classes are well defined by $2r_0^2-1>0.6$. Use Section 6 of the paper with three coordinates. Inequality (6) and its proof apply with the outside threshold $z_3$ and bad crossings only at $l=1,2$. Indeed a class with a passing and a failing member cannot have original rank three. Choose a class of size $c=2$ or $3$ and orient its internal edges positively. For a pair at Euclidean distance $d$ the cutoff is $d\le d_0 Z_3/z$.

For clarity the following specifies the quantities imported from the [uniform contraction proof](../audit/contract_all.md). Put $s_0=\sqrt{1-d_0^2/4}$, $a=0.6/s_0$. The loss per ordered pair, divided by $2d\phi(z_c)$ before multiplication by two, is at most
$$
 \sum_{l=1,2}\frac{\phi(Z_l)}{s_0\phi(Z_c)}
 e^{b_l^2/2}\left[\phi(v_l-b_l)-(v_l-b_l)\bar\Phi(v_l-b_l)\right],\qquad
 b_l=Z_l d_0/2,\quad v_l=(Z_l-Z_{l+1})/d_0 .
$$
Here $l\le c$ in all terms. For the gain in the same units take $[u,w]=[j/100,(j+1)/100]$, $j=0,\ldots,199$, $X=(Z_c+d_0 w/2)/s_0$, $t=(Z_3-aX)/\sqrt{1-a^2}$. Use $S=1$ if $c=3$. For $c=2$ take $S=(1-\bar\Phi(\sqrt{t^2-w^2})-\bar\Phi(Z_3-w))_+$ when both $Z_3,t>w$, and zero otherwise. Sum
$$
 (\phi(u)-\phi(w))\frac{\phi(X) S}{(c-1)\phi(Z_c)}.
$$
The three monotonicity arguments in that proof use $\log(3/l)$ in this case. Its outside-coordinate bound uses at most one other coordinate, of absolute correlation at most $0.6$ with each class member. By [the verification log](three.log) the gain exceeds twice the loss by more than $0.03$ for both class sizes. Thus replacement by a uniformly chosen representative improves the rejection probability strictly unless the absolute statistics in the class are already identical. This leaves at most two independent or correlated representative variables. The two-representative proof of Appendix B works for copy numbers $1,2$ with $h=q/3$. It gives strictness for absolute correlation strictly between zero and one. Independent groups and a single group give equality.

All calculations begun with a positive definite representation extend by mixing with the identity in the representative space. Rejection probabilities are continuous because the marginal thresholds have probability zero. At fixed $q$ the weak bounds are strictly positive away from $R_*=0$, the intermediate and strong bounds have positive margins, and the near-copy bound holds for singular covariances directly. At a common endpoint one may use the relevant neighboring bound.

With two true nulls in three tests average the replications $(1,2)$ and $(2,1)$ as in Appendix B. When just one null is at most $q$, the only bins allowing true rejection are the first two, and the replication fractions are $1,1/2$. With one true null use $q H_3/3$, and with none FDR is zero. This completes the three-test result.

## Appendix D. The uniform mixed bound for four tests

The one- and two-null parts of Appendix B apply at all levels, with the saving in the two-null case equal to $q^2/12$. For three true nulls the sign pairing and deterministic argument there use only $z_4>0$. We check the tail terms uniformly on $0<q\le1/20$. Write $y=z_4,v=z_2,w=z_1,d=v-y,e=w-v$, and $Y,V,D$ for the endpoint values of $y,v,d$. For each accompanying true null of absolute correlation $r<1$, use $s=\sqrt{1-r^2},\ t=\sqrt{(1-r)/(1+r)}$. Its cost is
$$
 \frac{13}{12}\bar\Phi(y/t)+\frac14 S,\qquad
 S=\Phi(tv-re/s)-\Phi(tv-d/s).
$$
For $r=1$ the two exceptional events are impossible. For $L=\log2$ and $a(u)=\bar\Phi^{-1}(e^{-u}\bar\Phi(y))$, the first two increments on intervals of length $L$ are $d,e$. Since $a'=m(a)$ is decreasing, $0<e\le d\le D$ and $ve\le L$. By monotonicity of $xm(x)$,
$$
 \frac{a'(u)}{a'(u+L)}\le\frac{a(u+L)}{a(u)}
 \le 1+d/y\le1+D/Y \qquad (0\le u\le L).
$$
Integration gives $d-e\le (D/Y)e$.

For $0\le r\le0.6$ use intervals $[a,b]$ of width $0.01$. Set $T=\sqrt{(1-b)/(1+b)}$, $H=D/\sqrt{1-b^2}$. Each satisfies $tv\ge TV>H$. Hence $S\le\Phi(TV)-\Phi(TV-H)$ by dropping $re/s$ and using the decreasing density on the positive axis. Bound the tail by $\bar\Phi(Y\sqrt{(1+a)/(1-a)})$.

For $r\ge0.6$, $t\le1/2$. Write $B=re/s$, so $Btv=rve/(1+r)\le L/2$. The interval for $S$ has length at most $D/2+(D/Y)B$ and upper endpoint $tv-B$. By $(B-tv)_+^2\ge B^2-L$,
$$
 B\phi((B-tv)_+)\le\sqrt2 B\phi(B)\le\sqrt2\phi(1).
$$
Thus $S\le D\phi(0)/2+(D/Y)\sqrt2\phi(1)$ and $\bar\Phi(y/t)\le\bar\Phi(2Y)$. The [mixed check](../mix4/mixed.py) bounds the costs by $0.030357$ and $0.026368$ on the two ranges. The anchor bound in Appendix B gives $\mathrm{FDR}/q<3(1.25+2\cdot0.031)/4=0.984$. These estimates complete the four-test statement in the [uniform extension](uniform.md).

## Reproduction

The new three-test calculation uses Python 3.11 with python-flint 0.9.0, 112-bit Arb arithmetic and assertions enabled. From this directory run the following in addition to the other checks of the paper and its uniform extension.

~~~text
python three.py
python ../mix4/repeated.py
python ../mix4/mixed.py
~~~

These are computer-assisted mathematical arguments. The continuous bounds are not verified by a proof assistant. The results have not been externally refereed.
