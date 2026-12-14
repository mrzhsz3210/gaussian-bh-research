# Four two-sided Gaussian tests at every level up to 0.05

**Supplement to the [four-test paper](paper.md) · 14 December 2026**

## 1. Result

In the model of the paper, allow every $0<q\le q_0=1/20$. For each such $q$ the following hold simultaneously over all correlation matrices, including singular matrices.

* Under the global null the Simes rejection probability is at most $q$. Equality holds exactly for independent groups of identical absolute statistics.
* With one, two, or three true nulls, the BH false discovery rate is at most $25q/48,\ q-q^2/12$, or $0.984q$, respectively. With no true nulls it is zero.

This gives an explicit common interval of validity in dimension four. The small-level result for every fixed dimension in [Zhang, Theorem 2.1](https://arxiv.org/abs/2611.02513) does not give a cutoff in this dimension. The lower-dimensional statement at exactly $0.05$ in [Section 8 of the paper](paper.md) is sufficient for the application to [Meng's question](https://hexagonmath.org/pdf/2612.00070v1#page=12).

We reuse the path identity (1), the first-entry inequality (3), the deterministic bound behind (4), the contraction inequality (6), and the replication arguments of the paper. The following calculations permit certification using one reference level rather than a grid of nominal levels. Separate notes give the [small-correlation calculation](../audit/weak_all.md), the [near-copy comparison](../audit/contract_all.md), the [one-repeated-pair calculation](../mix4/repeated.md), and the [nonzero-mean cases](../mix4/mixed.md). The summary in Section 5 specifies how they enter.

## 2. Moving the thresholds

Let $h=q/4$, $\eta=q/8$, $z_l=\bar\Phi^{-1}(l\eta)$, $z=z_4$, $p(x)=\bar\Phi(x)/\eta$ and $x=x(p)=\bar\Phi^{-1}(p\eta)$. A superscript $0$ denotes the reference value at $q_0$, in particular $z^0=z_4^0$. Use $L=\log(q_0/q)$, $m(x)=\bar\Phi(x)/\phi(x)$, $\lambda=1/m$, and $g(x)=xm(x)$. Holding the rank variable $p$ fixed gives
$$
 \frac{dx}{dL}=m(x),\qquad
 \left|\frac{dx}{dp}\right|=\frac{m(x)}p=\frac{\eta}{\phi(x)}.
$$
The function $m$ decreases, $g$ increases to one and $g(z^0)>0.83$. For example $m(x)=\int_0^\infty e^{-xt-t^2/2}dt$, and replacing $t$ by $u/x$ gives monotonicity of $g$. The hazard $\lambda$ increases, $\lambda(x)/x$ decreases, and $\log\lambda$ is concave. Indeed $(\log\lambda)'=\lambda-x>0$ and its derivative is $-\operatorname{Var}(Z\mid Z>x)<0$ for a standard normal $Z$. In particular $x-z_l$ decreases with $L$ when $p\le l$, whereas $z(x-z_l)$ increases. The latter follows from $m(z)\ge m(z_l)$ and $xm(x)\ge z_l m(z_l)$.

Let $D_l^\pm$ be as in the paper. Put $K_l^\pm=D_l^\pm/\phi(x)$. For $x\ge z_l$ the formulas are
$$
 K_l^\pm=
 \frac r{\sqrt{1-r^2}}\frac{\phi(z_l)}{\phi(x)}
 \exp\left[-\frac{r^2(x-z_l)^2}{2(1-r^2)}
                 \ \pm\frac{rxz_l}{1\pm r}\right]. \tag{9}
$$
Here and below the plus sign denotes the positive boundary. The log derivative of $\phi(z_l)/\phi(x)$ is $g(x)-g(z_l)\ge0$. It follows that
$$
 K_l^+(L)\ge K_l^+(0)
 \exp\left(\frac{2r}{1+r}\cdot0.83 L\right). \tag{10}
$$
We used $z_lm(x)+xm(z_l)\ge g(x)+g(z_l)$. For the other sign use the original density directly,
$$
 \frac{d}{dL}\log K_l^-
 =g(x)-\frac{(z_l+rx)(m(z_l)+rm(x))}{1-r^2}
 \le 1-\frac{1+r}{1-r}g(z_l).
$$
Hence for $r\ge0.1$ this kernel is nonincreasing. For smaller $r$ use
$\phi(z_l)/\phi(x)=(l/p)m(x)/m(z_l)\le l/p$ in the original exponent
$-[2rxz_l+r^2(x^2+z_l^2)]/[2(1-r^2)]$, which is nonincreasing. Therefore
$$
 K_l^-(L)\le K_l^-(0)
 \begin{cases}
 m(z_l^0)/m(x^0),&0\le r<0.1,\\
 1,&r\ge0.1.
 \end{cases} \tag{11}
$$
At $r=0$ all kernels vanish. A second consequence valid for all $r$ is the unnormalized debit bound
$$
 B(r,q)\le e^{-0.83L} B(r,q_0). \tag{12}
$$
Indeed each integral has an additional factor $\eta$ after the change of variable and the log derivative of $K_l^-$ is at most $0.17$.

## 3. One strong edge for all levels

Set
$$
 r_0=1997/2000,\qquad \delta=(1-r_0)(z^0)^2,\qquad r_*(z)=1-\delta/z^2.
$$
We claim a strict deficit if any absolute correlation lies in $[5/8,r_*(z)]$. It suffices to bound the first-entry credit (3) in each direction from below by $0.0163 e^{-0.83 L}$, by (2) and (12).

For fixed $r$ let $\sigma=\sqrt{1-r^2}$, take $x_l=(z_l-\sigma v)/r$ as in Section 3 of the paper and reparameterize $v<(1-r)z/\sigma$ by
$$
 t=\log\frac{\bar\Phi(z)}{\bar\Phi(x_4)}>0,\qquad
 x_4=\bar\Phi^{-1}(e^{-t}\bar\Phi(z)).
$$
The measure $\phi(v)|dv|$ is $D_4^+m(x_4)\,dt=\bar\Phi(z)e^{-t}K_4^+\,dt$. At fixed $t,r$ this density at level $q$ is at least its value at $q_0$ times $e^{-0.40L}$, by (10) and $r\ge5/8$. The same comparison applies between any two levels.

The credit integrand at fixed $t,r$ is nondecreasing with $z$. To see this, let $a(u)=\bar\Phi^{-1}(e^{-u}\bar\Phi(z))$. Then
$$
 F_l=\log\frac{\bar\Phi(x_4)}{\bar\Phi(x_l)}
 =\int_0^{\log(4/l)}\!
 \frac{\lambda(a(t)+(a(u)-z)/r)}{r\lambda(a(u))}\,du .
$$
The extra shift of the numerator argument over $a(u)$ is
$a(t)-z+(1/r-1)(a(u)-z)\ge0$. It decreases with $z$. Since $a(u)$ increases and $\log\lambda$ is concave, $F_l$ is nonincreasing in $z$. It is also nonincreasing in $r$ and nondecreasing in $t$. The integrand is at least one, so $F_l\ge\log(4/l)$. Thus the minimum in the first group of (3) is exactly $(1-e^{-t})/3$, attained at $l=4$, and the second group consists of $e^{-t-F_{k+1}}/k$. This proves the claimed monotonicity. In particular for $5/8\le r\le r_0$ the credit lower bound at $q_0$ applies after multiplication by $e^{-0.40 L}$.

It remains to start the comparison for $r>r_0$. First follow the boundary $r=r_*(z)$ from $z^0$ upwards, using **fixed residual** $-4\le v\le0$. Write
$$
 d=z(x_4-z)=\frac{\delta-\sqrt{\delta(1+r)}\,v}{r},
 \quad
 t=\int_0^d\frac{\lambda(z+u/z)}z\,du.
$$
Here $0<d<0.45$, $d$ decreases and $rd$ increases. The integrand decreases since both $\lambda(y)/y$ at $y=z+u/z$ and $y/z$ decrease. Hence $t$ decreases. Conversely $z+d w/z$ increases with $z$ for each $w\in[0,1]$. Indeed $d'/d\ge-r'/r$ with primes in $z$, and the derivative is at least $1-(d/z^2)(1+2(1-r)/r)>0$. Substitute $u=dw$ to obtain
$$
 \frac{t(z)}{t(z^0)}\ge\frac{d(z)z^0}{d(z^0)z}
 \ge\frac{r_0 z^0}{rz}\ge e^{-0.27L}.
$$
The last estimate uses $d\log(rz)/dL=(m(z)/z)(1+2(1-r)/r)<0.27$. By concavity of $1-e^{-t}$ the first group of (3) retains at least this fraction of its reference minimum. All second-group entries increase, by the monotonicities of $F_l$ and the decrease of $t$. The final check of [path.py](path.py) gives a reference lower bound above $0.0169$ even on $[-4,0]$ alone. Therefore the full credit on this boundary exceeds $0.0169 e^{-0.27 L}$.

For any $r_0<r\le r_*(z)$, start at $z'=\sqrt{\delta/(1-r)}\in[z^0,z]$. The boundary estimate applies at $z'$, and from there on the fixed-$r$ estimate applies. Thus the required $0.0163 e^{-0.83L}$ bound follows throughout.

## 4. Intermediate correlations at all levels

We now cover $0.1\le R_*\le5/8$ with the triple method. Use the variable $p$ and divide the deficit in (1) by $\eta/\eta^0$. This puts the new kernels on the old integration domain in $x^0$. For a credit at $+z_2$, **first** replace $K_2^+$ by the smaller $K_2^+(0)$, multiplying the actual nonnegative conditional pivotal probability. Only then apply the two-companion bound of Section 5. This order matters since the individual lower bounds in (4) may be negative. For debits use (11).

To transport a conditional tail $Q^\pm_{l,t}$, take the same regression coefficients as in the paper. On its support $p\le l$ and $z_t\le z_l$. If $|u\pm v|>1$ bound the probability by one. Otherwise put
$$
 M_0=\max\{|ux^0\pm v z_l^0|,\ |u\pm v| z_l^0\}.
$$
Then $|ux\pm v z_l|\le M_0+z_t-z_t^0$. Indeed $0\le x-z_l\le x^0-z_l^0$, so take the two endpoints in $u(x-z_l)+(u\pm v)z_l^0$ and add $|u\pm v|(z_l-z_l^0)$. We have $z_l-z_l^0\le z_t-z_t^0$ by monotonicity of $m$. For fixed conditional standard deviation, the absolute normal tail at threshold $z_t$ is bounded by the reference tail at threshold $z_t^0$ with mean $M_0$. This follows by considering the two standardized tail arguments separately after increasing the absolute mean to $M_0+z_t-z_t^0$. The variance is unchanged.

The integer loop of [triangles.py](triangles.py) with the option **--uniform** uses $|u+v|=|\alpha+\beta|/(1+r)$ and $|u-v|=|\alpha-\beta|/(1-r)$. When its interval bound may exceed one the code uses the trivial probability bound. The routine [table.py](table.py) adds the debit enlargement in (11) on $r<0.1$. In the term for rank two this is subtracted from the net density difference. Its factor is nonnegative since $x^0\ge z_2^0$ on that term. The normal hazard is evaluated at the upper endpoint of each integration cell for the enlarged factor. For $x^0>6$ use $K_l^-\le (r/\sigma)l/p\le l/p$, $W_{1,l}\le p$ to pay at most $\eta^0(2+3+4)160\bar\Phi(6)<10^{-8}$ per ordered edge.

The interval bounds on each unordered triple, after the stated normalization, are
$$
 T\ge-0.00030 \ \text{if its maximum is at most }0.1,\qquad
 T\ge 0.00032\ \text{if its maximum is in }[0.1,5/8].
$$
At least two of the four triples contain a largest edge. The net lower bound is therefore $2(0.00032-0.00030)-12\cdot10^{-8}>0$. This proves strictness on the entire intermediate range.

## 5. Assembly

If $R_*\le0.1$, [the weak-correlation estimate](../audit/weak_all.md) gives strictness unless the matrix is the identity. Sections 3 and 4 handle all other matrices except those with no edge in $[5/8,r_*(z)]$ and at least one edge above $r_*(z)$. For the latter the [uniform contraction](../audit/contract_all.md) applies, with $d_{\max}=\sqrt{0.003}\,z^0/z$. Contract each nonidentical class. Any remaining three representatives have multiplicities $2,1,1$ and absolute correlations below $5/8$ between representatives. Use the [uniform repeated-coordinate lemma](../mix4/repeated.md). The one- and two-class arguments in Section 7 of the paper hold at every $q$. This proves the global assertion and characterizes equality. As in the paper, endpoint cases follow by continuity, with strictly positive margins for fixed $q$ away from the equality cases.

The [uniform mixed calculation](../mix4/mixed.md) uses the same rank bounds and sign pairing as Appendix B of the paper. The uniform strict saving in the two-null case is $q^2/12$ in FDR units. A fixed relative saving of $1/240$ from that argument applies at $q=0.05$ only. This proves the second assertion.

## 6. Reproduction

Run the following from the directory of this supplement with Python 3.11, python-flint 0.9.0 and assertions enabled.

~~~text
python triangles.py
python triangles.py --uniform
python path.py
python ../audit/weak_all.py
python ../audit/contract_all.py
python ../mix4/repeated.py
python ../mix4/mixed.py
~~~

The first run includes the debit bounds at the reference level used in Section 3. All intervals in $q$ extending to zero are handled analytically. Finite meshes cover correlations and one-dimensional integration variables. The finite sums for the original four-test paper can also be checked independently of this extension. This is a research draft with internal checks. The continuous parts of the proof have not been formalized in Lean or externally refereed.
