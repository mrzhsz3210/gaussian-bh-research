# How large is the gap for five tests?

In the [one-sided model](five.md), put $G(q)=s_5(q)-m_5(q)$. This chapter strengthens the [all-level comparison](night/five.md). Its finite part uses the original low-level bounds, three-coordinate kernels and prices. The new ingredients are tighter numerical targets, an [independent interpolation](interpolation.md), and the spherical estimate below.

**Quantitative comparison.** For $0<q<5/6$, let $d(q)=\min(q,5/6-q)$. Then
$$
 \frac{d(q)}{15000}\ \le\ G(q)\ \le\ \frac{12}{5}d(q).
$$
In particular the gap vanishes to linear order at each end. From $5/6$ onward it is zero. The following separate lower bounds are often stronger.

|Level range|Lower bound for $G(q)$|
|---|---:|
|$0<q\le 0.05$|$q/5000$|
|$0.05\le q\le 0.614$|$\max(0.000030,0.000060q)$|
|$0.61\le q\le 5/7$|$0.000020$|
|$5/7\le q<5/6$|$(5/6-q)/5000$|

The second line gives at least 0.003 percentage points over the entire indicated interval. These are conservative constants. They measure distance between two suprema, each with its own correlation matrix. The proof makes no assertion of nominal FDR control for the global null.

## Upper bounds on the gap

The harmonic inequality gives $s_5(q)\le(137/60)q$ by charging each true null in rank bin $i$ at most $1/i$. Next take a mixed model with four true nulls and a constant alternative,
$$
 (U,U,1-U,1-U,1), \qquad U=\Phi(X),\quad X\sim N(0,1).
$$
Only true nulls can be rejected. On these four the effective level is $Q=4q/5$. For $Q\le2/3$ the events $U\le Q/2$, $U\ge1-Q/2$ and $1-Q\le U\le Q$ have disjoint interiors. Their union has probability $Q+(2Q-1)_+\ge3Q-1$. Therefore
$$
 G(q)\le 1-(3Q-1)=(12/5)(5/6-q).
$$
For $Q\ge2/3$ the events cover the entire unit interval. Both suprema are then one.

## The finite comparisons

With at most two true nulls, the harmonic bound gives $\mathrm{FDR}\le137q/150$ and $s_5(q)\ge q$. For three or four true nulls, the [small-level estimates](five.md) imply $\mathrm{FDR}\le0.9998q$ through $0.05$. This proves the first line of the table.

### Three true nulls on the middle interval

For each of the [209 level intervals](advance/mid/proof.md) with nominal endpoints $l,r$, let $h=r/5$ and $P=2^{30}$. The [original generator](advance/mid/tables.py) gives an integer target $g$ with $hg/P\le s_5(q)$ throughout the interval. In particular, the all-null lower value is computed at the left endpoint and remains valid by monotonicity. An accepted mixed bound with target $g$ is at most $hg/P$ in FDR units.

Replace only the target field in each row by
$$
 g'=g-\left\lceil\frac{P}{h}
              \max(0.000030,0.000060r)\right\rceil.
$$
The resulting upper bound is at most $s_5(q)-\max(0.000030,0.000060q)$. The [rebuild](five_three.py) regenerates the original inputs, checks their digest and row layout, reconstructs the rational endpoints and checks every rounding. The unchanged [angular kernel](advance/mid/verify.cpp) passes all 209 lowered goals in [5,906,587 boxes](logs/five-three.txt), including subdivided parents.

### Four true nulls on the middle interval

Use the [new interpolation argument](interpolation.md) with the supplied endpoint targets for 3,980 price rows. An additional equicorrelated all-null comparison covers the first 25 of the 79 bands. The [first calculation](logs/five-lift.txt) and [finer mesh](logs/five-lift-fine.txt) both give the claimed absolute and relative bounds. The [endpoint inequalities](night/mid/angles.md) and the [pointwise checks](night/audit/middle.txt) remain necessary.

### From 0.61 to 5/7

For $q\ge1/2$ the all-null vector $(U,U,1-U,1-U,1-U)$ has rejection probability
$$
 L(q)=\min(3q-1,7q/5,1).
$$
The [original high-level comparison](night/finite6/top/proof.md) bounds the false discovery proportion using ranks at the right endpoint $r$ and their reflections. It proves an upper bound below $L(l)$ on each of 19 intervals $[l,r]$, counting the two truth classes separately. Put $\epsilon=1/50000$. We now test the smaller target $\lfloor 6PS(L(l)-\epsilon)\rfloor$, where $P=2^{30}$ and $S=10^6$.

For the three-null row and 13 of the four-null rows, keep $r$ unchanged. For the five four-null rows starting in $[0.617,0.625)$, use $c=r-0.000050$ unless $r=0.625$, when $c=r-0.000250$. Use exactly the same price coefficients, recomputing the finite inequalities, bin endpoints and continuous bounds for $[l,c]$. On $[c,r]$ the [original full-interval upper certificate](night/finite6/top/proof5.txt) remains valid, and $L(c)-L(l)\ge\epsilon$. The [modified run](five_top.py) checks these inequalities, interval coverage and all lowered targets. See the [log](logs/five-top.txt). This proves the third line without extrapolating prices to unchecked bins.

## From the global-null plateau to the first mixed tie

Put $\delta=5/6-q$ with $0<\delta\le5/42$. Here $s_5(q)=1$. For a mixed configuration, first test its true nulls alone at the unchanged thresholds $kq/5$. Adding true nulls up to four while keeping these thresholds can only increase the event of any rejection. One may append independent Gaussian coordinates. Its probability is thus at most $s_4(4q/5)$.

On the complement of the original true-only rejection event, any nonempty full rejection must include an alternative. The false discovery proportion is then at most $4/5$. Taking expectations gives
$$
 G(q)\ \ge\ \frac{1-s_4(4q/5)}{5}.
$$
We bound the probability of no rejection uniformly over all four-coordinate correlation matrices.

### Finding a set of directions of fixed mass

Write the four Gaussian coordinates as $Rh_i$ with $h_i=\langle u_i,D\rangle$. Here the $u_i$ are arbitrary unit Gram vectors in $\mathbb R^4$, $D$ is uniform on the unit sphere and $R$ is an independent chi random variable with four degrees of freedom. This representation includes singular covariance matrices. Projections equal to zero may be ignored.

For each $i$ choose the cyclic successor $j$. Discard directions for which $h_j$ and $2h_j+h_i$ have opposite signs. By rotation invariance the discarded probability for that pair is the angle between $u_j$ and $2u_j+u_i$ divided by $\pi$. This angle is at most $\arcsin(1/2)=\pi/6$, since $2u_j+u_i$ lies in the unit ball centered at $2u_j$. The four exclusions cost at most $2/3$ in total. Also discard $|h_1|<1/5$, of probability at most $4/(5\pi)$ by the projection density $2\sqrt{1-x^2}/\pi$.

The remaining set is symmetric under $D\mapsto-D$. In each pair choose a sign with a positive majority when possible. In a two-against-two split choose one with a largest absolute projection on the positive side. Set $a=\max_i h_i$ after this choice. If exactly three projections are positive, the sole negative projection has magnitude at most $2a$ by the cyclic test. In a tied split both negatives have magnitude at most $a$. Consequently $1/10\le a\le1$ in every chosen direction, and these directions have mass at least
$$
 \frac16-\frac{2}{5\pi}>\frac1{26}.
$$

### A radial interval avoiding every rejection

Let $t=\Phi^{-1}(2/3)$, so $0.430<t<0.431$. Require $y=aR\in[t-2\delta,t]$. The interval is positive. The sorted true values then satisfy
$$
 p_{(1)}\ge\Phi(-2t)>1/6,\quad
 p_{(2)}\ge1/3,\quad p_{(3)}\ge1/2,\quad
 p_{(4)}\ge\Phi(t-2\delta)>2/3-4\delta/5 .
$$
The second bound follows from either two negatives bounded by $a$ in magnitude or at most one negative. The last uses $\sup\phi<2/5$. All four inequalities are strict against the actual thresholds $kq/5$.

For a fixed chosen direction set $u=1/a\in[1,10]$. The density of $y$ is $y^3 u^4\exp(-u^2y^2/2)/2$. The factor $u^4\exp(-u^2(0.431)^2/2)$ is unimodal with an interior maximum, and both endpoint values exceed $9/10$. Integration and the preceding direction bound give
$$
 \frac{G(q)}{\delta}
 \ \ge\ \frac{9}{10\cdot8\cdot26\cdot5}
 \frac{t^4-(t-2\delta)^4}{\delta}
 \ >\ \frac1{5000}.
$$
Indeed the difference quotient equals $8\int_0^1(t-2v\delta)^3\,dv$, increasing in $t$ and decreasing in $\delta$. Substitution of $43/100$ and $5/42$ gives $319257577/1337700000000$ for the full lower bound. The [scalar checker](plateau_gap.py) verifies these constants with [outward bounds and rational arithmetic](logs/plateau-gap.txt).

Finally $d(q)\le5/12$ in the middle range and $d(q)\le5/6-0.61$ on the high intervals. Together the four lower estimates imply $G(q)\ge d(q)/15000$. This quantitative conclusion retains the analytic and computational dependencies detailed in the [audit](audit.md).
