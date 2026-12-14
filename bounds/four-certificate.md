# Continuous verification of the four-test bound

This is the computational part of [the mixed comparison](four.md). Integer prices are data, even if originally found by optimization. The proof uses their checked inequalities alone. [Run the checker](check_prices.py) with no flags to cover the continuous parameters. The `--quick` option omits that step.

## 1. Match a rectangle before comparing the others

Use $C(x,t)=C_{h,\rho}(x,t)$ as in the first part and set $C(x,t)=t$ past $x=1/h$, for $0\le ht\le1$. First suppose $\rho\ge0$. For two curves with $h_1\le h_2$ and $t_1\le t_2$, if they agree at $r$ inside their common support, then

$$
 C_2(x)\le C_1(x)\quad(x\le r),\qquad
 C_2(x)\ge C_1(x)\quad(x\ge r).
$$

For interior parameters, differentiating with respect to $x$ gives

$$
 D_i(x)=\Phi\!\left(\frac{\Phi^{-1}(h_i t_i)-\rho_i\Phi^{-1}(h_ix)}
                                {\sqrt{1-\rho_i^2}}\right).
$$

In $u=\Phi^{-1}(h_2x)$ the difference $\Phi^{-1}(D_2)-\Phi^{-1}(D_1)$ is affine plus a nonnegative multiple of $f(u)=\Phi^{-1}((h_1/h_2)\Phi(u))$. This function is concave. Indeed $L(u)=\Phi(u)/\phi(u)=\int_0^\infty e^{uv-v^2/2}dv$ gives $f'=L(f)/L(u)$, $f''=f'(ff'-u)\le0$ since $f\le u$ and $uL(u)=L'(u)-1$ is increasing. Thus $D_2-D_1>0$ on at most one interval. Beyond the common support $D_2=0$ and $D_1\ge0$. The difference of the curves starts at zero and ends nonnegative. It can cross zero in the interior only from below. An interval of equal values in the nonsaturated interior implies identical derivatives there by analyticity, hence identical curves there.

For fixed $h,t$, $C(x,t)$ increases with correlation by the rectangle derivative. At a match $g=C(r,t)$ the positive-correlation range is $rht\le g\le\min(r,t)$. Extend below that interval by $xg/r$ and above it by $\min(x,g)$, for $0\le g\le r$. The first extension joins at independence, the second at correlation one if $t<r$. The entries are continuous and nondecreasing in $g$. At fixed $g$ the ordering just proved extends to the endpoints by continuity and by traversing the increasing $h,t$ parameters between the two curves. One passes at most once from the upper extension, through the actual range, into the lower extension. For $ht\ge1$ the lower extension suffices. Only $x,r\le4$ occur here.

For true pairs use $g=C(1,1)$. At fixed $g$, increasing $h$ increases $C(i,1)$ for $i\ge1$. By symmetry match next at $C(1,i)$ and use both orderings to see that $C(j,i)$ increases for $i,j\ge1$. For $g<h$ the continuous extension is $ijg$ at every such entry.

### The endpoint at zero

Let $z=-\Phi^{-1}(h)$, $m=h/\phi(z)$ and $z_i=-\Phi^{-1}(ih)$ for any fixed positive index $i$. Put $w=2\tan(\arccos(\rho)/2)/m$. At fixed $w$ the angular formula has limit

$$
 B_w(i,j)=i\Phi(\log(j/i)/w-w/2)+j\Phi(\log(i/j)/w-w/2).
$$

Indeed $zm\to1$ by the normal tail ratio, $(z-z_i)/m\to\log i$ by integrating the reciprocal hazard over a fixed logarithmic interval, and $\phi(z_i)/\phi(z)\to i$. The last two follow also from $\bar\Phi(z-mu)/\bar\Phi(z)\to e^u$ for fixed $u$. Substitution in the kernel of Section 3 below gives derivative

$$
 -\phi(0)\sqrt{ij}\exp\{-w^2/8-\log^2(i/j)/(2w^2)\}.
$$

The value at zero is $\min(i,j)$ and the displayed $B_w$ has this derivative. Convergence under the integral on compact $w$ intervals follows by bounded convergence. The matched entry decreases strictly with $w$. Bracketing its inverse gives convergence at every interior match. Endpoint values follow by monotonicity and continuity, including $w=\infty$ where all entries are zero.

## 2. One cost for two decisions

This part applies in region X only. The correction obeys

$$
 \mathbb E J/h=G-\eta C(1,t_3),\qquad G=C(1,t_2)-C(2,t_2)/2 .
$$

For $\rho\le0$ the conditional probabilities of $D_2$ are increasing with the true bin, so $G\le0$. For $\rho=1$, $t_2\ge3$ gives $G=0$. For $0<\rho<1$ match at $C(1,t_2)=B_w(1,3)$. By Section 1,

$$
 G\le\sup_w\{B_w(1,3)-B_w(2,3)/2\}<0.161.
$$

The derivative in Section 1 changes sign from positive to negative at $w=\sqrt{\log(9/2)}$. The checker evaluates the maximum with real balls. This bound alone suffices when $\eta=0$.

For $\eta>0$, use a second bound. Write $M(p)=\phi(z_p)/p$, $z_p=-\Phi^{-1}(p)$ and $m_p=1/M(p)$. Here subscripts on $z_p$ refer to probabilities. Put $\theta=\arccos\rho$ and $v=\tan\theta/m_h$. The difference between the conditional means of the normal quantiles in the first two bins in absolute value is $2(M(h)-M(2h))$. Couple at equal relative quantiles in those bins. The slope of the conditional decision probability is at most $\phi(0)\cot\theta$ in absolute value, giving

$$
 G\le\phi(0)\frac{M(h)-M(2h)}{m_h v}.
$$

For clarity, the hazard $H(x)=\phi(x)/\bar\Phi(x)$ satisfies $0<H'(x)=H(x)(H(x)-x)<1$. The upper bound is positivity of the variance of a normal conditioned on exceeding $x$. Hence $H(x)-x$ decreases, and $dM(p)/d\log p=-(M(p)-z_p)$. In particular $-2<dM(p)^2/d\log p<0$, and $M(h)-M(2h)$ increases with $h$ by integrating $M(p)-z_p$. On $l\le h\le r$ the coefficient in the numerator divided by $m_h$ is at most

$$
 c=\min\left\{
 \frac{2\log 2}{1+\sqrt{1-2m_r^2\log 2}},
 \frac{M(r)-M(2r)}{m_l}\right\}
$$

with the second candidate omitted for $l=0$. For the first, use $M(2h)^2\ge M(h)^2-2\log2$ and rationalize.

Let $t\ge1$ be the lower endpoint of the retained $t_3$ interval in this row. Only $t\le4$ is used with nonzero $\eta$. Condition on the true value $hu$ with $0<u\le1$ and write $U=-\log u$. Integrating $m_p$ in the logarithmic probability variable, with $M(he^{-s})^2\le M(h)^2+2s$, gives

$$
 z_{hu}-z_h\ge m_h\frac{2U}{1+\sqrt{1+2m_r^2U}},
 \qquad z_h-z_{ht}\ge m_h\log t .
$$

Also $z_hm_h\le z_lm_l$ since $x/H(x)$ increases for $x>0$ by $H(x)>x$ and $H'(x)<1$. Use $m_0=0$, $z_0m_0=1$ at the limit. Inserting the estimates in $(\rho z_{hu}-z_{ht})/\sin\theta$ gives the lower bound

$$
 \frac{2U}{v(1+\sqrt{1+2m_r^2U})}
 +\frac{\log t\sqrt{1+m_l^2v^2}}v
 -\frac{z_lm_l v}{1+\sqrt{1+m_l^2v^2}}.
$$

This decreases in $v$ and in $u$. Applying $\Phi$ and taking the right endpoints of 128 equal subintervals in $u$ gives a lower sum for $C(1,t_3)$. In each $v$ interval use its right endpoint for this sum, and its left endpoint for $\min(0.161,\phi(0)c/v)$. At zero use the constant bound, and after 32 discard the subtracted term. [The cost code](proof4data.py) covers $[0,\infty)$ by contiguous intervals and rounds the resulting maximum upward.

## 3. Certified bivariate tables

For true pairs of negative correlation the matching comparison is unnecessary. At fixed $\rho<0$ put $F(h)=hC(i,j)$. With $a=\Phi^{-1}(ih)$, $b=\Phi^{-1}(jh)$, $u=i/\phi(a)$ and $v=j/\phi(b)$, differentiation gives

$$
 F''(h)=\phi_2(a,b;\rho)\{2uv-\rho(u^2+v^2)\}\ge0 .
$$

Thus $F(h)/h$ increases in $h$ since $F(0)=0$. It also increases in $\rho$. Its limiting value at zero is zero by the independence upper bound $ijh$. Nonpositive correlations require $d\ge1-h$ and are included whenever a true-edge upper endpoint is 100.

For a negatively correlated decision bit, $0\le c_0\le\cdots\le c_3\le\min(1,ht/(1-4h))$ by conditioning also on the mass beyond $4h$. This set is the convex hull of zero and the four suffix vectors with entries equal to the cap. The checker uses their cumulative sums. No numerical integration is needed in this branch.

### Angular integral and its error

For the positive half use $x=\tan(\arccos\rho/2)\in[0,1]$. For indices $i,j$ with both cuts interior let $a=-\Phi^{-1}(ih)$ and $b=-\Phi^{-1}(jh)$. Starting at correlation one, subtract from $\min(i,j)$ the integral from zero to $x$ of

$$
 A\frac{\exp(-B y^2-C/y^2)}{1+y^2},\qquad
 A=\frac{e^{-(a^2+b^2)/4}}{\pi h},\quad B=\frac{(a+b)^2}8,\quad C=\frac{(a-b)^2}8.
$$

This is the half-angle substitution in the rectangle derivative. For a negative true pair reflect the second coordinate, replace $b$ with $-b$, take $x$ at $-\rho$, and add the integral to zero. The initial value is zero since $(i+j)h<1$. At $h=0$ on the positive branch use $w=16y$ in Section 1, giving $A=16\phi(0)\sqrt{ij}$, $B=32$, $C=\log^2(i/j)/512$ and denominator one. The tail beyond $w=16$ is bounded between zero and the first upper estimates.

[The table generator](curves.py) works at 96 bits. In units of $A$, omitting $[0,2^{-30}]$ costs at most $2^{-30}$. On a disk of radius half a positive real center the kernel divided by $A$ has modulus at most one. Indeed the argument has absolute value at most $\pi/6$, so $y^2$ and its reciprocal have nonnegative real parts. For a panel $[a,b]$ of length $d$, the code checks $d/a\le1/15$. The Taylor tail from degree 8 at its midpoint is bounded by $15^{-8}/(1-1/15)$. The four-node Gauss–Legendre rule is positive and exact through degree 7. Its total integrated error is therefore at most twice this bound.

The derivative of the normalized kernel at $u\ge a$ is bounded by $2/a$ by Cauchy's estimate. The chord error of its integral across a panel is at most $d^2/(4a)$, checked to be at most $1.1/1024^2$. Sum these three errors and multiply by $A$. At scale $P=10^8$ the ball radius before taking the integer part of a midpoint is below $1/4$ unit. The upward-rounded error plus two integer units covers both that radius and rounding. Noninteger endpoints $\min(i,j)P$ are bounded outward separately.

### Inverting the tables and summing the costs

Reverse the positive table to make it increasing. The parametrized curve lies between the piecewise linear bounds, including the straight extensions of Section 1. To get a lower ordinate at prescribed $g$, invert the upper reference coordinate at its first possible crossing and use the lower ordinate there. For an upper ordinate invert the lower reference coordinate at its last possible crossing and use the upper ordinate. Clamp to the endpoint when needed. This also encloses flat pieces. The routine checks monotonicity of the integer arrays. In interpolation each of the two factors in a product is at most $6P$, so even the rounded numerator fits in signed 64-bit arithmetic.

Divide the match interval into 4000 equal parts. True pairs use $g=C(1,1)$ and retain the prescribed edge range. The negative branch takes both endpoints of each angular panel and both endpoints in $h$. For a decision cut $a\le t\le b$, match at $r$ equal to the nearest integer to the midpoint, clamped to $[1,4]$. If $l\le h\le u$, use $rla\le g\le\min(r,b)$. Left of the match the lower bound comes from $(u,b)$ and the upper from $(l,a)$, with the roles reversed to its right. Monotonicity in $g$ supplies the two other endpoints. The final cut marker 41 means infinity. Here $r=4$ and the lower line $ig/4$ is valid for every $i\le4$ by concavity in the first coordinate. The bit cost uses the full suffix cap and $\min(12,t)\le12$ there.

Each record in [the price file](prices.json) has closed $h$ and cut intervals with all internal breakpoints listed. The checker sweeps between successive distinct $h$ endpoints, verifying that the union of the active cut intervals has no hole. F ends at 3, X covers every $t_3$, and A requires no bit. An anchor record consists of four constants, four rows of nine weights, 150 potential values in $(k,b_j,b_l,D)$ order with the bit varying fastest, and one surcharge. The first eight weights in each row are the two other true coordinates in index order, with four thresholds each. The ninth belongs to the decision bit. The two marked endpoints share one record. B shares one across all three anchors.

For each pair, differences along the anchor index turn the bin prices into a linear form on the cumulative probabilities. Each positive coefficient uses the upper end of its rectangle and each negative one the lower. The checker rejects out-of-range raw prices and checks the sum of absolute coefficients before each integer dot product. Final totals are Python integers. This gives upper bounds in units of $1/(SP)$ for $\mathrm{FDR}/h$.

## 4. Audit result

| Region | Rows | Largest upper numerator | Margin to target |
|---|---:|---:|---:|
| A | 8 | 224,969,178,883,278 | 30,821,116,722 |
| B | 390 | 224,987,624,481,144 | 12,375,518,856 |
| C | 48 | 224,990,409,427,924 | 9,590,572,076 |
| D | 49 | 224,851,539,719,127 | 148,460,280,873 |
| E | 60 | 224,975,841,193,176 | 24,158,806,824 |
| F | 37 | 224,970,627,533,621 | 29,372,466,379 |
| X | 125 | 224,997,645,496,354 | 2,354,503,646 |
| G | 158 | 224,985,530,833,585 | 14,469,166,415 |

Across 875 rows the program checks 546,875 labelled cells. The target numerator is 225,000,000,000,000. The smallest margin is 2,354,503,646, attained among the X bounds. The table describes bounds on whole parameter boxes. Its margin is unrelated to the gap between the global-null and mixed suprema.


The [full run](logs/prices.txt) and [finite checks](logs/four.txt) are separate. This is a computer-assisted argument conditional on the mathematical reductions, the implementation, integer operations and the Arb enclosures used through python-flint. The optimization solver has no role in verification. No end-to-end formal proof is asserted.
