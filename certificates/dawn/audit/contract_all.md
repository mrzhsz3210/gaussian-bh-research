# Near-copy comparison for every level up to 0.05

This extends the contraction in [Section 6 of the four-test paper](../twoside/paper.md). It is one part of a proof. The result below does not require positive definiteness.

## Statement

Write $z_0=\bar\Phi^{-1}(0.025)$, $z=\bar\Phi^{-1}(q/2)$, $z_j=\bar\Phi^{-1}(j q/8)$ and $z_j^0=z_j|_{q=0.05}$ for $1\le j\le4$. Thus $z=z_4\ge z_0$ when $0<q\le0.05$. Define

$$
 \delta=\sqrt{3/1000},\qquad
 D=\delta z_0/z,\qquad \rho_*(z)=1-D^2/2 .
$$

Let $C$ be a set of $c\ge2$ coordinates of a centered Gaussian four-vector with unit variances. Assume all internal correlations have magnitude at least $\rho_*(z)$, and those from $C$ to its complement have magnitude at most $5/8$. Let $J$ be the indicator of at least one rejection at level $q$ for two-sided Gaussian $p$-values. Let $J^*$ be the average of the corresponding indicators after replacing the whole class by copies of one member, averaging uniformly over the $c$ choices. Then

$$
 c\,\mathbb E(J^*-J)
 \ \ge\ \frac{2\phi(z_c)}{1000}
 \sum_{i\ne j\in C}\sqrt{2(1-|\rho_{ij}|)}.
$$

In particular the comparison is strict unless the absolute values in the class are already identical. If all absolute correlations lie in $[0,5/8]\cup[\rho_*(z),1]$, proximity at the upper threshold is an equivalence relation. Indeed orient both vectors towards a common close unit vector. Their inner product is at least $2\rho_*^2-1>5/8$. Thus classes are well-defined and their internal correlations can be made positive simultaneously.

## Three monotonicity facts

Let $M(x)=\bar\Phi(x)/\phi(x)$. For $x>0$, $M(x)$ decreases and $xM(x)$ increases. The first assertion follows by integrating $\exp(-xt-t^2/2)$ in $t$ over $(0,\infty)$, the second by the substitution $s=xt$. For $v\ge0$ let $y_v=\bar\Phi^{-1}(e^{-v}\bar\Phi(z))$. Then $y_v\ge z$, $\partial_z y_v=M(y_v)/M(z)\in(0,1]$, and $\partial_v y_v=M(y_v)$. In particular $y_v/z$ is nonincreasing, so $z M(y_v)=(z/y_v)y_v M(y_v)$ is nondecreasing. Apply this at $v_j=\log(4/j)$. As $z$ grows,

1. $z_j D$ is nonincreasing.
2. $(z_j-z_{j+1})/D$ is nondecreasing, since it equals $(\delta z_0)^{-1}\int_{v_{j+1}}^{v_j}zM(y_v)\,dv$.
3. For $j\le c$ the ratio $\phi(z_j)/\phi(z_c)$ is nonincreasing. The derivative of its logarithm is $[z_c M(z_c)-z_j M(z_j)]/M(z)\le0$. For $j>c$ use $\phi(z_j)/\phi(z_c)=(j/c) M(z_c)/M(z_j)\le j/c$. This last case matters for $j=3,c=2$.

## Loss per ordered pair

Orient the class positively and write $d=\sqrt{2(1-\rho_{ij})}\le D$. The deterministic comparison (6) in the paper holds unchanged since it uses only threshold order. Its discrete verification is in [TwoSided.lean](TwoSided.lean). For $d=0$ both events $A_{ij},B_{ij,l}$ there are null. Otherwise $H=(X_i+X_j)/(2s)$ and $U=(X_i-X_j)/d$ are independent standard normals with $s=\sqrt{1-d^2/4}\ge s_0=\sqrt{1-\delta^2/4}$.

For $B_{ij,l}$, take $X_i\ge z_l$, $|X_j|<z_{l+1}$ and double by symmetry. Given $U=u$, the possible interval for $sH$ has length at most $d(u-v_l)_+$ with $v_l=(z_l-z_{l+1})/D$. Its density is at most $\phi(z_l)e^{b_l u}/s_0$ where $b_l=z_l D/2$. Indeed the lower endpoint is at least $z_l-du/2$ and $u>0$. Therefore

$$
 \frac{\sum_{l=1}^3\Pr(B_{ij,l})}{2d\phi(z_c)}
 \le \sum_{l=1}^3\frac{\phi(z_l)}{s_0\phi(z_c)}
 \int_0^\infty (u-v_l)_+ e^{b_l u}\phi(u)\,du .
$$

The integral is nonincreasing with $z$ by facts 1 and 2. Evaluate it at the endpoint as $e^{b^2/2}[\phi(v-b)-(v-b)\bar\Phi(v-b)]$, with $b=z_l^0\delta/2$ and $v=(z_l^0-z_{l+1}^0)/\delta$. For its coefficient use fact 3. Denote the resulting upper bound by $L_c$.

## Gain per ordered pair

Retain $U\in[u,w]\subset[0,2]$ and $|sH-z_c|\le dU/2$. Up to null endpoints this entails $X_i\ge z_c>X_j>0$. Use the dependence on $D$ in both numerator and denominator to obtain
$$
 0<H\le x(z)=\frac{z_c+Dw/2}{\sqrt{1-D^2/4}} .
$$
The density of $sH$ divided by $\phi(z_c)$ is at least $\phi(x(z))/\phi(z_c)$, and
$$
 x(z)^2-z_c^2=
 \frac{z_c D w + D^2 w^2/4 + (z_c D)^2/4}{1-D^2/4}
$$
is nonincreasing by fact 1. Thus the density ratio is bounded below by $\phi(x(z_0))/\phi(z_c^0)$.

For each external Gaussian, choose its sign so its coefficient on $H$ is nonnegative. It has the form $a'H+b'U+\sqrt{1-(a')^2-(b')^2}E$ with $E$ independent of $H,U$ and $0\le a'\le a=5/(8s_0)<1$. Since $x(z)/z$ is nonincreasing, we have
$$
 t(z)=\frac{z-a x(z)}{\sqrt{1-a^2}}\ \ge\
 (z/z_0)t(z_0).
$$
Use only cells with $t(z_0)>w$ and $z_0>w$ when there are external coordinates. The probability of exceeding $z$ on the positive side is then at most $\bar\Phi(\sqrt{t(z_0)^2-w^2})$. In fact $(z-a'x(z))/\sqrt{1-(a')^2}$ decreases with $a'$ since $x(z)\ge z$, and for $\lambda=|b'|/\sqrt{1-(a')^2}<1$ we have $(t-\lambda w)/\sqrt{1-\lambda^2}\ge\sqrt{t^2-w^2}$. For $\lambda=1$ the positive event is impossible. On the negative side the bound is $\bar\Phi(z_0-w)$ since $a'H\ge0$, $|b'U|\le w$ and the residual standard deviation is at most one.

Let $p$ be one minus $4-c$ times the sum of those two tail bounds, taking $p=1$ directly for $c=4$. Keep only cells with $p>0$. Given $U$, the selected interval for $sH$ has length $dU$. Integrating its density lower bound and using the reflected event proves
$$
 \frac{\Pr(A_{ij})}{2d(c-1)\phi(z_c)}
 \ge G_c=\sum_{[u,w]}\frac{(\phi(u)-\phi(w))\phi(x(z_0))p}{(c-1)\phi(z_c^0)} .
$$

## Certificate

[contract_all.py](contract_all.py) uses cells of width $1/100$ and 128-bit Arb arithmetic at $z_0$ only. The bounds are rounded outward.

| $c$ | Retained cells | $G_c$ exceeds | $2L_c$ is below |
|---:|---:|---:|---:|
| 2 | 65 | 0.01973034 | 0.01857725 |
| 3 | 82 | 0.03502710 | 0.01243053 |
| 4 | 200 | 0.10835332 | 0.00974842 |

Thus $G_c-2L_c>1/1000$ throughout. Insert these constants in (6) and sum over ordered pairs to obtain the claimed inequality. The computation uses Python 3.11 and python-flint 0.9.0. Run `py -3.11 -B contract_all.py` in this directory with assertions enabled.
