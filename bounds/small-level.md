# One shifted normal in 20, 27 or 43 tests

**Scope.** A single ordinary mean shift can suffice for strict separation from every one-sided global null. We give a finite example with 27 tests and a family with 20 tests at much smaller levels. A two-sided family with 43 tests exceeds its nominal level. The constructions can depend on the level. No minimum dimension is claimed. In particular, none of these results concerns a level of five percent.

The dimensions and targets were suggested by supplied research summaries. The parameters, integrals and conservative finite-level bounds below give checkable versions. The two-sided family is related to the one-factor constructions in [Meng's preprint](https://hexagonmath.org/2612.00070v1).

## 1. Two comparisons

Write $h=q/K$, and denote the upper standard normal tail by $\bar\Phi$. A true one-sided value is $\Phi(X_i)$ with $X_i$ standard normal. A shifted value is $\Phi(Z-\mu)$ with $Z$ standard normal. In the two-sided setting apply $2\bar\Phi(|\cdot|)$ to the corresponding untransformed normal statistics.

For the one-sided global-null supremum one has $s_K(q)\le q+\binom K2q^2$. Here is the argument from the [seven-test note](../review/paper/seven-short.md). For each $i$, set all its negatively correlated neighbours' values to one and then its own value to zero. Write $R_i$ for the new rejection count. Before setting its own value to zero its contribution in the reduced problem is $\mathbf1\{P_i\le hR_i\}/R_i$, by the step-up rule. Conditional on the joint residuals of its retained neighbours after regression on $X_i$, $P_i$ is uniform and $R_i$ is nonincreasing in $P_i$. The event in the numerator is an initial interval of length at most $hr$, where $r$ is the least count there. The mean contribution is at most $h$.

Unless a negatively correlated pair both pass $q$, every rejected index retains all original rejections in its own reduced problem. The sum of these contributions then dominates the global-null rejection indicator. For a negatively correlated pair the chance of both passing $q$ is at most $q^2$, by monotonicity of the conditional probability. A union bound proves the comparison. We do not use this one-sided bound for the two-sided example.

## 2. A finite one-sided witness

Take $K=27$, $q=10^{-6}$, $a=17/25$, $\mu=9$ and independent standard normals $Z,E_1,\ldots,E_{26}$. Set

$$
 X_i=-aZ+\sqrt{1-a^2}\,E_i,\qquad P_{27}=\Phi(Z-9).
$$

The covariance is positive definite. At given $Z=y$ the conditional null CDF at rank $j$ is $\Phi((ay-x_j)/\sqrt{1-a^2})$, with $x_j=-\Phi^{-1}(jh)$. The signal passes that rank if $y\le9-x_j$. Split at all these thresholds and integrate only on $[-2,7]$. Omitted contributions are nonnegative.

[Two evaluations](check_27.py) use the reverse and forward recursions in [the calculation note](calculation.md). One uses complex ball integration on each gate interval. The other uses a 23-node Gaussian rule on each subpanel, with half-width at most one third of the radius $R=1/2$. For a fixed gate the translated Gaussian density bound including the density of $y$ is

$$
 B=\frac1{\sqrt{2\pi}}\exp\left\{\frac{R^2}{2}
          \left(1+\frac{26a^2}{1-a^2}\right)\right\}.
$$

The two [enclosures](logs/shift-27.txt) agree, giving a restricted integral divided by $q$ near $1.0006250544182$. They imply

$$
 \mathrm{FDR}/q>1.00062>1.000351\ge s_{27}(q)/q .
$$

## 3. A family at explicit smaller levels

Use the parameters in this table. All decimal entries are exact.

| Tests $K$ | Tails $\nu$ | $d$ | $b$ | Residual correlation $\rho$ |
|---|---:|---:|---:|---:|
| 20 | 1 | 4.6 | $-4.62$ | $-0.04$ |
| 43 | 2 | 5.25 | $-5.265$ | $-0.018$ |

For **every** $z\ge10^5$ take $n=K-1$ and

$$
 q=\nu K\bar\Phi(z),\quad \sigma=d/z,\quad a=\sqrt{1-\sigma^2},
 \qquad \mu=z+\frac{z+\sigma b}{a}.
$$

Equivalently the levels are $0<q\le\nu K\bar\Phi(10^5)$. Let $Z$ be standard normal, independent of $E$, a standard Gaussian vector with common correlation $\rho$. The null statistics are $X_i=-aZ+\sigma E_i$. The single shifted statistic is $Z-\mu$. The residual eigenvalue $\lambda=1+(n-1)\rho$ is $0.28$ for 20 tests and $0.262$ for 43. The full matrix is positive definite since the transformation from $(E,Z)$ is invertible. True-null correlations $a^2+\sigma^2\rho$ are positive.

We will prove the following inequalities at these finite, exceptionally small levels.

- For $K=20$, $\mathrm{FDR}/q>1.0006>s_{20}(q)/q$.
- For $K=43$, $\mathrm{FDR}/q>1.0001$ in the two-sided model.

## 4. Change of variables and proxy integral

Keep $Z=v(x)=(z+\sigma x)/a$ with $-11\le x\le0$. In the two-sided model also keep $Z=-v(x)$ and reflect $E$ on that half. Contributions from elsewhere may be dropped. Write $M(z)=\phi(z)/\bar\Phi(z)$ and

$$
 w(x)=\frac dK e^{-dx-d^2/2}.
$$

The density in the new coordinate, divided by $K\bar\Phi(z)$, is

$$
 w(x)\frac{M(z)}{az}
       \exp\left\{-\frac{d^2(x+d)^2}{2(z^2-d^2)}\right\}
 \ \ge\ (1-1000/z^2)w(x).
$$

This follows by expanding $v(x)^2$, using $M(z)\ge z$ and $e^{-u}\ge1-u$ for $u\ge0$. Because $q=\nu K\bar\Phi(z)$, use one orientation for $\nu=1$ and their average for $\nu=2$.

Let $x_j=-\Phi^{-1}(j\bar\Phi(z))$ and $\delta_j=(z-x_j)/\sigma$. In the retained orientation the main null decision at rank $j$ is $E_i\le x+\delta_j$. In the two-sided problem the other null tail is treated as an error. On the positive half the signal is negative and passes rank $j$ exactly when $x\le b+a\delta_j$. On the additional negative half the signal always passes rank 1.

Form a proxy by replacing both $\delta_j$ and $a\delta_j$ by $\ell_j=\log(j)/d$, keeping only the main null tail and weighting the score by $w(x)$. Denote its integral on the retained interval by $I_K$. The proxy uses the actual correlated residuals $E$. It is an auxiliary integral whose finite-level error is bounded in the next section.

[The program](check_small.py) uses the Fourier identity for equicorrelated residuals and splits the outer integral at $b+\ell_j$. On each piece the true-coordinate bins translate in the direction of the all-ones vector, an eigenvector with eigenvalue $\lambda$. For a panel centered at $c$ and radius $R$ the analytic absolute bound is $w(c-R)\exp(nR^2/(2\lambda))$. We apply the Taylor estimate from [Section 4 of the calculation note](calculation.md).

| Proxy | Primary and finer-grid values, rounded | Certified range |
|---|---:|---|
| $I_{20}$ | 1.0007428327 | $(1.00070,1.01)$ |
| $I_{43}$ | 1.0001857325 | $(1.00018,1.01)$ |

The frequency pairs $(d_F,N)$ are $(4,48)$ and $(5,60)$. The respective disk radii are $1/2$ and $9/20$. See the [20-test primary](logs/small-20.txt), [20-test finer](logs/small-20-fine.txt), [43-test primary](logs/small-43.txt) and [43-test finer](logs/small-43-fine.txt) enclosures.

## 5. Transfer to the actual level

For $u>0$, integration by parts gives $u<M(u)<u+1/u$. Since $\log j=\int_{x_j}^{z} M(u)du$, we have $x_j^2\ge z^2-2\log j\ge z^2-8$. Monotonicity of the normal hazard gives

$$
 \frac{\ell_j}{1+1/z^2}\le\delta_j\le
     \frac{\ell_j}{\sqrt{1-8/z^2}} .
$$

Here $\ell_K<1$, $|\delta_j-\ell_j|\le10/z^2$, and $|a\delta_j-\ell_j|\le46/z^2$ since $1-a\le d^2/z^2$. We couple the true and proxy decisions using identical residuals. A changed decision can cost at most one in FDP. The following bounds are in units of $q$ before the density factor.

**Null thresholds.** Integrating over a threshold offset $u$ between $\delta_j$ and $\ell_j$ costs at most

$$
 \int_{\mathbb R}w(x)\phi(x+u)\,dx
       =\frac dK e^{du}\le2d.
$$

Indeed $u\le\ell_K+10/z^2$. Summing the segment lengths over $nK$ decisions costs at most $120nK/z^2$.

**Signal gates.** Once the ideal null thresholds are used, changing a gate can affect FDP only if some $E_i\le x+\ell_K$. Over a gate mismatch interval $x+\ell_K<-1$, so $\Phi(x+\ell_K)\le\phi(x+\ell_K)$ and

$$
 w(x)\phi(x+\ell_K)=d\,\phi(x+\ell_K+d)\le6.
$$

Thus the total cost is at most $276nK/z^2$. No independence of the residual coordinates is used in either union bound.

**Additional null tail.** For $\nu=2$ this can occur only if some $E_i\ge (x_K+z+\sigma x)/\sigma\ge z^2/6$ in the retained orientation. The largest rank covers all earlier ranks. Its integrated cost is at most $n\bar\Phi(z^2/6)e^{58}\le z^{-2}$, since $\int_{-11}^0 w\le e^{58}$ and $z\ge10^5$. The last inequality follows from $\bar\Phi(t)\le e^{-t^2/2}$ and monotonicity of $z^2e^{-z^4/72}$ on that range.

Combining the bounds with $I_K<1.01$ gives

$$
 \mathrm{FDR}/q\ge I_K-\frac{396nK+1+1010}{z^2}.
$$

The displayed proxy lower endpoints yield the two stated finite-level margins. For 20 tests, $1+\binom{20}2 q<1.0006$ follows already from $q\le20e^{-10^{10}/2}$. This completes the one-sided comparison. For 43 tests we claim only a violation of nominal control here.
