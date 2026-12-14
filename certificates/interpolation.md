# Independent interpolation for four true nulls among five tests

**Result.** In the one-sided model,
$$
 s_5(q)-f_{4,5}(q) \ \ge\
 \max(0.000030,\ 0.000060 q)
 \qquad(0.05\le q\le0.614).
$$
This additional check uses the integer trivariate price tables and their angular endpoint bounds from the [five-test middle proof](night/mid/theory.md). It recomputes the cost of passing between endpoints and increases the all-null lower bound on the first 25 intervals. In particular it does not require the original interpolator's computed errors. The proof addresses four true nulls only. For the other counts see [the full five-test comparison](five-gap.md).

## What the endpoint inequalities give

Let $l,r$ be the left and right levels of one of the 79 intervals. Fix a model at $q=(1-u)l+ur$. Use its geometry and cutoff class to select a row as in the [original partition](night/mid/theory.md). Keep the directions fixed while moving the bin boundaries affinely in probability. Each row majorizes the false discovery proportion by sums of trivariate prices divided by $S=24000$. Repeated terms in each group are averaged. The [labelled check](night/audit/middle.txt) covers the allowable signal states. At an endpoint $e$ a price expectation is bounded by $(e/5)g_{je}$, by the [angular argument](night/mid/angles.md) and its [record](night/mid/audit.log).

Write $B_j$ for an upper bound on the excess of a price expectation above its endpoint chord. An upper bound for the mixed expectation for this row is the chord through
$$
 U_e=\frac{(e/5)\sum_j g_{je}+\sum_j B_j}{24000},
 \qquad e=l,r.
$$
The row can be different for every model and level. Its chord is used only as an envelope for that row. All rows have the same strict numerical comparison below.

## Bounds for the curvature of a price

For two affine boundary probabilities $p(t),b(t)$, set $x=\Phi^{-1}(p)$, $y=\Phi^{-1}(b)$, $v=p'/\phi(x)$, $w=b'/\phi(y)$. In a positive definite three-coordinate law, differentiating the probability faces twice gives the contribution of this threshold pair to the second derivative of the expected price $C$ as
$$
 \phi_2(x,y;\rho)\{2vw-\rho(v^2+w^2)\}
 \mathbb E[\Delta_{12} C\mid X_1=x,X_2=y].
$$
Indeed, moving the first face shifts the second conditional threshold by $w-\rho v$ in residual coordinates. Interchanging the faces gives the other term. Here $\Delta_{12}C$ is the discrete mixed difference of the price over the four adjacent bins, with the third bin left free. This is equation (1) of the [continuous-level proof](night/mid/theory.md).

Put $\lambda=\sqrt{(1-\rho)/(1+\rho)}$. The factor before the conditional expectation is the difference of two nonnegative terms. The first is
$$
 H=\frac{\lambda(v+w)^2}{4\pi}
 \exp\left(-\frac{x^2+y^2}{4}
 -\frac{\lambda^2(x+y)^2}{8}
 -\frac{(x-y)^2}{8\lambda^2}\right).
$$
The second uses $1-b,-y,-w,1/\lambda$ in place of $b,y,w,\lambda$. The chord error for a function $F$ equals $-\int_0^1 G(u,t)F''(t)\,dt$, where
$$
 G(u,t)=\min(u,t)\{1-\max(u,t)\}.
$$
For the first term charge the maximum negative mixed difference in absolute value, or zero if all are nonnegative. For the second term charge the maximum positive difference or zero. [five_transfer.py](five_transfer.py) forms both differences by successive integer array differences with no symmetry reduction of the three array axes.

### Step majorants for the Green integral

If $\lambda\le T$, then an upper bound for the portion of $4\pi H$ remaining after removing $\lambda e^{-\lambda^2(x+y)^2/8}$ is
$$
 g=(v+w)^2 \exp\left(-\frac{x^2+y^2}{4}
                  -\frac{(x-y)^2}{8T^2}\right).
$$
Omit the last term if $T=\infty$. The upper angle $\theta$ in units of $\pi$ gives $T=\tan(\pi\theta/2)$. For the reflected term replace the angle upper bound by one minus the original lower bound. True triples in mode U have every edge at least the cut, while helper triples retain only the distinguished edge restriction. In modes M and P the near or far designated edge carries the restriction. The shapes follow the original three geometry cases.

Use $n$ equal panels of $[0,1]$. Enclose the quantiles by their endpoint hulls, and enclose each velocity using the extreme squared quantiles on the panel. The remaining factor is at most $T$ whenever finite. On any panel where $p+b-1$ stays nonzero it is also at most $2/(\sqrt e |x+y|)$. A positive lower bound on $|x+y|$ comes from the larger of the interval minimum and $\sqrt{2\pi}\min|p+b-1|$ on the panel. The latter follows from the Lipschitz bound for $\Phi$. Take the smaller applicable upper bound. Round each resulting bound on $H$ up to an integer $b_j$ in units $1/M$ with $M=10^{18}$.

The new step is to integrate this nonconstant envelope. For $B(t)=b_j/M$ on panel $j$ put $W(u)=\int_0^1 G(u,t) B(t)\,dt$. It satisfies $W''=-B$ on each open panel, $W(0)=W(1)=0$, and has continuous first derivative. Store $V=2n^3 M W$ and $D=2n^2 M W'$ at the left endpoint of each panel. Initially
$$
 V=0,\qquad D=\sum_{j=0}^{n-1}(2n-2j-1)b_j.
$$
For the current panel the right endpoint is obtained by simultaneous updates
$$
 (V,D)\longmapsto(V+D-nb_j,\ D-2nb_j).
$$
When $0<D<2nb_j$, the interior maximum in the value scale is $V+D^2/(4nb_j)$. Round that candidate up, include both endpoints and take the largest over all panels. The terminal integer $V$ must return exactly to zero. This calculation uses exact integer arithmetic after rounding the panel bounds.

### Crossings at zero

Write $A=p(0)+b(0)-1$ and $B=p(1)+b(1)-1$. If both are zero, then $v+w=0$ identically. Otherwise if $AB\le0$, the crossing may prevent a uniform bound on $\lambda$-weighted density on one panel. Using $G\le1/4$ and
$$
 \int_0^1\lambda \exp\{-\pi\lambda^2(A+t(B-A))^2/4\}\,dt
 \le 2/|A-B|
$$
gives the alternative charge $\max g/(8\pi|A-B|)$. When a single endpoint is zero use also $\int G(u,t)/t\,dt=-u\log u\le1/e$, or its reflection, giving $\max g/(2\pi\sqrt{2\pi}\,e^{3/2}|A-B|)$. Use the smallest valid charge, including the step majorant when it covers every panel. Summing over threshold pairs yields each $B_j$. The established closed angular covers and continuity of the cell probabilities handle singular laws.

## Rechecking the all-null chords

The first all-null model uses two copies of one Gaussian direction and three of another, with the row-independent correlation $\rho\le0$ specified for that interval. Write $C_\rho$ for their uniform lower rectangle probability. Its rejection probability is
$$
 L(q)=q+C_\rho(q,q)-C_\rho(2q/5,q)-C_\rho(3q/5,q).
$$
At correlation zero the three rectangle terms cancel. For $\rho>-1$, [five_transfer.py](five_transfer.py) integrates their combined derivative in $s=-\rho$ by real Taylor series. At corner quantiles $x,y$ the density for correlation $-s$ equals
$$
 \frac{\exp\{-(x+y)^2/[4(1-s)]-(x-y)^2/[4(1+s)]\}}
      {2\pi\sqrt{1-s^2}}.
$$
Use the two off-diagonal densities minus the diagonal density. Halve the remaining distance to one until reaching the requested $s$, subdividing each segment. Enclose the Taylor coefficient of order $d$ on the full subpanel of radius $b$, and add $2b^{d+1}/(d+1)$ times its absolute upper bound as remainder. At $\rho=-1$, use $C_{-1}(a,b)=(a+b-1)_+$ directly.

For nonpositive correlation the two off-diagonal terms are convex in level by the two-face formula with positive speeds. Their negatives lie above their chords. For the diagonal subtract an error of $(r-l)^2/8$ times an upper bound on
$$
 2\sqrt{(1-\rho)/(1+\rho)}\,
 \exp\{\rho(\Phi^{-1}(q))^2/(1+\rho)\}.
$$
For $\rho=-1$ the diagonal is affine on the supplied intervals, which lie above $1/2$. This gives a common lower chord $C_*(q)$ for all 3,980 mixed rows across their respective bands. The [12-panel result](logs/five-transfer.txt) and [24-panel result](logs/five-transfer-fine.txt) separately recover the previous strict comparison.

## A stronger benchmark on the first 25 intervals

For $0.05\le q\le0.205$ also take five true coordinates with common correlation $r_0=-1/6$. This is positive definite. Let $J(q)$ be their rejection probability. The [Hermite recurrence](dawn/audit/hermite.md) applies with $n=5$, $D=5/7$ and truncation order 70. The error bound is $(5/7)^{71}/\sqrt{1-(5/7)^2}$. [five_lift.py](five_lift.py) evaluates the [same recurrence](dawn/audit/hermite.py) at the mesh nodes.

**Curvature bound.** We claim $|J''(q)|<270$. Apply the two-face identity to the monotone rejection indicator and sum over pairs of coordinates and five thresholds on each axis. The remaining three coordinates are conditioned on the two faces. The mixed difference has absolute value at most one because the indicator is monotone. All marginal cutoffs $x_k=\Phi^{-1}(kq/5)$ are negative. For this negative correlation,
$$
 \phi_2(x_k,x_j;r_0)
 \le \phi(x_k)\phi(x_j)/\sqrt{1-r_0^2}.
$$
The speeds $v_k=k/(5\phi(x_k))$ are nondecreasing in $k$ by the Mills integral. As $\phi(x_k)$ also increases, $1/5\le v_k/v_j\le5$. Consequently
$$
 |J''|\le
 \binom52\frac{(\sum_{k=1}^5 k)^2}{25}
 \frac{2+(5+1/5)/6}{\sqrt{1-1/36}} <270.
$$
For mesh width $h$, $J-C_*$ lies above its mesh chord minus $270h^2/8$. Take the smallest of the enclosed node differences minus this error in each of the first 25 bands. Add that positive amount to the old lower chord there. The benchmark may vary between bands, since $s_5$ is a pointwise supremum.

## Final margins

Compare the two endpoint values of the lower chord with each $U_e$. A lower bound for the difference at both endpoints holds throughout by affine interpolation. A lower bound for the difference divided by the level also holds throughout, by subtracting that multiple of the level at both endpoints.

|Run|Green panels|Equicorrelation mesh|Absolute lower bound|Relative lower bound|
|---|---:|---:|---:|---:|
|[First](logs/five-lift.txt)|18|0.0002|0.000030354523|0.000062178844|
|[Refined](logs/five-lift-fine.txt)|24|0.0001|0.000030680462|0.000062183882|

The first pass uses six Taylor subpanels per dyadic segment with remainder order 16 and 160-bit arithmetic. The refinement uses nine, order 20 and 224 bits. The equicorrelation recurrence uses 384 bits. The weaker constants in the statement work for both runs. The result depends on the pointwise price and angular proofs and is independent of the optimizer used to choose those prices.
