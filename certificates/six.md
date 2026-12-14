# Six tests at five percent

**One-sided Gaussian model.** Let $f_{n,6}(q)$ denote the supremum of the false discovery rate over configurations with exactly $n$ true nulls. Write $m_6=\max_{0\le n<6} f_{n,6}$ and $s_6=f_{6,6}$. The two suprema may use different correlation matrices. At $Q=1/20$ we obtain
$$
\begin{aligned}
0.05000674928594084519411997 &< m_6(Q)=f_{4,6}(Q)\\
 &\le 0.05005 < 0.05014534687 < s_6(Q).
\end{aligned}
$$
Thus the worst mixed configuration has four true nulls in the sense of suprema. Both sides can exceed the nominal level. We do not locate either exact supremum.

## A comparison with one fixed all-null law

Take all six marginally standard normal with common correlation $-0.136414$. This is positive definite since $1+5(-0.136414)>0$. The all-null rejection probability is enclosed by
$$
 (0.05014534687120033159,\ 0.05014534687120033161).
$$
See the [Hermite expansion](dawn/audit/hermite.md), [program](dawn/audit/hermite.py), [log](dawn/audit/hermite.txt) and [earlier independent calculation](../bounds/six-null.md). Its lower endpoint is sufficient. Its upper endpoint applies only to this particular matrix.

Here are the mixed upper bounds needed to complete the comparison.

|True nulls|Bound at $Q$|Proof input|
|---:|---:|---|
|0|0|There are no true nulls to reject.|
|1 or 2|$\le 49Q/60$|Sum the reciprocal ranks over the six uniform bins of each true null.|
|3|$<Q$|[Three-null bound](../bounds/six-three.md) with [new interval check](logs/three-band.txt).|
|4|$\le1001/20000$|The six revised goals below and the unchanged branches.|
|5|$<47989/960000$|[Grouped and separated cases](dawn/n5/proof.md), [strict comparison](dawn/n5/strict.md), [final tightening](dawn/n5/stronger.md).|

For example, with two true nulls the harmonic calculation gives $(2/6)(1+1/2+\cdots+1/6)=49/60$ times the nominal level. The five-null proof uses a different set of tables from the four-null proof. In particular the five-null comparison cannot be obtained by adding a true null to a four-null configuration.

## What changed in the four-null upper bound

The [base proof](dawn/n4/proof.md), the [first revision](dawn/n4/sharp.md) and the [received central improvement](dawn/n4/center.md) are retained. The last gives $180223/3600000=0.0500619444\ldots$. We change six continuous upper goals. The finite prices, Gaussian enclosures, integer rounding direction, coverage of the angles and all other goals stay the same.

For each signal let $c_s$ be the probability it fails the rank-$s$ cutoff. Since its function is nondecreasing, the failure event is a lower half-line in the reversed latent coordinate, up to a set of probability zero. In units of $1/120000$ the rank-three cutoff $c_3$ lies in one of
$$
 A=[0,2400],\qquad B=[2400,5000],\qquad C=[5000,120000].
$$
If the left endpoint is $l$, then $120000c_2\in[l,120000]$. Exchange the two signals to get six cases. A boundary can use either case. There are two gate terms after averaging within a common class and four otherwise.

For the four true directions put $t_{ij}=\arccos(\rho_{ij})/\pi$. If every $32t_{ij}\ge4$, use the unlabelled comparison, equation (6) of the base proof. Otherwise mark a shortest pair and the other pair. The [geometric split](dawn/n4/proof.md) first allows two short pairs and the two types of triple clusters. In the remainder the other pair has length at least $4/32$ and every cross edge at least $2/32$. Use the paired comparison, equation (11). This covers degenerate correlations by closed inequalities.

### Replacement rows

The columns are the trivariate truth goal and the ordered gate goals in equation (6). Their sum is divided by $120\cdot60000=7200000$. These are integer upper targets used by the continuous verifier.

|Class|Truth|Gate 1|Gate 2|Gate 3|Gate 4|Total|
|---|---:|---:|---:|---:|---:|---:|
|AA|241497|2912|115951|—|—|360360|
|BB|301050|22669|36641|—|—|360360|
|CC|305343|16206|38811|—|—|360360|
|AB|268516|12302|41715|552|37275|360360|
|AC|281398|25115|33227|3216|17404|360360|
|BC|301937|10398|17126|29501|1398|360360|

For AA, CC, BC, AB and AC subtract 36 from the received truth targets. For BB retain the truth goal 301050 and the second gate 36641. Lower the first gate from 22755 to 22669. This last check uses the entire original list of 173 nodes for that gate. The entry in the kernel is twice the displayed bound, as in the common-class formula.

[sharpen.py](sharpen.py) selects the rows from [center.py](dawn/n4/center.py) and [sharp.py](dawn/n4/sharp.py). It regenerates the common tables, verifies their SHA-256 digests, then passes the lower targets to the same continuous kernels. Each output is checked for the required rows, domains, subdivisions and final inequalities. A second run reproduced the same mathematical results.

|Run|Changed rows|Boxes visited|Finest mesh denominator|
|---|---|---:|---:|
|[a](logs/sharpen-a.txt)|AA, CC, BC truth|534386|2048|
|[b](logs/sharpen-b.txt)|AB, AC truth|957729|8192|
|[gate](logs/sharpen-gate.txt)|First BB gate|1869273|8192|

The [aggregation check](logs/sharpen-audit.txt) verifies each sum and retains the baseline audits. All totals give $360360/7200000=1001/20000$. The unchanged branches have the following upper bounds.

|Branch|Bound|
|---|---:|
|[Paired comparison](dawn/n4/center.md)|$216000/4320000$|
|[Two short pairs, refined gates](dawn/n4/logs/duoprice.txt)|$503818410302543/10066329600000000$|
|[Triple cluster](night/finite6/trio/proof.md)|$377684062848017/7549747200000000$|
|[Additional triple intervals](night/finite6/regular/proof.md)|$589889597509/11796480000000$|

Each is strictly below $1001/20000$. Thus this is a uniform upper bound for four true nulls. In particular the difference between the global-null and mixed suprema exceeds $0.00009534687$, or $0.009534687$ percentage points.

### A finite check with the labels restored

The pricing steps exploit exchangeability of the pointwise inequalities within classes. To check the labels separately, [labels.py](labels.py) recomputes the BH last rank on all $7^6=117649$ six-tuples of bin indices, including ties. It tests six unlabelled truth tables, six paired tables and twenty grouped five-null tables. These give [3,764,768 inequalities](logs/labels.txt). The Gaussian integration and the separate geometry bounds are still needed.

## A mixed value strictly above the nominal level

Take standard normals $X,Y$ with correlation $\rho=-465724564989442865/10^{18}$, put $U=\Phi(X)$, $V=\Phi(Y)$, $h=1/120$, and form
$$
 (U,U,V,V,a(U),a(V)),\qquad
 a(u)=\begin{cases}1&u\le2h,\\4h&u>2h.\end{cases}
$$
The first four coordinates are true nulls. The last two functions are nondecreasing in $-X$ and $-Y$, respectively. In particular this is an admissible singular Gaussian construction. The [received lower bound](dawn/n4/lower.md) uses a Hermite expansion. We obtain a separate enclosure by integrating the bivariate normal density in the correlation parameter.

Partition both uniform axes at $0,h,2h,\ldots,6h,1$. The rank and error count are constant on each of 49 cells up to zero-probability boundaries. For an interior corner $(u,v)$ put $x=\Phi^{-1}(u)$, $y=\Phi^{-1}(v)$. Its cumulative mass equals
$$
 uv-\int_\rho^0 \frac{\exp[-(x^2-2txy+y^2)/(2(1-t^2))]}
 {2\pi\sqrt{1-t^2}}\,dt .
$$
Indeed the derivative in $t$ of the joint density equals its mixed spatial derivative. Integrating over the lower rectangle proves the identity. Corners at 0 or 1 use the margins directly.

On each panel of half-width $b$ integrate the Taylor polynomial through degree $d-1$ at its midpoint. If $M_d$ bounds the absolute coefficient of order $d$ on the whole panel, Taylor's theorem gives an integrated remainder at most $2M_db^{d+1}/(d+1)$. The [program](rectangles.py) encloses the coefficient using a power series whose constant term is a ball covering the panel. It evaluates both $(16,28,192)$ and $(23,34,256)$ for the number of panels, remainder order and working bits. The 49 enclosures overlap cell by cell, have positive lower endpoints and include the required marginal sums.

Taking rectangle differences and weighting each cell by the actual false discovery proportion gives
$$
 0.05000674928594084519411997 < \mathrm{FDR}
 < 0.05000674928594084519411998 .
$$
See the [two numerical enclosures](logs/rectangles.txt) and the [interactive grid](six-demo.html). At independence of $X,Y$ the same step functions give exactly $2671/54000$. The display uses rounded numbers. Only the enclosures are used for the strict inequality.

## Scope

The [interval proof](wider.md) propagates this central bound. The [high-level comparison](dawn/high/proof.md) starts at $q=0.6235$. A separate [small-level argument](night/small6.md) with a [limiting reduction](night/limit6.md) gives an existence statement without a numerical cutoff. The [all-level duplicate-pair result](../pairs/all-levels.md) concerns a restricted four-null family. None of these implies the unrestricted comparison for every $q$.
