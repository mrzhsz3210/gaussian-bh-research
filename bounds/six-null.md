# Six true nulls at a nominal level of five percent

**Question.** At $K=6$ and $q=1/20$, how high can the global-null rejection probability be? We give two lower bounds for its supremum $s_6(q)$. The corresponding statement about the worst mixed configuration needs an upper bound and is a separate problem.

## 1. Two nearby inputs

Let $P_i=\Phi(X_i)$, where the six $X_i$ are jointly normal, centered, standardized and equicorrelated. Compare the decimal correlations $-0.1364$ and $-0.136414$ in the supplied progress materials, as exact rationals. The eigenvalues are $1+5\rho$ and $1-\rho$ with multiplicities one and five, so both matrices are positive definite.

The event is that at least one sorted value $P_{(j)}$ is at most $j/120$. On this event every discovery is false. Write $p(\rho)$ for its probability. The [calculation](check_six_null.py) gives the open enclosures

| Correlation | Lower endpoint | Upper endpoint |
|---|---:|---:|
| $-341/2500$ | 0.050145346870187792 | 0.050145346870187793 |
| $-68207/500000$ | 0.050145346871200331 | 0.050145346871200332 |

In particular $s_6(0.05)\ge p(-0.136414)>0.05014534$. The larger of these two values is a feasible benchmark. We have no optimality argument for either correlation.

## 2. Two discretizations, two event calculations

Use [the Fourier calculation](calculation.md) with $n=L=6$, no signals, $\beta^2=-\rho/(1+5\rho)$ and $\gamma^2=1+6\beta^2$. Put $a_j=\Phi^{-1}(j/120)/\sqrt{1-\rho}$. At frequency $t$, take $M=e^{-\beta^2t^2/2}$ and $F_j=M\Phi(a_j-i\beta t)$. For the remaining $6-k$ entries, the complex mass with no later crossing is

$$
 H_6=1,\qquad H_k=M^{6-k}-\sum_{j=k+1}^6
       \binom{6-k}{j-k}F_j^{j-k}H_j .
$$

The crossing mass is $M^6-H_0$. For a second route, assign each of six labels to one of the seven decision bins. Count the $7^6=117649$ assignments by their bin multiplicities, retaining only the 100842 that cross. Evaluate that polynomial in the seven consecutive differences of $(0,F_1,\ldots,F_6,M)$. The two calculations are checked for overlap at every retained frequency.

The grid of spacing $1/5$ through index 55 uses the recurrence at 208 bits. The grid of spacing $1/6$ through index 72 uses the enumerated polynomial at 256 bits. Both include the bounds for the extra Fourier shifts and the missing frequency tail. Each enclosure separately implies its row of decimal inequalities. The [run log](logs/six-null.txt) gives the balls before decimal rounding.

## 3. A simultaneous lower bound near 5%

For the second matrix let $p(q)$ be its global-null probability at a varying level. The same calculation yields

$$
 p(q)>q+0.000144\qquad(0.049900\le q\le0.050117).
$$

The rejection event increases with the level at a fixed sample. On a closed panel $[l,r]$, $p(q)-q\ge p(l)-r$. In [the interval checker](check_six_band.py), divide the specified range first into 512 and then into 640 equal rational panels. Use the same recurrence with $a_j=\Phi^{-1}(jl/6)/\sqrt{1-\rho}$ at the left end. The 512-panel run uses $(d,N)=(5,55)$ and the 640-panel run $(6,72)$. Both use 160-bit balls, including the Fourier errors. The least of these left-to-right differences exceeds 0.00014426 on the first grid and 0.00014435 on the second. See the [two complete sweeps](logs/six-band.txt).

## 4. What is still missing

The supplied summary gives a mixed upper bound of $5.006195\%$ for four true nulls among six, and a different one for five true nulls. No underlying mixed-case certificates for those numbers were accessible in this review. For scale, subtracting the displayed $5.006195\%$ from our second benchmark gives about $0.0083396871$ percentage points. Rounding this to $0.00834$ is reasonable. A strict gap greater than $0.00834$ does not follow from those displayed numbers alone.

The interval calculation supplies only the global-null half of the proposed comparison. It does not determine the least dimension for separation in the one-sided problem. In particular, a mixed FDR slightly above the nominal $q$ may still be below this global-null example.
