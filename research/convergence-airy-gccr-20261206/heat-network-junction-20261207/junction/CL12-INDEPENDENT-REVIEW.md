# Scoped independent-task review of CL1 and CL2

Reviewer: `/root/heat_junction_round`; date 2026-12-07.  
Reviewed documents: `heat-clock-round/CL1-ACTUAL-LONG-CLOCKS.md` and `CL2-CLOCK-WINDOW.md`, as actually read in this session.  
**Outcome: REVIEWED-DRAFT within the stated inherited hypotheses.** This is a separate internal agent task, not Fable, an external model session, or a Lean replay. It adds **zero** ETD cycles.

## Scope that remains conditional

The review checks the new logical consequences of the ETD11 specified-set corrected-face estimate and the ETD17 positive heat augmentation. It does not independently reprove ETD11's bound, change its admitted rectangular dyadic/site-reflection geometry, or extend it from the actual untilted coordinate-subspace twist average to arbitrary fixed labels, arbitrary sources, or boundary-conditioned ensembles. CL1 states those restrictions correctly.

## CL1.1: posterior tail — passes

Under the even clock law, \(m=\mathbb E B_T=\tanh(\beta w)\) and the corrected-positive posterior is tilted by \((1+B_T)/(1+m)\). Hence

\[
\mathbb E_+B_T=\frac{m+\mathbb E B_T^2}{1+m}\ge m,
\]

using \(\mathbb E B_T^2\ge m^2\). On \(T\ge s\), monotonicity of the envelope gives \(1-B_T\ge1-R(s)\). Consequently

\[
(1-R(s))\Pr_+(T\ge s)\le\mathbb E_+(1-B_T)\le1-m.
\]

The direction of each inequality is correct. A nonnegative source independent of the clocks preserves this conditional statement after all original links and labels are fixed. It does not preserve the unconditional ETD11 tail for free. The document's Hölder transfer prices the latter correctly.

## CL1.2–1.3: joint probability and connected supports — pass

Conditional clock independence is available in the augmented law even though plaquette holonomies are correlated. Expanding \(\prod_{p\in S}(1_{\rm bad}(p)+u)\), then using the inherited specified-set tail on each selected subset, gives exactly \((p+u)^{|S|}\). No FKG or unconditional independence is needed.

The plaquette adjacency degree is at most \(4(6-1)=20\). Rooted ordered spanning trees give at most \(80^{k-1}\) connected size-\(k\) supports containing a root. A component of size at least \(k\) contains one such support, so the union over roots is legitimate. Under the stipulated tuning, the exponent is \((2bk/9)-4\); the current CL1 choice \(k=50\) satisfies it. Fixed component size implies physical diameter \(O(a)\), not a bounded total number of exceptions.

## CL2.1: heat normalization and antipodal images — pass

With the unit \(S^3\), probability Haar, generator \(\Delta/2\), the coefficient is exactly
\(C_t=\sqrt{\pi/2}\,e^{t/2}t^{-3/2}\). At zero the derivative of the image numerator gives

\[
1+2\sum_{k\ge1}(1-4\pi^2k^2/t)e^{-2\pi^2k^2/t}.
\]

At \(\pi\), the derivative of \(\sin\theta\) is \(-1\), which reverses the numerator derivative and produces the positive factor

\[
2\sum_{k\ge0}((2k+1)^2\pi^2/t-1)e^{-(2k+1)^2\pi^2/(2t)}.
\]

Thus the stated endpoint signs are correct. For \(t\le1\) the nonzero zero-endpoint corrections are negative and the antipodal summands are positive. Radial monotonicity gives the extremal envelope at \(0,\pi\), and
\(1-R(t)=2H_t(\pi)/(H_t(0)+H_t(\pi))\ge H_t(\pi)/H_t(0)\).
The weaker lower bound \(2e^{-\pi^2/(2t)}\) follows with room to spare.

## CL2.2: microscopic window and component threshold — pass

For \(s=4\pi^2/\beta\), \(\delta=5/6\), \(\beta\ge4\pi^2\), the posterior exponent is

\[
-2\beta(1-\delta)+\frac{\pi^2}{2s}
=-\frac\beta3+\frac\beta8=-\frac{5\beta}{24}.
\]

The bad-face exponent is \(-\beta\delta/4=-5\beta/24\), so both pieces have the same rate. For \(k=64\), \((5bk/24)-4>0\). The inherited small-clock union exponent is \(20b-4>0\). The resulting statement is correctly about a microscopic interval away from small exceptional components; it does not make deletion of these components free, prove a polymer activity bound, or yield a sectorwise estimate after division by a small class partition function.

## Independent executable evidence

`review_cl12.py` independently reconstructs the image formulas and compares them with rational character sums equipped with the exact full-tail bound at four times \(t=-2\log q\), \(q\in\{1/2,3/4,7/8,15/16\}\). Both endpoint image values lie inside their whole-character reference intervals at the working precision. The image evaluations are **NUMERICAL-DIAGNOSTIC**, not interval arithmetic.

Using the classical rational upper bound \(\pi<355/113\), the executable also computes exact positive rational lower bounds on the three refinement exponents:

| Exponent | Exact lower bound |
|---|---:|
| CL1, \(k=50\) | \(17408/136107\) |
| CL2, \(k=64\) | \(216292/226845\) |
| Small-clock union | \(259376/75615\) |

No correction to CL1 or CL2 is required by this scoped review. Physical `P1-POSITIVE-HEAT-NETWORK`, P2, and P3 remain OPEN.
