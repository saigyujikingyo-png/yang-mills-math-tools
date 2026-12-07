# OM2 — certified original fiber response, including the actual environment

Date: 2026-12-07. Status: PROVED-DRAFT / EXACT-FINITE-CERTIFICATE, finite geometry only.
Dependencies: OM1 exact Haar reduction; original FR3 and CF1 conventions.

## Trigger, retrieval, operation

OM1 evaluated full endpoint moments, but the sharper quantity is `Var(E[S_original|Y])`. A regression approximation is an orthogonal projection onto a smaller subspace and hence yields a **lower**, not an upper, estimate. A polynomial numerator also leaves the fiber denominator M0 unresolved.

We read Johansson, *Numerical integration in arbitrary-precision ball arithmetic*, arXiv:1802.07942v1, §2 (especially the direct box enclosure and bisection steps) and §3.2 (endpoint singularity/tail accounting). The return uses the direct enclosure step with **rational boxes and positive Bessel-series tails**. It does not claim to use Arb, Gaussian quadrature or the paper's complexity guarantee. SciSpace independently located the same paper; its record is discovery metadata, not a proof substitute.

## Exact quotient to be integrated

For either OM1 source h, write `w=v0`, `dH(w)=(2/pi)sqrt(1-w^2)dw`, and

\[
 q_c(w)=\beta^2(c^2+1+2cw),\quad
 z_c(w)=h(w)f(q_c(w)),\quad
 m_c(w)=-4\beta^2(c+w)f'(q_c(w))/f(q_c(w)).
\]

Then, with the actual normalization `Z_c=int z_c dH`,

\[
 I_Y(t)=\frac{\int z_c m_c^2dH}{Z_c}
           -\left(\frac{\int z_c m_cdH}{Z_c}\right)^2,
 \qquad c=5-2t.                                         \tag{OM2.1}
\]

The source is fixed in t. For h=1, the exact mean is `-2 beta a(c beta)`. For the **eleven-face actual 4D two-link conditional**, `h(w)=exp(5 beta w)` and its mean and Z are separately enclosed; no missing environment is normalized away.

## Rational inclusion algorithm

Partition [-1,1] into rational cells [l,u]. Since c>=3, q is increasing in w. Positive coefficients enclose f(q) and f'(q) by their endpoint series/tail bounds. This gives a positive interval for the exact fiber denominator and an interval `[mlo,mhi]` for m. The Haar mass is bounded by cell width times the minimum/maximum of `(2/pi)sqrt(1-w^2)` on that cell. Integer square roots bound every radical. Machin's identity and alternating arctangent series independently enclose pi; no floating library constant is assumed.

For the eleven-face source, positive Taylor series and a geometric remainder enclose exp(5 beta w), using reciprocal intervals for negative arguments. Cell weights `Wlo<=int_cell z dH<=Whi` remain positive. All reductions are rounded outwards to a rational grid with denominator 10^20, avoiding unbounded denominator growth in sums.

Let `[mu_lo,mu_hi]` enclose the actual mean of m, and choose any rational center g (the checker uses the midpoint, rounded down). Then

\[
 I_Y\le Z_{lo}^{-1}\sum_j W_{hi,j}
                  \max_{x\in[m_{lo,j},m_{hi,j}]}(x-g)^2,
                                                               \tag{OM2.2}
\]

and a lower bound subtracts `max_{mu in [mu_lo,mu_hi]}(mu-g)^2` from the analogous lower second moment. Therefore even an inaccurate center cannot create a false upper certificate. No data-fitted conditional expectation is inserted.

A zero lower enclosure means only that the certified interval is wide; it is not an assertion of zero Fisher information. Each stated response sample is a pointwise time value. **These samples alone are not a full-path integral certificate.** Root R10 separately supplies full-path bounds through private controls.

## Actual finite results

The h=1 benchmark uses 256 cells and is recorded in `OM2-CHECKS.json`. At beta=1 the original `X=beta u0` projected-information intervals (one quarter of t-score information) are

| c | I_Y for X |
|---|---:|
| 3 | [0.0026143324,0.0032165214] |
| 4 | [0.0010993694,0.0015767832] |
| 5 | [0.0004743392,0.0008494277] |

The endpoint coarse normalized affinity is at least 0.9913008935, while its common-mixture affinity is in [0.8118224009,0.8244775153]. The actual scalar b remains the OM1 value 0.5738698667… .

### All eleven incident plaquettes retained

`OM2-ENV-CHECKS.json` uses 1024 cells with `h=exp(5 beta w)`.

| beta | full half-Fisher upper from original endpoint moments | actual local-sector b |
|---|---:|---:|
| 1/2 | 0.1994150467 | [0.2253095083,0.2354704996] |
| 1 | 0.2730136662 | [0.5961521162,0.6100238485] |

At beta=1 the certified upper bounds on original **t-score** projected information at c=3,4,5 are 0.0019020041, 0.0009592138 and 0.0005278460. Divide these by four for X-score information. These bounds include the retained V density tilt from all five extra environment plaquettes. They must not be represented as unconditional isotropic-box values: every other link is fixed to I.

## Return to the gate

A real, untruncated positive Wilson conditional now has certified endpoint moments and coarse fiber-response values at beta=1/2 and1, with scalar priors and source kept. This is more than a formal FR3 interface, but it is not the physical coarse law: the observation is a boundary-loop trace in a two-free-link Dirichlet conditional, and the changed face is not a global twist sheet.

The new obstacle is concrete: private integration produces strong normalized overlap, while the local insertion masses remain substantially unequal. OM3 tests the proposed remedy of amplifying such blocks and proves that normalized-information control alone can worsen this scalar imbalance even in original Wilson containers.
