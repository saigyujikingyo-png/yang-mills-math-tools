# Scoped cold review: ETD18 R1–R7 and the six-face/handle interfaces

**Date:** 2026-12-07. **Reviewer task:** `/root/heat_junction_round`.  
**Manuscript read:** `research/convergence-airy-gccr-20261206/ETD18-CORRELATED-HEAT-TOPOLOGY.md` at **`346b0158220f15e48ed8246cf59df50ad5aeee96`**. Its own frozen research baseline remains `7de8affd7c2d737a21c5365babd26f9e0e21b5d0`.  
**Outcome:** R1–R7 are **REVIEWED-DRAFT within their stated algebraic and source scopes**. No mandatory algebra correction was identified. The guards below are essential to subsequent composition.  
**Count:** zero new ETD cycles. No external source retrieval, Fable session, Monte Carlo, or Lean run was performed. The author's ZIP was not obtained; its claimed checks were **not replayed**. The small independent manuscript checks listed below are a different artifact.

## 1. Algebra checked

| Item | Outcome and exact scope |
|---|---|
| R1 STAR-HEAT | Pass. Reorienting central heat factors gives the complete six-factor integral. With `x=a1^-1 u`, the five relative targets have joint density of `(X1 X2,...,X1 X6)`. Its normalization uses independent target Haar reference only; it is not the actual retained-link law. |
| R2 STAR-CASIMIR | Pass. The independent leaf heat multipliers are scalar; the common root produces the diagonal tensor Casimir. `b_i^-1 b_j=Xi^-1 Xj` and its stated fundamental expectation are exact. Sending the root time to infinity leaves diagonal-singlet correlations. |
| R3 HEAT-COV | Pass. Positive-semidefinite covariance gives a Haar-preserving positive convolution diffusion. The independent-coordinate Casimirs commute with the correlated generator, which justifies the **joint** covariance splitting. Rank-one feasibility and the overlap eigenvalues `0,s,3s` are correct. Separate overlapping noises must not be factored without a commutation argument. |
| R4 OVERLAP-CAS | Pass. The commuting `13`-first coupling calculation gives the displayed exact minimum and `C_min>=4 max j_i`; the sharp nonzero bottom of **C** is `3`, so the heat generator's corresponding gap is `3/2`. The all-irrep density bound and the stated `<.026` estimate at `s=10` are valid for this auxiliary generator. |
| R5 OVERLAP-HAAR | Pass. Both projections survive only at equal spins. Their singlet overlap has norm `1/d`; hence `(P12 P23)^m` has rank `d` and norm `d^-(2m-1)`. The Fourier trace bound is `d^(5-2m)`. Five pairs give the full-tail bound `3/64`. These are ten genuine Haar averages, not short heat steps. |
| R6 HAND-2LINK | Pass. The actual adjacent-link normal form retains all eleven faces. The exact target actions have opposite handedness on the shared output and commute. The same-left R4 Lie bracket does not arise from these two actual root actions. |
| R7 CARRIER-NODESCENT | Pass. Inserting at a hidden middle factor acts through its prefix transporter. The two factorizations with the same output `C=I` produce `B` and `-B`, so there is no pointwise deterministic action on the displayed coarse carrier. A conditional stochastic kernel remains possible and must use the actual hidden law. |

For R4, direct algebra confirms

\[
C_{12}+C_{23}=C_{123}+C_2+C_1+C_3-C_{13}.
\]

At intermediate spin \(k\), the minimizing total spin is \(|k-j_2|\). The resulting piecewise-affine expression has slopes \(-2j_2-2\) and \(-2j_2\), so its minimum is attained at \(k=j_1+j_3\). This independently reproduces the manuscript's formula, rather than relying on its reported spectral tests.

## 2. R6 handedness: the change of variables is correct

For \(u=a_1X\), \(v=b_1Y\), and \(C=a_1^{-1}cb_1\),

\[
vu^{-1}c=b_1(YX^{-1}C)b_1^{-1}.
\]

Centrality therefore gives the claimed relative shared factor. The carrier can first be generated as \(C=XY^{-1}Z_0\), and then rewritten exactly as the manuscript's

\[
C=XZY^{-1},\qquad Z=Y^{-1}Z_0Y,
\]

where centrality of the independent \(Z_0\) law ensures that \(Z\) remains independent of \(Y\) and the other noises. The root actions are exactly

\[
T_g:(A,B,C)\mapsto(gA,B,gC),\qquad
S_h:(A,B,C)\mapsto(A,hB,Ch^{-1}).
\]

Their commutation is an identity on all outputs, not merely on the shared trace. Sources depending on either private link invalidate the source-free independent-noise interpretation unless their full factor is retained, as R6 already states.

## 3. Interfaces with HJ1–HJ3 and HH3

**HJ1/R1–R2 are equivalent descriptions of one kernel, not competing approximations.** HJ1 keeps six terminals and their invariant projector; R1 anchors one terminal and R2 diagonalizes the common noise on the five relative outputs. When mapping the original six signs to the relative coordinates, retain

\[
\sigma_i^{\rm relative}=\sigma_1\sigma_i,\qquad i=2,\ldots,6.
\]

Do not drop a label-dependent exterior scalar or an internal source when removing this anchor. HJ1's auxiliary endpoint cumulants are still not coefficients of a bare log-kernel action.

**HJ2 is compatible with all of R1–R5.** Exact positive convolution carriers and an abstract mixing mechanism do not imply enough available heat or an affordable class scalar. The coherent six-face conditional ratio remains exponentially small at clocks of order \(\beta^{-1}\). R3 charges the actual covariance budget, while R4's large-time estimate and R5's Haar projections need additional input.

**HJ3 is a conditional integration change, not a descended gauge action.** Its \(O(4)\) map is chosen from the fully retained six boundary centers and transforms the original source through \(\Xi_O\). It may depend on a transporter that disappears in a later coarse observation. HJ3's true common-law average remains legitimate; replacing it by a deterministic source-free action on a smaller carrier would violate R7. Multi-link assembly must pay every transformed side factor and preserve the marked scalar.

**R6 does not refute HH3's conjugation channel, but blocks a free identification with it.** Setting the same parameter in the two commuting root actions gives

\[
T_gS_g:(A,B,C)\mapsto(gA,gB,gCg^{-1}).
\]

Thus it conjugates the shared output **and changes both families of side outputs**. Retaining or conditioning on those outputs generally changes the law of \(g\). This does not supply the independent central heat arm, central second-arm law, and actual source-compatible channel estimate required by HH3. A genuine retained transporter loop or a paid conditional comparison can still provide such a channel; handedness alone does not do so.

The R4 overlapping-action gap, HH3's conjugation-channel nonscalar rate, and a physical transfer-matrix gap are three different objects. No spectrum or clock is transferred between them without the corresponding carrier/source identification.

## 4. Independent manuscript checks and publication boundary

`etd18_r1_r7_review_checks.py` was newly written for this review and executed successfully. It verifies:

- 48 exact rational-quaternion instances of R6's relative-coordinate identity, central-noise rewrite, and opposite-handed commutation;
- R7's exact hidden-prefix counterexample, including identical noisy side outputs;
- R3's overlap covariance eigenvalues by exact integer eigenvectors;
- 729 exact half-integer R4 coupling triples, with the minimum `C=3`;
- 12 exact singlet overlap dimensions and rational all-mode tail inequalities.

Results are in `ETD18-R1-R7-INDEPENDENT-CHECKS.json`. These checks do not reproduce the author's archive, establish any actual Wilson occupation probability, or certify a physical coarse-channel approximation. The manuscript's own ten-cycle count and this group's twelve-cycle count remain separate; this review adds zero. `P1-POSITIVE-HEAT-NETWORK`, physical P2, and P3 remain **OPEN**.
