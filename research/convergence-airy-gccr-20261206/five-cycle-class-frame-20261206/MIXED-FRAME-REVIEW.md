# Directed independent review of mixed-frame obstruction (cycle 1)

2026-12-06. Reviewer task: `five_cycle_rank`. Author task: `five_cycle_frame`.
Read `MIXED-FRAME-OBSTRUCTION.md` in full at the shared working snapshot.
This is an analytic cross-check of MF0–MF4; no author script was rerun and
no Wilson-measure probability statement is being certified.

**Verdict: the stated finite comparisons and obstruction pass.** The draft
already includes the required even-dimension, common-map, graph-normalization
and scope qualifications. No repair to a formula was needed in this review.

1. MF0 uses the actual normalized sector laws in the two Jensen directions.
   The residuals are `tau M-R` and `M-tau R`, so their norms agree. The
   probability law on maps need not be inversion invariant. All maps must
   preserve the fields and depend only on frozen data. Compactness of the
   complete-frame image and its finite-dimensional convex hull justifies
   the finite-mixture reduction.

2. MF1 follows from the exact trace/Frobenius identity, with coefficient
   `1/(2d)`. The trace deficit is nonnegative before averaging. This rules
   out an artificial cancellation based on independent edge marginals that
   do not come from any joint complete frame field.

3. In MF2, conjugated transports telescope, reversed edges have the same
   Frobenius defect, and weighted Cauchy–Schwarz gives the reciprocal
   conductance sum. The stated edge-distinct cycle convention avoids a
   multiplicity ambiguity in the capacity bound. The odd-loop trace lower
   bound is `4(tr H)^2/d` for squared Frobenius distance. Combining it with
   MF1 gives exactly the displayed `2/d^2` coefficient, and hence
   `2 beta/N3` for the actual quaternion trace substitution.

4. MF3 uses the antiperiodic eigenvalue `2-2 cos(pi/L)` for every real
   column, sums four unit-column norms over all vertices and divides by
   `2d=8` from MF1. The result is `beta V_s(1-cos(pi/L))`. The two globally
   opposite isoclinic phases attain it on every edge, including the wrap.
   Period-two parallel bonds must stay distinct, as the draft specifies.

5. The attaining construction requires an orthogonal complex structure;
   the text correctly restricts the sharp equality to the even-dimensional
   SU(2) slab case. The d=1 example correctly gives `2 beta` instead,
   preventing an incorrect extension to every dimension.

6. MF4 compares a fixed admissible mixture at both connections before
   taking either infimum. This is valid even if the optimizer depends on
   the connection. The total factor `6 beta V_s eta` follows from two
   transport differences on each of `3 V_s` edges. The same admissible map
   set is essential when external fields are present.

7. All lower bounds apply to the **chosen family of upper-comparison
   costs**, not to the actual free-energy difference or physical mass.
   Likewise a positive common-law mass of central-like backgrounds gives
   a floor for this absolute certificate family, while signed biases may
   still cancel. The final scope statement preserves that distinction.

This review supports REVIEWED status for the finite MF0–MF4 derivations.
The actual weighted Wilson occurrence probabilities, nonlinear/retained-variable
map alternatives and physical-scale convergence remain open.
