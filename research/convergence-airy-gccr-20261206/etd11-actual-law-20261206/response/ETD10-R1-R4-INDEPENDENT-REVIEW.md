# Independent branch audit: ETD10 R1–R4

Reviewer: child agent `/root/dressed_response`, independently checking the derivations supplied by the parent branch. Date 2026-12-06; baseline `77edb4232bcd94bec19a7022147ae99233cd4fc2`. This is a separate agent's mathematical review, **not** an external Fable/Neon review or Lean replay. Review/replay is not counted as a fresh ETD cycle.

## R1: PASS in its stated gauge-invariant trace setting

The left mark on a cut edge conjugates only with its tail gauge transformation. Right gauge multiplication at the head commutes with it. Because the positive direction-3 cut tails are distinct, Haar twirling gives independent *group integrations*, but does not make the representation labels independent. Link isotypic projectors commute, and their products have nonnegative traces against a positive density operator. This verifies the actual joint-probability formula. The reflected overlap is positive because both kernel factors are pointwise positive; this is an extra property of the stated `K0`, not a generic claim that every character sum is positive. The distinction between an arbitrary noncentral mark and `g=−I` is essential and retained.

## R2: PASS for actual reflected-law bare-mark absolute cost

1. The zero-deficit configuration exists for the stated static `k1,k3` family by taking the relevant two wrap holonomies on one imaginary axis and the common anticommuting holonomy on another. The two-term `C0` projection mixture includes that flat term with weight one half.
2. At radius `β^(−1/2)≤1`, the Haar lower-cap bound and the face-angle bound give the displayed partition lower bound. Convexity yields `E S≤−log Z/β`. Translation combined with movement of the center stack preserves the absolute plaquette observable. Dividing the sum by the `V` faces in one orientation gives the intentionally loose stated `qβ`; no unwarranted average over six orientations is used.
3. The union of two caps has Haar mass at most `(sqrt(2)π²/3) ε^(3/2)<5ε^(3/2)`. On the link fiber, the rank-`r_D` projector has constant diagonal, and the Hilbert–Schmidt split gives the factor 2 in the low-spin probability. The set depends on other links, but the fiber estimate is uniform and hence valid under direct integration.
4. With `D=floor(q^(−3/11))`, `ε=q^(8/11)`, the low-spin contribution is at most `12q^(3/11)`. The high-spin factor uses `d≥D+1>q^(−3/11)`, so the floor causes no loss in the stated constant.
5. `K+≥K0/2` pointwise and `Tr K0²≥Tr K+²` indeed imply `ω+≥ω0/4`. The positive measure involved is the normalized reflected pair law, not an arbitrary thermal-row law.
6. The tensor Peano-kernel identity for the mixed central difference gives the four-corner mean minus `G(0,0)` because all axial commutators are the identity. Jensen applied to the actual overlap gives the logarithmic lower bound. The corner marks all have zero scalar quaternion component, hence the same class trace.

No step in this audit supplies a lower bound on the physical center-flip free energy. The conclusion rules out the indicated absolute-response proof strategy for the bare interpolation. It does not rule out signed relative response, dressing, or a renormalized physical interpolation.

## R3: PASS; new MR1/MR2 identify the unpaid term more precisely

The transports use only unchanged links, so the triangular Haar argument and the SU(2) group-action composition are valid. Under gauge transformation only the shared root conjugates the group parameter; Schur decomposition therefore gives one collective representation mixture. Positive isotypic trace weights follow from the trace-class density, with no collective-spin tightness inferred.

For a crossing face the exact expression is `Re(g P L g^(−1)L^(−1))`. If the tangent is a tree edge, `L=1` and all plaquette values are invariant. If it is not, small corrected plaquette deficit alone does not control its root-loop commutator. MR1 derives the precise matrix price and an original-Wilson flat twisted counterexample; MR2 derives a distributed-axis repair and its residual capacitance. These are new cycles and do not change the validity of R3.

## R4: conditional theorem PASS; one terminology correction, one new route obstruction

The finite-rank kernel `1+c Re(UV^(−1))` is **strictly positive pointwise and positive semidefinite as an operator**. It is not strictly positive as an operator on all of `L²`, since all higher-spin eigenspaces are its kernel. The phrase “strict positive-definite finite-rank” should be replaced by the preceding precise wording. The eigenvalues `1,c/4` (the latter multiplicity 4), center insertion ratio and tight-support counterexample are correct.

The positive heat-convolution implication and the approximate-factorization lower bound follow from the pointwise minimum/maximum of the heat kernel. Nonnegative Fourier coefficients alone do not imply a nonnegative inverse-heat measure, correctly flagged in R4. MR3 now proves that the exact finite-step Wilson electric kernel, including its normalized reflected insertion, cannot satisfy any positive-time finite-measure heat factorization. This narrows possible applications of R4 but does not refute the conditional theorem. Magnetic dressed responses and controlled approximate factorizations still require direct estimates.

## Verdict

R1–R3 pass within the expressly stated finite, actual reflected-law setting. R4's conditional implication passes with the operator-positivity terminology repaired. Main physical gates remain OPEN. None of this audit is counted among MR1–MR3.
