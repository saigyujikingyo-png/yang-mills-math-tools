# Same-model internal review — ETD40-PKR

All analytic assertions remain **PROVED-DRAFT**. The following are real cold reads by collaborators of the same model, not independent external model/human review or a Lean proof.

## Proof-card audit

- Root read PK1–PK5 in full, with particular attention to PK3's singular propagated Gram, positive coefficient mixing and inertia equivalence, and PK5's noncommuting interval error pencil. Stated formulas passed.
- positive_kernel39 read root PM2, PM3 and PM4 in full. PM2 retains noncommuting order and complete trace; PM3 uses scalar Jensen in an E_next eigenbasis rather than false operator monotonicity of powers. Adaptive center-orbit progress and per-proposal normalization passed.
- PM4 review found an ambiguity between raw and trace-normalized residual powers. The implemented correction explicitly scales the integral by (Tr L)^(-2q), amplitude error by (Tr L)^(-q), and pays any trace-enclosure error. The reviewer read the repair and accepted its scale.
- signed_occupation39 read PK4 and found a budget-type ambiguity. Its gamma(epsilon)||L|| addition is now explicitly an operator-norm residual repair, not an automatic trace/Schatten-moment repair.
- positive_kernel39 read MN2/MN3 full constants and geometric proof. H minus the constant projector is now explicitly operator-positive, not pointwise nonnegative. Root read MN1–MN3, including full tail/Perron and one-step restrictions.
- Root read SO1–SO5; positive_kernel39 additionally cold-read SO4–SO5 plus SO1/SO3 law interfaces. The rank-nine non-diagonal stratum, codimension-three divergence, five-dimensional net, simplex factorial, O(log beta) anchor count and derivative constants passed in stated scope. Source/derivative dependencies remain inherited drafts.

## Final main-report audit and recorded repairs

All three children then read the complete main report, with focused checks on their chains. The final audit found and repaired:

1. Haar physical sources and Doob L2(pi) sources must be distinguished. The report now writes the actual vacuum unitary transform and applies the relative-frame derivative/source theorem in the Doob two-copy spectral window.
2. Section6 now explicitly divides both F and E by Tr L before using Tr E<=1 and the eta/Z_t scale; section7 explicitly returns to raw L. PM4 has its own equally explicit scaling.
3. Midpoint columns require even N=2m for the stated original discrete-time path integral. Beta>=1 and the original corridor-fit geometry are stated for growing anchors.
4. SO4 constructs a codimension-three smooth submanifold contained in the zero set; no unsupported global regularity of the entire zero set is asserted.
5. SO2's support lower bound applies only if the proposed operation implements the whole physical deck swap.
6. The filled square has no noncontractible spatial loops and hence no target torus seven charged sectors. This is not an assertion that the target sectors fail to contract.
7. REPLAY.json initially abbreviated command names while recording per-script cwd. The actual subprocess used absolute script paths. Metadata now records those actual paths plus separate portable commands; no tested code or output changed.

Exact scalar/table values and counts were cross-checked against frozen JSON, including all magnetic failures. No tolerance was relaxed. Seven unchanged programs were replayed in a fresh copy; all scripts and result files matched. The small-graph interval work is independent of the unproved target contraction, but not an external audit.

## Known limits intentionally left open

Actual 4D long-kernel integration, heat-trace/discovery costs, center-sensitive signed loss, coherent boundary dressing, fixed physical-time uniform margin, spatial extension and continuum source matching remain OPEN. No proof is promoted on the basis of a numerical example, an equivalent criterion or this internal review. All review, corrections and execution count0.

