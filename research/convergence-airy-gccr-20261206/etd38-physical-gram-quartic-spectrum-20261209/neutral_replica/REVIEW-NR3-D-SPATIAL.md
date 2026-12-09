# Scoped cold review of NR3-D

2026-12-09. Reviewer: the parallel spatial-kinetic workstream, same model family.
This is an analytic cold read, not an external independent-model audit, formal
verification, numerical full-spectrum calculation or new ETD event.

I read the complete `NR3-D-COMPLETE-SOURCE-DEPTH.md` manuscript. No blocking
defect was found in the stated fixed-cactus scope. In particular:

1. The exact bridge average and final Gauss projection are genuine stationary
   Markov postprocessing on the complete rooted holonomy space. Their correlated
   conjugation action commutes with the rooted transfer. The factorization of
   powers retains this action; it does not declare final physical rows independent.
2. The intrinsic one-cell Doob bound pays both Perron factors: using the same
   positive f in the Perron equation and quadratic form gives the extrema ratio
   squared, hence the stated exp(4 beta). Two-sided reversible row smoothing
   then yields `(kappa−1) q^(n−2)` with the displayed L2 estimate.
3. The triangular-divergence contraction follows from conditional convexity
   under the same postprocessing for both labels. The two matching laws have
   Jeffreys divergence twice the row Jeffreys divergence. Together with the
   normalization of J, this yields the claimed `4 M delta_n²` bound.
4. The complete-source Loewner bound follows from weighted Cauchy–Schwarz,
   reversibility, and the genuine rowwise bound. It covers interference and
   singular source Gram matrices on their actual quotient.
5. Substituting q≤1/4 verifies both the depth condition and its delta_n≤1/2
   side condition. The resulting `H_n≤4^(−n)G` is uniform in cactus tree shape;
   the finite beta threshold comes from the correctly credited fixed-cell
   norm limit, without an asserted numerical certification.
6. For necessity at fixed beta, observing each class eliminates only the
   conjugation postprocessing. The matching affinity uses the square of each
   row affinity. The displayed eigenfunction estimate gives
   `1−t_n≥q0^(2n)/(4 B²)`, and reversibility transports the real one-square
   source with its bounded norm, yielding the claimed lower bound on its
   coefficient. The beta dependence of B and q0 is correctly left explicit.

One notation clarification was suggested to the author: in the one-square
source, U_1 and U_2 denote the two replicas of one fixed loop, rather than two
of the M loop indices. This does not change the proof.

The result is a paid complete-source depth for the explicitly solvable
connected cactus family. It does not remove crossing magnetic faces in the
target spatial lattice or provide its unresolved four-dimensional dynamics.
