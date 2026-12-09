# Internal cold read of root CG1

Date: 2026-12-09. Reviewer: growing_cold_bounds agent, same model family and same collaborative session. This is a scoped internal review, not an external-model audit. Event credit: zero.

Reviewed document: ../root/CG1-CORRELATED-GAUSSIAN-OBSTRUCTION.md, version present when this record was written.

## Result

**PASS within the stated graph, coordinate, and Gaussian-family scope.** The proof depends on the actual single-cell weighted expansion and positive cumulant in this directory. Those dependencies are explicitly identified rather than replaced by a reference law.

## Checks performed

1. The global radial coordinate is increasing and joins with equal first derivative \(\sqrt\beta\) at \(\theta=\pi/2\). The Jacobian \(J_\beta=(2\pi^2)^{-1}\sin^2\theta\,r^{-2}d\theta/dr\) follows from probability Haar on the unit three-sphere. Its square root defines an exact unitary; no many-cell chart conditioning is present.

2. The original Haar eigenfunction bound follows from \(A=M K^4M\), the actual root lower bound, Cauchy–Schwarz and \(\|p_\beta\|_2^2=F_0(2\beta)/F_0(\beta)^2\). The logarithmic outer radial map has finite fixed moments against \(\sin^2\theta\,d\theta\), giving the claimed exponentially small eighth-moment tail.

3. For an actual radial cell with coordinate variance \(v\), direct contraction of the candidate-adapted polynomial gives
\[
E_p W_V=\gamma+[\operatorname{tr}(V-vI)]^2+
2\operatorname{tr}((V-vI)^2).
\]
The sign is positive. Isotropy is sufficient; no actual Gaussian hypothesis is used.

4. For a Gaussian pair of three-dimensional blocks, normal ordering leaves only cross-block pairings, producing
\[
\operatorname{Cov}(W_{V_i},W_{V_j})
=8[\operatorname{tr}(CC^T)]^2+16\operatorname{tr}[(CC^T)^2].
\]
For positive block covariance, \(C=V_i^{1/2}RV_j^{1/2}\) with \(\|R\|\le1\), and hence \(\|C\|_F^2\le\|V_i\|_F\|V_j\|_F\). With \(D=\operatorname{diag}(\|V_i\|_F I_3)\), the two inequalities
\(\sum\|C_{ij}\|_F^4\le\operatorname{tr}(D\Sigma D\Sigma)\le K^2\operatorname{tr}(D^2)\) are valid without a covariance condition number assumption.

5. The actual product-vacuum variance estimate requires only its proven product structure and uniform eighth moment. It does not claim independence of all rooted physical observables under an arbitrary Wilson ensemble.

6. The midpoint event and Chebyshev bounds give squared affinity at most \(8(\operatorname{Var}_pZ+\operatorname{Var}_qZ)/\Delta^2\). The scalar bound
\((A+M)/(A+M/\beta)^2\le\beta^2/M\), for \(\beta\ge1,A\ge0\), is valid.

7. Along a top covariance eigenvector, the actual variance is \(v\) because the actual product law has covariance \(vI_{3M}\). Gaussian small-ball control and the actual second moment give \(F\le C K^{-1/3}\). Splitting at \(K=(M/\beta^2)^{3/7}\) yields the stated \(C(\beta^2/M)^{1/7}\) bound. The regime \(M/\beta^2\le1\) is covered by the trivial bound one.

8. The connected-graph operator is the actual tensor transfer times a commuting positive contraction fixing the Perron product. Therefore the fixed-cell complete raw gap supplies an \(M\)-uniform complete physical gap. The compression lower bound \(1-F\) follows directly from \(T^N\ge|\Omega\rangle\langle\Omega|\). This proves the stated failure of Gaussian vacuum deflation without inferring gaplessness.

## Boundaries that must remain explicit

- The theorem covers centered Gaussian position laws and Gaussian wavefunctions with any quadratic phase. It does not prove the same estimate for arbitrary means unless separately extended.
- The comparison uses the specifically defined exact Haar coordinate. A general coordinate change can turn a Gaussian into a non-Gaussian law.
- Arbitrary Gauss projection of a noninvariant Gaussian generally leaves the Gaussian family and is not silently included.
- The model is the specified original connected cactus, with no added cross-cell magnetic faces. There is no transfer of this product-vacuum proof to a filled three-dimensional box or the target four-dimensional theory.
- The single-cell cumulants are in the \(A\) configuration representation; moving a claim to the \(G\) kinetic-Gram representation requires its actual intertwining map.

No blocking algebra or normalization error was found in the reviewed scope. The parent is independently checking the Wick polynomial by exact computation; that execution is not claimed as this reviewer's work.
