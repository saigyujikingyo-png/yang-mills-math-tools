# Separate-task cold review: MM1–MM3

Reviewer task: `/root/transverse_source_round`. Review of the exact files hashed in `MM-REVIEWED-HASHES.json`. This is same-team independent-task analytical review and checker replay, not external Fable/Neon verification. It adds **zero** ETD events.

## Verdict

**PASS within the displayed finite/auxiliary and conditional scopes.** No mathematical correction required. Physical Wilson source-compatible transporter refresh, actual relative scalar and physical spectrum remain OPEN.

## MM1: projectability and the finite noncommutation witness

1. The algebraic factor obstruction uses only injectivity of J and exact intertwining. Inserting `K_i J=J A_i` in either order is legitimate without any finite-dimensional assumption.
2. The quantitative version additionally needs the stated isometry and contraction bounds. Two triangle comparisons each cost epsilon_i+epsilon_j, giving the claimed `2(epsilon_i+epsilon_j)`; no hidden norm of J inverse is omitted.
3. On the triple fundamental block, with the unit-S3 Casimir convention, C12=4(I+P12) has pair-singlet/triplet eigenvalues0/8. The commutator has norm16sqrt3. Exponentiation gives swap coefficient `-(1-exp(-4s))/2`, hence the displayed heat commutator norm. At exp(-4s)=exp(-4t)=1/2, the error-sum lower bound is sqrt3/32.
4. Restricting commuting independent-link heat kernels to the invariant gauge subspace preserves commutation. The proof correctly excludes source-weighted heat baths, repeated conditioning and re-sampling from this statement. It is not a no-go for all interacting coarse dynamics.

## MM2: common-frame isotropy and hidden relative-frame memory

1. `R=B A^-1` is the correct relative frame for the two joint updates after conjugating the central heat noise by A. Joint rather than marginal descent is the essential issue.
2. Haar twirling the second factor of each spin-l projector gives `(2l+1)/d²` times the identity: diagonal SU2 invariance first makes its partial trace scalar, and the full trace fixes the coefficient. Thus the all-d expression for a_d(t) is correct.
3. Fixed-R two-step propagation averages the true semigroup at2t. Replacing it by the square of the averaged one-step map is a different process. The variance expression, strictness for d>1,t>0 and the fundamental 3/64 witness are correct.
4. The general identity `P K² P-(P K P)²=P K(I-P)K P>=0` requires the stated selfadjointness in the same law. The manuscript explicitly does not apply it to an unpriced Wilson/source tilt. The Pauli quadrature is correctly restricted to the displayed fundamental twirl.

## MM3: paid frame diffusion and exact memory rate

1. The two joint Haar-preserving flows remain on the retained state `(R,Y1,Y2)`. The coordinate map `(a,b,c)=(Y1,R^-1,R^-1Y2)` sends them exactly to same-left updates on `(a,c)` and `(b,c)`. This is a positive auxiliary construction and respects MM1: the original two operations are coupled, not independent link kernels in disguise.
2. Independently deriving the Casimir minimum: C_ac+C_bc is4 times `[J_total²+J_c²+J_a²+J_b²-J_ab²]`. For fixed spins the least total spin is |j_ab-j_c|, and the resulting expression decreases as j_ab increases. Taking j_ab=j_a+j_b yields precisely the manuscript's all-spin minimum. The integer case split gives the nonzero minimum3 and hence generator gap3/2.
3. Quadratic-form comparison with min(1,gamma)G1 gives a lower bound, and functions of a alone/b alone attain3/2 and3gamma/2. Consequently the exact full auxiliary gap is `(3/2)min(1,gamma)`. No finite spin enumeration is being promoted to the all-spin proof. The U1 character(1,1,-1) is annihilated by both noises and validates the Abelian control.
4. `P_R-I/4` lies in spin1 under R; its heat rate is4gamma. The two vectors e1,e2 are orthonormal because `E(P_R-I/4)²=3I/16`. Applying the two generators gives the exact invariant matrix `[[3,-sqrt3],[-sqrt3,1+4gamma]]`. Thus there is no discarded coupling to a higher block here.
5. Eigenvalues, gamma0/gamma1 spectral weights, the positive Volterra memory term, and the z-dependent Schur resolvent are correct. Solving the determinant condition for `G-kappa I>=0` with0<kappa<3 yields gamma>=kappa(4-kappa)/[4(3-kappa)]. This is the exact block threshold; it is correctly distinct from the full auxiliary gap.
6. The final actual-law Schur interface explicitly assumes selfadjointness, invariant odd sector and domain/form control. It correctly leaves realization of a compatible Wilson refresh, its covariance/time budget and the unnormalized class scalar unpaid.

## Executed verification

All three supplied checkers were rerun in this separate task. Their outputs match the author JSON byte-for-byte; see `MM-REPLAY-RECORD.json`. The analytical all-spin gap and projection theorem were independently checked as above. No production Wilson Monte Carlo, upstream Lean replay or independent external-model execution was performed.
