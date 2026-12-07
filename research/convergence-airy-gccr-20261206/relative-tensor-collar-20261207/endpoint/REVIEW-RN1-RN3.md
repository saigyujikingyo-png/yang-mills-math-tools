# Cold review of RN1–RN3 — zero research cycles

2026-12-07. Reviewer: sibling agent `/root/endpoint_sewing_round`. Reviewed the written proofs in `/workspace/scratch/1b8bce5f82c8/relative-normalizer-round/`. This is a separate-agent proof read, not Fable, Lean, human review, or a claim that the physical gate closes. Review work counts as zero new ETD cycles.

## Outcome

**PASS WITH THE STATED FINITE-MODEL SCOPE.** No substantive algebraic defect was found. The construction is anisotropic/open or one-site as explicitly stated, and must not be exported as an isotropic 4D typical-event estimate. After the initial proof read, `check_rn.py` became available; I read and independently executed it with `OPENBLAS_NUM_THREADS=1`, saving the output as `RN-COLD-REPLAY.json`. A JSON equality comparison against `RN-CHECKS.json` passed. The rational full-integral/frame checks are certificates within their stated finite model; the six mpmath quadrature rows remain numerical diagnostics.

## RN1 — actual rank-one correction

Checked the change x=g, y=gC against original Re(x^-1 B y), B=i3. Its scalar is minus the dot product of Im(C) and Ad_(g^-1)e3, so a uniform S2 integration gives sinh(beta r)/(beta r), including the continuous value at r=0. The reverse Haar integration gives exactly 2 I1(beta)/beta, not its reciprocal. The shape law therefore really is G dC/Z4, and Cauchy–Schwarz gives E_actual G>=Z4. The sign-flipped rank-one integral equals the original pointwise in C. The common retained source W(C) can remain arbitrary positive, but a g-dependent source cannot be removed; the text retains this condition.

The cap lower bound is sound: on a cap of angular radius theta=(1+beta)^(-1/2)<=1, the Haar mass is at least theta^3/(6 pi), using sin(t)>=t/2, while beta cos(theta)>=beta-1/2. Hence the displayed concentration bound follows for beta>=0. This explicitly exhibits a growing absolute correction under the actual shape law while a removable open-pair sign has zero relative cost. It does not establish nontrivial magnetic-twist balance.

Minor presentation recommendation was resolved: the model declaration now explicitly states beta>=0. The final reviewed file hashes, including this wording update, are recorded in `RN-REVIEWED-HASHES.json`. All derived claims already used that intended Wilson-coupling domain.

## RN2 — common tree normalization and endpoint source

Verified Q_y=R_e^T Q_x implies Q_x^T R_e Q_y=I. Every Q is orthogonal and product S3 Haar is preserved. Leaf integration on the tree gives C_T=prod Z4(J_e), with no unrecorded root factor under probability Haar. Both sectors use the same tree law and the actual transformed source W_s. Thus the RN2.1 likelihood equality follows exactly. Its bound has coefficient one, not two, because |v_x^T(H1-H0)v_y|<=||H1-H0||_op.

The source reframe W(x^-1 y) -> W(x^-1 B^-1 x C') is correct and generally g-dependent. The fixed-endpoint forest qualification is essential and is present: one cannot independently set both physical boundary orientations free. Strict-positive sources make the displayed log likelihood finite almost everywhere. If allowing nonnegative sources later, zero sets must be treated with a Radon–Nikodym/support statement instead of a bare logarithm.

No phase-sensitive inference is made from this group-independent tree bookkeeping. Chord correlations remain in the true law, as required.

## RN3 — shared A commutator star

Independently checked all steps:

1. With s=1-x² and Haar B, the sum of the two perpendicular quaternion squares is Beta(1,1), hence uniform on [0,1]. Re[A,B]=1-2sU gives F_-=F_+ exp(-2 beta x²), including s=0 by continuity.
2. The x -> s -> z changes yield the factor (2/pi)(2 beta)^(-3/2) and the weight (1-z/(2 beta))^(-1/2). Its upper-end singularity is integrable. On [beta,2 beta] the tail is O(beta^(3/2-d)), tending to zero for d>=2. On [0,beta] dominated convergence is legitimate because z^(1/2-d)(1-e^-z)^d is integrable at both ends.
3. The marked numerator localizes at x=0, with the independently recovered constant 2^(1/2-d)/(sqrt(pi k)). The outside-epsilon contribution is exponentially negligible using f<=1. This gives c_d=sqrt(pi)2^(1-d)/I_d after division.
4. I2=2 sqrt(pi)(2-sqrt2). Two integrations by parts for the combined I3 integrand give I3=(4 sqrt(pi)/3)(-3+6 sqrt2-3 sqrt3). No divergent exponential pieces need be separated. Both c2=(2+sqrt2)/8 and c3=3/[16(-3+6 sqrt2-3 sqrt3)] are correct and positive.
5. r_(d,2)>=r_(d,1)^2 is the variance inequality under the **same** mu_d. The enhancement asymptotic is beta^(d-1)/(sqrt2 c_d), as written. Replacing mu_d with an independent A per loop would change the model.
6. A fixed continuous positive source w(x²), bounded away from zero, contributes w(1) at denominator endpoints and w(0) at the marked interior saddle. The stated factor w(0)/w(1) is correct. Beta-dependent sources do not inherit it automatically.
7. The positive shifted exponent is X=2 beta[(d-k)-sV] in [0,2d beta]. Its rational moments use E s^n=(3/2)_n/(2)_n and E U^n=1/(n+1). The displayed uniform exponential tail is valid when N+2>2d beta. The checker independently reran successfully, including outward rounding in `out`, all 80 sphere-moment identities, 48 tree-frame identities and the d=2,3 full-Haar Taylor certificates.

The endpoint s=0, beta=0 continuous formulas and k>=1 fixed-asymptotic domain are handled consistently. The statement for fixed d>=2 is mathematically valid; its physical Wilson realization is explicitly limited to d=2,3 and at most four directions. The U1 mixed ratio is exactly one, as all its commutators equal one. This is a useful non-Abelian finite calibration; r still tends to zero, so no infrared class-balance conclusion is present or warranted.
