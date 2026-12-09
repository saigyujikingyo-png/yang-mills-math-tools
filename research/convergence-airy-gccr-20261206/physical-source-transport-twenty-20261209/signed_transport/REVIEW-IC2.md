# Scoped internal review of IC2

2026-12-09. Reviewer: signed-transport task in the same model/team.
Scope: full text of ../interface_compression/IC2-SIGNED-ROW-COLUMN-NORM.md.
This is not external independent-model review and counts zero events.

The complex coefficient convention in IC2.1 is correct. With
L'_j=Σ_i L_i S_ij and R'_j=Σ_k(S^-1)_jk R_k, the mixed indices give
Σ Q_ik L_iL_k* and Σ(Q^-1)_kl R_k*R_l, respectively. The tensor
row/column factorization requires no within-side commutativity.

The Schur block inequality in IC2.2 gives W≥Q^-1, and
W↦Σ W_kl R_k*R_l preserves positive order. The displayed coefficient
balancing is a genuine convex feasibility problem after equalizing the
two scalar row/column budgets; it does not assert that arbitrary
infinite half-space factors become finite matrices.

The maximally entangled projector calibration has row square D I and
column square I/D. Their norm product is one, recovering the exact
projector norm without the triangle-inequality factor D.

The spectral adapter correctly distinguishes one-sided from two-sided
errors. For the first, λ0(B)≤λ0(A)^N; for the second only
λ0(B)≤(1+ε)λ0(A)^N is available. The factor (1+ε) in the latter
bound is necessary with the stated lower normalization estimate.

One scope clarification was requested: the two-sided norm approximation
alone need not make B compact, so either compactness or variational
spectral numbers must be specified. The author added the assumption that
B is compact, as is true for the bounded feature sandwiches at issue.
No other blocking issue was found in this scoped reading.

Unreviewed by this note: the full IC1/IC3–IC5 proofs, any optimized
numerical LMI, actual Wilson spectral numbers, or the complete program
execution. This note does not promote any of those results.
