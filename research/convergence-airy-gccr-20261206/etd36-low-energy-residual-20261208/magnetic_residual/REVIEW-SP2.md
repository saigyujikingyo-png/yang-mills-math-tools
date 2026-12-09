# Zero-count scoped cold review: SP2

Reviewer: same-model separate task `magnetic_residual36`, 2026-12-09.
Reviewed `../signed_profile/SP2-LOCAL-CAP-CAPACITY.md`. Result: no blocking
defect found. This review adds zero ETD events and is not external review.

The cap map J is an isometry because pi=u^2*r/Z, and direct multiplication
gives J C_u J^-1=r^-1/2 L r^-1/2. The threshold congruence follows without
commuting L with r. The potential bound is an all-source form inequality,
not a mean occupation estimate; PSD of the physical transfer correctly
turns the top-eigenvalue bound into a sector norm bound.

For the dyadic proof, oddness of F_j reduces both sigma signs to two
possibilities. With equal transported signs, all F_j differences have
one sign and their absolute values sum to |t-sigma*s|. With opposite
signs their absolute values are sums of positive pieces, again totaling
|t-sigma*s|. The sum of their squares is thus bounded by the square of
that total. The layer estimate has constant3, and the one-step dyadic
index shift contributes4, giving12. Each truncation is in L2; Tonelli
applies to nonnegative sums. Real and imaginary parts cover complex
sources for this real signed form.

The neutral constant obstruction, bounded inverse multiplier condition,
actual-law capacity requirement, and missing refinement estimate remain
essential. No actual Wilson capacity bound or complete neutral-complement
certificate is supplied by this audit.
