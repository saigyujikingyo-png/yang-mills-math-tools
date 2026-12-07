# R10 trigger — observable response without an uncertified conditional regression

Date 2026-12-07. Base 5cf5d30cb3be4117c765938f6e792a708ee44cdf.

Gate P1-COARSE-MARKED-IR-BUDGET / original-score response.

Prior FR3 makes a pointwise-positive Wilson approximation legal but leaves
M1(y)^2/M0(y) integration. A finite regression of the original score on
observed functions gives a lower bound on observed Fisher information;
using it as an upper certificate would be unsound. A full-score variance
upper bound also throws away the private cut-compensation identified in
R10/CFR1 of the previous packet.

Attempt to return using conditionally centered functions produced by
integration by parts in actual private Haar variables. If such controls
are exactly orthogonal to the retained observation, a positive quadratic
residual should upper-bound the observed response and be computable from
ordinary original-Wilson moments. Search for the zero-variance/Stein
control-variate mechanism, then independently derive its conditional,
source-preserving version. No source theorem will be treated as a gauge
mass-gap input.

Freeze: finite original SU(2) Wilson lattice; fixed retained observation
Y; fixed nonnegative retained-measurable source; all twists and scalar
weights kept. Private vector fields must annihilate Y and the source.
No changing decoder or implicit source replacement. A one-private-link
conditional calculation is a calibration only; a physical block needs
its own eligibility and moment bounds.
