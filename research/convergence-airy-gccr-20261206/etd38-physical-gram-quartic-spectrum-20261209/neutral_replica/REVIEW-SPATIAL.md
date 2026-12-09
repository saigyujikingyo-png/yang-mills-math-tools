# Scoped same-model cold review by spatial_kinetic

2026-12-09. Read the complete NR report, including the zero-count tree and
center-projection supplements. This is a same-model task review, not an
external independent audit, formal verification or checker replay.

## NR1

The unordered-pair normalization and the factors 1/2 in Q and S agree with
the pushforward of the ordered product stationary law. The exterior spectrum
is the pairwise product spectrum of the actual positive Perron–Doob operator;
its top eigenvalue is the one-body second eigenvalue. The distinction between
independent center projection in each copy and diagonal center neutrality is
necessary and correctly retained.

The two disjoint fundamental plaquette traces have Haar squared norm 1/4,
kinetic eigenvalue c1^4, and RKHS squared norm 1/(4 c1^4). At the displayed
configuration both vanish, so their RKHS representers are orthogonal to the
evaluation feature. Optimizing Cauchy–Schwarz over their two coefficients gives
exactly 4 c1^4 times the Euclidean directional square, divided by K(z,z).
Thus the two-dimensional metric bound is on physical trace directions, not
on raw gauge tangents. The spanning-tree kernel upper bound is legitimate.

The logarithmic cross-ratio expansion has coefficient 4 epsilon^2 G(vi,vj),
and multiplying by the common leading P(z,z)^2 yields the stated minor sign.
Three negative pairwise inner products give a negative cycle product unchanged
by representative ordering. Its strict open-neighborhood version suffices for
the almost-everywhere no-positive-ordering statement. The full block extension
also has the required injection: positive Peter–Weyl kinetic multipliers are
injective on gauge-invariant distributions, while multiplication by the smooth
positive magnetic half is invertible there. Constants and the two loop traces
separate the evaluation-plus-derivative distribution. No quantitative typical
volume estimate is inferred from this local rank statement.

I also checked the explicit one-loop minors at beta=4 and the elementary
exponential inequality proving the negative sign. The comparison with Abelian
and massive Gaussian kernels is a valid scope guard.

## NR2

The total-variation identity uses the correct factor 1/2. Product Hellinger
overlap gives the displayed exponential expectation bound, and equality t=1
forces equality of almost every transition row. The Gaussian pair-means
distance gives exactly 2 Phi(-q|G|/sqrt(1-q^2)).

For NR.14 I independently recomputed both bounds. The weighted lower-loss
integral is 2(1-r^4)(1-r^2)^(d/2). The upper bound follows from the symmetrized
Gaussian relative entropy with J <= r^2 |G|^2/(1-r^2), then
E[|G|^2 G_j^2]=d+2. This yields r^2(d+2r^2)/(1-r^2), with no missing factor
from the unordered pair law. The logarithmic-depth sufficient inequality is
consistent with r^2=q^(4k). The regular source is actually transported through
the symmetric pair chain, not inserted under an unrelated product law.

The cactus is a complete connected Wilson graph at its stated restricted
geometry. Before Gauss projection its transfer factors into disjoint square
edge sets and bridge kernels; its positive product vacuum survives the full
Gauss projection. The raw square kinetic max/min ratio is exp(8 beta), and the
Doob minorization gives the nontrivial eigenvalue bound 1-exp(-8 beta). One can
justify this last step by applying the oscillation contraction to the continuous
nonzero eigenfunctions of the compact Doob operator; no unproved L2 form
minorization is needed. Tensorization followed by the commuting full physical
restriction covers relative-orientation states too. The observed holonomy-class
channels are exact products, so data processing and the bounded source estimate
give the claimed typical-row and transported-Gram locking despite the complete
physical spectral reserve.

## Zero-count tree supplement

The bridge-tree weight integrates to one leafwise. Each conjugation commutes
with the rooted square operator, the product vacuum is fixed, and a global
singlet needs either a scalar excitation or at least two nonscalar factors.
These facts give the two-sided NR.18 bound. Our SK1 single-square limit indeed
supplies q0 -> r(4)^2 and q_perp -> r(4), so the squeeze is uniform in the
number and arrangement of bridge-tree squares. This does not cover a connector
cycle or any crossed magnetic face. Credit to incoming ETD37 and zero new
event count for this supplement are appropriate.

No fatal algebraic, measure-normalization or physical-space mismatch was found
in this scope. The target full interacting spatial slice, all-source signed
reserve, physical refinement and continuum obligations remain open.
