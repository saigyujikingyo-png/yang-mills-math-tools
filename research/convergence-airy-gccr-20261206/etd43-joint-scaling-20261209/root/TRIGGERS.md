# Root triggers — actual kinetic comparison and magnetic normalization

Base: `09b434494a4fb1aa8c26fca410f9e54113dd3ead`. Active gate:
`P1-ACTUAL-THERMAL-BOUNDARY-DRESSED-GLUING`, still OPEN.

## KT1 — local approximation error versus complete kinetic propagation

ETD42 BW2 pays a one-step operator replacement and warns that microscopic
telescoping costs the number of steps. A different part of the current cold
comparison also replaces the normalized Wilson kinetic convolution by a
Casimir heat operator. Summing single-link errors over the number of edges,
and then over physical propagation steps, is potentially much too expensive.
The actual kinetic spectrum is exactly a product of Bessel ratios; can its
complete product spectrum be compared directly, uniformly in graph size and
all propagation powers? This is a question about the original kinetic
factor, not yet the magnetically dressed transfer or its Perron root.

Failed estimate: `||K_W^t-K_H^t|| <= |E| t ||k_W-k_H||`. We need a bound
using the *total* spectral energy and suppression of high total energy,
including unbounded representations, every Gauss multiplicity and sector.
Retrieve a uniform-in-order Bessel ratio barrier; fixed-order asymptotics
do not pay this input. The old ETD17 positive Hartman–Watson identity is
explicitly reused, not counted as a new representation.

## KT2 — does a dimension-uniform kinetic norm estimate survive magnetic dressing?

Even a dimension-uniform absolute kinetic error need not be small compared
with the Perron root of `M K M`. Test the actual connected magnetic cactus,
retaining all original bridge factors and relative angular sectors, against
replacement of its original kinetic factors by Casimir heat factors while
keeping the original Wilson magnetic multipliers unchanged. Need a
finite-beta joint-volume asymptotic, rather than another fixed-graph cold
limit or an assumed independent plaquette model. The prospective diagnostic
is the leading Perron free-energy shift and any surviving normalized
excitation shift. A missing relative comparison must remain OPEN.

No event is credited until a primary-source return and a substantive proof
or reproducible counterexample has been completed. Numerical cases,
corollaries, source refresh, internal reviews and publication count zero.
