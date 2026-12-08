# Received scoped reviews

Project date: 2026-12-08. These reviews came from team agents using the
same model family. They are cold scoped mathematical checks, not external
independent-model review. They count as **zero additional ETD cycles**.

## CP1 and CP2 — `physical_sources`

The reviewer checked the spectral Jensen/root inequality, symmetric Schur
row estimate, the `J <= 1-2 kappa` implication, the full-tail function
`S(z)`, the `4 sqrt(M) a` constant, the integer-power threshold, and the
uniform odd/even likelihood expansion leading to mean `8a^2`, variance
`16a^2`, and total variation limit `2 Phi(2 sqrt(tau))-1`. No substantive
defect was reported. The complex-source proof is valid for the present
real signed kernels. Any future complex-phase kernel version must use
`|B^k|^2` rather than an ordinary square in `J_k`.

The engineered conditional / original physical-time distinction was
confirmed. The reviewer will retain their own review record separately.

## CP4 and CP5 — `transport_dynamics`

The reviewer checked the pointwise staple deficit bound, original-law
Markov prices, conditional continuous Haar moment generating function,
CP5.1 geometric norm-difference estimate, Bessel Riccati barrier, the
`p=4` exponent, and section-unitary interpretation. No substantive defect
was reported. The conditioning in CP5.3 is on **all nonmarked links**;
conditional independence is then used only for the face-independent
marked set. The original outer-law price remains separate from the
fixed-exterior concentration estimate.

The review explicitly excludes an audit of the inherited CP3 spectral
machinery. It does not identify the endpoint lift parity with the target
magnetic class or with a full physical transfer channel.

## CP1, CP2 and CP4 — root

Root checked spectral Jensen, the order of signed powers and modulus, the
bridge denominator, the full-tail total-variation estimate and likelihood
central limit argument. No substantive defect was reported. Root asked
that CP4.6 explicitly display the constant-source test and the spectral
Jensen chain, because a norm lower bound by itself would not imply a mean
row-reserve upper bound. That explanatory chain has been added to CP4.
No theorem or numerical result was changed by this clarification.
