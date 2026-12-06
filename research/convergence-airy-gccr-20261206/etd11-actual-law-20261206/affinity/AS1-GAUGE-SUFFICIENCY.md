# AS1 — Gauge-only averaging does not improve the actual parity affinity

Base 77edb4232bcd94bec19a7022147ae99233cd4fc2; 2026-12-06.
Status PROVED-DRAFT. This is a scope no-go for a proposed UV repair, not a no-go for genuine physical coarse integration.

## Trigger, retrieval and return

The recorded attempt was to use interior gauge-orbit averaging to eliminate the bare noncentral attenuation of ETD10 R1–R2 and thereby improve the actual parity affinity. It failed because the two physical center-sector likelihoods transform together. SciSpace query and its invariant-likelihood candidates were discovery only. The primary proof read was van Erven–Harremoes arXiv:1206.2459, Theorem 1 proof (conditional Radon–Nikodym/Jensen, PDF pp.4–5), together with van Erven's April 2 2024 erratum. The erratum matters for singular measures; our finite positive Wilson comparison uses an actual mixture as dominating probability and proves the needed special case directly. No quantum sufficiency theorem is imported.

## Exact actual-law statement

Fix endpoints A,B, all retained static/twist labels, and the actual LF1 representation. Let positive sector densities on a skeleton space be z_+(eta),z_-(eta) relative to its actual common reference dR. Set

Z=int(z_++z_-)dR,
mu(deta)=(z_++z_-)dR/Z,
p=(z_+-z_-)/(z_++z_-).

Thus the paid conditional affinity is

A(mu,p)=E_mu sqrt(1-p^2)=2 int sqrt(z_+z_-)dR/Z.

For any legitimate deterministic coarsening T of the skeleton, keeping endpoints and sector labels, p_T=E_mu[p|T]. The coarse affinity is A_T=E_mu sqrt(1-p_T^2). Strict concavity of phi(x)=sqrt(1-x^2) on [-1,1] proves

A_T>=A, with equality iff p is T-measurable (mu-a.s.).

Proof of equality: conditional Jensen is nonnegative on every T-fiber. A positive mixture of two distinct values of p is strictly improved by phi; hence a zero integrated Jensen gap forces conditional p to be constant. Conversely measurable p is unchanged. This proof uses the mixture mu and applies also to endpoint values p=+-1; finite positive Wilson fibers have |p|<1.

For the compact group of interior gauge transformations equal to identity at the frozen endpoint vertices, a gauge transformation is Haar preserving, preserves every Wilson plaquette trace including its central twist sign, and preserves the boundary factors. Apply the same change of private variables separately in each sign sector. Consequently z_+/z_- is constant on the induced skeleton gauge orbit. The compact orbit quotient is measurable and p is measurable on it. Therefore

**Gauge-only quotienting or gauge-orbit randomization leaves A exactly unchanged.**

This applies to the original physical center marks. A bare noncentral interpolation need not be gauge invariant and its twirl attenuation is a different object. Correcting that attenuation does not itself generate a physical center-affinity margin. Genuine integration of gauge-invariant loop/interior variables may improve A and is not excluded.

## Common UV factors still affect the true outer law

If z_+=c(eta)a_+(eta) and z_-=c(eta)a_-(eta), c cancels from p but not from mu. Removing a physical-variable-dependent common factor requires a paid comparison of skeleton laws.

Exact two-atom countercontrol: let a_++a_-=1 at atoms u,v, p(u)=0 and p(v)=(N^4-1)/(N^4+1), N>=2. Its affinity at v is exactly 2N^2/(N^4+1). Take c(u)=1,c(v)=N^2. Then

A_actual=[1+2N^4/(N^4+1)]/(1+N^2) ->0,

while discarding c produces A_surrogate=[1+2N^2/(N^4+1)]/2 ->1/2.

The same pointwise center likelihood ratio thus gives an arbitrarily wrong affinity if its actual common determinant/background weight is removed. This is an exact probability countermodel, not asserted as a realized Wilson background. A constant factor independent of eta is harmless; a gauge orbit quotient with the correct pushed-forward measure is also harmless.

## What remains

To improve the physical affinity, one must integrate physical variables that genuinely vary the center posterior, or give a quantitative actual common-law comparison. Gauge redundancy and cancellation of a common symbolic factor alone cannot do it. The statement works in U(1) too and is not offered as non-Abelian confinement input.

## Sources actually inspected

- https://arxiv.org/pdf/1206.2459 : Theorem 1 proof, pp.4–5; tool refs turn165607587view0/2.
- https://www.timvanerven.nl/assets/publications/2014/Renyi-errata-2024-4-2.pdf : entire one-page author correction; turn165607587view1.
- SciSpace invariant-likelihood discovery id on-the-ratio-integral-formula-for-the-likelihood-ratio-of-a-1n6ih20760, https://scispace.com/papers/on-the-ratio-integral-formula-for-the-likelihood-ratio-of-a-1n6ih20760 . Abstract only, no theorem imported.
