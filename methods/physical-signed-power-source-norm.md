# P1-PHYSICAL-SIGNED-POWER-SOURCE-NORM

Status: **OPEN quantitative physical gate**. The finite reductions and countercontrols in **ETD34-PHYSICAL-SIGNED20** are PROVED-DRAFT with explicitly scoped same-model reviews. This governance card adds zero research events. 2026-12-08.

## Mechanisms and provenance

The primary transfer mechanism is Luescher, *Construction of a selfadjoint, strictly positive transfer matrix for Euclidean lattice gauge theories*, DESY76/54, Proposition1 and equations17/20-23, [original text](https://bib-pubdb1.desy.de/record/396349/files/7611148.pdf). The physical center Fourier decomposition uses the mechanism in de Forcrand and von Smekal, *Electric and Magnetic Fluxes in SU(2) Yang-Mills Theory*, arXiv:hep-lat/0107018v2, equations2-10. The actual common law, single-cut full spectral bounds and paid cap below are this packet's displayed finite adaptations, not claims quoted from those papers.

Generalized min-max and positive Perron comparisons are used with the explicit actual row bounds. Full SU(2) polynomial integration uses sphere moments and exact Gauss projection; the positive Wilson polynomial is inherited from ETD12 SW3. Signed-power spectral Jensen is applied before taking kernel modulus. Exact source readings, versions, sections and excluded assumptions are in the pinned source ledgers.

## Typed input contract


Use the original finite isotropic four-dimensional pure SU(2) Wilson law,
fixed static magnetic background, untwisted physical time, and probability
Haar. Let

\[
A=P_GMKM P_G,\qquad A\Omega=\lambda_0\Omega,\quad
\|\Omega\|_{L^2(dU)}=1,\qquad \pi=\Omega^2dU.
\]

The physical space is \(\mathcal H_{\rm phys}=P_GL^2(dU)\), decomposed by
commuting global center electric projectors \(E_\chi\). The neutral part is
\(E_1\mathcal H_{\rm phys}\cap\Omega^\perp\); all required \(\chi\ne1\)
sectors remain. The non-Gauss null complement is not a physical excitation.
Static magnetic labels, electric characters, and auxiliary conditional
parities are distinct. Any sum over magnetic backgrounds retains the
original weights and its separate Perron factors.

Take odd block length \(N=2q+1\), with \(Na\to\tau>0\) for physical use.
The desired stronger all-sector acceptance is

\[
\left\|(A/\lambda_0)^N-\Pi_\Omega\right\|_{\mathcal H_{\rm phys}}
\le q_*<1
\]

uniformly along the stated refinement and spatial-volume regime. A neutral
local-field route instead needs its own dense vacuum-field coverage. Neither
route follows from finite-box positivity alone.

## Two explicit acceptance interfaces

**Single-cut finite certificate.** For the positive kinetic polynomial cut,
\(F=A^qA_JA^q\), \(\kappa=(1-r_J)^{|E_s|}\),
\(r_J=\Pr\{\operatorname{Pois}(2\beta)>J\}\), and
\(\epsilon=1-\kappa\), the separate form and pointwise proofs give

\[
0\preceq F\preceq A^N,\qquad
\|A^N-F\|\le\epsilon\lambda_0^N,
\qquad q_{\rm phys}\le a_1/a_0+\epsilon,
\]

where \(a_j\) are the complete physical eigenvalues of the exact finite
Gram. This is independent of an assumed equality of the two vacua.
R4's fully polynomial, rational physical realization instead uses the paid
total error \(d_+\) and exact inertia/Rayleigh bounds \(t_1\le u\),
\(t_0\ge\ell>0\). Its sufficient acceptance is
\(u/\ell+d_+<1\), including every mode outside the finite range.

**Paid cap and signed powers.** Let \(L=A^N\), \(Fu=a_0u\), \(u>0\).
The true capped pair and marginal are

\[
d\gamma_u(U,V)=\frac{u(U)L(U,V)u(V)}{\langle u,Lu\rangle}\,dU\,dV,
\quad d\pi_u=\frac{u^2r}{\langle u,Lu\rangle}\,dU,
\quad r=Lu/u\in[a_0,a_0/\kappa].
\]

Let \(Q_u\) be its physical neutral quotient channel and \(S_{\chi,u}\)
its electric signed channels. Then

\[
q_u=\max\{\|Q_u-\Pi_1\|,\max_{\chi\ne1}\|S_{\chi,u}\|\},
\qquad q_{\rm phys}\le q_u/\kappa.
\]

For \(h_{\chi,k}=1-|S_{\chi,u}^{2k}|1\), a true uniform lower bound
\(h_{\chi,k}\ge\eta_\chi\) yields
\(\|S_{\chi,u}\|\le(1-\eta_\chi)^{1/(2k)}\). Thus the electric budget is
\(\eta_\chi>1-\kappa^{2k}\), together with a separate neutral bound below
\(\kappa\). For general source-weighted bounds, retain the complete actual
Gram, coefficient dependence, interference and omitted-source tail. An
ordinary mean loss is insufficient. Integrate signed paths first:
\(|B^k|\) and \(|B|^k\) are different kernels.

## Countercontrols and remaining OPEN inputs

- Bare all-L2 graph Haarization does not give physical source density:
  \(\|E_{[0,E]}(H)\Pi_\Gamma\|\le e^{aE}\delta_\Gamma\). Time filtering
  can recover a slow mode while its true Gram becomes extremely small.
- U(1) shares the positive finite-cut architecture. Maxwell normalized
  bare loops can decorrelate on the perimeter scale while fixed-width
  physical loops retain algebraic tails. Neither finite rank nor bare
  source flattening is the non-Abelian mechanism.
- Four-dimensional flow does not preserve positive-time source support.
  Its repaired actual conditional source has a paid influence and physical
  reflection-Gram cost. Spatial flow preserves the exact spectrum as a
  coordinate transformation; it does not create a gap.
- Engineered rotor/corridor conditionals, cap pinning, and a negative
  physical triangle are scoped controls. They do not supply actual typical
  signed loss on \(\pi_u\), a neutral bound, or uniform spatial dynamics.

**OPEN:** actual \(q_u\le\kappa q_*\) with \(q_*<1\), or an evaluated
complete finite-matrix certificate with a uniform margin; neutral spectral
control; required electric sectors; any restricted-source completion;
fixed positive physical time and spatial extension; continuum/vacuum/phase
matching. The finite Gauss/electric identification and complete finite
spectral-tail interfaces are now paid in their stated construction. Their
uniform dynamical estimates are not.


## Pinned proof and evidence

- [R1 single-cut complete physical spectrum](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/f2b712fde158b61ecdd9352bebc9acbffda281ff/research/convergence-airy-gccr-20261206/etd34-physical-signed-20261208/root/R1-SINGLE-CUT-PHYSICAL-SPECTRUM.md)
- [R2 physical center quotient](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/f2b712fde158b61ecdd9352bebc9acbffda281ff/research/convergence-airy-gccr-20261206/etd34-physical-signed-20261208/root/R2-PHYSICAL-CENTER-QUOTIENT.md)
- [R3 paid Perron cap](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/f2b712fde158b61ecdd9352bebc9acbffda281ff/research/convergence-airy-gccr-20261206/etd34-physical-signed-20261208/root/R3-PAID-PERRON-CAP.md)
- [R4 rational physical realization](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/f2b712fde158b61ecdd9352bebc9acbffda281ff/research/convergence-airy-gccr-20261206/etd34-physical-signed-20261208/root/R4-RATIONAL-PHYSICAL-REALIZATION.md)
- [CP1 signed powers](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/f2b712fde158b61ecdd9352bebc9acbffda281ff/research/convergence-airy-gccr-20261206/etd34-physical-signed-20261208/cycle_physics/CP1-SIGNED-POWER.md)
- [R5 physical commutator sign](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/f2b712fde158b61ecdd9352bebc9acbffda281ff/research/convergence-airy-gccr-20261206/etd34-physical-signed-20261208/root/R5-PHYSICAL-COMMUTATOR-SIGN.md)
- [Full report](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/f2b712fde158b61ecdd9352bebc9acbffda281ff/research/convergence-airy-gccr-20261206/etd34-physical-signed-20261208/README.md)
- [Exact remaining inputs](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/f2b712fde158b61ecdd9352bebc9acbffda281ff/research/convergence-airy-gccr-20261206/etd34-physical-signed-20261208/OPEN-INPUTS.md)
- [Primary source index](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/f2b712fde158b61ecdd9352bebc9acbffda281ff/research/convergence-airy-gccr-20261206/etd34-physical-signed-20261208/SOURCE-INDEX.md)
- [Twenty-event ledger](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/f2b712fde158b61ecdd9352bebc9acbffda281ff/research/convergence-airy-gccr-20261206/etd34-physical-signed-20261208/EVENT-LEDGER.json)
- [Final root replay](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/f2b712fde158b61ecdd9352bebc9acbffda281ff/research/convergence-airy-gccr-20261206/etd34-physical-signed-20261208/REPLAY.json)
- [Scoped review](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/f2b712fde158b61ecdd9352bebc9acbffda281ff/research/convergence-airy-gccr-20261206/etd34-physical-signed-20261208/REVIEW.md)
- [SHA256 manifest](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/f2b712fde158b61ecdd9352bebc9acbffda281ff/research/convergence-airy-gccr-20261206/etd34-physical-signed-20261208/SHA256SUMS)

Four final programs passed. Exact finite checks and floating diagnostics are distinguished. No outside independent-model audit, Lean run, interval physical spectrum, full interacting Wilson Gibbs sampling or blanket audit of inherited tails is asserted. The concurrent open-bridge report at 5f0f9b7 keeps its separate ID and scope; see the pinned integration record. Existing transport, signed-message, cycle-admission and pinned-spectrum gates remain open.
