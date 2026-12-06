# Finite-box propagation and external-source scope

2026-12-06. This document records which versions were actually accessible.
It does not certify the analytic proofs of the external preprints or build
their Lean projects. The new local algebra in this packet does not depend on
assuming those external projects prove the four-dimensional mass gap.

## 1. The requested single-volume preprint is conditional

The supplied download URL was

https://www.preprints.org/frontend/manuscript/5d32494805c6a439438e12fb9593307a/download_pub

It could not be read through the available web retrieval, and direct download
returned HTTP 403. The canonical page
https://www.preprints.org/manuscript/202611.1282 was accessible. It lists
version 3, posted 26 November 2026, titled *The SU(2) Yang-Mills Mass Gap
Delta > 0 from a Single Finite-Volume Bound*, and identifies the work as not
peer reviewed. Its abstract states a conditional result, not a verified
unconditional four-dimensional mass-gap proof.

A readable earlier manuscript was found at

https://www.preprints.org/frontend/manuscript/f5ec9c0398989d6c25ecffc9a0840fa0/download_pub

This is version 1, dated 12 November 2026, *The Yang-Mills Mass Gap from One
Bound at One Scale*. It must not be silently substituted for version 3.

### What was checked in the readable version

Theorem 7 in section 7.11 assumes a normalized thermal-pressure estimate of
the form

    log Z_s(T0) <= gamma V(s)

for a family of spatial rectangular tori whose individual side lengths lie
in `[2 T0,48 T0)`, with

    y0=2 gamma (96 T0)^3 <= 1/20.

The nonlinear recurrence displayed there is

    y_(i+1)=16(exp(y_i)-1)^2.

Those hypotheses cannot be supplied merely by quoting a small purity on the
single narrow box `L^3 x 3L`: setting T0=3L puts L outside the displayed
spatial window. This is a check of the stated hypothesis and geometry, not
an audit of every step of the theorem's proof. The ground-energy subtraction
and associated shape/Casimir estimates also matter.

The constants 1/4097, the single-box purity variable and this pressure
criterion must be matched through the exact definitions of the intended
version. They are not interchangeable labels. In particular, numerical
comparison of a free chimney oscillator sum with 1/4097 is not by itself a
finite-size criterion for the full periodic Wilson theory.

## 2. Current formal arithmetic does not remove its explicit physical inputs

The associated public repository was examined at the pinned commit

    anaxia-research/4Y-M
    0047c1b224894f97349b812fa6fb5e0ac02a45a0

Relevant inspected files:

- [README.md](https://github.com/anaxia-research/4Y-M/blob/0047c1b224894f97349b812fa6fb5e0ac02a45a0/README.md)
- [BoundEquiv.lean](https://github.com/anaxia-research/4Y-M/blob/0047c1b224894f97349b812fa6fb5e0ac02a45a0/YangMills/BoundEquiv.lean)
- [OneBox.lean](https://github.com/anaxia-research/4Y-M/blob/0047c1b224894f97349b812fa6fb5e0ac02a45a0/YangMills/OneBox.lean)

`BoundEquiv.lean` proves finite numerical/algebraic implications, including
the rescaling of gamma and the window constants. `OneBox.lean` treats an
abstract pressure function X. Its one-box implication explicitly takes as
inputs continuity, the certificate in the datum coupling band, existence of
the matching set, and a bound placing its infimum in that band. The latter
conditions are not produced by the local scalar theorem itself. Subsequent
ladder statements likewise take their matching/drop hypotheses as inputs.

The repository's scope discussion distinguishes finite formal arithmetic
from the analytic transfer, reflection-positivity and continuum arguments.
No claim is made here that the physical hypotheses are false; they have not
been supplied by Neon's oscillator calculation or by this audit packet.

## 3. Why no chimney-to-volume theorem is announced here

At any fixed finite volume, a positive transfer with a unique largest
eigenvalue can have arbitrarily small thermal purity defect by taking time
large enough. This remains true for families whose excitation energy tends
to zero as the volume grows. Therefore finite-box purity plus permission to
increase time is not, without a quantitative inter-box statement, a lower
bound on the thermodynamic physical mass.

The proposed amplification estimate

    psi(new geometry) <= C * psi(old geometry)

needs a proof for the specified geometries, twists, normalizations and
boundaries. Ordinary reflection positivity alone is not a supplied proof of
that particular estimate. We have neither proved nor assumed a factor-eight
spatial doubling rule. Even a valid algebraic scalar recurrence does not
identify its input with the full SU(2) heat trace.

H3 has an earlier obstruction: its proposed perturbative starting trace
omits the discrete electric-flux doublet. Repair that trace before spending
effort optimizing an aspect-ratio threshold. After repair, the acceptance
conditions for a finite-box propagation lemma are:

1. A single named operator and physical Hilbert space, with every electric
   and magnetic sector accounted for on both sides of each comparison.
2. The exact normalized pressure/purity definition and relation to the
   Perron root, including any vacuum-energy or shape terms.
3. A stated family of spatial shapes and temporal circumferences, with
   constants uniform in the lattice refinement at fixed physical size.
4. A proven propagation inequality on that family, followed by the correct
   order of continuum and spatial-volume limits.

These are the actual scope of the proposed lemma 3.1, not routine omissions
that a two-direction trace comparison can fill.

## 4. The cited continuum-construction project requires an interface match

The external repository `yang-mills-group/YM` was inspected at

    319ecd5274241200b27bb5b143a59133fd670ea6.

The relevant scope statement is
[submissions/openai-20261028/docs/checks.md](https://github.com/yang-mills-group/YM/blob/319ecd5274241200b27bb5b143a59133fd670ea6/submissions/openai-20261028/docs/checks.md).
It distinguishes its assessment of a selected constructive/Wightman bridge
from the still-unproved mass gap and uniqueness. It also specifies the
selected Wilson family, scale calibration and observable/domain scope.

An estimate in a new twisted finite box, or on an auxiliary diffusion, is
not automatically an estimate for that same continuum witness. An adapter
must match the Wilson sequence, physical scale, sector, vacuum normalization,
observables and limiting Hilbert representation. This review does not
re-audit the entire external construction and does not declare it a proved
black box for all claims in Neon.

## 5. Other cited literature: useful, with narrower scopes

- [Lott 2003](https://math.berkeley.edu/~lott/UTUVG9H38FGF7Y09.pdf), equations
  (3.9)-(3.11), supports the regular-stratum weighted quotient identity.
  Its hypotheses do not resolve singular quotient domains or source-tilted
  physical slab comparisons. See `H2-REVIEW.md`.
- [Piazza--Shen 2026](https://arxiv.org/abs/2610.35286) proves a 2D SU(N)
  fixed-coupling statement with coupling-dependent constants. Dimension
  and continuum-uniformity cannot be dropped.
- [Nair 2026](https://arxiv.org/html/2608.10133v2) is a 2+1D proposal using
  two-dimensional spatial complex/WZW structure. It supplies no direct
  four-dimensional replacement for the missing physical gap estimate.
- [Bauerschmidt--Bodineau--Dagallier](https://arxiv.org/pdf/2307.07619),
  Theorem 3.20 and its stated continuity condition, supplies a conditional
  multiscale functional-inequality framework. It does not verify that a
  Wilson coarse measure meets those hypotheses or establish the endpoint
  screening operator bound in `H4-COARSE-CLOCK.md`.
- [RTN 1993](https://arxiv.org/abs/hep-lat/9302007) and
  [Poppitz--Wandler](https://arxiv.org/pdf/2211.10347) distinguish local
  twisted oscillators from nonperturbative electric-flux splitting. The
  RTN abstract was read; the modern source's relevant full sections were
  read. The direct two-orbit algebra in this packet is independent of a
  claim to have read the inaccessible 1993 full text.

SciSpace was used to locate relevant twist/electric-flux literature. Its
search snippets were treated as discovery aids. The claims used above were
checked against original papers or pinned repository files.

## Unreproduced results in the incoming report

The Monte Carlo means and high-beta magnetic-clock ratios in the pasted
report arrived without algorithms, seeds, autocorrelation estimates, raw
samples or certified error bounds. They are retained as unverified incoming
diagnostics. This packet independently reconstructs the stated H1 local
numbers and H3 free-oscillator values; it does not label the other claimed
computations as reproduced. The separately mentioned December twisted-glueball
study was not unambiguously identified from the three supplied references
and is not used as evidence here.
