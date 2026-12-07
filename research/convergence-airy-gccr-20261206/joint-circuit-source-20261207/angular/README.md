# Three new actual-Haar ETD cycles: JD1–JD3

Base repository commit: 381d76408692ff6cf1a804bfe19ef8db49d34b57.
Date: 2026-12-07.
These files are a scratch handoff for parent integration. The repository
itself has not been changed by this child.

## Main mathematical return

For an original reoriented Wilson slab, arbitrary genuine fixed exterior
and transports, all center labels retained, and even transverse periods
at least four, a simple circuit of length \(L\) obeys
\[
\mathbb E_{\rm actual}\prod_{e\in C}t_e
\le B_J^{L/2}s_J^{\lfloor L/4\rfloor}.
\]
The new factor is paid under the actual correlated opposite-color
marginal, not an independent Haar proxy. Its derivation preserves the
two transported directions, constructs their exact angular loss, and
integrates two incident losses at alternate opposite-color vertices by
conditional expectation.

The sufficient untyped fixed-bare window increases from the inherited
\(J=.343\) to **\(J=44/125=.352\)** with exact rational certification.
The unchanged one-direction gate is independently certified to fail at
the new point. The new gain is therefore not merely a repeated old
check or an enumeration improvement.

The conditional center-even coarse pair adapter additionally certifies
**\(J=.3,\ \omega=.37\)** while the inherited OSC-EVEN gate fails there.
This does not assert that actual Wilson RG outputs this coarse action.

## Files and order

1. JD1-DIRECTIONAL-KERNEL.md — exact two-direction tilted \(S^3\) disk
   integral and Gram-aware raw-moment bound.
2. JD2-ANGULAR-DEFECT.md — exact nonlinear angular loss, its Haar
   orientation average, elementary lower bound, and four-factor local
   version.
3. JD3-ACTUAL-OCCUPATION.md — actual conditional mixture, two-wedge tower,
   original projected ratio, exact gate, and paid even-background adapter.
4. JD-SOURCES.md — precise public source sections, borrowed operations,
   inaccessible-source discipline and evidence levels.
5. JD-EVENT-LEDGER.json — three distinct event-triggered returns and the
   resulting next gate.
6. jd_checks.py and JD-CHECKS.json — executable exact Fraction certificate
   plus separately labelled deterministic disk diagnostics.

Reproduce:

    OPENBLAS_NUM_THREADS=1 python jd_checks.py > JD-CHECKS.json

## Exact numerical acceptance

For \(J=.352\), the script certifies
\[
625B^2s<1,\quad 5\sqrt B\,s^{1/4}<.997,\quad s^{-1/2}<1.07.
\]
It also certifies \(25B_{\rm true}>1.06048>1\), excluding the old
one-direction gate at that point. At equal periods \(8192\), the
conservative unchanged circuit count gives the finite analytic bound
\(r_{\rm slab}<1/2\), and hence \(b<2^{-8192}\) under inherited MT1.
This is not a simulation on that torus.

The point \(.353\) fails this particular upper certificate and is
recorded honestly. No claim of criticality follows.

## Hard boundaries for integration

- Simple circuits have distinct white neighbors. Period-two parallel-edge
  circuits are excluded from the improvement, or must retain separate old
  bounds. They cannot be silently included.
- The rate conversion needs \(s^{-1/2}\) for lengths \(2\bmod4\).
- Actual scalar weights, labels, sources and opposite-color
  normalizers remain; only exterior-supported sources are free.
- Arbitrary center-even background is not free in the angular average.
  Its uniform single-coordinate log oscillation is paid on both colors.
- No global two-circuit typed improvement is asserted from the local
  four-direction formula without extra overlap bookkeeping.
- The bounded-field occupation gain vanishes at weak coupling.
  Analogous \(S^1\) estimates exist, so this theorem is not itself the
  SU(2)-versus-U(1) infrared discriminator.
- All theorem text is PROVED-DRAFT. Exact finite scalar checks are
  separate from NUMERICAL-DIAGNOSTIC quadrature.
- Fable is unavailable; no external independent review or Lean replay.
  P1 physical RG entry, P2 and P3 remain OPEN.
