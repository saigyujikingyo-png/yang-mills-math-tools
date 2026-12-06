# Event-triggered RG attack: local bad patches and Wilson double winding

2026-12-06. Additive research packet, following the user's request to learn
from public internal-model results and use those methods to attack concrete
obstructions. The source methods, our derived mathematical statements,
executed finite controls and remaining physical inputs are kept separate.

## Main results

- The concurrent [RG-STAR / CB-3B card](../RG-STAR-PIVOT.md) was synchronized,
  independently reviewed and replayed. Its exact first Haar layer certifies
  the same finite magnetic target at beta=18/625 on 4^3 x 8, while its rank
  obstruction rules out a small raw-star ledger at high beta.
- [LOCAL-BAD-PATCH.md](LOCAL-BAD-PATCH.md): a conditional center-detection
  bound using joint local bad-patch prices. It permits many bad patches in a
  large box and does not require a global all-good event. Full interaction
  fillings are paid, including those hidden inside a bad region.
- [WILSON-DOUBLE-WINDING.md](WILSON-DOUBLE-WINDING.md): for the actual finite
  SU(2) Wilson Haar partition functions, the mixed spatial-twist/time-double
  difference has no Taylor terms below degree N2*N3+2N0. A specified
  intersecting-torus monomial realizes this order when N2=2, with exact
  non-Abelian coefficient 4^(1-A-B). A small-beta convergent estimate and a
  conditional matched-polymer tail interface are given separately.
- [RG-JOINT-MOMENT-CERTIFICATE.md](RG-JOINT-MOMENT-CERTIFICATE.md): an
  actual-law moment interface and a conditional Gaussian overlap lemma
  converting simultaneous large-field tests into the required joint prices.
  An explicit combined good/bad budget meets the finite magnetic target;
  its assumptions are not asserted for an actual weak-coupling RG trajectory.
- [PIVOT-LOCAL-BAD-COROLLARY.md](PIVOT-LOCAL-BAD-COROLLARY.md) composes the
  strong-row witness projection with local bad-patch control, retaining the
  original common law and the full projected fillings. The raw-star rank
  obstruction cannot be relabeled as a rare bad event.

## Public-source distillation and proof status

[PUBLIC-METHOD-SOURCES.md](PUBLIC-METHOD-SOURCES.md) records the relevant
OpenAI O(4) joint integration and complete-record mechanisms, selected
Yang--Mills source interfaces, and Anthropic's public failure-ledger and
theorem-dependency workflow. [SOURCE-MANIFEST.json](SOURCE-MANIFEST.json)
pins the files actually read. No source proof is imported solely from its
title or a research announcement. In particular, a precision-matrix
`Twist.lean` file is not itself a physical magnetic-twist identification,
and the O(4) final comparison uses a polynomial terminal-volume restriction.

The [event procedure](EVENT-DISTILLATION-PROTOCOL.md) makes the user's
requested loop concrete: failure -> primary source -> proof operation ->
new statement -> independent check -> return to the attack. The
[event ledger](DISTILLATION-LEDGER.json) records the present completed
transplants and missing inputs. The [review](INDEPENDENT-REVIEW.md) and
[Chinese research reply](RESEARCH-REPLY-ZH.md) explain the resulting scope.

## Reproduction

Run from the repository root, without Python optimization:

```bash
python research/convergence-airy-gccr-20261206/event-rg-20261206/local_bad_checks.py
python research/convergence-airy-gccr-20261206/event-rg-20261206/wilson_double_winding_checks.py
python research/convergence-airy-gccr-20261206/event-rg-20261206/joint_moment_checks.py
python research/convergence-airy-gccr-20261206/event-rg-20261206/audit_new_lemmas_checks.py
python scalar/harmonic_rg_checks.py
python scalar/rg_star_checks.py
python scalar/rg_strong_pivot_checks.py
```

The four packet programs use Python's standard library. The inherited
harmonic and star checks use NumPy and SciPy. Saved execution records describe
which checks are exact and which are floating Gaussian diagnostics.
No production Wilson Monte Carlo or Lean-kernel replay was performed.

## Physical gap still requiring work

The local joint prices and center-sensitive coarse coefficients must still
be proved for the real Wilson RG family at a fixed physical scale. The
interacting coarse construction must preserve common normalizations and
complete winding records. The present Wilson Taylor theorem is at beta=0,
not an expansion around the weak-coupling continuum trajectory. Its
unprojected trace does not supply neutral purity or all charged-sector
ratios. Actual Wilson spatial extension and the required continuum and
volume limits remain separate open nodes. None of the finite results is
a four-dimensional physical mass-gap claim.

## Late concurrent CB4 review

After the main packet was published, the concurrent
[CB4 affine-block and pair card](../CB4-AFFINE-BLOCK-PAIR.md) arrived. The
[limited independent review](LATE-CB4-WITNESS-REVIEW.md) verifies **section 6
only**: the original-law Haar witness inclusion bound, algebraic-boundary
adjacency, one-candidate-per-star probability scope, and root factor. A fresh
exact-rational replay in [cb4_witness_gate_checks.py](cb4_witness_gate_checks.py)
confirms the `4^3 x 8` strong-coupling gate at `beta=77/2500=0.0308`:
`|b| < 2.453786520371453e-5 < 1/40000`.
The [saved output](CB4-WITNESS-GATE-CHECKS.json) records source hash and scope.
The unsigned witness argument gives the magnitude bound; nonnegativity uses
the earlier Wilson comparison. No broader CB4 replay or physical weak-coupling
conclusion is claimed by this addendum.
