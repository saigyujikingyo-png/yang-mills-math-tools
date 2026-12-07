# Tensor-relative round: TR1–TR3

Prepared at repository baseline `cd345b45b030d20de2c8f64762bc9dc0a29a729c`, 2026-12-07. Primary gate `P1-PHYSICAL-COLLECTIVE-TENSOR`. Three linked obstacle → primary-source read → reattack cycles, plus reproducible finite checks. No repository/governance files were edited by this workstream.

## Main return

The scalar `G_beta(M)=int_SO(3) exp[-beta <O,M>] dO` can be controlled relatively through the minimum and gaps of its trace-zero quaternion quadratic form. This pays common stiffness through its actual classical minimum and a fluctuation determinant. It does not pay the full tensor norm at each comparison.

1. **TR1:** a universal positive determinant envelope, including repeated minima. The uncertainty in a relative log ratio is at most `log(3pi)`.
2. **TR2:** a finite explicit anisotropic remainder removes that fixed slack on the regular stratum. Two admissible quaternion tensors with a common minimum give certified relative scalar `1.2247056192–1.2294363404` at beta 64 and `1.2251571898–1.2253708735` at beta 256. A full-rank tensor can nevertheless have a double quaternion minimum and acquire a `sqrt(beta)` enhancement; matrix rank is the wrong exceptional-set test.
3. **TR3:** an explicit spectral proxy keeps the actual G-tilted law and the reference class scalars. Its good/bad comparison uses **proxy-weighted** near-degeneracy mass. A labeled two-atom reference control shows raw probability can go to zero while actual tilted probability goes to one.

These are finite conditional reductions and controls. The distribution of the tensor under the actual Wilson common measure, reference/proxy class balance, fixed-endpoint compatibility, physical spectrum, and continuum limit remain OPEN.

## Files and evidence

- `TRIGGERS.md`: sequential obstacles, not retrospective relabeling of calculations.
- `TR1-DETERMINANT-ENVELOPE.md`: all-concentration theorem and an admissible conditional realization.
- `TR2-FINITE-REMAINDER-AND-WALL.md`: finite regular correction, exact double-minimum treatment, fluctuation-power obstruction.
- `TR3-PROXY-WEIGHTED-WALL-BUDGET.md`: actual class/outer-law accounting and a precise exceptional contribution.
- `checks.py`: standard-library rational certificate calculations; SciPy is used only for a separately labeled floating quadrature diagnostic.
- `CHECKS.json`, `CHECKS.txt`: reproducible results. Rational numerator/denominator outputs are intentionally preserved.
- `EVENT-LEDGER.json`, `SOURCES.json`: source scope and genuine cycle count.
- `MANIFEST.sha256`: file integrity manifest, not proof certification.

Reproduce with `OPENBLAS_NUM_THREADS=1 python checks.py`. The script makes no random draws, has no unrecorded seed, and claims no MC, Lean, external Fable, or full Wilson-measure verification.

## Exact limits

The allowed fixed tensor realization uses three actual slab transverse edge coefficients `B_i=i_i`, `A_i=C_i^-1`, `v_x=v_y=1`, with `C_i=sqrt(1-m_i^2)+m_i i_i`. It establishes admissibility, not a thermal occupation probability or a pair of global magnetic sectors. The rare-event control law is explicitly artificial. A non-invariant orientation source or fixed endpoint invalidates the free Haar premise unless its likelihood or boundary cost is separately supplied.

Root should cold-review the proofs and merge only their scoped claims. No public-lab result is adopted on an abstract alone; unavailable 2026 Bingham texts are recorded as discovery-only.
