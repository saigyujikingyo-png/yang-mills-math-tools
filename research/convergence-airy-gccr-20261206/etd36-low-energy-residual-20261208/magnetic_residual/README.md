# ETD36-LER magnetic residual: five linked returns

Base: **59566bd0a01a4edcf7ea95d2c4be81c0e2a95921**. This child chain
completed **five** trigger / primary-proof retrieval / substantive return
events, MR1--MR5. It contributes five to the parent round's ledger; it
does not by itself fulfill the inherited twenty-event quota. Reviews,
checks, source refresh, repair of a printed underflow and publication
add zero events. All mathematical results remain **PROVED-DRAFT**.

## Results

| Event | New result | Remaining price |
|---|---|---|
| [MR1](MR1-RELATIVE-POSITIVE-SCHUR.md) | Sharp retained-block Schur bound for a positive relative remainder: C*(x-D)^-1C <= U(tau-U)/(x-tau+U) | Actual finite residual Gram and an accepted physical-time margin |
| [MR2](MR2-POSITIVE-RESIDUAL-GRAM.md) | A direct positive residual Gram, approximated with error delta_res*tau through conditional Poisson tails | Magnetic/propagation feature integration, rank and Gram conditioning |
| [MR3](MR3-CYCLE-RANK-PIN-PRICE.md) | Physical pin smoothing costs H_theta^b1(W); forest-only pins preserve the full physical spectrum exactly | Cycle constraints, magnetic normalization and refinement cost |
| [MR4](MR4-CENTER-COMPLETE-PIN-FIBERS.md) | Exact center stabilizer and minimal normalized orbit of2^k pin fibers, with no extra fiber factor in the heat norm | Original-to-cycle-pinned spectral comparison |
| [MR5](MR5-CENTER-PIN-ARTIFICIAL-SLOW-MODE.md) | An actual continuous SU(2) cycle shows exponentially slow central-pin dynamics despite an inverse-polynomial original gap | Special skeleton comparisons must pay the removed continuous holonomies |

### The quantitative residual improvement

For the inherited actual middle-cut approximation F<=L=A^(2q+1), let
E=L-F, P=ran(F), U=PEP, and suppose the actual relative positive kernel
comparison pays 0<=E<=tau I. With x>tau the true finite Schur operator
is bounded by

    F_0 + x U ((x-tau)I+U)^-1.

This uses measured U and avoids the inherited B_max spatial price for
that residual. MR2 makes U directly accessible as a positive Gram:

    Uhat <= U <= Uhat + delta_res*tau I.

The relative error comes from approximating the omitted kinetic series,
not from independently subtracting nearly equal full magnetic moments.
The actual Wilson magnetic factors and Gauss projection remain in all
features. Neither result makes their evaluation or rank inexpensive by
itself; the parent's thermal compression addresses a separate rank gate.

### The exact pin-domain improvement and its boundary

A maximal forest in W consists of gauge coordinates, so only the b1(W)
remaining chord constraints need smoothing. But a winding pin cycle can
break a center action. The retained group is exactly the annihilator of
the image of H1(W;F2) in H1(T3;F2). Completing its central pin-fiber orbit
restores the full action, with actual cross-fiber entries and the explicit
probability factor1/2^k. That operation still does not restore continuous
cycle holonomies.

MR5 makes this limitation quantitative on the exact continuous Wilson
cycle. For fixed cycle length ell,

    gamma_original ~ 3ell/(2beta),
    gamma_pin <= C_ell beta^(3(ell-1)/2) exp(-2beta/ell).

At rotor time spacing1/beta, the original fixed-time ratio stays below1
while the center-complete pinned ratio tends to1. This refutes automatic
two-sided spectral-rate matching, not a separately paid one-sided lower
bound from a slower pinned model. It is not a four-dimensional no-go.

## Actual checks

The final `python check_magnetic_residual.py` run exited0 with empty
stderr. Its [machine-readable results](CHECK-RESULTS.json) and
[stdout](CHECK.stdout.log) record:

| Evidence type | Assertions / scope |
|---|---|
| Rational arithmetic |798 assertions: sharp/noncommuting Schur matrices, positive character residuals, physical finite Z2 pin controls |
| Exact F2 geometry |2,241 assertions on27 pin graphs in a4x4x4 spatial torus and their full center actions |
| High precision |673 assertions, including continuous conditional-tail envelopes and positive SU(2) Haar integrals |
| Ordinary quadrature |104 assertions across8 magnetic single-plaquette controls at two Haar resolutions |

In the simple four-edge continuous Wilson cycle, the actual values were:

| beta | Original normalized gap | Center-complete pin gap |
|---:|---:|---:|
|8 |0.5495313729 |0.008210822647 |
|32 |0.1734130753 |2.1968589434e-14 |
|128 |0.04596837148 |1.2768788829e-62 |

These are high-precision diagnostics, independently expressed as
positive Haar quadratures and character sums, not interval certificates.
The proof is the analytic bound in MR5. Single-plaquette quadrature
changes were below1.4e-15; the displayed positive omitted-character
bounds range from about1.1e-859 to3.1e-466. The initial floating
serialization underflow is retained in [diagnostics](diagnostics/README.md).

## Provenance and review

- [TRIGGERS.md](TRIGGERS.md) records the actual prelookup obstacles,
  including the transparently repaired MR1 clock bracket.
- [EVENTS.json](EVENTS.json) records deduplicated returns and unpaid gates.
- [SOURCES.md](SOURCES.md) distinguishes proof reads, discovery and shared
  [public-lab/community refresh](../SOURCE-REFRESH.md).
- [VERIFICATION.md](VERIFICATION.md) separates exact, numerical and
  unavailable validation.
- [REVIEW-INCOMING.md](REVIEW-INCOMING.md) records actual same-model
  separate-task audits. They are not independent outside-model reviews.
- [LATE-CONCURRENT-REVIEW.md](LATE-CONCURRENT-REVIEW.md) distinguishes
  concurrent kinetic-image/spatial-cut compression from the present
  residual and thermal-feature gates. It credits SMA20's protected-set
  cochain and local locking mechanisms at zero additional novelty count.

No original4D Gibbs sampling, new Lean run, rigorous interval acceptance,
external independent model or human review is claimed. The actual
low-spectrum residual, uniform signed contraction, full physical source
matching, spatial extension and continuum mass gap remain **OPEN**.
