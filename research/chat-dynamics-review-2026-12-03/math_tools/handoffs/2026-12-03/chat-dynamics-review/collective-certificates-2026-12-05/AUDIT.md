# Audit and reproduction scope

## Status

Four analytic notes are provided for independent review. They are not Lean formalizations. The finite controls do not stand in for continuous-measure estimates, actual weak-coupling Wilson matrix enclosures, an infinite-volume proof or continuum reconstruction.

The main conditional advances are:

1. A weighted finite-window certificate in the original temporal-representative Wilson law, with a transfer decay rate of order the square root of its auxiliary gap. The full-window cyclic version has a weaker boundary input than the clipped-window version.
2. A finite-source extension with explicit omitted and cross-block costs, obtained from the ordinary positive Wilson kernel. The exact physical-loss lift removes physical-loss cross terms only.
3. Noncommuting compact-orbit score bounds at finite precision, with an actual-source weighted consequence and explicit remaining Ward geometry costs.
4. A capped integral comparison that charges a time-dependent physical-loss remainder logarithmically in its integrated coefficient.

An actual conditional radius bound at all finite coupling is also proved. It controls local radial bad events under observation-measurable weights. It does not establish a uniform holonomy or near-stabilizer estimate.

## Independent proof review

- The root agent read all four notes and checked the weighted-square coefficient comparison, projection locality, physical covariance passage, PSD cutoff remainder, physical-loss completion, orbit derivative order and capped comparison.
- The orbit agent independently reviewed the block proof before the cyclic variant and rederived its support and variance inequalities. It then reviewed the signed finite-source extension and root capped budget.
- The signed agent independently reviewed the root capped comparison and the final cyclic block variant: raw trace to Perron law, gauge-invariant restriction, the union-of-endpoints covariance and nested-projection physical price.
- The final signed note explicitly uses bilateral physical/vacuum compression. The cutoff transfer itself need not preserve the exact vacuum complement.
- The new singular-orbit construction is an analytic support-shape obstruction, with deterministic finite matrix checks. It does not claim an actual propagated physical source attains the prescribed gradient, and it supplies no uniform lower bound on the probability of the shrinking neighborhoods.

These are internal independent reviews, not external peer acceptance.

## Reproduction

Run python3 check.py from this packet after installing requirements.txt. The runner copies the four programs into temporary directories, invokes isolated Python subprocesses and compares their output with the frozen reports. It never overwrites the child reports.

| Suite | What runs | What does not run |
|---|---|---|
| root | 250 exact rational algebra controls for scalar damping, caps, terminal ratios and illustrative budgets | The true Wilson initial-response or integrated-production bound |
| signed | 5,680 exact rational controls for positive truncations, loss lifts, Schur costs, stochastic order and finite innovation examples | An enclosed continuous weak-coupling response matrix |
| blocks | Exact tent sums, Wilson neighbor counts, strong-coupling margin, binary two-block/cyclic bridge, and Gaussian scale/scan controls | A weak-coupling conditional-window eigenvalue enumeration |
| orbit | Deterministic S3 quadrature, a circle control and explicit cubic gauge matrices; numerical tolerances are in the script | Wilson Monte Carlo or interval certification of the orbit integrals |

The combined count 5,930 is only root plus signed. It does not count analytic theorems or add floating quadrature nodes as independent proofs. No new Lean result is claimed. Orbit uses NumPy 2.3.5. The aggregate runner allows floating variation of 1e-10 relative / 1e-11 absolute for the orbit report and retains the script's own stronger mathematical consistency assertions.

## Dependency and boundary cautions

- Fixed finite-volume Perron separation follows from the positive compact kernel. Its use in taking a stationary limit does not supply a volume-independent physical mass.
- The cyclic raw trace is an auxiliary law. The physical transfer is obtained on gauge-invariant observables after the Perron limit; this is not a claim that the finite raw trace equals the gauge-projected physical thermal trace.
- A worst-exterior window estimate is a stronger requirement than the physical vacuum target. The earlier conditional O(4) example has not been identified with this packet's boundary class. The proof distinguishes an illustrative temporal-link O(4) conditioning from its active spatial-link temporal representative.
- The finite-source trace remainder can grow severely with volume. Its convergence at a fixed box is not a bound uniform in boxes.
- General Poincaré/entropy-factorization assumptions from the literature remain assumptions when applied to Wilson. The packet does not use them to smuggle in a desired gap.
- A coefficient multiplying physical loss may be affordable through the capped logarithmic budget. Its dependence on volume, cutoff and the initial regime must still be supplied.
- The continuum physical matching and full spectral coverage require the project's original hypotheses or a separate proof. No automatic transfer from one shear channel to every excitation is asserted here.

## Publication

This packet is appended to the existing research review branch and PR. It preserves historical reports and their fixed source pins. It does not replace a controller verdict, merge a production theorem, start production chains or signal that another thread has consumed the handoff.
