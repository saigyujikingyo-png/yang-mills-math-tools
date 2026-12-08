# Executed finite controls

2026-12-08. Run: `python weak_source/checks.py` from the containing packet, or invoke the script by its full path. Output: **ALL CHECKS PASS**. Seed: `2026120830`. The JSON and log beside the script are the actual final-run outputs.

## What was checked

| Mathematical role | Executed control | Scope |
|---|---|---|
| W1 actual-marginal bookkeeping | 32 positive rational joint laws, 32 bounded caps each: **1,024 exact cases** | Exact `Fraction` marginals, signed adjoints, row loss, weak inequalities, and the profile majorant |
| W1 changing marginals | 80 independently generated finite chains, five caps each: **400 product/cap cases**; 1,600 desired-tolerance bounds; 1,200 polynomial-profile bounds | Each chain's consecutive marginals are propagated from its own positive transitions; the many tolerance/exponent checks are not separate generated chains |
| W1 nonlinear rate and trap | 120 nonlinear worst-case recursions; 18 checkpoints from three rare-trap profiles | Tests the inverse-power rate and exposes the slow remainder cost; no uniform Wilson profile is inferred |
| W2 source tilts | 240 positive normalized likelihoods; five exact rare-event normalization controls and five numerical entropy equalities | Checks the binary partition divergence, Holder bounds, normalization, and source-weighted event cost |
| W3 norm and tail adapters | 388 actual finite conditional steps, each checked in four `L^p` norms (1,552 inequalities) and one Orlicz functional; 500 clipping, 400 terminal `L^p`, 400 terminal Orlicz, 400 exterior quadratic `L^p`, and 500 square-tail bounds | These are multiple inequalities on 100 generated chains, not independent Wilson samples |
| W3 failure mode | Five exact rare-source mass controls, with 15 numerical centered Bernoulli moment checks | Demonstrates loss of uniform integrability after normalization |
| W4 full source span | Eight exact rare-span Gram/envelope controls; 160 complex source-matrix cases; 80 terminal-transport Gram cases | Checks Hermitian order and all source interference, separately from the distinct positive transport Gram |
| W5 coverage | 120 actual-weighted finite projection budgets; five strictly positive even-kernel rare-source cases | Tests the explicit approximation error and the separation between bounded-cap and all-source norms |
| W5 legitimate continuous source diagnostics | 80 continuous `SU(2)` closed-loop gauge transformations; six 256-node weighted-Haar character Gram quadratures | Exact group geometry is evaluated in floating point. The weighted-Haar model is one holonomy, not the interacting four-dimensional Wilson Gibbs law |

There are **1,042 exact rational case checks** in total. Their labels and the separately numerical checks are machine-readable in `checks.json`. Repeated inequalities or exponents do not create extra ETD research cycles.

## Three informative outcomes

1. With trap mass `p=0.01`, cross-block parameter `epsilon=0.001`, and 100,000 steps, the old fixed-remainder floor is about `0.0538721`, while the profile majorant is about `4.80231e-10`. This succeeds only because the test model's smaller-remainder profile is known explicitly, and its price is proportional to `1/epsilon`. That profile is not available for the physical Wilson bands from the existing hypotheses.
2. With trap mass `1e-5`, cross-block parameter `1e-10`, and 100 steps, a certified squared bounded-cap norm is `9.9999998013e-6`, while the signed `L^2` operator norm is `0.9999999899001`. The normalized rare source has envelope `1e5` and retains essentially unit norm. This is a positive-even finite interface counterexample to a free all-source conclusion.
3. Four bounded normalized characters in a one-holonomy `SU(2)` weighted-Haar law have actual Gram condition number about `4.54e8` at `beta=30`, compared with `16` at `beta=0`. Their basis functions remain bounded; actual normalization has become ill conditioned. The displayed values are numerical diagnostics, not certified asymptotic bounds for four-dimensional Wilson sources.

## Numerical precision and limits

The maximum positive inequality residual was `2.220446049250313e-16`. The maximum **scaled equality** residual was `1.5307439316103455e-8`, arising within the deliberately ill-conditioned continuous source-Gram checks; those envelope-dimension checks use tolerance `2e-7`, while ordinary checks use `3e-10`. These are distinct error summaries. No interval arithmetic, rigorous Bessel-tail evaluation, proof-kernel check, or interacting Wilson Gibbs sampling was performed by this subchain.

The finite checks support the formulas and scope tests in the proof notes. They do not prove the actual mesoscopic weak profile/reserve, normalized-source uniform integrability, refinement source coverage, or physical spectral matching.
