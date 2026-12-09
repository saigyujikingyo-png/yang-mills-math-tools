# Executed checks and frozen replay

Four authors' final programs were copied byte-for-byte to fresh directories and
executed by run_frozen_checks.py. All returned0/PASS with empty stderr. Author
and copied script SHA256 values agree before and after each run. REPLAY.json
records Python version, command, thread settings, output hashes, tolerance and
the sole ignored nondeterministic JSON path (`seconds` in the dressed result).

Three result files are byte-identical to author outputs. The dressed result is
compared recursively at absolute tolerance1e-11 and relative tolerance1e-9,
excluding elapsed seconds; all substantive entries pass. This numerical
comparison is not an interval enclosure. The original scripts are not edited
by the runner and no incoming author's absent archive is claimed as replayed.

## Actual test scope

| Program | Evidence | Interpretation |
|---|---|---|
| check_phase_obstruction.py | 9720 original spatial face incidences,8488 unchanged-side faces,77 private witnesses,240 continuous quaternion sign identities;7 continuous square spectra,35 full-window inequalities;60 polygon closures,3 actual low-deficit phase trials | Exact geometry/algebra where discrete; continuous finite-cutoff spectra and quadrature are floating diagnostics; no Wilson Gibbs |
| boundary_audit/checks.py | 625 exact inverse-deficit character integrals,2145 exact angular squared coefficients,66 continuous Gegenbauer integrals,5 full-angular complex-vector decompositions,4 continuous square spectra/vacuum-and-interference comparisons | Full angular formulas are tested; physical continuum claim not certified |
| dressed_vacuum/checks.py | 117 exact Racah6j-squared identities,3 commutators away from cutoff boundary,6 actual theta cutoff spectra,24 connected all-mode product evaluations | Some depth parameters repeat at small L;24 is evaluations, not24 independent cases. No interval eigenvalue or joint-limit certificate |
| infrared_gaussian/checks.py | 48 noncommuting determinant comparisons,3 independent Mehler quadratures,16 distinct full-mode slab rows,6 local magnetic ansatz cases,4 whole chains,18 off-diagonal kernel quadratures | Exact specified Gaussian law; no data-driven approximation of Wilson |

Maximum reported continuous errors: Gegenbauer9.54e-14; noncommuting log
determinant1.73e-14; independent Mehler quadrature4.86e-13. Exact polygon closure
is proved analytically; floating closure errors are about1.18e-15 on generic
tests. Very small center-shifted square Rayleigh numbers at large beta can
reach floating cancellation/resolution limits and are explicitly not relatively
certified. No computation count is advertised as independent Gibbs samples.

## Representative checks of the actual claim

The beta16 theta, cutoff30,7816-state physical basis gives q=.043604242043,
G1 Rayleigh=.997091533881 and coupled G-trial Rayleigh=.999983285865.
Full-deflation upper estimates are respectively .046637762468 and .043621640313.

The actual square polygon trials at beta512,1024,2048 have overlap errors below
3.2e-16, beta times every relevant deficit about24.61,24.77,24.84, and Rayleigh
fractions about .00628. They confirm the finite continuous model can have
excellent true spectral contraction while a small-curvature wrong reference is
orthogonal to vacuum. They do not promote that reference to low physical energy.

## Evidence exclusions

No outside model or human audit, Lean kernel, outward interval eigenvalue solve,
full original4D interacting Gibbs, target logarithmic-refinement calculation,
or spatially infinite-volume spectrum was executed. Inherited probabilistic
and reflection-positive inputs remain separately identified. PKR's independent
small-graph interval certificates retain their own authors' evidence and are
not this packet's tests.
