# Checks and frozen execution — ETD43-PBSD

The root executed `run_frozen_checks.py` using Python at `/opt/codex/runtimes/codex-primary-runtime/dependencies/python/bin/python3` with NumPy 2.3.5, SciPy 1.17.0, mpmath 1.3.0 and SymPy 1.14.0. Each core program was copied to a fresh directory; before/copy/after program SHA256 values agree. Four commands exited zero with empty stderr and their result JSON files were byte-identical to the frozen author outputs. The machine-readable receipt and copied stdout/stderr/results are [REPLAY.json](REPLAY.json) and `replay/`.

| Program | Paid finite check | Interpretation |
|---|---|---|
| `root/check_positive_bridge.py` | 150 fractional-kernel points, 216 Laplace-derivative signs, 16 four-cycle clock distinctions, four actual continuous-square Perron bridge checks with complex sources | High-precision or continuous spectral quadrature diagnostics; analytic positivity comes from the original theorem and its full Wilson adaptation. The truncation estimate is analytic, but numerical evaluation is not an outward interval certificate. |
| `boundary_prepare/checks.py` | Exact Q(sqrt2) first/second correction polynomials and coefficient identities; six actual continuous-character beta diagnostics | Exact finite algebra and floating operator truncations are separately identified. No claimed full target spectral certificate. |
| `signed_loss/check_signed_loss.py` | 18 exact support cases/16,380 vectors, exact source moments and small-ball/concentration constants, nine complete planar cold spectra and 2,560 relative-matrix checks | Abstract finite support identities and the explicitly identified cold Gaussian limit; no four-dimensional interacting Wilson Gibbs experiment. |
| `physical_certificate/checks.py` | 247 exact representation identities, eight outward rational scalar Bessel intervals, 30 retained angular-block diagnostics, 105 score integrals, 500,050 character controls and 15 rank examples | Scalar rational intervals do not certify a complete physical spectrum. All remaining continuous numerical diagnostics are kept at that level. |

No optional broad test reruns were added after these risks were resolved. The subsequent PC2 time-record clarification and integrated PC1 liminf/limsup wording change affect no code or mathematical formula used by the checks.

The figure generator reads the frozen boundary-preparation output and the proved ordered-cold formulas. Its SVG/data/source are included. The PNG is only a generated display derivative. No plot is treated as a proof or as data from a new Gibbs run.

Replays are same-model computational verification. There is no Lean run, external independent-model review, target four-dimensional Gibbs run, or complete growing-lattice spectral interval acceptance. The incoming parallel PCVC note's reported local checks were not executed from repository bytes here.

