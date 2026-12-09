# Actual shared-face SU(2) vacuum dressing

This companion to ETD41 contains an explicit positive three-Wilson-loop trial,
a complete full-Gauss continuous theta implementation, and three integer
interval acceptances of the actual full nonvacuum/Perron ratio. The original
graph is two square faces sharing an edge, with seven spatial links. This is a
finite cell complex; it is not the full four-dimensional Yang–Mills lattice.

Start with [REPORT.md](REPORT.md). Its analytic results are PROVED-DRAFT.
The independently reproducible arithmetic status for beta 4, 8 and 16 is
EXACT-FINITE-CERTIFICATE, within the explicit analytic reduction and finite-graph
scope. The floating runs are separately labelled NUMERICAL-DIAGNOSTIC.

## Files

| File | Purpose |
|---|---|
| `REPORT.md` | Derivations, trial theorem, complete basis, certificate proof, scope |
| `theta_certificate.py` | Integer/dyadic interval acceptance; no floating acceptance |
| `trial_beta*_R*.json` | Explicit rational seeds, fixed before interval acceptance |
| `certificate_beta*_R*.json` | Exact rational results, including full spin tails |
| `theta_numeric.py` | Continuous quadrature and full retained angular spectrum |
| `theta_results.json`, `theta_refine.json` | Floating baselines and cutoff checks |
| `check_exact.py`, `exact.json` | Exact polynomial, 6j and independent radial checks |
| `make_seeds.py` | Optional floating proposal reproducing rational seed files |
| `SOURCES.md`, `EVENTS.json`, `TRIGGERS.md` | Proof-reading scope and event ledger |
| `CONCURRENT-INTAKE.md` | Duplicate exclusions and revisions |
| `CHECKS.md` | Executed commands, verification limits and review status |
| `SHA256SUMS` | Final payload checksums |

## Reproduce

Use Python 3 with SymPy, NumPy and SciPy. Exact certificate acceptance itself
imports neither NumPy nor SciPy. The supplied seed files suffice for it.

From this directory:

```bash
python check_exact.py > check_exact.log 2> check_exact.stderr
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python theta_numeric.py > theta_numeric.log 2> theta_numeric.stderr
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python theta_numeric.py --refine > theta_refine.log 2> theta_refine.stderr
python theta_certificate.py --beta 4 --R 6 > certificate_beta4.log 2> certificate_beta4.stderr
python theta_certificate.py --beta 8 --R 8 > certificate_beta8.log 2> certificate_beta8.stderr
python theta_certificate.py --beta 16 --R 12 > certificate_beta16.log 2> certificate_beta16.stderr
```

The three certificates assert the exact target `q < 1/10`. Their stronger
upward decimal bounds are 0.062762388, 0.059440290 and 0.058242877. The interval
JSON excludes elapsed time and can be compared byte for byte. Floating
diagnostics may vary with numerical library versions; exact acceptance does
not depend on the floating eigensolver, quadrature or a presumed eigenvector.

Optionally regenerate the proposal files with:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python make_seeds.py
```

This does not turn the proposal routine into an interval algorithm. Any exact
rational seed is legal in the acceptance formula; these seeds come from the
explicit positive trial, not from fitting a computed Perron vector.

## Limits

There is no external audit, Lean verification or four-dimensional Gibbs
simulation. The exact acceptance depends on the analytic graph reduction and
tail theorem stated in REPORT.md. The fixed-cell cold result also works in the
abelian analogue and does not prove confinement. Growing-boundary coherence,
all torus electric sectors, fixed physical time and continuum control remain
outside these certificates.
