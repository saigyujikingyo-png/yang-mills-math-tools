# Reproduce the finite evidence

Run from this packet directory. Python 3.12.16 was used; `REPLAY.json` records the observed runtime. `coarse`, `scalar`, and the independent EC reviewer use only the Python standard library. JD's separately labelled numerical disk diagnostics use NumPy 2.3.5 and SciPy 1.17.0. PS high-precision diagnostics use mpmath 1.3.0. Their rational acceptances do not depend on convergence of a Monte Carlo sampler.

Commands used, with standard output compared to the indicated saved file:

```bash
OPENBLAS_NUM_THREADS=1 python angular/jd_checks.py
OPENBLAS_NUM_THREADS=1 python coarse/checks.py
OPENBLAS_NUM_THREADS=1 python physical/checks.py
OPENBLAS_NUM_THREADS=1 python scalar/sb_checks.py
OPENBLAS_NUM_THREADS=1 python reviews/review_ec_checks.py
```

| Program | Saved output | Acceptance scope |
|---|---|---|
| angular/jd_checks.py | angular/JD-CHECKS.json | .352 and (.3,.37) rational certificates, 101 tensor identities, 99 cycle-group sizes; 48 disk cases diagnostic only |
| coarse/checks.py | coarse/CHECKS.json | 199 spherical moment checks, 25 rational gauge checks, 255 support checks, six all-spin intervals, exact FP/KP calibrations |
| physical/checks.py | physical/CHECKS.json | One exact rational negative reflection determinant; finite-flow and free-field high-precision diagnostics labelled separately |
| scalar/sb_checks.py | scalar/SB-CHECKS.json | Exact finite path/bridge controls, 256 parity powers, 2382 circuit-multiplicity checks, source-projector countercontrol and source-moment rational acceptance |
| reviews/review_ec_checks.py | reviews/REVIEW-EC-CHECKS.json | Independent all-spin reenclosure using lmax=18, 43 direct Bessel terms and a different tail, plus the temporal-neutral 2+6 embedding |

The final five outputs were byte-identical to the saved corresponding logs. The reviewer checker was made portable by changing only its author-directory lookup to `../coarse` relative to its own location; proof hashes and mathematical code were preserved. Source-dependent hypotheses such as `C_W<=2^64` are clearly hypotheses, not numerically established universal facts.

`SHA256SUMS` checks the package. `VERIFICATION.json` separately records that the 15 pre-existing text manifests (642 entries) and all 41 released-manifest paths matched their existing hashes before publication. This is integrity verification, not a new proof of historical statements. No historical manifest was rewritten.

No production Wilson ensemble, independent Markov-chain sampling guarantee, new Lean kernel run, external Fable audit or physical RG certificate is contained in these commands.
