# OM1–OM3 actual original-score returns

Three linked new ETD cycles, base `5cf5d30cb3be4117c765938f6e792a708ee44cdf`, 2026-12-07. These pay finite original Wilson moments and projected-score enclosures, with a countercontrol preventing improper amplification. They do not pay the physical coarse twist balance gate.

Read in order: `OM1-ACTUAL-ENDPOINTS.md`, `OM2-FIBER-CERTIFICATE.md`, `OM3-SCALAR-AMPLIFICATION.md`, `SOURCE-SCOPE.md`, `EVENT-LEDGER.json`.

Reproduce (Python standard library only):

```sh
python om_checks.py --cycle OM1 --output OM1-CHECKS.json
python om_checks.py --cycle OM2 --cells 256 --output OM2-CHECKS.json
python om_checks.py --cycle OM2-ENV --cells 1024 --output OM2-ENV-CHECKS.json
python om_checks.py --cycle OM3 --output OM3-CHECKS.json
```

The arithmetic uses exact rationals, integer square roots, a proved positive-series tail, and outward decimal display. No MC, spin truncation, fitted effective action, or numeric regression bias is hidden. The six-face free-boundary model and the eleven-face full two-free-link Dirichlet conditional are different actual finite source laws; their numerical values are not interchangeable. The locally reversed face is not a global magnetic twist cocycle.

Root's separately derived R10 private-control certificate uses the same model to avoid nonlinear fiber integration and to certify the entire response path. That is a separate mathematical return; our sample-time response enclosure is not asserted to bound the full path by itself. Cross-review and replay are excluded from the three-cycle count.
