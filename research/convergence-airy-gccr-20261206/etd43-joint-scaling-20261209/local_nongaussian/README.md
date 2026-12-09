# ETD43 local non-Gaussian Wilson comparison

Read [REPORT.md](REPORT.md) for three linked analytical returns:

- **NG1:** optimized geodesic radial-Gaussian private-star replacement has a
  genuine original-law volume cost; local affinity loss5/(192h²).
- **NG2:** chord coordinates remove the first local defect, but optimized
  Gaussian replacement retains loss15/(4096h⁴). This prevents an invalid
  coordinate-invariant interpretation of NG1.
- **NG3:** a positive rational approximation of the exact chord Haar
  Jacobian gives a uniform original-law/slab-kernel comparison with degree
  O(log²(r/epsilon)), retaining all exterior interactions.

All three are **PROVED-DRAFT**. The physical mass gap and actual vacuum
construction remain open. NG3 is a representation-degree result, not an
efficient many-body integration algorithm. Exact F0 star integration was
already available and is not counted anew.

[Triggers](TRIGGERS.md), [events](EVENTS.json), [source/read scope](SOURCES.md),
[checks](checks.json), [execution log](checks.log), [limitations](OPEN-INPUTS.md).

Reproduce the frozen checker from any directory:

```bash
python /absolute/path/to/local_nongaussian/checks.py --quick --out /tmp/ng-replay.json
```

The published run used Python3 with NumPy, SciPy and mpmath at60 digits.
The executable checks are exact finite moment/geometry identities and
floating one-dimensional diagnostics, not interval certification or Wilson
Gibbs sampling. The `--quick` switch selects h16,64,256 in both charts, exactly
the six high-precision optimization cases in the frozen output.
