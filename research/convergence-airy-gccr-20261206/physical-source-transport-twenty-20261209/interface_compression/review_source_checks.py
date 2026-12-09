#!/usr/bin/env python3
"""Zero-event scoped review check: Cauchy constants in source_occupation L2."""
from pathlib import Path
import hashlib
import json

import sympy as s

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "source_occupation"
checks = 0
for degree in range(13):
    for ell in range(degree + 1):
        n, alpha = degree - ell, s.Rational(2 * ell + 1, 2)
        c = s.Matrix(n + 1, n + 1, lambda i, j: 1 / (i + j + alpha + 1))
        inverse = c.inv()
        for i in range(n + 1):
            diagonal = (2 * i + alpha + 1) * s.prod(
                ((i + k + alpha + 1) / (i - k)) ** 2 for k in range(n + 1) if k != i)
            assert inverse[i, i] == diagonal
            checks += 1
        assert s.trace(inverse) <= 3 * (degree + 1) ** 2 * (3 * (degree + 1)) ** (2 * degree)
        u = sum(s.Rational(2 ** (2 * j + 1), 2 * j + 1) for j in range(n + 1))
        assert u <= s.Rational(8, 3) * 4 ** degree
        checks += 2
names = ["L2-COUPLED-BLOCK-BARRIER.md", "L4-PHYSICAL-SCORE-REGULARITY.md",
         "L5-ADAPTIVE-MAGNETIC-TRANSPORT.md", "L1-LOW-ENERGY-CONDITIONAL-EXCESS.md", "CONTRACT.md"]
report = {
    "status": "PASS",
    "scope": "Same-team scoped review; exact Cauchy and U_n constants through J=12; no independent model or primary retrieval replay.",
    "exact_checks": checks,
    "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    "reviewed_sha256": {name: hashlib.sha256((SOURCE / name).read_bytes()).hexdigest() for name in names},
}
text = json.dumps(report, indent=2, sort_keys=True) + "\n"
(HERE / "REVIEW-SOURCE-OCCUPATION.json").write_text(text)
print(text, end="")
