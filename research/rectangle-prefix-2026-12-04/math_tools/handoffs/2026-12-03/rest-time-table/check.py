"""Bound the two-time loss in the same units as the original state."""
import hashlib
import json
from fractions import Fraction as F
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

HERE = Path(__file__).resolve().parent
TEAM = HERE.parent / "corner-team"
spec = spec_from_file_location("rectangle", TEAM / "seed32-evidence.py")
rect = module_from_spec(spec)
spec.loader.exec_module(rect)

def check(run):
    side = run["side"]
    rate, step = (F(43, 100), 8) if side == 4 else (F(27, 100), 6)
    cap = [8 * side**3 * rate**((run["period"] - j)//step) + F(1, 10**10) for j in range(5)]
    a = F(3, 100)
    # In the basis (M, (P-a)M), these are the entries of G(loss)-G(norm)/2.
    polys = [(1,), (-a, 1), (a*a, -2*a, 1)]
    entries = []
    for poly in polys:
        coeff = [F(0)] * 5
        for j, term in enumerate(poly):
            coeff[j] += term/ F(2)
            coeff[j+2] -= term
        vals = [sum(c * F.from_float(row["conditional"][j][0]) for j, c in enumerate(coeff))
                for row in run["rows"]]
        pad = sum(abs(c)*eps for c, eps in zip(coeff, cap))
        entries.append(rect.interval(vals, pad)[1:])
    lo0, lo2 = entries[0][0], entries[2][0]
    det_lower = lo0*lo2 - max(abs(x) for x in entries[1])**2
    assert lo0 > 0 and lo2 > 0 and det_lower > 0
    old = rect.compute(run, "conditional")["working"]
    assert old["captured_over_remaining"][0] > .14
    return {"L": side, "matrix": [[float(x) for x in bounds] for bounds in entries],
            "det_lower": float(det_lower), "new_fraction_lower": old["captured_over_remaining"][0]}

if __name__ == "__main__":
    data = TEAM / "seed32-evidence-chains.json"
    assert hashlib.sha256(data.read_bytes()).hexdigest() == rect.CHAIN_SHA256
    for run in json.loads(data.read_bytes())["runs"][:2]:
        print(json.dumps(check(run)))

