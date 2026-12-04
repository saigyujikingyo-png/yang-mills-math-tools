"""Exact two-column evaluation on the frozen round-38 Wilson work event."""
from decimal import Decimal
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parent.parent
DIGESTS = {
    "innovation36-measure": "d08bcec7fe3f526f44d28a2e36c2f7537a48e378802c97eec8519c0b7c341e73",
    "physical37-measure": "03abcc588f7cc33de5da159249a0b9a0d1a6104a653ad9ff99b3e03acd816a60",
    "physical38-measure": "2c08f915cedf123f5598c4344fee64bb7ea3d92a28e95647c496e1ad81dee4d4",
}
PAD = F(1, 10**16)


def read_report(name):
    raw = (ROOT / name / "report.json").read_bytes()
    if sha256(raw).hexdigest() != DIGESTS[name]:
        raise ValueError(f"Changed input {name}/report.json")
    return json.loads(raw, parse_float=Decimal)


def interval(raw):
    """Allow for the printed binary64 endpoints in all three reports."""
    return F(raw[0]) - PAD, F(raw[1]) + PAD


def plus(a, b):
    return a[0] + b[0], a[1] + b[1]


def times(t, pair):
    values = [t * v for v in pair]
    return min(values), max(values)


def row_vertices(lines):
    """Exact vertices of the bounded polygon a*x+b*y <= v."""
    vertices = set()
    for (a, b, v), (d, e, w) in combinations(lines, 2):
        det = a * e - b * d
        if not det:
            continue
        x, y = (v * e - b * w) / det, (a * w - v * d) / det
        if all(i * x + j * y <= k for i, j, k in lines):
            vertices.add((x, y))
    if len(vertices) < 3:
        raise ValueError("Empty or degenerate response polygon")
    return sorted(vertices)


def gram_pair(t, entries):
    pp, pb, pm, bb, bm, mm = map(interval, entries)
    qq = plus(plus(times(t * t, pp), times(2 * t, pb)), bb)
    qm = plus(times(t, pm), bm)
    return qq, qm, mm


def gram_upper_vertices(diag1, off, diag2):
    vertices = [(diag1[1], v, diag2[1]) for v in off]
    if not all(a > 0 and a * d > b * b for a, b, d in vertices):
        raise ValueError("A proposed Gram upper vertex is not positive definite")
    return vertices


def setup(box, t, s):
    previous = read_report("innovation36-measure")["boxes"][str(box)]
    sources = previous["intersection_source"]
    archive = read_report("physical37-measure" if box == 4 else "physical38-measure")
    w = gram_pair(t, archive["w_gram" if box == 4 else "W"])
    h = gram_pair(t, archive["h_gram" if box == 4 else "H"])
    f = [plus(x, times(s, y)) for x, y in zip(w, h)]
    f_vertices = gram_upper_vertices(*f)
    d_vertices = gram_upper_vertices(*(interval(sources[k]) for k in ("d11", "d1n", "dnn")))

    slopes = [interval(a) for a in archive["slopes"]]
    x_lo, x_hi = plus(slopes[1], times(t, slopes[0]))
    lines = [(1, 0, x_hi), (-1, 0, -x_lo)]
    alphas = {"mirror": F(53988 if box == 4 else 47070, 10**6),
              "svd": F(244 if box == 4 else 232, 4096)}
    for key, alpha in alphas.items():
        old = previous["weak"][key]
        low, high = plus(interval(old["slab_B"]["C"]),
                         times(t, interval(old["transverse_P"]["C"])))
        slope = F(1, 20) - alpha
        lines.extend([(slope, 1, high), (-slope, -1, -low)])
    first_row = row_vertices(lines)
    second_row = product(interval(sources["m1"]), interval(sources["mn"]))
    r_vertices = [(x, y, z, w) for (x, y), (z, w) in product(first_row, second_row)]
    determinants = [x*w - y*z for x, y, z, w in r_vertices]
    if not (min(determinants) > 0 or max(determinants) < 0):
        raise ValueError("Enclosure has a singular response")
    return r_vertices, f_vertices, d_vertices


def corner_budget(case, s):
    """Prepare the numerator of (1+s)*R^T F^{-1} R for each Gram corner."""
    r_vertices, f_vertices, d_vertices = case
    records = []
    for (x, y, z, w), (a, b, d), source in product(r_vertices, f_vertices, d_vertices):
        det_f = a*d - b*b
        p = (1+s) * (d*x*x - 2*b*x*z + a*z*z) / det_f
        q = (1+s) * (d*x*y - b*(x*w+y*z) + a*z*w) / det_f
        r = (1+s) * (d*y*y - 2*b*y*w + a*w*w) / det_f
        records.append(((p, q, r), source))
    return records


def accepts(records, s, eps):
    price = 1 + s * eps
    for (p, q, r), (a, b, d) in records:
        m, n, k = p - price*a, q - price*b, r - price*d
        if m < 0 or k < 0 or m*k < n*n:
            return False
    return True


def threshold(box, t, s, units=10**9):
    case = setup(box, t, s)
    records = corner_budget(case, s)
    lo, hi = 0, units
    if not accepts(records, s, F(0)):
        return len(records), None
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if accepts(records, s, F(mid, units)):
            lo = mid
        else:
            hi = mid
    return len(records), lo
