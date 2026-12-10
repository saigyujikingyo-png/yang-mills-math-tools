"""Offline audit of the fixed survey, transfer tests and 4D reweighting diagnostics."""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import math
import re
from fractions import Fraction as Q
from pathlib import Path
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
ZIP_SHA = "81efdf2700a780002d69966fa60f7164a4eecaea1859156c85fd07de7a269697"
M = 16 * 1024
COLS = ("from", "to", "log_max", "sum_scaled", "sum_scaled_sq")


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def survey(pdf_dir=None):
    assert digest(HERE / "sources.json") == "2e20a1304182dcb08ac2167488c415dfef0ad5c7992b65c404a3ed0793fba88c"
    d = json.loads((HERE / "sources.json").read_text(encoding="utf8"))
    assert d["baseline"]["n"] == d["local_feeds"]["n"] == 11
    assert d["baseline"]["sha256"] == "4b0bca062f6bd0c2716125644365a0cc01cd1ba909885c23da9e423273a72582"
    records = {k: v for k, v in d["fixed"].items() if "baseline" in v}
    assert len(records) == 8
    assert all(v["local_feeds"] == v["head"] for v in records.values())
    moves = {k for k, v in records.items() if v["head"] != v["baseline"]}
    assert moves == {"openai/math", "davidsd/sdpb", "anthropics/formal-math", "google-deepmind/superhuman"}
    assert all(records[k]["base"] == records[k]["baseline"] for k in moves)
    in_window = {k for k in moves if "2026-12-04" <= records[k]["committed_utc"][:10] <= "2026-12-10"}
    assert in_window == {"openai/math", "davidsd/sdpb"}
    assert len(d["indexes"]) == 24
    for i, vi in enumerate(d["search"], 1):
        assert vi["head_count"] == sum(i in ent["queries"] for ent in d["indexes"].values())
    for k in ("fixed", "indexes"):
        assert all(re.fullmatch("[a-f0-9]{40}", ent["head"]) for ent in d[k].values())
    for repo, files in d["anchors"].items():
        assert repo in d["fixed"] or repo in d["indexes"]
        assert all(re.fullmatch("[a-f0-9]{40}", value) for value in files.values())
    sets = {}
    for cat, counts in (("hep-lat", [9, 6, 10, 6, 4]), ("math-ph", [42, 38, 90, 46, 28])):
        day = d["announcement_lists"][cat]["ids_by_utc_date"]
        assert sorted(day) == [f"2026-12-{n:02d}" for n in (4, 7, 8, 9, 10)]
        assert [len(day[t]) for t in sorted(day)] == counts
        ids = {ident for group in day.values() for ident in group}
        assert len(ids) == sum(counts)
        sets[cat] = ids
    unique = set.union(*sets.values())
    assert len(unique) == 278 and len(d["papers"]) == 13
    for key, p in d["papers"].items():
        assert key.endswith("v1") and key[:-2] in unique
        assert p["pages"] > 0 and re.fullmatch("[a-f0-9]{64}", p["pdf_sha256"])
        if pdf_dir:
            assert digest(pdf_dir / (key + ".pdf")) == p["pdf_sha256"]
    print("arXiv 35 + 244 -> 278, overlap", sorted(set.intersection(*sets.values())),
          "PDF hashes checked" if pdf_dir else "13 PDF metadata records")
    print("Tracked GitHub heads changed in window:", ", ".join(sorted(in_window)))


def geometry():
    # x=(x1,x2) and a 34-plaquette based at (x,0,0).
    for L in (4, 6, 8, 12, 16, 24):
        m = L // 2
        swap = lambda x: (x[1], x[0])
        h = lambda x: (x[0] - x[1]) % L
        for j in range(L):
            x = ((j + m) % L, j)
            y = swap(x)
            assert h(x) == h(y) == m and y != x and swap(y) == x
            assert y == tuple((s + m) % L for s in x)
            assert swap((j, j)) == (j, j)
            # Change just the +3 link at x to -I on the all-identity field.
            def plaquette(z):
                links = [(z, 0, 0, 3), (z, 1, 0, 4), (z, 0, 1, 3), (z, 0, 0, 4)]
                return math.prod(-1 if e == (x, 0, 0, 3) else 1 for e in links)
            f = plaquette(x) - plaquette(y)
            tf = plaquette(swap(x)) - plaquette(swap(y))
            assert f * tf == -4
    # The pair envelope is attained at r^2=20. The 8/3 linear bound is sharp:
    # 8/3 - (6+r)(r^2-4)/(4r^2) = (6-r)(3r^2+4r+12)/(12r^2).
    for k in range(1, 601):
        r = Q(k, 100)
        if r * r <= 12:
            val = Q(4)
        else:
            x = (r*r-12)/(2*r)
            val = 4-x*x
            assert val == 16-(r-x)**2 == (36-r*r)*(r*r-4)/(4*r*r)
            assert Q(8, 3)-(6+r)*(r*r-4)/(4*r*r) == (6-r)*(3*r*r+4*r+12)/(12*r*r)
        assert 0 <= val <= Q(8, 3)*(6-r)
    assert Q(4) - Q(4, 5) == Q((36-20)*(20-4), 4*20) == Q(16, 5)
    print("Diagonal half-torus sign and temporal pair envelope OK")


def fisher():
    # At beta=1, a=log(2), the k-th transfer ratio is 2^(-2^(1-k)).
    # Instead choose a=2^(n-1)*log(2) for an exact rational finite-algebra check.
    for n in range(1, 7):
        q = [Q(1, 2**(2**(n-k))) for k in range(1, n+1)]
        assert all(0 < x < 1 for x in q)
        eigen = [math.prod((x for j, x in enumerate(q) if mask >> j & 1), start=Q(1))
                 for mask in range(2**n)]
        assert eigen.count(1) == 1
        D, t = 8, 3
        Z = sum(x**D for x in eigen)
        assert Z == math.prod(1+x**D for x in q)
        num = sum(Q(1, 4**(j+1))*y**(D-t)*eigen[i ^ (1 << j)]**t
                  for i, y in enumerate(eigen) for j in range(n))
        assert num/Z == sum(Q(1, 4**(j+1))*(x**t+x**(D-t))/(1+x**D) for j, x in enumerate(q))
    print("Thermal trace and source on 1..6 independent spins OK")


def weighted_test():
    # Six parallel links in a star have distinct starts on all L >= 4.
    # Six target staples sum to zero, with temporal pair of norm two.
    targets = [(0, 1), (0, 1), (0, -1), (0, -1), (1, 0), (-1, 0)]
    assert all(x*x+y*y == 1 for x, y in targets)
    assert tuple(map(sum, zip(*targets))) == (0, 0)
    assert tuple(map(sum, zip(*targets[:2]))) == (0, 2)
    for L in (4, 6, 8, 12):
        starts = {tuple(s % L if i == j else 0 for i in range(4)) for j in (1, 2, 3) for s in (-1, 1)}
        assert len(starts) == 6
    # pi < 4, log(5184) < 9 by the positive Taylor series, e < 3.
    assert Q(8, 3*4**3) == Q(1, 24) and 24*6**3 == 5184
    assert sum(Q(9**k, math.factorial(k)) for k in range(11)) > 5184
    assert 72 + 6*9 + 18 == 144
    assert Q(1, 4*3**2) == Q(1, 36)
    # x^2 exp(-x/8) has its positive stationary point at x=16.
    assert 2*16-Q(16**2, 8) == 0 and 16**2 == 256
    # alpha=1: concrete, very rare finite events with p=2^(-100 beta).
    # These are algebraic proxy masses. The Wilson lower bound is analytic.
    for beta in (2, 4, 8, 16, 32):
        p = Q(1, 2**(100*beta))
        w0 = 1-Q(1, beta)
        w1 = w0+Q(1, beta)/p
        assert p*w1+(1-p)*w0 == 1 and w1 <= 1/p
        assert p*w1*100*beta < 101
        assert p*w1*Q(beta**2, 36) >= Q(beta, 36)
    print("Weighted curvature cutoff, local cancellation and entropy witness OK")


def recalc(path):
    assert digest(path) == ZIP_SHA
    cols = [[] for _ in range(33)]
    with ZipFile(path) as z:
        assert z.namelist() == [f"ladder-{i:02d}.txt.gz" for i in range(16)]
        for name in z.namelist():
            lines = gzip.decompress(z.read(name)).decode("ascii").splitlines()
            assert len(lines) == 1027 and lines[0].startswith("# L 4 T 8 beta 2.299188 K 33 ")
            for t, line in enumerate(lines[2:-1], 1):
                v = line.split()
                assert int(v[0]) == 4*t and len(v) == 38
                for col, number in zip(cols, v[1:34], strict=True):
                    col.append(float(number))
    assert all(len(col) == M for col in cols)
    rows = []
    for i, j in [(32, 0), (0, 32)] + [(i, i+1) for i in range(32)] + [(i, i-1) for i in range(32, 0, -1)]:
        w = [(j-i)*s/32 for s in cols[i]]
        c = max(w)
        y = [math.exp(z-c) for z in w]
        rows.append((i, j, c, math.fsum(y), math.fsum(u*u for u in y)))
    return rows


def replay(path, refresh):
    csv_path = HERE / "weights.csv"
    if refresh:
        assert path is not None
        with csv_path.open("w", newline="") as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(COLS)
            writer.writerows(recalc(path))
    with csv_path.open(newline="") as f:
        reader = csv.reader(f)
        assert tuple(next(reader)) == COLS
        rows = [(int(i), int(j), float(c), float(s), float(q)) for i, j, c, s, q in reader]
    assert len(rows) == 66
    if path is not None:
        for got, want in zip(recalc(path), rows, strict=True):
            assert got[:2] == want[:2]
            assert all(math.isclose(x, y, rel_tol=5e-14) for x, y in zip(got[2:], want[2:], strict=True))
        print("Original 16 x 1024 x 33 Wilson scores verified")
    d = {}
    for i, j, c, s, q in rows:
        assert 1 <= q <= s <= M and s*s <= M*q*(1+1e-14)
        d[i, j] = (c+math.log(s/M), s*s/q, 1/s)
    assert len(d) == 66
    expected = {
        (32, 0): (-438.382630590, 1.00446679, .997772165, .27919549, .461918219),
        (0, 32): (-421.389583244, 1.00000004, .999999978, .27131687, -.413466871),
    }
    for (a, b), reference in expected.items():
        step = 1 if b > a else -1
        batch = [d[i, i+step] for i in range(a, b, step)]
        logw, ess, dominance = d[a, b]
        minimum = min(e for _, e, _ in batch)/M
        accumulated = math.fsum(r[0] for r in batch)
        got = (logw, ess, dominance, minimum, accumulated)
        assert all(abs(x-y) < 6e-9 for x, y in zip(got, reference, strict=True))
        print(f"{a}-> {b}: direct log mean={logw:.9f}, ESS={ess:.8f}/{M}, peak share={dominance:.9f}, "
              f"min adjacent ESS fraction={minimum:.8f}, sum of adjacent log means={accumulated:.9f}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--archive", type=Path, help="recompute all weights from the pinned ladder ZIP")
    ap.add_argument("--pdf-dir", type=Path, help="check downloaded <arXivID>v1.pdf files")
    ap.add_argument("--refresh", action="store_true", help="write weights.csv from the specified archive")
    opts = ap.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions required. Run without -O.")
    survey(opts.pdf_dir)
    geometry()
    weighted_test()
    fisher()
    replay(opts.archive, opts.refresh)
