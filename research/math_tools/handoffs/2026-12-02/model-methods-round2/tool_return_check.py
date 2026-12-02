"""Exact replay of block threshold cuts, the K=24 pair and a released HYM index."""
import argparse
import csv
import hashlib
import io
import json
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from math import comb
from pathlib import Path
from zipfile import ZipFile

from replay import matching_pair


def threshold_cells(law, score, blocks, kappa=F(1, 2), block_weights=None):
    """Integrate two ordered thresholds over constant rectangles and half squares."""
    levels = sorted(set(score.values()))
    weights = {x: mass for x, mass in law.items()}
    partitions = []
    if block_weights is None:
        block_weights = [F(1)] * len(blocks)
    assert len(blocks) == len(block_weights) and all(c >= 0 for c in block_weights)
    for block, block_weight in zip(blocks, block_weights):
        groups = defaultdict(dict)
        for x, mass in weights.items():
            outside = tuple(bit for i, bit in enumerate(x) if i not in block)
            groups[outside][x] = mass
        partitions.append((block_weight, list(groups.values())))

    def cut(group, s, t):
        low = sum(mass for x, mass in group.items() if score[x] <= s)
        high = sum(mass for x, mass in group.items() if score[x] > t)
        return low * high / sum(group.values())

    def variance(group):
        mass = sum(group.values())
        mean = sum(w * score[x] for x, w in group.items()) / mass
        return sum(w * (score[x] - mean) ** 2 for x, w in group.items())

    total = local = failed = unmet = F()
    intervals = list(zip(levels, levels[1:]))
    for i, (a, b) in enumerate(intervals):
        s = (2 * a + b) / 3
        for j in range(i, len(intervals)):
            c, d = intervals[j]
            t = (c + 2 * d) / 3
            twice_area = (b - a) * (d - c) * (1 if i == j else 2)
            global_cut = cut(weights, s, t)
            local_cut = sum(w * cut(group, s, t) for w, groups in partitions for group in groups)
            total += twice_area * global_cut
            local += twice_area * local_cut
            failed += twice_area * global_cut * (local_cut < kappa * global_cut)
            unmet += twice_area * max(0, kappa * global_cut - local_cut)
    assert total == variance(weights)
    assert local == sum(w * variance(g) for w, groups in partitions for g in groups)
    assert local / total >= kappa * (1 - failed / total)
    return [str(v) for v in (total, local, local / total, failed / total, unmet / total)]


def locked_controls():
    result = {}
    for n in (2, 3):
        points = list(product(range(2), repeat=n))
        eps = F(1, 100)
        law = {x: (eps if sum(x) % 2 else 1 - eps) / 2 ** (n - 1) for x in points}
        assert sum(law.values()) == 1
        if n == 3:
            for a, b in ((0, 1), (0, 2), (1, 2)):
                assert all(sum(w for x, w in law.items() if (x[a], x[b]) == v) == F(1, 4)
                           for v in product(range(2), repeat=2))
        for label, coeff in (("first", [F(1), F(0)]), ("graded", [F(1, 3), F(2, 3)])):
            row = coeff + [F(0)] * (n - 2)
            score = {x: sum(v * bit for v, bit in zip(row, x)) for x in points}
            for x, y in product(points, repeat=2):
                assert abs(score[x] - score[y]) <= sum(v for v, a, b in zip(row, x, y) if a != b)
            key = f"{n}_bits_{label}"
            result[key] = {
                "singleton_sum": threshold_cells(law, score, [(i,) for i in range(n)]),
                "block_12": threshold_cells(law, score, [(0, 1)])
            }
            if label == "first":
                assert result[key]["singleton_sum"] == ["1/4", "99/10000", "99/2500", "1", "1151/2500"]
                assert result[key]["block_12"] == ["1/4", "1/4", "1", "0", "0"]
    return result


def positive_controls():
    fair = {x: F(1, 4) for x in product(range(2), repeat=2)}
    graded = {x: F(sum(x), 2) for x in fair}
    cuts = threshold_cells(fair, graded, [(0,), (1,)])
    assert cuts[:4] == ["1/8", "1/8", "1", "1/4"]
    # Exact center-subgroup counterpart of the one-plaquette Haar argument.
    p = F(1, 100)
    face = {x: (p if sum(x) % 2 else 1-p)/8 for x in product(range(2), repeat=4)}
    score = {x: F(sum(x) % 2) for x in face}
    face_cuts = threshold_cells(face, score, [(i,) for i in range(4)], block_weights=[F(1, 4)]*4)
    assert face_cuts == ["99/10000", "99/10000", "1", "0", "0"]
    return {"fair_two_bits": cuts, "one_plaquette_center_subgroup": face_cuts}


def reference(power):
    return F(2 ** (power + 1) - 1, (power + 1) * 4 ** power)


def independent_tail(top):
    """Build the tail moments from centered symmetry, not raw forward moments."""
    central = [F(1)] + [F(0)] * top
    for n in range(2, top + 1, 2):
        central[n] = sum(comb(n, j) * central[j] * F(1, (n - j + 1) * 2 ** (n - j))
                         for j in range(0, n, 2)) / (2 ** n - 1)
    return [sum(comb(n, j) * F(3, 4) ** (n - j) * central[j] / 2 ** j
                for j in range(0, n + 1, 2)) for n in range(top + 1)]


def fixed_spectrum():
    k = 24
    tail = independent_tail(k + 1)
    # P_j(2z-1) has explicit binomial coefficients, here z=4x-1.
    z_mom = [sum(comb(n, j) * 4 ** j * (-1) ** (n-j) * tail[j] for j in range(n + 1))
             for n in range(k + 2)]
    legendre = [sum((-1) ** (n-j) * comb(n, j) * comb(n+j, j) * z_mom[j]
                    for j in range(n + 1)) for n in range(k + 2)]
    epsilon = F(1, 2) / sum((2 * j + 1) * abs(legendre[j]) for j in range(k + 1))
    # Solve the monomial projection in the Gram matrix of the reference law.
    matrix = [[reference(i + j) for j in range(k + 1)] + [tail[i]] for i in range(k + 1)]
    for j in range(k + 1):
        pivot = matrix[j][j]
        assert pivot > 0
        matrix[j] = [v / pivot for v in matrix[j]]
        for i in range(k + 1):
            if i != j:
                scale = matrix[i][j]
                matrix[i] = [x - scale * y for x, y in zip(matrix[i], matrix[j])]
    coeff = [r[-1] for r in matrix]
    ref = [reference(i) for i in range(k + 2)]
    alt = [r + epsilon * (tail[i] - sum(c * reference(i + j) for j, c in enumerate(coeff)))
           for i, r in enumerate(ref)]
    old_ref, old_alt, meta = matching_pair(k)
    assert (ref, alt, str(epsilon)) == (old_ref, old_alt, meta["tail_mass"])
    lead = comb(2 * (k + 1), k + 1) * 4 ** (k + 1)
    assert alt[-1] - ref[-1] == epsilon * legendre[-1] / lead > 0
    circles = {}
    for a, b in ((6, 12), (8, 16)):
        normalizer = sum(ref[j] for j in (0, a, b, a + b))
        assert normalizer == sum(alt[j] for j in (0, a, b, a + b))
        count = 0
        for n, other in ((a, b), (b, a)):
            for j in range(n + 1):
                powers = (j, n-j, j+other, n-j+other)
                r = sum(ref[i] for i in powers) / normalizer
                z = sum(alt[i] for i in powers) / normalizer
                assert r == z and (j not in (0, n) or r == 1)
                count += 1
        circles[f"{a},{b}"] = {"labelled_readouts": count, "normalizer": str(normalizer)}
    return {"matches": 25, "epsilon": str(epsilon), "next_difference": str(alt[-1] - ref[-1]),
            "circles": circles}


def hym_report(path):
    if path.suffix == ".zip":
        with ZipFile(path) as archive:
            entries = [n for n in archive.namelist() if n.rsplit("/", 1)[-1] == "index.csv"]
            assert len(entries) == 1
            raw = archive.read(entries[0])
    else:
        raw = path.read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    assert digest == "d0fe18da88f3dc501503afe6b5448c902411b8c5cf69609d7e856b2f4e73ef4d"
    rows = list(csv.DictReader(io.StringIO(raw.decode("utf-8"))))
    groups = defaultdict(list)
    for r in rows:
        groups[r["problem_id"]].append(r)
    assert len(rows) == 416 and len(groups) == 52
    assert all(sorted(int(r["pass"]) for r in group) == list(range(1, 9)) for group in groups.values())
    verdicts = Counter(r["verdict"] for r in rows)
    reasons = Counter(r["reason_category"] for r in rows)
    solved_per_problem = [sum(r["verdict"] == "solved" for r in group) for group in groups.values()]
    assert verdicts["solved"] == 296 and min(solved_per_problem) == 1
    return {"index_sha256": digest, "selected_problems": len(groups), "runs": len(rows),
            "verdicts": dict(verdicts), "reason_categories": dict(reasons),
            "solved_histogram": dict(sorted(Counter(solved_per_problem).items()))}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--hym-index", type=Path, help="official unzipped index.csv or full release zip")
    args = parser.parse_args()
    output = {"threshold_columns": ["global", "local", "ratio", "failed_fraction", "unmet_per_global"],
              "cut_checks": locked_controls(), "positive_controls": positive_controls(),
              "fixed_spectrum": fixed_spectrum()}
    if args.hym_index:
        output["hym"] = hym_report(args.hym_index)
    print(json.dumps(output, indent=2))
