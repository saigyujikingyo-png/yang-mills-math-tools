"""Routes for the public OpenAI / Anthropic math methods, using exact rationals."""

import argparse
import json
import sys
from fractions import Fraction as F
from math import ceil
from pathlib import Path

from replay import matching_pair, paired_circles


HERE = Path(__file__).resolve().parent


def read_json(path):
    if str(path) == "-":
        return json.load(sys.stdin)
    return json.loads(Path(path).read_text(encoding="utf-8"))


def rational(value):
    if type(value) not in (int, str):
        raise ValueError("use integers or quoted rational strings")
    return F(value)


def gram(entries):
    matrix = [[rational(x) for x in row] for row in entries]
    n = len(matrix)
    if not n or any(len(row) != n for row in matrix):
        raise ValueError("expected a nonempty square matrix")
    if any(matrix[i][j] != matrix[j][i] for i in range(n) for j in range(i)):
        raise ValueError("matrix must be symmetric in the same basis")

    def product(u, v):
        return sum(u[i] * matrix[i][j] * v[j] for i in range(n) for j in range(n))

    basis = [[F(i == j) for i in range(n)] for j in range(n)]
    positive = negative = zero = 0
    witness = None
    while basis:
        pivot = next((i for i, u in enumerate(basis) if product(u, u)), None)
        if pivot is None:
            pair = next(((i, j) for i, u in enumerate(basis)
                         for j in range(i) if product(u, basis[j])), None)
            if pair is None:
                zero = len(basis)
                break
            i, j = pair
            sign = 1 if product(basis[i], basis[j]) < 0 else -1
            basis[i] = [a + sign * b for a, b in zip(basis[i], basis[j])]
            pivot = i
        u = basis.pop(pivot)
        q = product(u, u)
        if q < 0:
            negative += 1
            if witness is None:
                witness = {"v": list(map(str, u)), "q": str(q)}
        else:
            positive += 1
        for i, v in enumerate(basis):
            coefficient = product(u, v) / q
            basis[i] = [a - coefficient * b for a, b in zip(v, u)]
    trace = sum(matrix[i][i] for i in range(n))
    square_trace = sum(x * x for row in matrix for x in row)
    lower = ceil(max(F(0), trace) ** 2 / square_trace) if square_trace else 0
    return {"inertia": [positive, negative, zero], "trace": str(trace),
            "trace_square": str(square_trace), "positive_rank_lower_from_traces": lower,
            "negative_witness": witness}


def frontier(nodes, target):
    """Find the first undischarged premises, using only the submitted labels."""
    active = set()
    cache = {}

    def visit(name):
        if name in active:
            raise ValueError(f"dependency cycle through {name}")
        if name not in nodes:
            raise ValueError(f"unknown premise {name}")
        if name in cache:
            return cache[name]
        node = nodes[name]
        state = node["state"]
        if state not in ("checked", "open", "refuted"):
            raise ValueError(f"unknown state in {name}")
        active.add(name)
        blocked = set()
        for premise in node["requires"]:
            blocked.update(visit(premise))
        active.remove(name)
        if state == "refuted" or (state == "open" and not blocked):
            blocked.add(name)
        cache[name] = blocked
        return blocked

    blockers = sorted(visit(target))
    return {"target": target, "all_listed_premises_checked": not blockers,
            "first_unresolved": [{"id": key, **nodes[key]} for key in blockers]}


def focus(rows):
    """Order same-scale discriminating measurements by their reported resolution."""
    ranked = []
    for row in rows:
        ratio = rational(row["halfwidth_over_half_split"])
        if ratio < 0 or len(row["model_contrast_intervals"]) != 2:
            raise ValueError("supply a nonnegative resolution ratio and two contrast intervals")
        included = []
        for interval in row["model_contrast_intervals"]:
            lo, hi = map(rational, interval)
            if lo > hi:
                raise ValueError("reversed contrast interval")
            included.append(lo <= 0 <= hi)
        ranked.append((ratio, row["id"], included))
    return [{"id": name, "halfwidth_over_half_split": str(ratio),
             "both_models_compatible_with_supplied_intervals": all(included),
             "zero_in_model_contrasts": included} for ratio, name, included in sorted(ranked)]


def calibrate(case):
    """Fit a declared finite linear family and evaluate separately supplied rows."""
    fit = case["fit"]
    if not fit or not case["holdout"]:
        raise ValueError("supply fitting rows and at least one separate holdout")
    size = len(fit[0]["basis"])
    rows = fit + case["holdout"]
    if not size or any(len(row["basis"]) != size for row in rows):
        raise ValueError("basis size mismatch")
    if len({str(row["id"]) for row in rows}) != len(rows):
        raise ValueError("fit and holdout need distinct row identifiers")
    table = [[*(rational(x) for x in row["basis"]), rational(row["value"])] for row in fit]
    pivot_rows = {}
    for j in range(size):
        k = len(pivot_rows)
        found = next((i for i in range(k, len(table)) if table[i][j]), None)
        if found is None:
            continue
        table[k], table[found] = table[found], table[k]
        table[k] = [x / table[k][j] for x in table[k]]
        for i, row in enumerate(table):
            if i != k and row[j]:
                table[i] = [x - row[j] * y for x, y in zip(row, table[k])]
        pivot_rows[j] = k
    if any(not any(row[:-1]) and row[-1] for row in table):
        return {"status": "inconsistent_fit"}
    if len(pivot_rows) != size:
        return {"status": "underdetermined", "rank": len(pivot_rows)}
    coefficients = [table[pivot_rows[j]][-1] for j in range(size)]
    residuals = {}
    for row in case["holdout"]:
        prediction = sum(rational(x) * c for x, c in zip(row["basis"], coefficients))
        residuals[row["id"]] = rational(row["value"]) - prediction
    return {"status": "holdout_fails" if any(residuals.values()) else "matches_listed_rows",
            "coefficients": list(map(str, coefficients)),
            "holdout_residuals": {k: str(v) for k, v in residuals.items()}}


def audit_examples(examples):
    results = {}
    for key, case in examples["forms"].items():
        result = gram(case["matrix"])
        if result["inertia"] != case["inertia"]:
            raise ArithmeticError(f"inertia mismatch in {key}")
        if "old_cut" in case and result["negative_witness"]["q"] != case["old_cut"]:
            raise ArithmeticError(f"previous Wilson certificate differs in {key}")
        results[key] = {"inertia": result["inertia"], "old_cut_reproduced": "old_cut" in case}
    graph = examples["dependencies"]
    pending = frontier(graph, "original-gap")["first_unresolved"]
    if {row["id"] for row in pending} != {"uniform-propagation", "ward-matching"}:
        raise ArithmeticError("dependency example lost a premise")
    rows = focus(examples["measurements"])
    if rows[0]["id"] != "lag5-integrated" or not all(
            row["both_models_compatible_with_supplied_intervals"] for row in rows):
        raise ArithmeticError("archived measurement resolution changed")
    fits = {k: calibrate(v) for k, v in examples["calibrations"].items()}
    if (fits["two-poles"]["coefficients"] != ["1/3", "2/3"] or
            fits["two-poles"]["status"] != "matches_listed_rows" or
            fits["three-node-fit"]["holdout_residuals"] != {"time3": "0", "time4": "-1/30720"}):
        raise ArithmeticError("calibration controls changed")
    return {"forms": results, "first_open": [row["id"] for row in pending],
            "best_archived_measurement": rows[0], "holdouts": fits,
            "circle_kernels": paired_circles(), "prefix": matching_pair(24)[2]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    routes = commands.add_parser("route", help="list methods or open a method card")
    routes.add_argument("method", nargs="?")
    routes.add_argument("--lab", choices=["OpenAI", "Anthropic"])
    form = commands.add_parser("gram", help="exact inertia and a negative direction")
    inputs = form.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--file", help="JSON array, or - for stdin")
    inputs.add_argument("--example")
    fr = commands.add_parser("frontier", help="first open premises of a declared dependency graph")
    fr.add_argument("target", nargs="?", default="original-gap")
    fr.add_argument("--file", help="JSON object of nodes, or - for stdin")
    attention = commands.add_parser("focus", help="rank candidate readouts on one uncertainty convention")
    attention.add_argument("--file", help="JSON array of readouts, or - for stdin")
    fit = commands.add_parser("calibrate", help="fit an exact basis, test separate rows")
    inp = fit.add_mutually_exclusive_group(required=True)
    inp.add_argument("--file", help="JSON with fit and holdout rows, or - for stdin")
    inp.add_argument("--example")
    probe = commands.add_parser("probe", help="evaluate a polynomial on the matched spectra")
    probe.add_argument("order", type=int)
    probe.add_argument("coefficients", nargs="+", help="constant term first")
    commands.add_parser("check", help="replay project controls and two published relaxation witnesses")
    args = parser.parse_args()
    try:
        examples = read_json(HERE / "examples.json")
        if args.command == "route":
            methods = read_json(HERE / "methods.json")
            if args.lab:
                methods = [m for m in methods if args.lab in m["labs"]]
            if args.method:
                result = next((m for m in methods if m["id"] == args.method), None)
                if result is None:
                    raise ValueError("no matching method")
            else:
                result = [{"id": m["id"], "labs": m["labs"], "when": m["when"]} for m in methods]
        elif args.command == "gram":
            matrix = read_json(args.file) if args.file else examples["forms"][args.example]["matrix"]
            result = gram(matrix)
        elif args.command == "frontier":
            nodes = read_json(args.file) if args.file else examples["dependencies"]
            result = frontier(nodes, args.target)
        elif args.command == "focus":
            result = focus(read_json(args.file) if args.file else examples["measurements"])
        elif args.command == "calibrate":
            case = read_json(args.file) if args.file else examples["calibrations"][args.example]
            result = calibrate(case)
        elif args.command == "probe":
            if args.order < 0 or len(args.coefficients) > args.order + 2:
                raise ValueError("provide degree at most order+1, with a nonnegative order")
            p = list(map(rational, args.coefficients))
            reference, alternative, _ = matching_pair(args.order)
            left = sum(a * m for a, m in zip(p, reference))
            right = sum(a * m for a, m in zip(p, alternative))
            result = {"reference": str(left), "gapless": str(right), "difference": str(right - left)}
        else:
            result = audit_examples(examples)
    except (KeyError, ValueError, OSError, ZeroDivisionError) as error:
        parser.error(str(error))
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
