"""Replay the theta Poisson certificate with explicit, exact acceptance gates.

Run from any working directory, including with ``python -I -B``.  The two
upstream modules must be siblings of this file.  They are loaded by absolute
file path, without depending on PYTHONPATH.  JSON goes to stdout; progress
goes to stderr.  Floating values and captured upstream PASS lines are only
diagnostics: the returned Fraction objects determine acceptance here.
"""

from __future__ import annotations

import argparse
from collections import defaultdict
import contextlib
from fractions import Fraction
import hashlib
import importlib.util
import io
import json
import math
from pathlib import Path
import platform
import sys
import time


CASES = (("1", 4, 22), ("2.299188", 5, 29), ("4", 7, 38), ("8", 9, 53))


def require(condition: bool, message: str) -> None:
    if not condition:
        raise RuntimeError(message)


def load_sibling(name: str):
    path = Path(__file__).resolve().with_name(name + ".py")
    spec = importlib.util.spec_from_file_location(name, path)
    require(spec is not None and spec.loader is not None, "Cannot load " + str(path))
    module = importlib.util.module_from_spec(spec)
    # airy_theta_certificate imports airy_theta_network by its normal name.
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def exact(value: Fraction) -> dict[str, str]:
    return {"numerator": str(value.numerator), "denominator": str(value.denominator)}


def exact_network_checks(network) -> dict[str, int | bool]:
    """Independently enforce T1 identities; no assert-dependent acceptance."""
    labels = network.labels(16)
    move_count = 0
    for a in labels:
        for face in (0, 1):
            row = network.moves(a, face)
            require(sum(p for _, p in row) == 1, "Fusion row does not sum to one")
            for b, p in row:
                require(p > 0 and min(b) >= 0, "Invalid positive fusion move")
                reverse = dict(network.moves(b, face))
                require(a in reverse, "Missing reverse fusion move")
                require(network.dim(a) * p == network.dim(b) * reverse[a],
                        "Detailed balance failed")
                move_count += 1

        def twice(first, second):
            result = defaultdict(Fraction)
            for b, p in network.moves(a, first):
                for c, q in network.moves(b, second):
                    result[c] += p * q
            return dict(result)

        require(twice(0, 1) == twice(1, 0), "Face multiplications do not commute")

    require(dict(network.moves((1, 0, 0), 1)) == {
        (1, 1, 0): Fraction(3, 4), (0, 0, 1): Fraction(1, 4)
    }, "Shared-spin fusion regression failed")
    return {"cutoff": 16, "labels": len(labels), "moves": move_count,
            "positive_stochastic_reversible_commuting": True}


def arithmetic_preflight(network, certificate, beta, ncut, order):
    """Check every relevant signed-int64 upper bound with Python integers."""
    Q = int(certificate.Q)
    limit = 1 << 63
    require(Q > 0, "The arithmetic grid must be positive")
    R = ncut + order // 2
    labels = network.labels(R)
    selected = set(labels)
    max_lower_row = max_upper_row = max_moves = 0
    for a in labels:
        lower = upper = count = 0
        for face in (0, 1):
            for b, p in network.moves(a, face):
                if b in selected:
                    low = int(certificate.floor(Q * p / 2))
                    high = int(certificate.ceil(Q * p / 2))
                    require(0 <= low <= high <= Q, "Invalid rounded walk entry")
                    lower += low
                    upper += high
                    count += 1
        max_lower_row = max(max_lower_row, lower)
        max_upper_row = max(max_upper_row, upper)
        max_moves = max(max_moves, count)
    require(max_moves <= 8 and max_lower_row <= Q and max_upper_row <= Q + 8,
            "Rounded sparse row bound failed")
    sparse_peak = Q * max_upper_row + Q - 1
    require(sparse_peak < limit, "Sparse multiplication could overflow int64")
    wl, wu, tail = certificate.poisson(beta, order)
    require(len(wl) == len(wu) == order + 1, "Poisson weight count mismatch")
    require(all(0 <= l <= u <= Q for l, u in zip(wl, wu)),
            "Invalid rounded Poisson weights")
    require(tail >= 0, "Negative Poisson tail")
    poisson_product_peak = max(wu) * Q + Q - 1
    poisson_sum_peak = sum(wu) + tail
    require(poisson_product_peak < limit and poisson_sum_peak < limit,
            "Poisson arithmetic could overflow int64")
    require(2 * (R - ncut + 1) > order, "Return-path truncation is insufficient")
    require(beta / (2 * ((ncut + 2) // 2 + 2)) < 1,
            "Electric Bessel-tail monotonicity condition failed")
    return {
        "grid": Q, "max_outgoing_contributions": max_moves,
        "maximum_lower_row_sum": max_lower_row,
        "maximum_upper_row_sum": max_upper_row,
        "sparse_product_plus_rounding_upper": sparse_peak,
        "poisson_product_plus_rounding_upper": poisson_product_peak,
        "poisson_accumulation_plus_tail_upper": poisson_sum_peak,
        "poisson_tail_grid_upper": int(tail),
        "signed_int64_limit_exclusive": limit,
        "all_bounds_safe": True,
    }


def main(argv=None) -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--provenance", default="INDEPENDENT-REPLAY")
    parser.add_argument("--source-commit", default=None,
                        help="Optional source commit identifier, recorded as supplied")
    args = parser.parse_args(argv)
    # Upstream also guards its series hypotheses with assertions.  Refuse
    # optimized execution, even though the acceptance gates below are explicit.
    require(sys.flags.optimize == 0, "Replay requires assertions enabled; do not use -O")
    if hasattr(sys, "set_int_max_str_digits"):
        sys.set_int_max_str_digits(0)
    network = load_sibling("airy_theta_network")
    certificate = load_sibling("airy_theta_certificate")
    import numpy
    import scipy

    directory = Path(__file__).resolve().parent
    files = ("airy_theta_network.py", "airy_theta_certificate.py",
             "airy_theta_independent_replay.py")
    report = {
        "schema": "theta-poisson-independent-replay-v1",
        "provenance": args.provenance,
        "source_commit_recorded_as_supplied": args.source_commit,
        "files_sha256": {name: hashlib.sha256((directory / name).read_bytes()).hexdigest()
                         for name in files},
        "environment": {"python": platform.python_version(), "numpy": numpy.__version__,
                        "scipy": scipy.__version__, "optimization_level": sys.flags.optimize},
        "acceptance": "Explicit Fraction comparisons; decimal numbers are diagnostic only",
        "network_checks": exact_network_checks(network),
        "cases": [],
    }
    threshold = Fraction(1, 10)
    for text_beta, ncut, order in CASES:
        beta = Fraction(text_beta)
        print(f"{args.provenance}: beta={text_beta}, N={ncut}, J={order}",
              file=sys.stderr, flush=True)
        started = time.perf_counter()
        arithmetic = arithmetic_preflight(network, certificate, beta, ncut, order)
        captured = io.StringIO()
        with contextlib.redirect_stdout(captured):
            lower, square_trace, tail = certificate.cert(beta, ncut, order)
        require(all(isinstance(x, Fraction) for x in (lower, square_trace, tail)),
                "Upstream returned a non-rational certificate")
        defect = square_trace - lower * lower
        margin = threshold * lower - tail
        slack = margin * margin - defect
        require(lower > 0, "Rayleigh lower bound must be positive")
        require(tail >= 0, "Electric tail must be nonnegative")
        require(defect >= 0, "Trace-square bound is inconsistent with Rayleigh bound")
        require(margin > 0, "The tail exhausts the requested spectral-ratio margin")
        require(slack > 0, "Exact rho < 1/10 acceptance gate failed")
        R = ncut + order // 2
        report["cases"].append({
            "beta": text_beta, "N": ncut, "J": order, "R": R,
            "compressed_dimension": len(network.labels(ncut)),
            "walk_dimension": len(network.labels(R)),
            "lower": exact(lower), "square_trace_upper": exact(square_trace),
            "electric_operator_tail_upper": exact(tail),
            "requested_rho_threshold": exact(threshold),
            "trace_square_defect_upper": exact(defect),
            "positive_margin": exact(margin), "positive_gate_slack": exact(slack),
            "exact_gate_pass": True,
            "diagnostics": {
                "lower_float": float(lower), "square_trace_float": float(square_trace),
                "tail_float": float(tail),
                "rho_upper_float": (math.sqrt(float(defect)) + float(tail)) / float(lower),
                "upstream_stdout": captured.getvalue().strip(),
                "elapsed_seconds": time.perf_counter() - started,
            },
            "arithmetic_checks": arithmetic,
        })
        print(f"{args.provenance}: beta={text_beta} exact gate passed", file=sys.stderr, flush=True)
    report["all_exact_gates_pass"] = True
    print(json.dumps(report, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
