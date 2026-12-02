"""Compile a signed block of open Wilson paths with a common right path.

Run from the project root with python3 -B -m scalar.ir_shared_path.
The rational rows control a specified part of the full spatial target.
"""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction
import gzip
import json
from pathlib import Path

from .energy_range_loop_bound import bessel_upper, heatbath_edges
from .overlap_path_gram import in_half, inv, refl
from .ward_overlap_attack.indirect import BETA, PERIODS, reduced


def half_pair(left, right, axis):
    return reduced(left + inv(refl(right, axis)))


def endpoint(path):
    return tuple((path.count(axis) - path.count(-axis)) % period
                 for axis, period in enumerate(PERIODS, 1))


def align(left, right, common, axis):
    if right == common:
        return left
    for space_axis in (1, 2, 3):
        if space_axis != axis and refl(right, space_axis) == common:
            return refl(left, space_axis)
    raise ValueError("These open paths do not have a matched right leg.")


def signed_block(base, thermal, gram, scale):
    word_table = base["word_table"] + thermal["additional_word_table"]
    target = {i: Fraction(c) for i, c in base["target"]}
    stored = thermal["positive_two_level_witness"]
    normalization = scale * Fraction(stored["thermal_pair_weight_exact"])
    candidate = {i: normalization * Fraction(v)
                 for i, v in stored["word_values_before_single_scale"]}
    selected = [p for p in gram["failing_paths"] if p["off_diagonal_word_id"] in target]
    common = tuple(selected[0]["right_path"])
    axis = selected[0]["axis"]
    diagonal = half_pair(common, common, axis)
    diagonal_id = selected[0]["right_diagonal_id"]
    assert diagonal == tuple(word_table[diagonal_id])
    assert len(selected) == len({p["off_diagonal_word_id"] for p in selected}) == 6
    legs = []
    for path in selected:
        i = path["off_diagonal_word_id"]
        right = tuple(path["right_path"])
        left = align(tuple(path["left_path"]), right, common, axis)
        assert path["axis"] == axis and path["right_diagonal_id"] == diagonal_id
        assert endpoint(left) == endpoint(common)
        assert in_half(left, axis, -1) and in_half(common, axis, -1)
        assert half_pair(left, common, axis) == tuple(word_table[i])
        assert candidate[i] == scale * Fraction(path["off_diagonal_value"])
        legs.append((i, left, target[i]))
    norm_terms = defaultdict(Fraction)
    for _, left, c in legs:
        for _, other, d in legs:
            norm_terms[half_pair(left, other, axis)] += c * d
    norm_terms = {word: c for word, c in norm_terms.items() if c}
    radius = bessel_upper(6 * BETA)
    def bound(word):
        return radius ** len(heatbath_edges(word, PERIODS))
    # The empty loop, when present, is exactly one.
    upper = sum((abs(c) if w else c) * bound(w) for w, c in norm_terms.items())
    l1 = sum(abs(c) for _, _, c in legs)
    assert all(len(heatbath_edges(half_pair(left, left, axis), PERIODS)) == 2
               for _, left, _ in legs)
    triangle_upper = (l1 * radius) ** 2
    upper = min(upper, triangle_upper)
    assert upper > 0
    selected_value = sum(c * candidate[i] for i, _, c in legs)
    full_value = sum(c * candidate.get(i, 0) for i, c in target.items())
    d_value = candidate.get(diagonal_id, Fraction(0))
    assert full_value == scale * Fraction(stored["target_positive_exact"]) == selected_value > 0
    assert d_value == 0
    # For all physical completions D + t² N - 2t S >= 0, with N <= upper.
    ruler = selected_value / upper
    cut_upper = d_value + ruler ** 2 * upper - 2 * ruler * selected_value
    assert cut_upper == -selected_value ** 2 / upper < 0
    return {
        "channel": gram["channel"], "scale": str(scale), "axis": axis,
        "common_right_path": common, "right_diagonal_id": diagonal_id,
        "failure_counts_by_diagonal": dict(Counter(p["right_diagonal_id"] for p in gram["failing_paths"])),
        "six_target_legs": [{"id": i, "left_path": left, "coefficient": str(c)}
                            for i, left, c in legs],
        "norm_row": [{"word": w, "coefficient": str(c)} for w, c in sorted(norm_terms.items())],
        "l1": str(l1), "norm_upper": str(upper), "triangle_upper": str(triangle_upper),
        "selected_value": str(selected_value), "full_value": str(full_value),
        "remaining_value": str(full_value - selected_value), "right_diagonal": str(d_value),
        "adaptive_ruler": str(ruler), "strict_cut_upper": str(cut_upper),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scale", type=Fraction, default=Fraction(1, 4))
    parser.add_argument("--json", action="store_true")
    args = parser.parse_args()
    if not 0 < args.scale <= 1:
        parser.error("the archived test family uses 0 < scale <= 1")
    directory = Path(__file__).with_name("ward_overlap_attack")
    def load(name):
        with gzip.open(directory / name, "rt") as handle:
            return json.load(handle)
    inputs = [load(name) for name in ("indirect_certificate.json.gz",
                                     "indirect_thermal_certificate.json.gz",
                                     "path_gram_certificate.json.gz")]
    rows = [signed_block(*data, args.scale) for data in zip(*inputs, strict=True)]
    if args.json:
        print(json.dumps(rows, indent=2))
    else:
        for row in rows:
            print(row["channel"], "right diagonal", row["right_diagonal_id"],
                  "norm words", len(row["norm_row"]), "remaining target", row["remaining_value"],
                  "norm upper", float(Fraction(row["norm_upper"])),
                  "triangle upper", float(Fraction(row["triangle_upper"])),
                  "cut upper", float(Fraction(row["strict_cut_upper"])))


if __name__ == "__main__":
    main()
