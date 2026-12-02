"""Rebuild a positive point on the zero face of the archived Wilson path blocks."""

from fractions import Fraction as F
import gzip
import json
from pathlib import Path

from .energy_range_loop_bound import bessel_upper, heatbath_edges
from .ir_shared_path import half_pair, signed_block
from .ward_overlap_attack.indirect import BETA, PERIODS, echelon
from .ward_overlap_attack.indirect_thermal import pure_pair_witness, transfer_certificate


FOLDER = Path(__file__).with_name("ward_overlap_attack")


def load(name):
    with gzip.open(FOLDER / name, "rt") as source:
        return json.load(source)


def rebuild(base, thermal, gram):
    block = signed_block(base, thermal, gram, F(1))
    words = base["word_table"] + thermal["additional_word_table"]
    zero_words = {tuple(term["word"]) for term in block["norm_row"]}
    for path in gram["failing_paths"]:
        zero_words.add(tuple(words[path["off_diagonal_word_id"]]))
        for key in ("left_path", "right_path"):
            leg = tuple(path[key])
            zero_words.add(half_pair(leg, leg, path["axis"]))
    zero_words.discard(())
    by_word = {tuple(w): i for i, w in enumerate(words) if tuple(w) in zero_words}
    added = sorted(zero_words - by_word.keys())
    for w in added:
        by_word[w] = len(words)
        words.append(w)
    W = {k: {i: F(v) for i, v in row} for k, row in thermal["W_rows"]}
    target = {i: F(v) for i, v in base["target"]}
    raw = [dict(r["entries"]) for r in base["raw_rows"]]
    count = len(raw)
    raw.extend({i: 1} for i in sorted(by_word.values()))
    active = set(target) | set(thermal["extra_8_ring_patch"]) | set(by_word.values())
    active.update(i for r in W.values() for i in r)
    direct = {i for i, r in enumerate(raw) if r.keys() <= active}
    outer, inner, _, freq = echelon(raw, active, direct)
    point = pure_pair_witness(W, target, outer, inner, freq, raw,
                              transfer_certificate(thermal["channel"]))
    weight = F(point["thermal_pair_weight_exact"])
    sparse = {i: F(c) for i, c in point["word_values_before_single_scale"]}
    radius = bessel_upper(6 * BETA)
    for i, value in sparse.items():
        assert words[i] and weight * abs(value) <= radius ** len(heatbath_edges(tuple(words[i]), PERIODS))
    def value(word):
        return F(1) if not word else weight * sparse.get(by_word[word], 0)
    for path in gram["failing_paths"]:
        for key in ("left_path", "right_path"):
            leg = tuple(path[key])
            assert value(half_pair(leg, leg, path["axis"])) >= 0
        assert sparse.get(path["off_diagonal_word_id"], 0) == 0
    for _, row, rhs in gram["cuts_after_original_18"]:
        assert weight * sum(F(c) * sparse.get(i, 0) for i, c in row) >= F(rhs)
    S = weight * sum(F(t["coefficient"]) * sparse.get(t["id"], 0) for t in block["six_target_legs"])
    D = weight * sparse.get(block["right_diagonal_id"], 0)
    N = sum(F(t["coefficient"]) * value(tuple(t["word"])) for t in block["norm_row"])
    L = weight * sum(c * sparse.get(i, 0) for i, c in target.items())
    assert S == D == 0 and N >= 0 and L == F(point["target_positive_exact"]) > 0
    return {"channel": thermal["channel"], "periods": PERIODS, "beta": str(BETA),
            "raw_equations": count, "archived_path_blocks": len(gram["failing_paths"]),
            "archived_linear_path_cuts": len(gram["cuts_after_original_18"]),
            "zero_nonempty_words": len(zero_words), "additional_zero_words": added,
            "S": str(S), "D": str(D), "N": str(N), "L_minus_S": str(L-S),
            "two_level_witness": point}


if __name__ == "__main__":
    datasets = [load(name) for name in ("indirect_certificate.json.gz",
                "indirect_thermal_certificate.json.gz", "path_gram_certificate.json.gz")]
    result = []
    for data in zip(*datasets, strict=True):
        row = rebuild(*data)
        result.append(row)
        print(row["channel"], "pinned", row["zero_nonempty_words"],
              "R", row["L_minus_S"], float(F(row["L_minus_S"])),
              "N", row["N"], flush=True)
    dest = FOLDER / "shared_path_remainder_witness.json"
    dest.write_text(json.dumps(result, indent=2) + "\n")
