"""Test common-leg shear/mixed combinations in the fixed reflection-block certificate."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import permutations, product
from pathlib import Path
import gzip
import json

from .energy_range_loop_bound import bessel_upper, heatbath_edges
from .ir_shared_path import half_pair
from .ward_overlap_attack.indirect import BETA, PERIODS


def rotate(path, axes):
    return tuple((axes[abs(d)-1] if d > 0 else -axes[abs(d)-1]) if abs(d)<4 else d
                 for d in path)


def inner(left, right):
    row = defaultdict(F)
    for p, coefficient in left:
        for q, other in right:
            row[half_pair(p,q,4)] += coefficient * other
    return {word: value for word, value in row.items() if value}


def main():
    root = Path(__file__).resolve().parents[1]
    rows = json.loads((root/"math_tools/frontier_2026/shared-path-certificates.json").read_text())
    mixed, shear = rows
    readers = [[(tuple(p["left_path"]), F(p["coefficient"])) for p in channel["six_target_legs"]]
               for channel in rows]
    qm, qe = [tuple(channel["common_right_path"]) for channel in rows]
    assert half_pair(qm,qm,4) == half_pair(qe,qe,4)
    norm_m, norm_e = [inner(reader, reader) for reader in readers]
    assert len(norm_m.keys() & norm_e.keys()) == 10
    assert len(norm_m.keys() | norm_e.keys()) == 20
    directory = root / "scalar/ward_overlap_attack"
    with gzip.open(directory/"indirect_certificate.json.gz", "rt") as f:
        old = json.load(f)
    with gzip.open(directory/"indirect_thermal_certificate.json.gz", "rt") as f:
        extension = json.load(f)
    for norm, geom, thermal in zip((norm_m,norm_e), old, extension, strict=True):
        assert not any(tuple(w) in norm for words in (geom["word_table"], thermal["additional_word_table"])
                       for w in words)
    radius = bessel_upper(6*BETA)
    def box(row):
        return sum(abs(c) * radius**len(heatbath_edges(w,PERIODS)) for w,c in row.items())
    am, ae = box(norm_m), box(norm_e)
    assert am == F(mixed["norm_upper"]) and ae == F(shear["norm_upper"])
    tested = []
    for perm in permutations((1,2,3)):
        for signs in product((-1,1), repeat=3):
            axes = tuple(a*s for a,s in zip(perm,signs))
            if rotate(qe,axes) != qm:
                continue
            rotated = [(rotate(p,axes),c) for p,c in readers[1]]
            assert inner(rotated,rotated) == norm_e
            cross = inner(readers[0],rotated)
            assert len(cross) == 20 and not (cross.keys() & (norm_m.keys() | norm_e.keys()))
            assert inner(rotated, readers[0]) == cross
            c = box(cross)
            assert 4*c*c > am*ae
            tested.append((axes,c))
    assert len(tested) == 8
    print("8 joint alignments, 20 diagonal-block words (10 shared), 20 disjoint cross words each")
    print("individual box norms:", float(am), float(ae))
    print("cross box range:", min(float(c) for _,c in tested), max(float(c) for _,c in tested))
    print("4 C^2/(A_m A_e) range:", min(float(4*c*c/(am*ae)) for _,c in tested),
          max(float(4*c*c/(am*ae)) for _,c in tested))
    print("All eight satisfy the strict criterion for unique minimum at zero admixture.")


if __name__ == "__main__":
    main()
