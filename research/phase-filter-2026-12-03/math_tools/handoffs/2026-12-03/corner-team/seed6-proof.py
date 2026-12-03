"""Check the scale inequalities of seed6-proof.md with exact rational arithmetic.

With --tree /path/to/checkout this also checks a digest of the cited Lean sources.
No Lean binaries, network, sampling, or additional Python packages are required.
"""

from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path


COMMIT = "3456e5e75cf8d4cd558955a5c7638fba2d68f464"
TREE_DIGEST = "92aa04798a54da941f15189fcd50547bdff468c19102a01b67be3ad670f1606f"
SOURCES = (
    "Independent/ConstructionRun",
    "FullVolume/Cross",
    "FullVolume/Cohort",
    "FullVolume/Rent",
    "FullVolume/Literal",
    "FullVolume/Moneys",
    "FullVolume/Sluggish",
    "FullVolume/Paid",
    "FullVolume/Hits",
    "FullVolume/Discrete",
    "Extraction/Center",
    "RG/History",
    "Lattice/Scale",
    "Lattice/Site",
    "MergeProof/North/Lauder",
    "Source/Construction",
    "Euclid/Register",
    "Extraction/Pairs",
)


def check_sources(root):
    root = root if root.name == "YM" else root / "YM"
    digest = sha256()
    for name in sorted(SOURCES):
        data = (root / (name + ".lean")).read_bytes()
        digest.update(name.encode() + b"\0" + data + b"\0")
    if digest.hexdigest() != TREE_DIGEST:
        raise ValueError(f"Source mismatch: {digest.hexdigest()}")
    print(f"{len(SOURCES)} pinned files agree: {digest.hexdigest()}")


def offset(m):
    assert m >= 1
    h = 0
    while 3**h <= 6 * m:
        h += 1
    assert 3**(h - 1) <= 6 * m < 3**h
    return h


def scale(i):
    # Synthetic example only. D_i = 3^scale(i), b_i = 3^((i+1)^2).
    return i * (i + 1) * (2 * i + 1) // 6


def test_geometry():
    # The minimal admissible coarse level l obeys scale(l-1) <= q < scale(l)
    # with q = log_3(2/s). Test the exact lower endpoint and the interior.
    tests = 0
    for m in (1, 2, 4, 6, 12, 13, 32, 48, 257, 4096):
        h = offset(m)
        for l in (2, 3, 7, 25, 121, 1024, 10000):
            k = l + h
            assert scale(k) - scale(l) >= h
            assert 6*m < 3**h
            ratios = [Q(scale(i+1), scale(i)) for i in range(l - 1, k)]
            gamma = max(ratios) - 1
            total = Q(1)
            for value in ratios:
                total *= value
            assert total == Q(scale(k), scale(l - 1))
            for q in (Q(scale(l - 1)), Q(scale(l - 1) + scale(l), 2),
                      Q(scale(l)) - Q(1, 257)):
                assert scale(l - 1) <= q < scale(l)
                assert 1 < scale(k) / q <= total <= (1 + gamma)**(h+1)
                tests += 1
    print(f"admissible scale and packing comparisons: {tests}")


def test_budget():
    # Three slots in one word. Each entry is (grade, order of lattice differences).
    slots = ((2, 1), (3, 0), (4, 2))
    w = sum(d + ell for d, ell in slots)
    slack = Q(1)
    for copies in (1, 4, 16):
        m = 4 * copies * len(slots)
        total_grade = 4 * copies * w
        h = offset(m)
        eps = slack / (2 * m)
        # A sufficient ratio threshold. For this test schedule the ratio decreases.
        l = 2
        while True:
            gamma = max(Q(scale(i+1) - scale(i), scale(i))
                        for i in range(l - 1, l + h))
            power = (total_grade + m * eps) * (1 + gamma)**(h+1)
            if power <= total_grade + slack:
                break
            l *= 2
        exact = (total_grade + m * eps) * Q(scale(l + h), scale(l - 1))
        assert total_grade < exact <= power <= total_grade + slack
        assert (total_grade + slack) / copies <= 4 * w + slack
        print(f"boxes={copies}, slots={m}, h={h}, example l={l}, "
              f"power<={float(power):.6f}, target={total_grade + 1}")

    # In the cubic odd-difference estimate, the high order changes only the
    # separated-point remainder. The single-box short-time loss is fixed.
    loss = Q(1, 4)
    theta = loss / (2 * (4*w + 4))
    order = 2 + (3 * theta.denominator + theta.numerator - 1) // theta.numerator
    separated_rate = theta * (order - 2)
    contact_rate = 3 - theta * (4*w + 4)
    assert separated_rate >= 3 and contact_rate >= 3 - loss
    print(f"one-word weight={w}, theta={theta}, order={order}, "
          f"separated rate={separated_rate}, contact rate={contact_rate}")


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--tree", type=Path, help="upstream checkout or its YM directory")
    args = parser.parse_args()
    if args.tree is not None:
        check_sources(args.tree)
    test_geometry()
    test_budget()
