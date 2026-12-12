"""Offline checks for bulk-five65. Requires Python 3 and NumPy."""
from collections import Counter
from fractions import Fraction
from pathlib import Path
import re
import numpy as np
import entropy_check
import fiber_check
import frame_check
import markov_check
import sparse_check


def documents():
    files = Path(__file__).resolve().parent
    labels, links = Counter(), 0
    for doc in sorted(files.glob("*.md")):
        body = doc.read_text(encoding="utf-8")
        for start, end in ((r"\[", r"\]"), (r"\(", r"\)"),
                           (r"\begin{split}", r"\end{split}")):
            assert body.count(start) == body.count(end), (doc.name, start)
        labels.update(map(int, re.findall(r"\\tag\{(\d+)\}", body)))
        for link in re.findall(r"\]\(([^)\s]+)\)", body):
            if "://" not in link:
                assert (files/link.split("#")[0]).is_file(), (doc.name, link)
                links += 1
    assert labels == Counter(range(508, 605)), labels
    print("documents, equation tags, local links", len(list(files.glob("*.md"))),
          len(labels), links)


def powers():
    # (518), (520), (551), (556), (571) and (575)
    a, s, t, k = Fraction(3), Fraction(-17, 4), Fraction(-6), Fraction(1, 3)
    assert s+a+1 == Fraction(-1, 4)
    assert 1+3*s+3*a == Fraction(-11, 4)
    assert 2+2*s == Fraction(-13, 2)
    assert 3*a+2 == 11 and 2-s < 11
    side = -5
    assert side+a+2 == 0 and 2*side+4*a == 2
    assert 1+2*(side+a+1) == -1 and 1+2*side+6 == -3
    assert 2*k+t+a == -7*k and k+t+a+2 < 0
    # Geometric repetitions with no factor proportional to space volume.
    # At n=20 the omitted tail for theta=2 is still visible in double precision.
    n = 20
    w = 2.**np.arange(n)
    assert np.sum(w) < 2*w[-1]
    for theta in (0.25, 1., 2.):
        assert np.sum((w/w[-1])**theta) < 1./(1-2.**(-theta))
    print("exact powers verified; high-trace errors", 1+3*s+3*a, 2+2*s)


def independent_bad_seeds():
    # Distinct hidden indicators may not be handled with a global union bound.
    n = 7
    rng = np.random.default_rng(6508)
    flags = np.indices((2,)*n).reshape(n, -1)
    eps = np.linspace(.08, .12, n)
    w = np.prod(np.where(flags, eps[:, None], 1-eps[:, None]), axis=0)
    center = flags-eps[:, None]
    gram = (center*w) @ center.T
    assert np.max(abs(gram-np.diag(eps*(1-eps)))) < 1e-14
    max_ratio = 0.
    for k in range(15):
        f = rng.normal(size=len(w)) if k else np.sum(flags, axis=0)
        m = w @ f
        variance = w @ ((f-m)**2)
        b = (1-flags) @ (w*f)/(1-eps)
        ratio = np.sum((b-m)**2)/variance
        assert ratio <= max(eps/(1-eps))+1e-13
        max_ratio = max(max_ratio, ratio)
    # Reusing one shared bad bit for every group violates the dimension-free estimate.
    assert n*eps[0]/(1-eps[0]) > max(eps/(1-eps))
    print("disjoint bad-seed Bessel ratio and shared-bit violation",
          max_ratio, n*eps[0]/(1-eps[0]))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so all checks execute")
    documents()
    powers()
    frame_check.verify()
    sparse_check.verify()
    markov_check.verify()
    entropy_check.compress()
    entropy_check.scores()
    fiber_check.columns()
    fiber_check.tensor()
    fiber_check.circle()
    independent_bad_seeds()
