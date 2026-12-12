"""Run the finite bulk-four64 checks with Python 3 and NumPy, offline."""
from collections import Counter
from fractions import Fraction
from pathlib import Path
import re
import numpy as np
import analytic_check
import flat_check
import law_check
import station_check
import stein_check


def documents():
    here = Path(__file__).resolve().parent
    tags = Counter()
    links = 0
    for doc in sorted(here.glob("*.md")):
        text = doc.read_text(encoding="utf-8")
        for start, end in ((r"\[", r"\]"), (r"\(", r"\)"),
                           (r"\begin{split}", r"\end{split}")):
            assert text.count(start) == text.count(end), (doc.name, start)
        tags.update(map(int, re.findall(r"\\tag\{(\d+)\}", text)))
        for link in re.findall(r"\]\(([^)\s]+)\)", text):
            if "://" not in link:
                assert (doc.parent/link.split("#")[0]).is_file(), (doc.name, link)
                links += 1
    assert tags == Counter(range(476, 508)), tags
    print("document equation tags and local links", len(tags), links)


def exponents():
    # Powers of ell after cancelling powers of beta, at maximal T.
    s, t = Fraction(-17, 4), Fraction(-6)
    k, a = Fraction(1, 3), Fraction(3)
    assert s-1 == Fraction(-21, 4) and s-1 < -5
    assert a+s+1 == Fraction(-1, 4)
    assert 2*(a+s)+1 == Fraction(-3, 2)
    assert 2*k+t+a == Fraction(-7, 3)
    # Hessian, drift, then all four borderline scaled errors in (495).
    second = 2*k+5*k+1
    drift = 2*k+a+1
    assert second == Fraction(10, 3) and drift == Fraction(14, 3)
    errors = [k+t+drift, 3*k+s+a, 3*k+t+2*s+4*a, 3*k+t+s+a+1]
    assert errors == [-1, Fraction(-1, 4), Fraction(-3, 2), Fraction(-21, 4)]
    assert s-t == Fraction(7, 4)
    assert 5-4*(s-t) == -2 and 1-(s-t) == Fraction(-3, 4) < -2*k
    assert Fraction(41, 24) < s-t and Fraction(41, 24)*3 > 5
    assert s-t-Fraction(3, 2) == Fraction(1, 4)
    print("powers of ell at four terms of (495)", list(map(str, errors)))


def discrete():
    # Uniform factorial weights in the shifted discrete product rule.
    n = 512
    w = 1./np.arange(1., n+3)**2
    pair = np.convolve(w, w)[:n+1]/w[:n+1]
    triple = np.convolve(np.convolve(w, w), w)[:n+1]/w[:n+1]
    shifted = np.convolve(w, w[1:]*np.arange(1., n+2))[:n+1]
    shifted /= w[1:n+2]*np.arange(1., n+2)
    assert np.max(pair) < 5 and np.max(shifted) < 5 and np.max(triple) < 25
    print("weight sums: two factors, shifted derivative, three factors",
          np.max(pair), np.max(shifted), np.max(triple))

    # The common Green majorant on two coincident axis paths.
    ns = np.array([32, 256, 4096, 65536])
    sums = []
    for length in ns:
        d = np.arange(1., length)
        sums.append(1.+2*np.sum((1-d/length)/(1+d)**2))
    assert 1. < np.min(sums) and np.max(sums) <= np.pi**2/3-1
    print("coincident path cost divided by length", np.round(sums, 7))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so that all checks execute")
    documents()
    exponents()
    discrete()
    stein_check.verify()
    flat_check.main()
    station_check.verify()
    law_check.main()
    analytic_check.main()
