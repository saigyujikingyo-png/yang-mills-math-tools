"""Offline checks of bulk-seven67.  Run with -B and optionally --standalone."""
import argparse
from collections import Counter
from fractions import Fraction
from math import factorial
from pathlib import Path
import re
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(HERE))

import active_check
import edge_check
import free_check
import record_check
import round_check
import wave_check
import plaquette_check


def documents(standalone):
    tags = []
    links = 0
    docs = sorted(HERE.glob("*.md"))
    for doc in docs:
        src = doc.read_text(encoding="utf-8")
        tags.extend(map(int, re.findall(r"\\tag\{(\d+)\}", src)))
        for left, right in ((r"\(", r"\)"), (r"\[", r"\]")):
            assert src.count(left) == src.count(right), (doc, left)
        for link in re.findall(r"\]\(([^)\s]+)\)", src):
            if link.startswith(("https://", "http://", "#")):
                continue
            path = (HERE / link.partition("#")[0]).resolve()
            if standalone and HERE not in path.parents:
                continue
            assert path.is_file(), (doc.name, link)
            links += 1
    expect = Counter(range(685, 839))
    assert Counter(tags) == expect, (Counter(tags) - expect, expect - Counter(tags))
    print("documents", len(docs), "unique tags", len(tags), "local links", links)


def angular():
    # A finite circle with real and imaginary coordinates.  Projection onto
    # polynomial restrictions of degree m is Fourier cutoff at |k| <= m.
    t = 2 * np.pi * np.arange(64) / 64
    u = t[:, None] - t[None, :]
    k = np.fft.fftfreq(t.size, 1 / t.size)
    checks = 0
    for ell in (0.25, 1.7, 5.0):
        z = 0.5 * ell * (1.0 - np.cos(u))
        pref = np.exp(-ell) / np.exp(-z).mean(axis=1, keepdims=True)
        assert np.max(pref) <= 1
        exact = pref * np.exp(-z)
        assert np.min(exact) >= 0 and np.max(exact) <= 1
        curr = np.ones_like(z)
        term = np.ones_like(z)
        for m in range(11):
            if m:
                term *= -z / m
                curr += term
            err = ell ** (m + 1) / factorial(m + 1)
            assert np.max(np.abs(exact - pref * curr)) <= err + 1e-13
            coeff = np.fft.fft(pref * curr, axis=1, norm="forward")
            assert np.max(np.abs(coeff[:, abs(k) > m])) <= 1e-13
            coeff = np.fft.fft(exact, axis=1, norm="forward")
            tail = (abs(coeff[:, abs(k) > m]) ** 2).sum(axis=1)
            assert np.max(tail) <= err ** 2 + 1e-26
            checks += 1
    print("finite angular truncations", checks)


def powers():
    # Check the deletion exponents and the positive and near-zero branch
    # inequalities with *strict* rational margins; no rounding of floors.
    counts = 0
    for s in range(256):
        ell = max(4, 2 * ((s + 4) // 8 + 1))
        assert ell % 2 == 0 and 4 * ell - 4 > s
        for d in range(5):
            assert (4 * ell - 4) + (4 - d) == 4 * ell - d
        counts += 1
    for c in [Fraction(1, 12), Fraction(5, 3), Fraction(16)]:
        for k in range(100):
            delta = Fraction(k, 100)
            lam = Fraction(99, 100) * (4 - delta) / c
            lam2 = (lam + (4 - delta) / c) / 2
            near = min(lam / 2, (1 - delta) / (2 * c))
            assert 0 < near < lam < lam2
            assert min(1 - near * c, 1 - near * c / 4, 4 - lam2 * c) > delta
            complete = Fraction(99, 100) * 4 * (1 - delta) / c
            assert 1 - complete * c / 4 > delta
            counts += 1
    print("rational exponent checks", counts)


def main():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--standalone", action="store_true",
                   help="skip links that leave this directory")
    args = p.parse_args()
    documents(args.standalone)
    angular()
    powers()
    for module in (round_check, active_check, record_check, free_check,
                   edge_check, wave_check, plaquette_check):
        print(module.__name__)
        module.run()
    print("bulk-seven67 PASS")


if __name__ == "__main__":
    main()
