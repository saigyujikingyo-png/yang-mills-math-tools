"""Exact controls for the hard-constraint model and the five trace moments."""
from fractions import Fraction as F
from itertools import product


def local_count(lengths, d):
    sites = list(product(*(range(length) for length in lengths)))
    edges = []
    for x in sites:
        for axis, size in enumerate(lengths):
            y = list(x)
            y[axis] = (x[axis] + 1) % size
            edges.append((axis, x, tuple(y)))

    def components(skip):
        parent = {x: x for x in sites}

        def root(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x

        for axis, x, y in edges:
            if axis != skip:
                parent[root(x)] = root(y)
        return len({root(x) for x in sites})

    assert components(None) == 1
    return sum(d ** components(label) for label in range(4))


def obstruction(seq):
    a, b, c, d, e = seq
    defect = e - 5*d + F(37, 4)*c - F(15, 2)*b + F(9, 4)*a
    return 3*a - 2*b, defect


def check():
    for lengths in product(range(1, 4), repeat=4):
        for d in (2, 3):
            z = local_count(lengths, d)
            for time in range(4):
                multiplicity = sum(d**n for i, n in enumerate(lengths) if i != time)
                assert z == d**lengths[time] + multiplicity
    target = [F(3, 2)**k + F(9, 2) for k in range(1, 6)]
    assert obstruction(target) == (F(9, 2), 0)
    eps = F(1, 40000)
    assert (F(1, 2) - 5*eps)**2 > 64*(6+eps)*25*eps
    for m in (4, 5):
        assert obstruction([F(3, 2)**k + m for k in range(1, 6)]) == (m, 0)
    roots = [F(i, 8) for i in range(17)]
    for pair in product(roots, repeat=2):
        seq = [sum(x**k for x in pair) for k in range(1, 6)]
        a, defect = obstruction(seq)
        count = sum(abs(x-1) < F(1, 4) for x in pair)
        assert defect >= 0 and (a-count)**2 <= 64*seq[0]*defect
    print("CO: 162 local counts, 648 trace checks, 289 spectra, 2 integer controls, 1 refusal")


if __name__ == "__main__":
    check()
