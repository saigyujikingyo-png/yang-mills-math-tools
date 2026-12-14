"""Exact, stand-alone verification of the seven finite linear identities."""
import json
from collections import defaultdict
from fractions import Fraction as Q
from pathlib import Path


def shape(t, X):
    return (t, *sorted(X))


def dyad(s, j, time):
    for factor, offset in ((2, 0), (-3, 1), (1, 2)):
        yield factor, shape(j+offset, s) if time else shape(s[0], (*s[1:], j+offset))


def marked(key):
    stem, _, shift = key.partition("+")
    a = int(shift or "0")
    k, x = stem[0], tuple(map(int, stem[1:]))
    if k in "Cc":
        out = dyad(x[:-1], x[-1], k == "C")
    elif k == "D":
        t, y, j = x
        out = [(1, shape(t, (y, j, j+2))), (-1, shape(t, (y, j+1, j+1)))]
    elif k == "R":
        (j,) = x
        assert not a and j in range(4)
        out = [(-v, y) for v, y in dyad((2, 3, 5), j, True)]
    elif k == "S":
        i, j, l = x
        assert 0 <= j <= 4 and 1 <= l and not a
        s = [2, 3, 5]
        b = s.pop(i)
        out = [(-1, shape(j, (2, 3, 5))), (1, shape(b-l, (*s, j+l)))]
    else:
        raise AssertionError(key)
    for v, y in out:
        yield v, tuple(i+a for i in y)


def ordinary(key):
    k, x = key[0], tuple(map(int, key[1:]))
    s, j = x[:-1], x[-1]
    if k in "CR":
        assert len(s) == 3 and max(s) < 7 and j+2 < 7
        sign = 1 if k == "C" else -1
        if sign < 0:
            m = s[0]-2
            assert s == (m+2, m+3, m+5) and 0 <= j-m <= 3
            assert m in (-1, 0, 1)
        out = [(sign*v, y) for v, y in dyad(s, j, True)]
    elif k == "D":
        assert len(s) == 2 and max(s) < 7 and j+2 < 7
        out = [(1, (*s, j, j+2)), (-1, (*s, j+1, j+1))]
    elif k == "P":
        assert len(s) == 3 and j < 7
        out = [(1, x), (-2**j, (*s, 7))]
    elif k == "S":
        assert len(s) == 3 and j+1 < 7
        r = Q(1, 2) if 7 in s else Q(1)
        out = [(r, x), (-1, (*s, j+1)), ((2-r)*2**j, (*s, 7))]
    else:
        raise AssertionError(key)
    for v, y in out:
        z = tuple(sorted(y))
        if z != (7, 7, 7, 7):
            yield v, z


def collect(table, rule):
    val = defaultdict(Q)
    for x, v in table.items():
        assert v > 0
        for w, y in rule(x):
            val[y] += w*v
    return {z: v for z, v in val.items() if v}


def increment(table, unmark):
    val = defaultdict(Q)
    for x, v in table.items():
        for off, c in ((0, 1), (1, -1)):
            z = tuple(t+off for t in x)
            val[tuple(sorted(z)) if unmark else z] += c*v
    return {z: v for z, v in val.items() if v}


def verify(verbose=False):
    data = json.loads(Path(__file__).with_name("positive.json").read_text())
    main, first, second = [{k: Q(v) for k,v in t.items()} for t in data]
    rhs = collect(main, marked)
    potential = defaultdict(Q)
    for z, w in rhs.items():
        for i in range(1, min(z)+1):
            potential[tuple(j-i for j in z)] -= w
    potential = {k:v for k,v in potential.items() if v}
    assert sum(potential.values()) == 1
    assert increment(potential, False) == rhs
    p = defaultdict(Q)
    for z, w in potential.items():
        p[tuple(sorted(z))] += w
    p[(0, 2, 3, 5)] -= Q(1, 10)
    assert collect(first, ordinary) == {z:v for z,v in p.items() if v}
    assert collect(second, ordinary) == increment(potential, True)
    costs = [sum(v for k,v in table.items() if k.startswith("R")) for table in (main,first,second)]
    seam = sum(v for k,v in main.items() if k.startswith("S"))
    assert set(k for k in main if k.startswith("S")) == {"S041","S203"}
    norm = sum(map(abs,potential.values()))
    assert costs[0] <= 1 and costs[1] <= 6 and costs[2] <= 6 and seam < 3
    assert norm < 9
    if verbose:
        print("potential", " ".join("".join(map(str,z))+":"+str(v) for z,v in sorted(potential.items())))
        print("norm", norm, "R", costs, "shears", seam)
    print(f"certificate exact rows={tuple(map(len,data))} potential={len(potential)}")
    print("norm, R-prices, S-price",*[round(float(c),8) for c in (norm,*costs,seam)])
    verify_shifts()
    verify_marked()


def verify_shifts():
    def secondary(key):
        if key == "X2040":
            for v,z in marked("S204"):
                yield v, tuple(sorted(z))
        else:
            assert key[0] in "CPSD"
            # Here 6 represents infinity and no finite index exceeds 5.
            yield from ordinary(key.replace("6", "7"))

    data = json.loads(Path(__file__).with_name("shifts.json").read_text())
    main,lower = [{k: Q(v) for k,v in t.items()} for t in data]
    rhs = collect(main,marked)
    potential = defaultdict(Q)
    for z, w in rhs.items():
        for i in range(1, min(z)+1):
            potential[tuple(j-i for j in z)] -= w
    potential = {k:v for k,v in potential.items() if v}
    assert sum(potential.values()) == 1
    assert increment(potential, False) == rhs
    p = defaultdict(Q)
    for z,w in potential.items():
        p[tuple(sorted(z))] += w
    p[(0,2,3,5)]-=Q(19,20)
    assert collect(lower,secondary) == {z:v for z,v in p.items() if v}
    assert set(k for k in main if k[0] in "RS") == {"S204","S041"}
    assert main["S204"] == Q(1181,945)
    assert main["S041"] == Q(1693,6615)
    assert main["C2350"] == Q(214,6615)
    assert 0 < lower["X2040"] < 3
    assert sum(map(abs,potential.values())) < 10
    print("shifts exact rows",tuple(map(len,data)),"potential",len(potential),"X2040",lower["X2040"])


def verify_marked():
    def expand(key):
        if "@" in key:
            name, shift = key.split("@")
            assert name[0] in "CcD" or name in ("S041","S204")
            for w, z in marked(name):
                new = tuple(v + int(shift) for v in z)
                assert 0 <= min(new) <= max(new) <= 6
                yield w, new
            return
        kind, axis = key[:2]
        a,b,c,j = map(int,key[2:])
        assert axis in "tx" and kind in "PL"
        assert max(a,b,c)<=7 and j <= (6 if kind=="P" else 5)
        def point(i):
            return shape(i,(a,b,c)) if axis=="t" else shape(a,(b,c,i))
        r = Q(1,2) if 7 in (a,b,c) and kind=="L" else Q(1)
        yield r, point(j)
        if kind == "L":
            yield -1,point(j+1)
        if point(7) != (7,7,7,7):
            yield (-1 if kind=="P" else 2-r)*2**j, point(7)

    data = json.loads(Path(__file__).with_name("marked.json").read_text())
    main,lower = [{k: Q(v) for k,v in t.items()} for t in data]
    assert all("@" in k for k in main)
    rhs = collect(main,expand)
    potential = defaultdict(Q)
    for z,w in rhs.items():
        for i in range(1,min(z)+1):
            potential[tuple(j-i for j in z)] -= w
    potential = {k:v for k,v in potential.items() if v}
    assert sum(potential.values()) == 1
    assert increment(potential,False) == rhs
    p = defaultdict(Q,potential)
    p[(0,2,3,5)] -= Q(49,50)
    assert collect(lower,expand) == {z:v for z,v in p.items() if v}
    assert set(k for k in main if k.startswith("S")) == {"S041@0","S204@0"}
    assert main["S204@0"] == Q(1181,945)
    assert main["S041@0"] == Q(1693,6615)
    assert main["C2350@0"] == Q(1,1000)
    costs = {k:v for k,v in lower.items() if k.startswith("S")}
    assert set(costs) == {"S041@-1","S041@0","S204@0","S204@1"}
    assert sum(costs.values()) < 3
    norm = sum(map(abs,potential.values()))
    assert norm < 20
    seam = main["S204@0"]+main["S041@0"]
    assert seam == Q(664,441)
    assert seam*Q(21609,33200) == Q(49,50)
    assert seam*Q(8379,13280) == Q(19,20)
    assert seam*Q(50,49)*8 < 13
    print("marked exact rows",tuple(map(len,data)),"potential",len(potential),
          "norm",round(float(norm),8),"endpoint",round(float(sum(costs.values())),8))


if __name__ == "__main__":
    import sys
    verify("--full" in sys.argv)
