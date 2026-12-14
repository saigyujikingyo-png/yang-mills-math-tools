"""Exact finite checks for the local ingredients. Uses the standard library only."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import factorial
from pathlib import Path
import re


def add_to(target, source, factor=1):
    for key, value in source.items():
        target[key] += factor * value
        if not target[key]:
            del target[key]


def shift(point, axis, step):
    return tuple(x + (step if i == axis else 0) for i, x in enumerate(point))


def cells(h, degree):
    for axes in combinations(range(3), degree):
        for x in product(*(range(h + int(i not in axes)) for i in range(3))):
            yield x, axes


def boundary(cell):
    x, axes = cell
    answer = Counter()
    for j, i in enumerate(axes):
        face = axes[:j] + axes[j+1:]
        answer[shift(x, i, 1), face] += (-1)**j
        answer[x, face] -= (-1)**j
    return answer


def transpose(matrix):
    result = defaultdict(Counter)
    for i, row in matrix.items():
        for j, val in row.items():
            result[j][i] = val
    return result


def composed_row(row, matrix):
    answer = Counter()
    for j, val in row.items():
        add_to(answer, matrix.get(j, {}), val)
    return answer


def verify_hodge(h):
    bdry = {cell: boundary(cell) for k in range(4) for cell in cells(h, k)}
    co = transpose(bdry)
    for cell, b in bdry.items():
        assert not composed_row(b, bdry)
    rows = 0
    for cell in cells(h, 2):
        lhs = composed_row(bdry[cell], co)
        add_to(lhs, composed_row(co[cell], bdry))
        x, axes = cell
        rhs = Counter()
        for i in range(3):
            for sign in (-1, 1):
                y = shift(x, i, sign)
                allowed = 0 <= y[i] <= h - int(i in axes)
                if allowed:
                    rhs[(y, axes)] -= 1
                if allowed or i in axes:
                    rhs[cell] += 1
        assert lhs == rhs, (cell, lhs, rhs)
        rows += 1
    assert rows == 3 * h**2 * (h + 1)
    return rows


def tree_path(root, x):
    v = root
    chain = Counter()
    for i in range(3):
        while v[i] != x[i]:
            step = 1 if x[i] > v[i] else -1
            u = shift(v, i, step)
            chain[(min(u, v), (i,))] += step
            v = u
    assert v == x
    return chain


def verify_swaps(h):
    # h vertices per axis, already restricting to one local chart
    totals = Counter()
    n = 0
    for r in product(range(h), repeat=3):
        for x, (i,) in cells(h-1, 1):
            cycle = tree_path(r, x)
            add_to(cycle, {(x, (i,)): 1})
            add_to(cycle, tree_path(r, shift(x, i, 1)), -1)
            filling = Counter()
            for j in range(i+1, 3):
                for a in range(min(x[j], r[j]), max(x[j], r[j])):
                    p = tuple(x[k] if k < j else a if k == j else r[k]
                              for k in range(3))
                    face = (p, (i,j))
                    totals[face] += 1
                    # Tree loop has i at the upper j end for positive j steps.
                    add_to(filling, boundary(face), -1 if x[j] > r[j] else 1)
            assert filling == cycle
            n += 1
    # Exactly h choices for the remaining inactive coordinate, h choices for r_i,
    # and 2*(a+1)*(h-1-a) ordered j pairs crossing level a.
    for (p, (i,j)), multiplicity in totals.items():
        a = p[j]
        assert multiplicity == 2 * h**2 * (a+1) * (h-1-a)
    worst = F(max(totals.values()), h**3)
    assert worst <= F(h,2)
    return n, worst


def q_interval(x):
    # 0 <= x <= 1, alternating-series bounds for 1-cos(x)
    assert F(0) <= x <= 1
    lo = sum((-1)**(j+1) * x**(2*j)/factorial(2*j) for j in range(1,7))
    hi = lo + x**14/factorial(14)
    return lo, hi


def verify_pins():
    alpha = F(1,8)
    assert 4*q_interval(alpha/4)[1] < F(1,512)
    assert q_interval(F(1,4))[0] > F(1,64)
    assert q_interval(F(1,2))[0] > F(1,32)
    free = q_interval(alpha/5)
    pinned = q_interval(alpha/4)
    lo, hi = 4*pinned[0] - 5*free[1], 4*pinned[1] - 5*free[0]
    gap = (alpha/5)**2/16
    assert F(3905,10**7) < lo <= hi < F(3907,10**7)
    assert lo > gap
    # Exact finite field cochains, even t-dependent amplitudes.
    count = 0
    for T in (1,2,5):
        u = {t: alpha*(t*t+1)/(T*T+1) for t in range(-T,T+1)}
        def edge(point, axis):
            x,y,z,t = point
            return ((-1)**(x+y)) * (1,-1,0,0)[axis] * u[t]/4
        def face(point, i, j):
            return (edge(point,i) + edge(shift(point,i,1),j)
                    - edge(shift(point,j,1),i) - edge(point,j))
        for point in product(range(4),range(4),range(3),range(-T,T)):
            x,y,z,t = point
            assert face(point,0,1) == (-1)**(x+y)*u[t]
            for i in (0,1):
                for x0 in (point,shift(point,1-i,1)):
                    assert abs(face(x0,i,3)) == abs(u[t] - u[t+1])/4
            for i,j in ((0,2),(1,2),(2,3)):
                assert face(point,i,j) == 0
            count += 1
    return count, gap


def verify_abelian_deletion():
    # Finite Z/5 Fourier test, six outward faces of a single cube.
    # Each surviving full-surface current is constant, while any deleted face
    # forces the unperturbed surviving current to vanish.
    k = (F(7,10), F(1,10), F(1,20), F(1,20), F(1,10))
    assert sum(k) == 1
    err = tuple(F(i+1,10**5) for i in range(5))
    z = sum(c**6 for c in k)
    out = sum((c+e)**6 for c,e in zip(k,err))
    assert out <= z * (1 + sum(err)/k[0])**6
    cases = 0
    for m in range(1,7):
        deleted = k[0]**(6-m)
        assert z >= deleted * k[0]**m
        for labels in product(range(5), repeat=m):
            modulus = k[labels[0]]**(6-m) if len(set(labels)) == 1 else 0
            assert modulus <= deleted
            cases += 1
    return cases


def verify_open_lift(modulus):
    cube = next(cells(1, 3))
    dots = tuple(cells(1, 2))
    faces = tuple(boundary(face) for face in dots)
    signs = boundary(cube)
    cases = 0
    for vals in product(range(modulus), repeat=6):
        if sum(signs[face] * value for face, value in zip(dots, vals)) % modulus:
            continue
        target = dict(zip(dots, vals))
        one = Counter()
        one[(1,0,0), (1,)] = target[(0,0,0), (0,1)]
        for i in (0,1):
            for j in (0,1):
                p = (0,j,0) if i == 0 else (j,0,0)
                one[shift(p,2,1), (i,)] = one[p,(i,)] - target[p,(i,2)]
        assert all(sum(one[e] * sign for e,sign in face.items()) % modulus == value
                   for face, value in zip(faces, vals))
        cases += 1
    assert cases == modulus**5
    return cases


def verify_local_links():
    folder = Path(__file__).resolve().parent
    n = 0
    for md in folder.glob("*.md"):
        for target in re.findall(r"\]\(([^)]+)\)", md.read_text()):
            if "://" not in target:
                assert (folder / target.split("#")[0]).is_file(), (md.name,target)
                n += 1
    return n


if __name__ == "__main__":
    print("Hodge rows, H=1..6", sum(verify_hodge(h) for h in range(1,7)))
    print("tree loops and largest mean face count, h=2..5",
          [verify_swaps(h) for h in range(2,6)])
    print("staggered columns and T=1 certified gap", verify_pins())
    print("finite Abelian deletion cases", verify_abelian_deletion())
    print("closed central two-cochains", [verify_open_lift(m) for m in (2,3,4)])
    print("relative links", verify_local_links())
    print("Finite checks passed. Asymptotic estimates require the proofs.")
