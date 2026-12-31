"""Finite SU(2) checks for HigherWindow294. No dependencies, sampling or writes."""
from fractions import Fraction as F
from itertools import product
from math import prod, log

R4 = range(4)
# Unit quaternions multiplied by two. Uniform weights form a spherical 5-design.
POINTS = tuple(tuple(sign * 2 * (i == j) for i in R4)
               for j in R4 for sign in (1, -1)) + tuple(product((-1, 1), repeat=4))
NQ = len(POINTS)


def conjugate(a):
    t, x, y, z = a
    return (t, -x, -y, -z)


def times(a, b):
    s, x, y, z = a
    t, u, v, w = b
    return (s*t-x*u-y*v-z*w, s*u+x*t+y*w-z*v, s*v+y*t+z*u-x*w, s*w+z*t+x*v-y*u)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def chain(path):
    q = (1, 0, 0, 0)
    for step in path:
        q = times(q, step)
    return q


def real_pair(path1, path2):
    return F(dot(chain(path1), chain(path2)), 2 ** (len(path1) + len(path2)))


def haar_score():
    count = 0
    for powers in product(range(6), repeat=4):
        degree = sum(powers)
        if degree > 5:
            continue
        value = F(sum(prod(x ** a for x, a in zip(q, powers)) for q in POINTS),
                  NQ * 2**degree)
        expected = F(0)
        if not any(k % 2 for k in powers):
            expected = F(prod(prod(range(1, k, 2)) for k in powers),
                         prod(range(4, 4 + degree, 2)))
        assert value == expected
        count += 1

    # Exact integration by parts for a positive *noncentral* polynomial density.
    rows = []
    for point in POINTS:
        t, x, y, z = q = tuple(F(i, 2) for i in point)
        density = 1 + t/4 + x*y/16 + x*y*z/8
        assert density > 0
        vel = [times(tuple(int(k == i) for k in R4), q) for i in range(1, 4)]
        deriv = [r/4 + (u*y+x*v)/16 + (u*y*z+x*v*z+x*y*w)/8 for r, u, v, w in vel]
        rows.append((q, density, vel, deriv))
    assert sum(p for _, p, _, _ in rows) == NQ
    mean = [sum(q[i]*p for q, p, _, _ in rows)/NQ for i in R4]
    assert mean == [F(1, 16), 0, 0, 0]
    two = []
    three = []
    for i, j in product(range(3), range(1, 4)):
        two.append(sum(q[j]*d[i] for q, _, _, d in rows)/NQ)
        assert two[-1] == -int(i+1 == j)*mean[0]
        for k in range(1, 4):
            moment = sum(p*q[i+1]*q[j]*q[k] for q, p, _, _ in rows)/NQ
            rhs = sum(F(1, 5)*p*(v[i][j]*q[k]+v[i][k]*q[j])
                      + (q[i+1]*p + F(1, 5)*d[i])*q[j]*q[k]
                      for q, p, v, d in rows)/NQ
            assert rhs == moment
            three.append(moment)
    assert any(three)
    print("Haar degree <= 5:", count, "score tests:", len(two)+len(three),
          "nonzero skew moment:", max(three))


def matmul(a, b):
    cols = list(zip(*b))
    return [[dot(row, col) for col in cols] for row in a]


def casimir():
    # Matrices on the monomial basis of Sym^j. Divide generators 1 and 3 by i.
    for j in range(1, 25):
        dim = j+1
        a, b, c = [[[0]*dim for _ in range(dim)] for _ in range(3)]
        for k in range(dim):
            a[k][k] = j-2*k
            if k > 0:
                b[k-1][k] = c[k-1][k] = k
            if k < j:
                b[k+1][k] = -(j-k)
                c[k+1][k] = j-k
        aa, bb, cc = matmul(a, a), matmul(b, b), matmul(c, c)
        assert all(-aa[r][s]+bb[r][s]-cc[r][s] == -j*(j+2)*(r == s)
                   for r, s in product(range(dim), repeat=2))
    print("Symmetric-power Casimirs:", "j=1..24")


def kernel(y, u):
    # 32 times 1 + Re(h^-1 y k u^-1)/2. The two endpoint frames are h,k.
    return [[32+dot(chain((conjugate(h), y, k)), u) for k in POINTS] for h in POINTS]


def path_matrix(path, centers):
    p = kernel(path[0], centers[0])
    for y, u in zip(path[1:], centers[1:]):
        p = matmul(p, kernel(y, u))
    return p


def edges(*indices):
    return tuple(POINTS[i] for i in indices)


def two_faces():
    # A two-cell rectangle as three directed paths between the shared endpoints.
    # Sum all six independent vertex frames by eliminating four degree-two sites.
    left, right = edges(12, 3, 9), edges(10, 17, 2)
    ul, ur, uc = edges(14, 2, 10), edges(5, 16, 19), edges(11)
    assert times(left[0], left[1]) != times(left[1], left[0])
    left_matrix, right_matrix = path_matrix(left, ul), path_matrix(right, ur)
    base = [[x*y for x, y in zip(l, r)] for l, r in zip(left_matrix, right_matrix)]
    outer = real_pair(left, right)
    preceding = F(sum(map(sum, base)), NQ**6 * 32**6)
    w = F(1, 8)
    assert preceding == 1+4*w**6*outer*real_pair(ul, ur)
    assert preceding != 1 and real_pair(ul, uc) and real_pair(ur, uc)
    means, cross, updates = [], [], []
    for point in POINTS:
        center = (point,)
        matrix = kernel(point, uc[0])
        together = F(sum(dot(row, c) for row, c in zip(base, matrix)), NQ**6 * 32**7)
        b1, b2 = real_pair(left, center), real_pair(center, right)
        correction = 4*w**4*(b1*real_pair(ul, uc)+b2*real_pair(uc, ur))
        assert together == preceding+correction
        updates.append(together/preceding)
        means.append(b1*b1)
        cross.append(b1*b2)
    assert sum(updates) == NQ
    assert sum(means)/NQ == F(1, 4)
    assert sum(cross)/NQ == outer/4 == F(-1, 8)
    forward = sum(float(p)*log(float(p)) for p in updates)/NQ
    reverse = -sum(log(float(p)) for p in updates)/NQ
    quadratic = float(sum((p-1)**2 for p in updates)/(2*NQ))
    assert abs(forward/quadratic-1) < .002 and abs(reverse/quadratic-1) < .002
    print("Two-face frame sum:", NQ**6, "per final edge, old density:", preceding,
          "history cross:", outer/4, "KL/quadratic:", round(forward/quadratic, 7),
          round(reverse/quadratic, 7))


def move(x, i, d, n):
    return x[:i] + ((x[i]+d) % n,) + x[i+1:]


def faces(edge, n):
    x, i = edge
    for j in R4:
        if j != i:
            for d in (0, -1):
                yield (move(x, j, d, n), min(i, j), max(i, j))


def sides(face, n):
    x, i, j = face
    return ((x, i), (move(x, i, 1, n), j), (move(x, j, 1, n), i), (x, j))


def geometry(dim, lengths, trim):
    # Genuine 4D transverse cross-sections even for a 2D observed mesh.
    n = sum(lengths)
    axes = tuple(sum(lengths[:i]) for i in range(len(lengths)))
    periods = (axes,)*dim + ((0,),)*(4-dim)
    active = {}
    for x in product(*periods):
        for i in range(dim):
            ell = lengths[axes.index(x[i])]
            for s in range(trim, ell-trim):
                base = move(x, i, s, n)
                label = base, i
                for offsets in product((-1, 0, 1), repeat=3):
                    disp = offsets[:i]+(0,)+offsets[i:]
                    key = tuple((v+d) % n for v, d in zip(base, disp)), i
                    assert key not in active
                    active[key] = label
    bad = 0
    for key, label in active.items():
        for face in faces(key, n):
            if any(a in active and active[a] != label for a in sides(face, n)):
                bad += 1
    return len(active), bad


def action():
    # Conditional action in an actual periodic 5^4 lattice. All quaternion values
    # lie in SU(2). No cubature is used to approximate the Wilson expectation.
    from random import Random
    random = Random(294)
    n = 5
    field = {(x, i): random.choice(POINTS)
             for x in product(range(n), repeat=4) for i in R4}
    edge = ((0, 0, 0, 0), 0)
    def mixed(second):
        used = set(faces(edge, n)) | set(faces(second, n))
        def partial(a, b):
            field[edge], field[second] = a, b
            s = 0
            for f in used:
                u, v, w, z = [field[t] for t in sides(f, n)]
                s += dot(times(u, v), times(z, w))
            return s   # 16 times the sum of real plaquette parts
        previous = field[edge], field[second]
        table = [[partial(a, b) for a in POINTS] for b in POINTS]
        field[edge], field[second] = previous
        return sum(value+table[0][0] != table[0][j]+row[0]
                   for row in table for j, value in enumerate(row))
    count = [mixed(e) for e in [((1, 0, 0, 0), 0), ((2, 2, 0, 0), 1),
                                  ((0, 1, 0, 0), 0), ((0, 0, 0, 0), 1)]]
    assert count[:2] == [0, 0] and min(count[2:]) > 0
    print("5^4 mixed action differences, two separated then two shared:", count)


if __name__ == "__main__":
    haar_score()
    casimir()
    two_faces()
    action()
    for d in range(2, 5):
        total, failures = geometry(d, (200, 201, 202, 203, 204), 99)
        assert failures == 0
        print("mesh dimension", d, "active edges", total, "conflicts", failures)
    total, failures = geometry(2, (7, 8, 9, 10, 11), 1)
    assert failures > 0
    print("too little margin:", failures, "conflicts for", total, "active edges")
