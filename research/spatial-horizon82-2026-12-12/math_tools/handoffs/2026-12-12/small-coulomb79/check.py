"""Integer and rational checks for the marked-root barrier. Offline, no dependencies."""

from collections import deque
from fractions import Fraction as F
from itertools import product


def need(test, name):
    if not test:
        raise ArithmeticError(name)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def minus(x, y):
    return tuple(a-b for a, b in zip(x, y))


def cartan(kind, n):
    # The j-th column acts on root coefficients by pairing with beta_j^vee.
    a = [[2*int(i == j) for j in range(n)] for i in range(n)]
    for i in range(1, n):
        a[i-1][i] = a[i][i-1] = -1
    if kind == "B":
        a[n-2][n-1] = -2
    if kind == "C":
        a[n-1][n-2] = -2
    if kind == "D":
        a[n-1][n-2] = a[n-2][n-1] = 0
        a[n-1][n-3] = a[n-3][n-1] = -1
    if kind == "E":
        a[0][1] = a[1][0] = a[1][2] = a[2][1] = 0
        a[0][2] = a[2][0] = a[1][3] = a[3][1] = -1
    if kind == "F":
        a[1][2] = -2
    if kind == "G":
        a[1][0] = -3
    return tuple(map(tuple, a))


def all_positive(a):
    n = len(a)
    units = [tuple(int(i == j) for i in range(n)) for j in range(n)]
    cols = list(zip(*a))
    seen, todo = set(units), units[:]
    while todo:
        v = todo.pop()
        for j, c in enumerate(cols):
            u = list(v)
            u[j] -= dot(v, c)
            u = tuple(u)
            if u not in seen:
                todo.append(u)
                seen.add(u)
                need(len(seen) <= 240, "finite root system")
    positive = sorted(v for v in seen if min(v) >= 0)
    need(len(seen) == 2*len(positive), "root signs")
    theta = tuple(max(c) for c in zip(*positive))
    need(theta in seen, "highest root")
    return units, positive, theta


def marked_data(a, roots, units, theta, j):
    n = len(a)
    inner = [v for v in roots if v[j] == 0]
    cross = [v for v in roots if v[j] == 1]
    need(len(inner)+len(cross) == len(roots), "two blocks")
    zero = (0,)*n
    allowed = set(inner+[zero])
    for v in inner:
        need(any(minus(v, u) in allowed for u in units), "inside descent")
    pairings = [dot(theta, c) for c in zip(*a)]
    need(min(pairings) >= 0 and max(pairings) > 0, "dominant highest root")
    dest = pairings.index(max(pairings))
    queue, visited = deque([(j,)]), {j}
    while queue:
        path = queue.popleft()
        if path[-1] == dest:
            break
        for s, c in enumerate(a[path[-1]]):
            if c < 0 and s not in visited:
                queue.append(path+(s,))
                visited.add(s)
    need(path[-1] == dest, "Dynkin path")
    gamma = tuple(int(i in path) for i in range(n))
    need(gamma in cross and minus(theta, gamma) in allowed
         and minus(gamma, units[j]) in allowed, "A4 two internal roots")
    return inner, cross


def gradient(a, cross):
    n = len(a)
    # Relative squared root lengths. All arithmetic in this routine is exact.
    length = [None]*n
    length[0] = F(2)
    for _ in range(n):
        for i, j in product(range(n), repeat=2):
            if a[i][j] and length[i] is not None:
                length[j] = length[i]*F(a[j][i], a[i][j])
    gram = [[a[i][j]*length[j]/2 for j in range(n)] for i in range(n)]
    need(all(gram[i][j] == gram[j][i] for i, j in product(range(n), repeat=2)),
         "symmetric simple-root metric")
    vectors = [[dot(v, row) for row in gram] for v in cross]
    g = [[dot(v, u) for u in cross] for v in vectors]
    scale = sum(g[0])
    need(scale > 0 and all(min(row) >= 0 and sum(row) == scale for row in g),
         "A30 nonnegative Gram with constant row sums")
    # Connected positive edges give a strictly positive variance gap.
    component = {0}
    for _ in g:
        component |= {i for j in component for i, value in enumerate(g[j]) if value}
    need(len(component) == len(g), "A30 connected support")
    y = [(sum(v)**2+17*j) % 43 for j, v in enumerate(cross)]
    lhs = scale*dot(y, y)-sum(y[i]*dot(g[i], y) for i in range(len(y)))
    rhs = sum(g[i][j]*(y[i]-y[j])**2 for i, j in product(range(len(y)), repeat=2))
    need(2*lhs == rhs >= 0, "A30 identity")


def points(theta, m):
    def rec(i, rest, prefix):
        if i == len(theta):
            yield prefix
            return
        for x in range(rest//theta[i]+1):
            yield from rec(i+1, rest-x*theta[i], prefix+(x,))
    yield from rec(0, m, ())


def shifted(x, a, j, m):
    y = list(x)
    y[j] -= m
    for _ in range(121):
        if min(y) >= 0:
            return tuple(y)
        s = y.index(min(y))
        y = [t-y[s]*row[s] for t, row in zip(y, a)]
    raise ArithmeticError("ordinary Weyl folding")


def grid(a, roots, theta, tables, m):
    count = cones = walls = centres = 0
    ell = [u*u*(3*m-2*u) for u in range(m+1)]
    dist = [min(u, m-u) for u in range(m+1)]
    for x in points(theta, m):
        values = {v: dot(v, x) for v in roots}
        rho = max(dist[u] for u in values.values())
        full = sum(ell[u] for u in values.values())
        for j, (inner, cross) in tables.items():
            block = [values[v] for v in cross]
            d = max((dist[values[v]] for v in inner), default=0)
            if rho and 4*d <= rho:
                need(all(values[v] <= d for v in inner), "A4 lifted inside roots")
                need(max(block) == dot(theta, x) and min(block) == x[j], "A4 extrema")
                need(max(block)-min(block) <= 2*d
                     and min(dist[u] for u in block) >= rho-2*d, "A4 spread")
                mean = F(sum(block), len(block))
                need(min(mean, m-mean) >= rho-2*d
                     and max(abs(v-mean) for v in block) <= 2*d, "A6 mean")
                cones += 1
            if rho and (min(block) == 0 or max(block) == m):
                need(4*d > rho, "wall slack")
                walls += 1
            y = shifted(x, a, j, m)
            need(dot(theta, y) <= m, "A10 folded alcove")
            other = sum(ell[dot(v, y)] for v in roots)
            value = sum(ell[t] for t in block)
            need(2*value == full-other+len(block)*ell[m], "A10")
            if not rho:
                expected = sum(sum(v[k] for v in cross)
                               for k, s in enumerate(x) if s == m)
                need(value == expected*ell[m], "A11")
                centres += 1
            count += 1
    return count, cones, walls, centres


def check_d(n, tables):
    v, s, c = 0, n-2, n-1
    expected = ((1, F(1, 2), F(1, 2)),
                (F(2, n), 1, F(n-2, n)), (F(2, n), F(n-2, n), 1))
    for j, row in zip((v, s, c), expected):
        cross = tables[j][1]
        need(2*len(cross) == (4*(n-1) if j == v else n*(n-1)), "D sizes")
        for k, target in zip((v, s, c), row):
            need(F(sum(beta[k] for beta in cross), len(cross)) == target, "A28")
    for tag in (1, 2, 3):
        if n % 2:
            detected = [tag*z % 4 != 0 for z in (2, 1, 3)]
        else:
            detected = [bool((tag & z).bit_count() % 2) for z in (3, 1, 2)]
        need(detected[0] or all(detected[1:]), "D characters")
        choices = [2*len(tables[j][1]) for j, ok in zip((v, s, c), detected) if ok]
        need(min(choices) == (4*(n-1) if detected[0] else n*(n-1)), "D selection")


def root_checks():
    families = ([(k, n) for k, start in (("A", 1), ("B", 2), ("C", 2), ("D", 4))
                 for n in range(start, 9)]
                +[("E", 6), ("E", 7), ("E", 8), ("F", 4), ("G", 2)])
    totals, marks = [0]*4, 0
    for kind, n in families:
        a = cartan(kind, n)
        units, roots, theta = all_positive(a)
        tables = {}
        for j, m in enumerate(theta):
            if m != 1:
                continue
            tables[j] = marked_data(a, roots, units, theta, j)
            gradient(a, tables[j][1])
            marks += 1
        expected = {"A": n, "B": 1, "C": 1, "D": 3,
                    "E": 8-n, "F": 0, "G": 0}
        need(len(tables) == expected[kind], "centre count")
        if kind == "D":
            check_d(n, tables)
        if tables:
            counts = grid(a, roots, theta, tables, 10 if n <= 5 else 6)
            totals = [p+q for p, q in zip(totals, counts)]
    print("root systems", len(families), "marks", marks)
    print("alcove samples", totals[0], "cone", totals[1], "walls", totals[2],
          "centres", totals[3])


def powers():
    r, a, eta, s, d, v, b = (F(7, 15), F(1, 15), F(2, 5), F(49, 50),
                             F(99, 100), F(12, 25), F(1, 100))
    e, p, q = F(2, 3), F(7, 10), F(47, 50)
    need(e+a/2 == 3*r/2 == p < q-r/2 and q > 2*r, "A9")
    need(min(3*d-2, 2*d-b-1, 2*d-2*b-s) == F(97, 100) > q, "A21")
    need(r < v and s > 2*v and min(v, s-v, F(97, 100)-r) > r, "A22")
    need(min(s-F(1, 4), F(3, 4)) > p and s-eta > eta, "A24")
    need(2*(d-eta) == F(59, 50) and 2*(d-a) == F(277, 150), "A17 IMS")
    need(d > 5*a and min(3*d-2*a-2, 2*d-1-a/2, d-a, 2*d-3*a)
         == F(251, 300) > p, "A31-32")
    print("powers", "action", p, "inner", 3*d-2*a-2, "outer", F(97, 100))


if __name__ == "__main__":
    powers()
    root_checks()
    print("small-coulomb79 checks passed")
