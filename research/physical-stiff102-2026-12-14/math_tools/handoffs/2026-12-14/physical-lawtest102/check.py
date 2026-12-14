"""第 102 轮独立复算。仅用标准库，不写文件。"""

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import exp, factorial, sqrt
from random import Random


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def quaternion(p, q):
    w, x, y, z = p
    t, a, b, c = q
    return (w*t-x*a-y*b-z*c, w*a+x*t+y*c-z*b,
            w*b+y*t+z*a-x*c, w*c+z*t+x*b-y*a)


def inverse(p):
    return (p[0], -p[1], -p[2], -p[3])


def polynomial():
    # (P) 的一维 Gaussian Gram 恒等式，所有比较都在有理数上进行。
    rng = Random(306)
    for _ in range(256):
        t = F(1, rng.randrange(2, 9))  # ε²
        x, z = (F(rng.randrange(-5, 6), 5) for _ in range(2))
        n = rng.randrange(1, 8)
        a = [F(rng.randrange(-9, 10), 4) for _ in range(n+1)]

        def derivative(y, k):
            return sum(a[j]*y**(j-k)*factorial(j)/factorial(j-k)
                       for j in range(k, n+1))

        def residual(y):
            # u=i ε² b，D* 作用于 f_y 乘多项式，相当于 y+u+ε²∂_u。
            p = [F(1)]
            out = [F(0)]*(n+1)
            for coeff in a:
                for j, value in enumerate(p):
                    out[j] += coeff*value
                q = [F(0)]*(len(p)+1)
                for j, value in enumerate(p):
                    q[j] += y*value
                    q[j+1] += value
                    if j:
                        q[j-1] += t*j*value
                p = q
            out[0] -= derivative(y, 0)
            return out

        moments = [F(1), x-z]
        for j in range(1, 2*n):
            moments.append((x-z)*moments[j]-t*j*moments[j-1])
        rx, rz = residual(x), residual(z)
        gram = sum((-1)**i*u*v*moments[i+j]
                   for i, u in enumerate(rx) for j, v in enumerate(rz))
        rhs = sum(t**j*derivative(x, j)*derivative(z, j)/factorial(j)
                  for j in range(1, n+1))
        assert gram == rhs-(derivative(x, 0)-derivative(z, 0))**2
    print("高斯多项式核恒等式 256 组有理检验，最高七次")


def mixed_derivative():
    rng = Random(102)
    points = []
    for _ in range(10):
        v = tuple(F(rng.randrange(-11, 12), 9) for _ in range(3))
        r = dot(v, v)
        points.append(((1-r)/(1+r),) + tuple(2*u/(1+r) for u in v))
    axes = [tuple(int(i == a) for i in range(4)) for a in (1, 2, 3)]
    beta = F(9, 2)
    dim = 3*len(points)
    gram = [[0.0]*dim for _ in range(dim)]
    asymmetric = 0
    for i, x in enumerate(points):
        for j, z in enumerate(points):
            p = quaternion(z, inverse(x))
            assert dot(p, p) == 1
            scale = exp(float(beta*(p[0]-1)))
            for a, e in enumerate(axes):
                for b, f in enumerate(axes):
                    # 两种写法分别从 X、Z 左乘直接微分和从有序迹导出。
                    mixed = -quaternion(quaternion(f, p), e)[0]
                    ordered = -quaternion(quaternion(e, f), p)[0]
                    assert mixed == ordered
                    asymmetric += int(mixed != -quaternion(quaternion(f, e), p)[0])
                    assert dot(quaternion(e, x), quaternion(f, z)) == mixed
                    deriv = beta*mixed-beta**2*p[1+a]*p[1+b]
                    gram[3*i+a][3*j+b] = scale*float(deriv)
    assert asymmetric > 0
    assert all(gram[i][j] == gram[j][i] for i, j in product(range(dim), repeat=2))
    # 样点上核混合导数的 Cholesky 主元，单边 B 无需对称。
    pivots = []
    for i in range(dim):
        for j in range(i+1):
            s = gram[i][j]-dot(gram[i][:j], gram[j][:j])
            if i == j:
                assert s > 1e-8
                pivots.append(s)
                gram[i][j] = sqrt(s)
            else:
                gram[i][j] = s/gram[j][j]
    print(f"有序导数 900 项，逆序会改变 {asymmetric} 项，混合核最小主元 {min(pivots):.6f}")


def move(u, i, delta, size=None):
    v = list(u)
    v[i] += delta
    if size:
        v[i] %= size[i]
    return tuple(v)


def box_green(m):
    # Dirichlet 盒 [-m,m]^3，按有符号坐标置换对称压缩。
    points = list(combinations_with_replacement(range(m+1), 3))
    index = {p: i for i, p in enumerate(points)}
    mat = [[F(0)]*(len(points)+1) for p in points]
    for u, row in zip(points, mat):
        row[index[u]] = F(6)
        row[-1] = F(max(u) == 0)
        for i, d in product(range(3), (-1, 1)):
            v = tuple(sorted(map(abs, move(u, i, d))))
            if v in index:
                row[index[v]] -= 1
    for i, row in enumerate(mat):
        mat[i] = [x/row[i] for x in row]
        for j, other in enumerate(mat):
            if j != i and other[i]:
                mat[j] = [x-other[i]*y for x, y in zip(other, mat[i])]
    g = {p: row[-1] for p, row in zip(points, mat)}
    return lambda u: g.get(tuple(sorted(map(abs, u))), F(0))


def flow():
    for k in (1, 2, 3):
        radius = 2*k
        g = box_green(radius)
        origin = (0, 0, 0)
        pts = sorted(product(range(-radius, radius+1), repeat=3),
                     key=lambda p: sum(map(abs, p)))
        energy = F(0)
        tail = F(0)
        incoming = defaultdict(F)
        incoming[origin] = F(1)
        for u in pts:
            out = F(0)
            for i, d in product(range(3), (-1, 1)):
                if d*u[i] < 0:
                    continue
                v = move(u, i, d)
                current = g(u)-g(v)
                assert current > 0
                out += current
                incoming[v] += current
                energy += current**2
                if max(map(abs, u)) >= k-1:
                    tail += current**2
            assert out == incoming[u]
        assert energy == g(origin)
        # 向外流不会再进入小盒，首次到达该层的质量等于入层流量。
        stop = defaultdict(F)
        for u in pts:
            r = max(map(abs, u))
            if k <= r <= radius:
                for i, d in product(range(3), (-1, 1)):
                    v = move(u, i, d)
                    if max(map(abs, v)) == r-1:
                        stop[u] += (g(v)-g(u))/(k+1)
        assert sum(stop.values()) == 1
        cost = k*k*sum(x*x for x in stop.values())
        assert cost <= 6*tail
        print(f"零外延盒半径 {radius}，能量 {float(energy):.9f}，停止律 k²‖π‖² {float(cost):.6f}")


def torus():
    rng = Random(204)
    size = (4, 5, 6)
    points = list(product(*(range(n) for n in size)))
    edges = [(u, i) for u in points for i in range(3)]
    faces = []
    for u in points:
        for i, j in ((0, 1), (1, 2), (0, 2)):
            faces.append({(u, i), (u, j), (move(u, i, 1, size), j),
                          (move(u, j, 1, size), i)})
    adjacency = defaultdict(set)
    for face in faces:
        for e in face:
            adjacency[e].update(face)
    loops = [[] for _ in range(3)]
    for u, i in edges:
        if u[i] == 0:
            loops[i].append({(move(u, i, j, size), i) for j in range(size[i])})
    masks = [{u for u in points if u[i] < 2} for i in range(3)]
    masks += [{u for u in points if rng.random() < p}
              for p in (.01, .1, .3, .6) for _ in range(40)]
    winding = local = 0
    for selected in masks:
        cut = {(u, i) for u, i in edges
               if (u in selected) != (move(u, i, 1, size) in selected)}
        while cut:
            first = cut.pop()
            component = {first}
            stack = [first]
            while stack:
                more = adjacency[stack.pop()] & cut
                stack.extend(more)
                component.update(more)
                cut.difference_update(more)
            assert all(len(component & f) % 2 == 0 for f in faces)
            odd = False
            for family in loops:
                parity = {len(component & path) % 2 for path in family}
                assert len(parity) == 1
                if 1 in parity:
                    assert len(component) >= len(family)
                    odd = True
            winding += int(odd)
            local += int(not odd)
    assert winding >= 6 and local > 0
    print(f"周期割 {len(masks)} 组，非零绕数分量 {winding}，零绕数分量 {local}")


if __name__ == "__main__":
    polynomial()
    mixed_derivative()
    flow()
    torus()
