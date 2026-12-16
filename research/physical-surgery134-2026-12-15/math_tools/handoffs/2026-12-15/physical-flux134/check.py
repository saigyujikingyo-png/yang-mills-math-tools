"""只读复算原壳第 134 轮的有限公式。依赖 Python 与 NumPy。"""
import itertools as it
import json
import math
from collections import Counter, defaultdict, deque
from fractions import Fraction as Q
from pathlib import Path
import re

import numpy as np

rng = np.random.default_rng(1340708)
checks = Counter()
errors = defaultdict(float)


def verify(name, value):
    assert value, name
    checks[name] += 1


def close(name, x, y, bound=2e-11):
    err = float(np.max(np.abs(np.asarray(x)-y)))
    errors[name] = max(errors[name], err)
    assert err <= bound, (name, err, x, y)
    checks[name] += 1


def group_sum(table, key):
    result = defaultdict(Q)
    for state, weight in table.items():
        result[key(state)] += weight
    return result


def remove(s, j):
    return s[:j]+s[j+1:]


def conditional(w, f, j):
    a = group_sum(w, lambda x: remove(x, j))
    b = group_sum({x: w[x]*f[x] for x in w}, lambda x: remove(x, j))
    return {x: b[remove(x, j)]/a[remove(x, j)] for x in w}


def exact_flux():
    states = list(it.product(range(2), repeat=6))

    def swap(x):
        return x[2:3]+x[1:2]+x[0:1]+x[3:4]+x[5:6]+x[4:5]

    for _ in range(6):
        base = {x: Q(int(rng.integers(2, 13))) for x in it.product(range(2), repeat=3)}
        mass = sum(base.values())
        w = {(x, y, u, v, z, t): base[x, y, z]*base[u, v, t]/mass**2
             for x, y, u, v, z, t in states}
        marginal = group_sum(w, lambda x: x[:4])
        for theta in (Q(1, 4), Q(1), Q(13)):
            H = sum(p*theta*marginal[swap(x)]/(p+theta*marginal[swap(x)])
                    for x, p in marginal.items())
            verify("FL1 range", 0 < H <= theta/(theta+1))
            r = {x: w[swap(x)]/w[x] for x in states}
            coeff = {x: theta*r[x]/(1+theta*r[x]) for x in states}
            fmean = group_sum({x: w[x]*coeff[x] for x in states}, lambda x: x[:4])
            for optimal in (False, True):
                v = {x: (theta*marginal[swap(x[:4])]*marginal[x[:4]] /
                         (marginal[x[:4]]+theta*marginal[swap(x[:4])])/fmean[x[:4]]
                         if optimal else Q(int(rng.integers(-8, 11)))) for x in states}
                f = {x: coeff[x]*v[x] for x in states}
                g = {x: theta*r[x]*v[swap(x)]/(theta+r[x]) for x in states}
                for x in states:
                    verify("FL5 local", f[x] == r[x]*g[swap(x)])
                if optimal:
                    em = group_sum({x: w[x]*f[x] for x in w}, lambda x: x[:4])
                    ez = group_sum({x: w[x]*g[x] for x in w}, lambda x: x[:4])
                    f = {x: em[x[:4]]/marginal[x[:4]] for x in w}
                    g = {x: ez[x[:4]]/marginal[x[:4]] for x in w}
                else:
                    for u, j in ((f, 4), (g, 5)):
                        corr = conditional(w, v, j)
                        for x in states:
                            u[x] += v[x]-corr[x]
                    f = conditional(w, f, 5)
                left = group_sum({x: w[x]*f[x] for x in w}, lambda x: x[:4])
                right = group_sum({x: w[x]*g[x] for x in w}, lambda x: swap(x)[:4])
                verify("FL3 balance", left == right)
                mean = sum(left.values())
                cost = sum(w[x]*(f[x]**2+g[x]**2/theta) for x in w)
                verify("FL4 flux", mean**2 <= H*cost and 2*mean-cost <= H)
                if optimal:
                    verify("FL4 equality", mean == cost == H)
            # 首个回文往返用有理数，随后用浮点复查更多步。
            ext = {(i,)+x: (w[x] if i == 0 else theta*w[swap(x)])
                   for i in range(2) for x in states}
            out = {s: Q(s[0]) for s in ext}
            order = [0, 5, 6, 6, 5, 0]
            for j in order:
                out = conditional(ext, out, j)
            first = sum(w[x]*out[(0,)+x] for x in w)
            verify("FL6 first", 0 < first <= H)
            weights = np.array(list(map(float, ext.values()))).reshape((2,)*7)
            trial = np.zeros_like(weights)
            trial[1] = 1
            last = 0
            for iteration in range(40):
                for j in order:
                    trial = (weights*trial).sum(axis=j, keepdims=True)/weights.sum(axis=j, keepdims=True)
                p = float((weights[0]*np.broadcast_to(trial, weights.shape)[0]).sum())
                if not iteration:
                    close("FL6 exact start", p, float(first))
                verify("FL6 monotone", last-1e-13 <= p <= float(H)+1e-13)
                last = p
            close("FL6 limit", p, float(H), 1e-10)


def risk(pair, theta):
    law = np.einsum("ij,kl->ijkl", pair, pair)
    alt = law.transpose(2, 1, 0, 3)
    return np.sum(law*theta*alt/(law+theta*alt))


def random_law(shape):
    x = rng.uniform(.04, 1, shape)
    return x/x.sum()


def records():
    for _ in range(40):
        joint = random_law((2, 3, 4, 2))
        p = joint.sum(axis=(0, 3))
        left = joint.sum(axis=(2, 3))
        right = joint.sum(axis=(0, 1))
        left = left/left.sum(axis=0)
        right = right/right.sum(axis=1, keepdims=True)
        product = np.einsum("ab,bc,cd->abcd", left, p, right)
        err1 = np.abs(joint-left[:, :, None, None]*joint.sum(axis=0)).sum()/2
        err2 = np.abs(joint-joint.sum(axis=3)[:, :, :, None]*right).sum()/2
        err = np.abs(joint-product).sum()/2
        verify("FL15", err <= err1+err2+1e-13)
        for theta in (.1, 1, 6, 113):
            verify("FL16 channel", risk(left@p@right, theta) >= risk(p, theta)-1e-13)
            verify("FL16 error", risk(joint.sum(axis=(1, 2)), theta)
                   >= risk(p, theta)-2*(1+theta)*err-1e-13)


def multiply(a, b):
    r, x, y, z = a
    u, v, w, t = b
    return np.array([r*u-x*v-y*w-z*t, r*v+x*u+y*t-z*w,
                     r*w+y*u+z*v-x*t, r*t+z*u+x*w-y*v])


def unit(v):
    return v/np.linalg.norm(v, axis=-1, keepdims=True)


def face(u):
    q = np.array([1., 0, 0, 0])
    for i, z in enumerate(u):
        if i > 1:
            z = z*np.array([1, -1, -1, -1])
        q = multiply(q, z)
    return q[0]


def plaquette():
    verify("FL11 counting", 2*128*math.sqrt(22*2**-40) < 1/2)
    for _ in range(45):
        c = unit(rng.normal(size=(4, 4)))
        c *= np.sign(c[:, 0, None])
        s = 1 if face(c) >= 0 else -1
        delta = .002
        diff = delta*.44*unit(rng.normal(size=(2, 4, 4)))
        u, v = unit(c+diff)
        beta = 3.81

        def log_stop(x):
            linear = -3*face(c)
            for i in range(4):
                z = c.copy()
                z[i] = x[i]
                linear += face(z)
            return beta*(s*(linear-face(x))-11*delta**2)

        def log_weight(x, sign):
            return beta*sign*face(x)+log_stop(x)

        for mask in it.product((0, 1), repeat=4):
            m = np.array(mask, bool)[:, None]
            a, b = np.where(m, u, v), np.where(m, v, u)
            verify("FL9 linear", -22*beta*delta**2 <= log_stop(a) <= 0)
            verify("FL9 sign", -s*face(a) <= 4*delta)
            close("FL9 switch", log_weight(a, s)+log_weight(b, s),
                  log_weight(u, s)+log_weight(v, s))
        # 错号时分离等式不能照搬。
        a, b = u.copy(), v.copy()
        a[0], b[0] = v[0], u[0]
        verify("FL9 wrong sign control", abs(log_weight(a, -s)+log_weight(b, s) -
                                              log_weight(u, -s)-log_weight(v, s)) > 1e-10)
        # 一段固定边压为一个四元数。
        for k in range(1, 4):
            def prefix(row):
                q = np.array([1., 0, 0, 0])
                for i in range(k):
                    q = multiply(q, row[i] if i < 2 else row[i]*[1, -1, -1, -1])
                return q
            p = rng.uniform()
            z = (1-p)*prefix(u)+p*prefix(v)
            verify("FL17 strength", np.linalg.norm(z) <= 1+2e-15)
            for i in range(k, 4):
                z = multiply(z, c[i] if i < 2 else c[i]*[1, -1, -1, -1])
            close("FL17 merge", z[0], (1-p)*face(np.vstack((u[:k], c[k:]))) +
                  p*face(np.vstack((v[:k], c[k:]))))


def shift(v, i):
    return v[:i]+(v[i]+1,)+v[i+1:]


def geometry():
    R = 3
    verts = list(it.product(range(-R, R+1), repeat=4))
    rad = {x: max(map(abs, x)) for x in verts}
    edges = [(x, i) for x in verts for i in range(4) if x[i] < R]
    end = {e: (e[0], shift(*e)) for e in edges}
    near = {e: min(rad[x] for x in end[e]) for e in edges}
    far = {e: max(rad[x] for x in end[e]) for e in edges}
    faces = {}
    incident = Counter()
    for x in verts:
        for i, j in it.combinations(range(4), 2):
            if max(x[i], x[j]) == R:
                continue
            f = ((x, i), (shift(x, i), j), (shift(x, j), i), (x, j))
            faces[x, i, j] = f
            if max(far[e] for e in f) <= 1:
                continue
            frozen = [near[e] == far[e] and far[e] in (1, R) for e in f]
            verify("FL17 geometry", sum(frozen[i] != frozen[i-1] for i in range(4)) <= 2)
            verify("FL18 layers", max(far[e] for e in f)-min(far[e] for e in f) <= 1)
            for e, flag in zip(f, frozen):
                if not flag:
                    incident[e] += 1
    for e in edges:
        if far[e] > 1 and near[e] < R:
            verify("FL19 six", incident[e] == 6)
    # 单层 H 的层次树。核对首次同室的树路与树边符号校正。
    shell = [e for e in edges if near[e] == far[e] == 2]
    offsets = (1, 3, 2, 6)

    def cell(v, s):
        if s > 3:
            return (0,)*4
        return tuple((v[i]+offsets[i])//(1 << s) for i in range(4))

    parent = {x: x for x in verts if rad[x] == 2}

    def root(x):
        while parent[x] != x:
            x = parent[x]
        return x

    scale = {e: next(s for s in range(5) if cell(end[e][0], s) == cell(end[e][1], s))
             for e in shell}
    tree = set()
    adj = defaultdict(list)
    for e in sorted(shell, key=scale.get):
        x, y = end[e]
        if root(x) != root(y):
            parent[root(y)] = root(x)
            tree.add(e)
            adj[x].append(y)
            adj[y].append(x)
    verify("FL12 tree", len(tree)+1 == len(parent))
    for e in shell:
        if e in tree:
            continue
        x, y = end[e]
        target = cell(x, scale[e])
        seen = {x}
        queue = [x]
        while queue and y not in seen:
            v = queue.pop()
            for w in adj[v]:
                if w not in seen and cell(w, scale[e]) == target:
                    seen.add(w)
                    queue.append(w)
        verify("FL13 path", y in seen)
    for s in range(4):
        count = sum((x >> s) != ((x+1) >> s) for x in range(8))
        verify("FL12 levels", count*2**s == 8)
    # 模二二上链闭合及相对解。a 在内侧取相对面号，在外侧取零。
    cubes = []
    for x in verts:
        for axes in it.combinations(range(4), 3):
            if any(x[i] == R for i in axes):
                continue
            boundary = []
            for i in axes:
                j, k = [a for a in axes if a != i]
                boundary.extend([(x, j, k), (shift(x, i), j, k)])
            cubes.append(boundary)
    for _ in range(5):
        relative = {e: int(rng.integers(2)) if e not in tree else 0 for e in edges}
        # 先造真闭合面号，内外之间留一层。外侧可独立有缺陷。
        candidate = {e: (relative[e] if far[e] <= 1 else
                         int(rng.integers(2)) if far[e] == 2 and e not in tree else 0)
                     for e in edges}
        a = {p: sum(candidate[e] for e in f) % 2 for p, f in faces.items()}
        for cube in cubes:
            verify("FL11 closed", sum(a[p] for p in cube) % 2 == 0)
        tau = {}
        for v, i in edges:
            val = 0
            for j in range(i+1, 4):
                for k in range(-R, v[j]):
                    x = v[:j]+(k,)+(-R,)*(3-j)
                    val ^= a[x, i, j]
            tau[v, i] = val
        constraints = defaultdict(list)
        for e, (x, y) in end.items():
            if e in tree or near[e] == R or far[e] <= 1:
                diff = tau[e] ^ (relative[e] if far[e] <= 1 else 0)
                constraints[x].append((y, diff))
                constraints[y].append((x, diff))
        gauge = {}
        for v in verts:
            if v in gauge:
                continue
            gauge[v] = 0
            todo = deque([v])
            while todo:
                v = todo.popleft()
                for w, diff in constraints[v]:
                    if w not in gauge:
                        gauge[w] = gauge[v] ^ diff
                        todo.append(w)
                    verify("FL11 constraint", gauge[w] == gauge[v] ^ diff)
        for e, (x, y) in end.items():
            tau[e] ^= gauge[x] ^ gauge[y]
            if e in tree or near[e] == R:
                verify("FL11 tree and wall", tau[e] == 0)
            if far[e] <= 1:
                verify("FL11 inner", tau[e] == relative[e])
        for p, f in faces.items():
            verify("FL11 filling", sum(tau[e] for e in f) % 2 == a[p])
    return dict(edges=len(edges), faces=len(faces), cubes=len(cubes), tree=len(tree),
                free=len(incident))


def radial_spectrum():
    verify("FL19 constants", 6*Q(161, 192)-5 == Q(1, 32) and
           Q(1, 32)/Q(9, 4) == Q(1, 72))
    for j in range(1, 16):
        for c in (.52, .77, .94, 72/73, .997):
            z = np.linspace(0., c*c, 51)
            q = np.polynomial.chebyshev.Chebyshev.basis(j)
            denom = q(2/c**2-1)
            bound = 1/math.cosh(2*j*math.acosh(1/c))
            close("FL18 Chebyshev", 1/denom, bound)
            verify("FL18 norm", np.max(abs(q(2*z/c**2-1)/denom)) <= bound+1e-13)
    for n in (3, 4, 5, 8):
        for _ in range(7):
            w = rng.random((n, n))+.03
            t = w@w.T
            t /= np.linalg.eigvalsh(t)[-1]
            for i, j in ((1, 1), (1, 4), (2, 3)):
                a, b = np.linalg.matrix_power(t, i), np.linalg.matrix_power(t, j)
                z = a@b
                mass = np.trace(z)
                g = np.sqrt(z.diagonal()/mass)
                prob = a*b/mass
                law = np.einsum("ij,kl->ijkl", prob, prob)
                r = np.einsum("il,kj->ijkl", a, a)/np.einsum("ij,kl->ijkl", a, a)
                close("RA18 mean", np.sum(law*r), np.trace(z@z)/mass**2)
                verify("RA18 half", np.sum(law*np.sqrt(r)) <= g@z@g/mass+1e-13)
                # 在四重底测度中逐项替换算术平均。
                A = a/g[:, None]/g
                B = b/g[:, None]/g
                core = np.einsum("ij,kl,i,j,k,l->ijkl", B, B, g*g, g*g, g*g, g*g)
                for left in (A[:, :, None, None], A[None, None, :, :]):
                    for right in (A[:, None, None, :], A.T[None, :, :, None]):
                        close("RA18 terms", (core*left*right).sum(), mass*(g@z@g))


def gaussian():
    # FL20 的局部漂移用不同范数的离散原子对时间及所有源坐标差分。
    for _ in range(55):
        atoms = rng.normal(size=(6, 4))
        prior = random_law((6,))
        theta = float(rng.uniform(.4, 5.))
        t = rng.uniform(.2, 1.3)
        v = rng.normal(size=4)
        alpha = complex(.65, .29)

        def data(t, v):
            w = np.exp(atoms@v-t*np.sum(atoms**2, axis=1)/2)
            plus = prior*w
            minus = np.flip(prior)*w
            p = plus.sum()/(plus.sum()+theta*minus.sum())
            m1 = plus@atoms/plus.sum()
            m2 = minus@atoms/minus.sum()
            return p, m1, m2

        def f(t, v):
            return data(t, v)[0]**alpha

        p, u, w = data(t, v)
        speed = (1-p)**2*np.sum((u-w)**2)
        step = 2e-4
        dx = np.eye(4)*step
        left = np.array([f(t, v-x) for x in dx])
        right = np.array([f(t, v+x) for x in dx])
        central = f(t, v)
        grad = (right-left)/(2*step)
        lap = (right+left-2*central).sum()/step**2
        dt = (f(t+step, v)-f(t-step, v))/(2*step)
        close("FL20 drift finite difference", dt+u@grad+lap/2,
              central*speed*alpha*(1+alpha)/2, 2e-6)

    for p in (.51, .68, .74, .85, .97):
        # 两点质量，Q 是有漂移布朗运动至两端中的首达时。
        x, y = math.log(2*p), math.log(2-2*p)
        L = p*math.log(p)+(1-p)*math.log(1-p)
        verify("FL23 binary", 2*p*(1-p) >= L*L)
        for s in (0., .5, 3., 2.1j, -.8j):
            alpha = (np.sqrt(1+8*s)-1)/2
            def solutions(x):
                return [np.exp(alpha*x), np.exp(-(1+alpha)*x)]
            # 两支特征函数对应 u''+u'=2s u。
            upper, lower = np.linalg.solve(np.array([solutions(x), solutions(y)]).T, [1, 1])
            close("FL20 terminal", upper*p**alpha+lower*(1-p)**alpha,
                  2.**(-alpha))
            if not s:
                close("FL20 nonnegative branch", upper, p)
            if s == 0.5:
                verify("FL21 order", upper+lower+2e-14 >= 2.**(-alpha))
    for t in (.5, 1., 1.5, 2.):
        last = 1.e9
        for h in (10., 100., 1.e3, 1.e4, 1.e5, 1.e6):
            s = 1j*t/math.sqrt(8*h)
            alpha = 4*s/(np.sqrt(1+8*s)+1)
            err = abs(np.exp((2*s-alpha)*h)-math.exp(-t*t/2))
            verify("FL22 scaling", alpha.real >= 0 and err < last and err < 4/math.sqrt(h))
            last = err
    for _ in range(200):
        a = rng.choice([-1., 1.])*math.sqrt(rng.random())
        b = rng.choice([-1., 1.])*math.sqrt(1-a*a)
        u = unit(rng.normal(size=4))
        n = rng.normal(size=4)
        w = a*(a*u+b*n)
        d = b*u-a*n
        f = rng.normal(size=4)
        f -= u*(u@f)
        R = f-3*u+(u@d)*d+(d@d)*w/2
        rhs = u-(3-w@w)*w/2+b*b*(f-3*u)+w-u*(w@u)
        close("FL24 sphere", b*b*R, rhs)


def curvature():
    lower = 1-.5*math.log(2)-math.log(1.5)
    upper = math.log(2)+1.5*math.log(1.5)-1
    nodes, weights = np.polynomial.legendre.leggauss(12)
    for _ in range(30):
        law = random_law((3, 4))
        f = np.einsum("ij,kl->ijkl", law, law).ravel()
        g = np.einsum("kj,il->ijkl", law, law).ravel()

        def entropy(t):
            return f@np.log1p(t*g/f)+t*g@np.log1p(f/(t*g))

        def cross(t, q):
            return -f@np.log(q)-t*g@np.log1p(-q)

        def barrier(t):
            return f@(t*g/(f+t*g))

        for theta in (.01, .1, 1, 10, 100, 1000):
            p = f/(f+theta*g)
            h = barrier(theta)
            close("FL25 optimum", entropy(theta), cross(theta, p))
            base = math.log1p(theta)+theta*math.log1p(1/theta)
            score = f@np.log((1+theta)*p)+theta*g@np.log((1+1/theta)*(1-p))
            close("FL25 gain", score, base-entropy(theta))
            value = 2*entropy(theta)-entropy(.5*theta)-entropy(1.5*theta)
            integral = 0.
            for mid in (.75, 1.25):
                for node, weight in zip(nodes, weights):
                    t = mid+.25*node
                    integral += .25*weight*(.5-abs(t-1))*barrier(t*theta)/t**2
            close("FL25 curvature", value, integral)
            verify("FL26", lower*h < value < upper*h)
            q1 = .95*f/(f+.5*theta*g)+.05*p
            q2 = .95*f/(f+1.5*theta*g)+.05*p
            trial = 2*base-2*score-cross(.5*theta, q1)-cross(1.5*theta, q2)
            verify("FL27", trial <= value+2e-11 and trial/upper <= h+2e-11)


def explore_masks():
    # 附带回路的面图。0 为通，1 为普通停，2 为错号停。
    edges = [(0, 1), (1, 2), (2, 3), (1, 4), (2, 5), (4, 5), (5, 6), (6, 3)]
    graph = defaultdict(list)
    for i, j in edges:
        graph[i].append(j)
        graph[j].append(i)
    paths = []

    def extend(path):
        paths.append(path)
        for i in graph[path[-1]]:
            if i not in path:
                extend(path+(i,))

    extend((0,))
    for mask in it.product(range(3), repeat=7):
        for budget in (1, 2, 3):
            reached = set()
            todo = [(0, 0)]
            while todo:
                cost, face_id = min(todo)
                todo.remove((cost, face_id))
                if face_id in reached or cost >= budget:
                    continue
                reached.add(face_id)
                todo.extend((cost+(mask[face_id] != 0), k) for k in graph[face_id])
            reference = {path[-1] for path in paths
                         if sum(mask[i] != 0 for i in path[:-1]) < budget}
            verify("FL10 adaptive", reached == reference)
            crossed = any(path[-1] not in reached and
                          all(i in reached and mask[i] != 1 for i in path[:-1])
                          for path in paths)
            witness = any(sum(mask[i] == 2 for i in path) >= budget and
                          all(mask[i] != 1 for i in path) for path in paths)
            verify("FL11 path witness", not crossed or witness)


def files():
    doc = Path(__file__).with_name("README.md")
    s = doc.read_text(encoding="utf-8")
    for link in re.findall(r"\]\(([^)]+\.md)\)", s):
        verify("links", (doc.parent/link).is_file())
    tags = re.findall(r"\\tag\{FL(\d+)\}", s)
    verify("tags", list(map(int, tags)) == list(range(1, 28)))


def main():
    exact_flux()
    records()
    plaquette()
    box = geometry()
    radial_spectrum()
    gaussian()
    curvature()
    explore_masks()
    files()
    print(json.dumps(dict(assertions=sum(checks.values()), box=box,
                          checks=checks, errors=errors), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
