"""Finite checks for OPEN, COMPRESS and DUAL. Standard library, read-only."""
from collections import defaultdict, deque
from fractions import Fraction as F
from itertools import permutations, product
from math import atanh, comb, cosh, fsum, log, pi, prod, tanh

BITS = (0, 1)
T = ((F(4, 5), F(1, 5)), (F(1, 5), F(4, 5)))


def kernel(step, x, y):
    return (1 + (1 if x == y else -1) * F(3, 5)**step) / 2


def trace(step):
    return 1 + F(3, 5)**step


def norm(weights):
    total = sum(weights.values())
    return {key: value / total for key, value in weights.items()}


def project(law, func):
    result = defaultdict(int)
    for key, value in law.items():
        result[func(key)] += value
    return dict(result)


def kl(p, q):
    return fsum(float(v) * log(v / q[key]) for key, v in p.items() if v)


def expect(p, func):
    return fsum(float(v) * func(key) for key, v in p.items())


def check_reflection():
    # Each link has an orientation mark z. Its reversal inverts z.
    def tagged(x, y, z):
        return T[x][y] * (2 + z * (x-y)) / 4

    def turn(triple):
        x, y, z = triple
        return y, x, -z

    def weight(path):
        x, y, z = path
        return 8 + 9*x + y + 2*z

    links = list(product(BITS, BITS, (-1, 1)))
    assert all(tagged(*edge) == tagged(*turn(edge)) for edge in links)
    for m in (2, 4, 6):
        base, tilted = {}, {}
        for states in product(BITS, repeat=m):
            for marks in product((-1, 1), repeat=m):
                p = F(1)
                f = 1
                oriented = []
                for i, mark in enumerate(marks):
                    edge = (states[i], states[(i+1) % m], mark)
                    p *= tagged(*edge)
                    edge = turn(edge) if i % 2 else edge
                    f *= weight(edge)
                    oriented.append(edge)
                base[tuple(oriented)] = p
                tilted[tuple(oriented)] = p*f
        assert sum(base.values()) == trace(m)
        base = norm(base)
        tilted = norm(tilted)
        sigma = project(tilted, lambda path: path[0])
        sigma0 = project(base, lambda path: path[0])
        for i in range(m):
            assert project(tilted, lambda path: path[i]) == sigma
        assert project(sigma, lambda path: path[0]) != project(sigma, lambda path: path[1])
        assert project(sigma, lambda path: path[2]) != project(sigma, lambda path: -path[2])
        single = sum(p*weight(edge) for edge, p in sigma0.items())
        multi = sum(p*prod(weight(e) for e in path) for path, p in base.items())
        assert single**m <= multi
        full = kl(tilted, base)
        bound = m*kl(sigma, sigma0)
        assert -2e-13 <= m*expect(sigma, lambda edge: log(weight(edge))) - log(multi) - full <= 2e-13
        assert full <= bound + 2e-13
        print(f"(42) m={m}, KL={full:.10f}, m KL(segment)={bound:.10f}, all marginals exact")
        if m == 2:
            pair = lambda edge: edge[:2]
            end_cost = kl(project(sigma, pair), project(sigma0, pair))
            # Same endpoints on both segments, so this KL is paid once.
            assert abs(2*kl(sigma, sigma0) - end_cost - full) < 2e-13
            unflipped = project(tilted, lambda path: turn(path[1]))
            assert unflipped != sigma
            print("negative control: the unreflected second marginal is different")


def check_caps():
    a, b, q = 2, 3, 1
    length = a+b+2*q
    p = {}
    for x, y, z, w in product(BITS, repeat=4):
        p[x,y,z,w] = kernel(a,x,y)*kernel(q,y,z)*kernel(b,z,w)*kernel(q,w,x)/trace(length)
        cap = kernel(a,x,y)*kernel(b,z,w)*kernel(q,x,x)**2/trace(length)
        assert p[x,y,z,w] <= cap
    assert sum(p.values()) == 1
    assert T[0][0] > kernel(2,0,0)
    nu = norm({k: v*(2 + 7*(k[0] == k[2]) + 3*k[1]) for k, v in p.items()})
    ra = project(nu, lambda k: k[:2])
    rc = project(nu, lambda k: k[2:])
    mutual = kl(nu, {k: ra[k[:2]]*rc[k[2:]] for k in nu})
    bound = kl(nu,p) + 2*log(trace(q)) - log(trace(length))
    assert mutual <= bound
    print(f"(A1) I={mutual:.10f}, upper={bound:.10f}, T_1(0,0)={T[0][0]} > T_2(0,0)={kernel(2,0,0)}")
    c = length-b-2*q
    xy = {(x,y): kernel(b,x,y)*kernel(c+2*q,x,y)/trace(length) for x,y in product(BITS, repeat=2)}
    ratio = {(x,y): kernel(c+2*q,x,y)/kernel(c,x,x) for x,y in xy}
    assert sum(xy[k]/ratio[k] for k in xy) == trace(c)/trace(length)
    selected = norm({k: p*(3+8*(k[0] != k[1])) for k,p in xy.items()})
    cost = expect(selected, lambda k: -log(ratio[k]))
    assert cost <= kl(selected,xy) + log(trace(c)/trace(length))
    print(f"(34) E[1/r]={trace(c)/trace(length)} exact, tilted E[-log r]={cost:.10f}")


def check_open():
    # Non-stationary endpoint selection on a four-step segment.
    ell = 4
    for m in (2, 4, 6):
        length = m*ell
        k = {w: prod(T[a][b] for a,b in zip(w,w[1:]))
             for w in product(BITS, repeat=ell+1)}
        r = norm(k)  # The endpoint weights g are constant for this T.
        sigma0 = {w: v*kernel(length-ell,w[-1],w[0])/trace(length) for w,v in k.items()}
        middle = lambda w: (w[1], w[3])
        ends = lambda w: (w[0], w[-1])
        pxy = project(sigma0,middle)
        rxy = project(r,middle)
        nu = norm({xy: p*(2+11*xy[0]+3*xy[1]) for xy,p in pxy.items()})
        sigma = {w: p*nu[middle(w)]/rxy[middle(w)] for w,p in r.items()}
        assert project(sigma,middle) == nu
        for x,y in nu:
            uv = project({w: p/nu[x,y] for w,p in sigma.items() if middle(w)==(x,y)}, ends)
            assert all(uv[u,v] == T[x][u]*T[y][v] for u,v in uv)
        tau = project(sigma,ends)
        tau0 = project(sigma0,ends)
        bridge = kl(sigma,sigma0) - kl(tau,tau0)
        prior = {z: float(prod(kernel(ell,z[i],z[(i+1)%m]) for i in range(m))
                          /trace(length)) for z in product(BITS, repeat=m)}
        def oriented(z,i):
            w = z[i], z[(i+1)%m]
            return w[::-1] if i%2 else w
        # IPF on shared endpoints, then attach independent segment bridges.
        current = prior.copy()
        for iteration in range(500):
            for i in range(m):
                u = project(current, lambda z: oriented(z,i))
                current = {z: p*float(tau[oriented(z,i)])/u[oriented(z,i)]
                           for z,p in current.items()}
            err = max(abs(v-float(tau[key])) for i in range(m)
                      for key,v in project(current, lambda z: oriented(z,i)).items())
            if err < 1e-13:
                break
        assert err < 1e-13
        actual = bridge + kl(current,prior)/m
        original = kl(sigma,sigma0)
        bound = kl(nu,pxy) + log(trace(length-ell)/trace(length)) + log(trace(length))/m
        assert actual <= min(bound,original) + 2e-12
        print(f"(A5) m={m}, per-segment KL={actual:.10f}, upper={bound:.10f}, residual={err:.2e}")


def check_entropy_chain():
    # E=(a,b) is the exterior, local labels retain just a or b.
    states = list(product(BITS, repeat=4))
    kernel0 = lambda a,x: F(3,4) if a==x else F(1,4)
    ref = {(a,b,x,y): kernel0(a,x)*kernel0(b,y)/4 for a,b,x,y in states}
    nu = norm({key: p*(1 + 7*(key[2]==key[3]) + 3*key[0]*key[3]) for key,p in ref.items()})
    cost = kl(nu,ref)
    def projected_cost(indices):
        f = lambda k: tuple(k[i] for i in indices)
        return kl(project(nu,f),project(ref,f))
    ext = projected_cost((0,1))
    cond = sum(projected_cost((0,1,i))-ext for i in (2,3))
    local = sum(projected_cost((j,j+2))-projected_cost((j,)) for j in (0,1))
    assert 0 < local < cond < cost-ext
    print(f"(45) local={local:.10f} < all exterior={cond:.10f} < conditional KL={cost-ext:.10f}")
    # J=A xor Z. Reusing Z gives I(J:A|Z)=log 2 even though I(J:A)=0.
    xor = {(a,z,a^z):F(1,4) for a,z in product(BITS,repeat=2)}
    assert set(project(xor,lambda k:(k[0],k[2])).values()) == {F(1,4)}
    assert all(a==(z^j) for a,z,j in xor)
    print("negative control: reusing the correlated label gives log(2) in place of zero")


def check_local_tree():
    # Nonabelian finite group test of the shell/path identities, no Lie chart assumed.
    group = tuple(permutations(range(3)))
    identity = group[0]
    mul = lambda a,b: tuple(a[b[i]] for i in range(3))
    inv = lambda a: tuple(a.index(i) for i in range(3))
    shape = (6,5,5,6)
    vertices = set(product(*(range(h+1) for h in shape)))
    interior = {x for x in vertices if all(1 < x[i] < shape[i]-1 for i in range(4))}
    shell = vertices-interior
    def near(v):
        for i in range(4):
            for sign in (-1,1):
                w = tuple(a+sign*(j==i) for j,a in enumerate(v))
                if w in vertices:
                    yield w
    def link(x,y):
        if x>y:
            return inv(link(y,x))
        i = next(i for i in range(4) if x[i]!=y[i])
        return group[(i+sum((j+3)*a for j,a in enumerate(x)))%6]
    root = min(shell)
    local = {root:identity}
    queue = deque((root,))
    while queue:
        v = queue.popleft()
        for w in near(v):
            if w in shell and w not in local:
                local[w] = mul(local[v],link(v,w))
                queue.append(w)
    assert set(local)==shell
    tree = set()
    for w in sorted(interior):
        v = (w[0]-1,)+w[1:]
        assert v in local and v[3]==w[3]
        local[w] = mul(local[v],link(v,w))
        tree.add((v,w))
    anchor = group[3]
    entire = {v:mul(anchor,p) for v,p in local.items()}
    def fixed(frame,v,w):
        return mul(mul(frame[v],link(v,w)),inv(frame[w]))
    changed = count = 0
    for v in vertices:
        for w in near(v):
            if w <= v or v in shell and w in shell:
                continue
            count += 1
            a,b = fixed(local,v,w), fixed(entire,v,w)
            assert b == mul(mul(anchor,a),inv(anchor))
            if (v,w) in tree:
                assert a==identity
            changed += a!=b
    assert changed and count>len(tree)
    print(f"shell tree: {len(shell)} vertices, {count} active edges, {changed} nontrivial conjugations")


def check_twisted_inverse():
    # A transverse component with mixed magnetic/electric terms. All arithmetic rational.
    # M(theta) = I + 4 |d(theta)|^2 [[2,1],[1,1]], H=L^* M L.
    size = 12
    rho = F(1,5)
    weights = F(101,100)
    def field(i, t):
        return (rho*(i==t), F((i==t+1)-(i==t)))
    def diff(i, t):
        return tuple(a-b for a,b in zip(field(i,t+1), field(i,t)))
    def entry(i,j):
        val = F(0)
        for t in range(-2,size+1):
            a,b = field(i,t)
            c,d = field(j,t)
            val += a*c+b*d
            a,b = diff(i,t)
            c,d = diff(j,t)
            val += 4*((2*a+b)*c+(a+b)*d)
        return val
    h = [[entry(i,j) for j in range(size)] for i in range(size)]
    def positive_pivots(matrix):
        a = [row.copy() for row in matrix]
        n = len(a)
        pivots = []
        for k in range(n):
            assert a[k][k]>0
            pivots.append(a[k][k])
            for i in range(k+1,n):
                for j in range(k+1,n):
                    a[i][j] -= a[i][k]*a[k][j]/a[k][k]
        return pivots
    # For D=W H W^-1-H, the block norm test is equivalent to
    # positive definiteness of [[H/2,D],[D^t,H/2]].
    block = []
    for i in range(2*size):
        row = []
        for j in range(2*size):
            a,b = i%size,j%size
            factor = F(1,2) if i//size == j//size else weights**((a-b) if i<size else (b-a))-1
            row.append(h[a][b]*factor)
        block.append(row)
    pivots = positive_pivots(block)
    print(f"(C3) relative norm < 1/2, all {len(pivots)} rational pivots positive")


def check_dual():
    g = lambda x: log(cosh(x))
    maxerr = 0
    for r,s,lam in product((0,.15,.7,.97),(.1,.45,1.),(.12,.75,1.,2.4,40.)):
        gamma = atanh(r)
        def phi(u):
            t = u if s==1 else min(u,atanh(s))
            return u-t+g(t)/s
        def objective(u):
            return phi(u)+lam*g(gamma-u)
        lo,hi = 0.,gamma
        for _ in range(100):
            u = (lo+hi)/2
            if min(1,tanh(u)/s) < lam*tanh(gamma-u):
                lo = u
            else:
                hi = u
        rho = tanh(u)
        w = min(1,rho/s)
        variance = (1-r*r)/(1-r*rho)
        assert abs(w-lam*tanh(gamma-u)) < 5e-14
        assert objective(u) <= min(objective(gamma*j/128) for j in range(129)) + 2e-12
        if lam<1:
            assert rho<=s*lam
        if lam==s==1:
            assert abs(objective(u)-2*g(gamma/2))<1e-13
        for x,y in ((1.,-1.5),(-.7,.3),(0.,0.)):
            def logdensity(v,t):
                return (-log(v)-.5*log(1-t*t)
                        -(x+y)**2/(4*v*(1+t))-(x-y)**2/(4*v*(1-t)))
            lhs = lam*(logdensity(variance,rho)-logdensity(1.,r))
            rhs = lam*g(gamma-u)-w*((x+y)**2/(4*variance*(1+rho))
                                    -(x-y)**2/(4*variance*(1-rho)))
            maxerr = max(maxerr,abs(lhs-rhs))
    assert maxerr < 5e-11
    print(f"(D1)-(D2) 60 parameter triples, max pointwise residual={maxerr:.2e}")
    kmax = 128
    partial = sum((1-F(comb(2*k,k),4**k))/k**4 for k in range(1,kmax+1))
    tail = F(1,3*kmax**3)
    print(f"(D4) Psi_11/D={float(partial)/(8*pi*pi):.11f} + tail in [0, {float(tail)/(8*pi*pi):.3e}], series bound={tail}")
    print(f"(D4) Psi_11/a_D = {float(partial)*90/pi**4:.8f} + tail < {float(tail)*90/pi**4:.3e}")


if __name__=="__main__":
    check_reflection()
    check_caps()
    check_open()
    check_entropy_chain()
    check_local_tree()
    check_twisted_inverse()
    check_dual()
