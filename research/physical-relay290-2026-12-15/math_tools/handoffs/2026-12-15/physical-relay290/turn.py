"""Finite algebra checks for Reset, Trace and Models. Standard library, offline, no writes."""
from fractions import Fraction as F
from itertools import product
from math import prod
from decimal import Decimal as D, localcontext


def mm(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def trace_word(mats):
    t = mats[0]
    for mat in mats[1:]:
        t = mm(t, mat)
    return sum(t[i][i] for i in range(len(t)))


def check_empty():
    w = [[8, 1, 2], [1, 7, 2], [2, 2, 9]]
    labels = [[0, 0, 2], [0, 1, 2], [2, 2, 1]]
    # A genuine partition of symmetric edges. I={0}, I1={0,1}.
    colors = range(3)
    q = [[[w[x][y] * (labels[x][y] == i) for y in colors] for x in colors] for i in colors]
    w2 = mm(w, w)
    qq = [mm(a, a) for a in q]
    a = [[w2[x][y] - qq[0][x][y] - qq[1][x][y] for y in colors] for x in colors]
    assert trace_word([a, a]) <= trace_word([w]*4) - sum(trace_word([m]*4) for m in q[:2])
    counter = total = 0
    cases = [0, 0, 0]
    for n in (6, 7, 8):
        for mode in range(4):
            # We leave a factor 2 in each edge weight to stay in integer arithmetic.
            z = [mode if mode < 3 else k % 3 for k in range(n)]
            b = [[[w[x][y] * (2 if x == y and x < 2 else zv)
                   for y in colors] for x in colors] for zv in z]
            b0 = [[[mat[x][y]*(labels[x][y] == 0) for y in colors] for x in colors] for mat in b]
            mass = 0
            isol = 0
            for path in product(colors, repeat=n):
                total += 1
                h = [labels[path[k-1]][path[k]] for k in range(n)]
                if not any(h):
                    continue
                val = prod(b[k][path[k-1]][path[k]] for k in range(n))
                mass += val
                bad = [k for k in range(n) if not h[k-1] == h[k] < 2]
                if any((x-y) % n not in (0, 1, n-1) for x in bad for y in bad):
                    cases[0] += 1
                elif h.count(1) >= n-1:
                    assert sum(u != 0 for u in h[:3]) >= 2
                    cases[1] += 1
                else:
                    assert h.count(0) == n-1
                    cases[2] += 1
                    isol += val
            assert mass == trace_word(b) - trace_word(b0)
            assert isol <= n * 2**n * (trace_word([w] + [q[0]]*(n-1)) - trace_word([q[0]]*n))
            counter += 1
    assert all(cases)
    # Independently test the combinatorial cover for all color strings.
    words = 0
    for n in range(6, 10):
        for h in product(range(4), repeat=n):
            bad = [k for k in range(n) if not h[k-1] == h[k] < 3]
            if not any((x-y) % n not in (0, 1, n-1) for x in bad for y in bad):
                assert max(h.count(i) for i in range(3)) >= n-1
            words += 1
    print('J1-J3 words', words, 'weighted paths', total, 'traces', counter, 'cases', cases)


def check_open():
    # Orthogonal constant and contrast modes. The signed high end weight
    # is negative on some pairs. The Euclidean modulus is not Perron.
    rho, fast = F(15, 16), F(7, 8)
    weight = F(6, 11)
    h = (3, 3, 2)  # the common denominator is sqrt(22)
    u, v = (1, -1, 0), (1, 1, -2)
    states = range(3)
    def kernel(t):
        return [[F(1,3)+rho**t*u[i]*u[j]/2+fast**t*v[i]*v[j]/6
                 for j in states] for i in states]
    def signed(i, j):
        return weight/3+(1-weight)*u[i]*u[j]/2
    assert signed(0, 1) < 0
    count = 0
    for b in (1, 2):
        ub = kernel(b)
        assert min(map(min, ub)) > 0
        col = [sum(ub[i][j]*h[j] for j in states) for i in states]
        q = sum(col[i]*h[i] for i in states)/22
        sigma = [col[i]*h[i]/(22*q) for i in states]
        trans = [[ub[i][j]*h[j]/col[i] for j in states] for i in states]
        for i in states:
            low2 = weight/3+(1-weight)*rho**(2*b)*u[i]**2/2
            assert low2 <= min(F(h[i]**2, 22), col[i]**2/22)
            assert sum(trans[i]) == 1
            for j in states:
                assert sigma[i]*trans[i][j] == sigma[j]*trans[j][i]
        for steps in range(1, 6):
            t = b*steps
            ut = kernel(t)
            qt = sum(h[i]*ut[i][j]*h[j] for i,j in product(states, repeat=2))/22
            assert q >= qt >= weight+(1-weight)*rho**t
            diff = tv = 0
            for path in product(states, repeat=steps+1):
                i,j = path[0],path[-1]
                uprod = prod(ub[x][y] for x,y in zip(path, path[1:]))
                pos = F(h[i]*h[j], 22)*uprod
                raw = sigma[i]*prod(trans[x][y] for x,y in zip(path, path[1:]))
                diff += abs(pos-signed(i,j)*uprod)
                tv += abs(pos/qt-raw)/2
                assert pos/qt == raw*(q/qt)*prod(col[k]/h[k] for k in path[1:-1])
                count += 1
            assert diff == qt-weight-(1-weight)*rho**t
            assert tv <= (steps-1)*(1-weight)*(1-rho**(2*b))/q
    print('J9-J11 paths', count, 'signed off diagonal', signed(0, 1))


def check_return():
    # The original reversible pair has masses w[i][j]. The first four states
    # form two visible atoms. The last two remain exact states.
    w = [[20, 3, 2, 1, 2, 1], [3, 22, 1, 5, 3, 3],
         [2, 1, 18, 3, 4, 2], [1, 5, 3, 21, 2, 2],
         [2, 3, 4, 2, 23, 5], [1, 3, 2, 2, 5, 25]]
    lab = [0, 0, 1, 1, 2, 3]
    z = sum(map(sum, w))
    p = [[F(t, sum(row)) for t in row] for row in w]
    pi = [F(sum(row), z) for row in w]
    joint = [[F(sum(w[x][y] for x in range(6) for y in range(6)
                    if lab[x] == i and lab[y] == j), z) for j in range(4)] for i in range(4)]
    mass = list(map(sum, joint))
    r = [[u / sum(row) for u in row] for row in joint]
    a, b = 1-r[2][2], -r[2][3]
    c, d = -r[3][2], 1-r[3][3]
    inv = [[d/(a*d-b*c), -b/(a*d-b*c)], [-c/(a*d-b*c), a/(a*d-b*c)]]
    h = mm(inv, [row[:2] for row in r[2:]])
    t = mm([row[2:] for row in r[:2]], h)
    ret = [[r[i][j]+t[i][j] for j in range(2)] for i in range(2)]
    assert list(map(sum, ret)) == [1, 1]
    assert ret[0][1]*mass[0] == ret[1][0]*mass[1]
    assert sum(mass[i]*(1+sum(r[i][j+2]*sum(inv[j]) for j in range(2)))
               for i in range(2)) == 1
    for i in range(2):
        f = [int(lab[x] == i) if x < 4 else h[x-4][i] for x in range(6)]
        energy = sum(F(w[x][y], 2*z)*(f[x]-f[y])**2 for x in range(6) for y in range(6))
        assert energy == mass[i]*(1-ret[i][i])
    # TV cost of removing conditional memory at one site.
    err = 0
    for j in range(4):
        for x, y in product(range(6), repeat=2):
            rows = [k for k in range(6) if lab[k] == j]
            actual = sum(pi[k]*p[k][x]*p[k][y] for k in rows)
            ref = prod(sum(pi[k]*p[k][l] for k in rows) for l in (x, y))/mass[j]
            err += abs(actual-ref)/2
    assert err > 0
    count = 0
    for steps in (2, 3, 4):
        raw = {}
        for path in product(range(6), repeat=steps+1):
            k = tuple(lab[x] for x in path)
            raw[k] = raw.get(k, 0)+pi[path[0]]*prod(p[x][y] for x,y in zip(path, path[1:]))
            count += 1
        tv = sum(abs(v-mass[k[0]]*prod(r[x][y] for x,y in zip(k, k[1:]))) for k,v in raw.items())/2
        assert 0 < tv <= (steps-1)*err
    print('J16-J20 paths', count, 'memory TV', float(err), 'capacity', mass[0]*ret[0][1])


def check_pair_blocks():
    # Two nontrivial endpoint blocks with eigenvalues 8/16 and 3/16.
    # Their residual projections have signed entries. The full matrix is
    # strictly diagonally dominant, symmetric and strictly positive.
    w = [[F(x,16) for x in row] for row in
         ((7,2,1,1),(2,4,F(1,2),1),(1,F(1,2),4,2),(1,1,2,7))]
    h = [F(1,2)]*4
    states = range(4)
    g = [(2,1,0,0),(0,0,1,2)]
    v = [(1,-2,0,0),(0,0,2,-1)]
    def projector(x):
        return [[F(i*j,5) for j in x] for i in x]
    def power(a,n):
        out = [[int(i == j) for j in states] for i in states]
        for k in range(n):
            out = mm(out,a)
        return out
    def bilinear(x,a,y):
        return sum(x[i]*a[i][j]*y[j] for i in states for j in states)
    def block(i):
        return [[w[x][y]*(x//2 == i and y//2 == i) for y in states] for x in states]
    count = 0
    for i in range(2):
        lhs = power(block(i),4)
        rhs = [[F(8,16)**4*projector(g[i])[x][y]+F(3,16)**4*projector(v[i])[x][y]
                for y in states] for x in states]
        assert lhs == rhs
    for t in range(1, 10):
        a = power(w,t)
        err = 0
        for i,j in product(range(2),repeat=2):
            raw = bilinear(h,mm(mm(power(block(i),4),a),power(block(j),4)),h)
            approx = F(8,16)**8*bilinear(h,mm(mm(projector(g[i]),a),projector(g[j])),h)
            err += abs(raw-approx)
            count += 1
        assert 0 < err <= 4*F(3,16)**4
    print('J29 signed endpoint pair blocks', count)


def check_hidden():
    # Exact three-symbol law. A hidden sign refreshes with probability 2/3.
    d = 8
    a, corr = F(1, 2), F(1, 3)
    signs = (-1, 1)
    def emission(u, j):
        return (1+a*u*signs[j%2])/d
    def prop(u, v):
        return (1+corr*u*v)/2
    law = {}
    for k in product(range(d), repeat=3):
        law[k] = sum(prop(u, v)*prop(v, w)*emission(u, k[0])*emission(v, k[1])*
                     emission(w, k[2])/2 for u, v, w in product(signs, repeat=3))
    assert sum(law.values()) == 1
    joint = [[sum(law[i, j, k] for k in range(d)) for j in range(d)] for i in range(d)]
    assert list(map(sum, joint)) == [F(1,d)]*d
    end_sign = lambda key: signs[key[0]%2]*signs[key[2]%2]
    markov = {(i,j,k): d*joint[i][j]*joint[j][k] for i,j,k in law}
    assert sum(end_sign(k)*v for k, v in law.items()) == a**2*corr**2
    assert sum(end_sign(k)*v for k, v in markov.items()) == a**4*corr**2
    diff = sum(abs(v-markov[k]) for k,v in law.items())/2
    assert 2*diff == a**2*(1-a**2)*corr**2
    print('J23 observed triples', len(law), 'TV to one-step Markov law', diff)


def scaling():
    with localcontext() as ctx:
        for m in (8, 16, 32, 64, 128):
            n0 = 2**(4*m)
            ctx.prec = len(str(n0))+48
            n, beta = D(n0), D(1)/m
            eta, aux = n.ln()**-3, n.ln()**2
            def ratio(t):
                return 1+((beta*t).exp()-1)/n
            z = ratio(1)/ratio(2)
            x = n*z*ratio(1)
            t = D(int(n*m*x.ln()))/n
            grid = 2*2**(int(t).bit_length()-1)
            s = t/grid
            def defect(p):
                return sum(abs(z**u*(1+((beta*u).exp()-1)*p)-1) for u in (s, 2*s))
            assert defect(eta/(n-2)) < D(1)/(4*grid) < defect((1-eta)/2)
            assert 2*n**2*(-s*aux).exp() < 1/n
            c = beta+z.ln()
            q = 1-(-s*(c-1/t)).exp()-D(1)/grid
            assert 0 < q < 1 and 0 < q*grid < c*t
            assert ((c*t).exp()*(1-q)**grid) < D(10)
            print('J5/J22 m', m, 'mu/L', f'{q*grid/x.ln():.8f}')


if __name__ == '__main__':
    check_empty()
    check_open()
    check_return()
    check_pair_blocks()
    check_hidden()
    scaling()
