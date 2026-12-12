"""Offline exact checks for the physical-block pressure bounds. Python >=3.10."""
from fractions import Fraction as F
from itertools import combinations, product
from math import prod


def exp_bounds(x, n=38):
    assert 0 < x < n + 2
    v = s = F(1)
    for m in range(1, n + 1):
        v *= x / m
        s += v
    return s, s + v * x / (n + 1) / (1 - x / (n + 2))


def growth():
    seed = (1 - F(4, 300)) ** 4
    threshold = F(1297, 1369)
    assert seed > threshold == (1 + F(1, 36)**2) / (1 + F(1, 36))**2
    assert exp_bounds(F("3.58"))[1] < 36
    assert exp_bounds(F("3.56"))[0] > 35
    r, x = F(1, 35), F("3.56")
    s, y, k = F("2.002"), F("7.16"), F("1.17")
    assert F(1025, 512) < s
    assert -1 + (s-1)*r/(1-r) + r + s*r*r < 0
    assert (1+r)*(1+r*r+x*r)/(1-r) < k
    assert y/s-3*k/1024 > x
    c = 3*s*k
    assert y-c*(1+F(1, 1024)) > F(1, 10)
    print("seed", seed, ">", threshold, "growth reserve", y-c*F(1025,1024))


def le_cam():
    def G(t):
        return (t-1)**2 / (2*(1+t))

    # Both conditional likelihood ratios are squares of rationals.
    # Each branch is normalized conditional on its complete past.
    tree = [(F(1), F(1))]
    budget = F(0)
    for i in range(8):
        nxt = []
        for j, (p, rt) in enumerate(tree):
            t = rt**2
            a, b = F(1+i, 2+i), 1+F(1, 1+(j % 7))
            q = (b*b-1)/(b*b-a*a)
            law = ((q, a), (1-q, b))
            assert sum(w*u*u for w, u in law) == 1
            h = 1-sum(w*u for w, u in law)
            delta = sum(w*G(t*u*u) for w, u in law)-G(t)
            exact = 2*t*t/(1+t)**2 * sum(
                w*(u*u-1)**2/(1+t*u*u) for w, u in law)
            assert delta == exact <= 4*t/(1+t)*h
            budget += p*h
            nxt.extend((p*w, rt*u) for w, u in law)
        tree = nxt
    assert sum(p*r*r for p, r in tree) == sum(p for p, r in tree) == 1
    d = 1-sum(p*r for p, r in tree)
    assert d <= sum(p*G(r*r) for p, r in tree) <= 4*budget
    print("adaptive Hellinger tree", len(tree), "terminal atoms")


def geometry():
    # D=1, ell=2 is the thinnest integer example.
    periods = (8,8,8,4)
    vertices = set(product(*(range(n) for n in periods)))

    def shift(x, i):
        return tuple((z + (i == j)) % periods[j] for j, z in enumerate(x))

    plaquettes = [
        {x, shift(x,i), shift(x,j)}
        for x in vertices for i,j in combinations(range(4), 2)
    ]
    assert len(plaquettes) == 6*prod(periods)
    near = {x for x in vertices if x[-1] == 0}
    far = {x for x in vertices if x[-1] == 2}
    past = set()
    for origin in product((0,4), repeat=3):
        def box(d):
            return {
                x for x in vertices if (x[-1]+1+d) % 4 < 2+2*d
                and all((x[j]-origin[j]+1+d) % 8 < 6+2*d for j in range(3))
            }

        core = {x for x in near if all(
            (x[j]-origin[j]) % 8 < 4 for j in range(3))}
        interior = box(0)
        shell = box(1)-interior
        assert len(core) == 4**3 and len(interior) == 2*6**3
        assert core <= interior and not (past & core or far & interior)
        assert all(p <= interior | shell for p in plaquettes if p & interior)
        assert (past & interior) | (past - interior) == past
        past |= core
    assert past == near
    for h in (1, 2):
        outer = set(product(range(-4*h,4*h),repeat=4))
        cubes = [set(product(*(range(x-2*h,x+2*h) for x in z)))
                 for z in product((-2*h,2*h),repeat=4)]
        assert len(cubes) == 16 and sum(map(len,cubes)) == len(outer)
        assert set.union(*cubes) == outer
    print("geometry", len(plaquettes), "faces, eight blocks, 16-core cover")


def screen():
    b = 1-4*F(1,256)
    eta = F(1,32)
    assert 1-b**2 < eta
    # cosh(j arcosh 2) on the subsequence with steps of 2h.
    cheb = [1,2]
    for _ in range(32):
        cheb.append(4*cheb[-1]-cheb[-2])
    for j in range(-32,33):
        assert cheb[abs(j)] == 8*eta*(cheb[abs(j-1)] + cheb[abs(j+1)])
    assert 16*eta < 1
    r = F(9,16)
    assert 4*256**4*r**64/(1-r) < F(1,256)
    assert r*F(65,64)**4 < 1
    # A nontrivial binary output channel with rational square roots.
    a, c = F(21,29), F(20,29)
    assert a*a+c*c == 1 and 2*a*c >= b
    for i in range(1,100):
        p = F(i,100)
        v = p*a*a + (1-p)*c*c
        overlap = a*a*c*c*(1/v+1/(1-v))
        assert overlap >= (2*a*c)**2
    print("shell contraction", 1-b*b, "<", eta)


def forest():
    # Two space-indexed walls, n=4 temporal steps and beta=atanh(1/2).
    # Sum all four temporal links at one step before taking powers.
    t = F(1,2)
    states = list(product((-1, 1),repeat=4))
    M = len(states)

    def electric(x, y):
        return sum(prod(1+t*x[i]*y[i]*u[i]*u[(i+1) % 4] for i in range(4))
                   for u in states)/M

    one = {(x,y): electric(x,y) for x in states for y in states}
    half = {(x,y): sum(one[x,z]*one[z,y] for z in states)/M
            for x in states for y in states}
    assert all(v == 1+t**8*prod(x)*prod(y) for (x,y),v in half.items())
    Z = sum(v*v for v in half.values())/(M*M)
    assert Z == 1+t**16
    law = {(x,y): v*v/Z/(M*M) for (x,y),v in half.items()}
    assert sum(law.values()) == 1 and len(set(law.values())) == 2
    for mask in range(15):
        joint = {}
        for (x,y),v in law.items():
            key = (tuple(z for j,z in enumerate(x) if mask & (1<<j)),y)
            joint[key] = joint.get(key,0)+v
        assert set(joint.values()) == {F(1,M*2**mask.bit_count())}
    assert (sum(half.values())/(M*M))**2/Z == 1/Z
    print("Wilson Z2 cycle", Z, "all 15 proper subsets independent")


def shell_size(L):
    from math import comb
    return sum(comb(5, i)*comb(5-i, j)*comb(L, i-1)*comb(L, j-1)
               for i in range(1,5) for j in range(1,6-i))


def ball_size(r):
    s = r*(r+1)
    return 1+F(25,6)*s+F(35,12)*s*s


def root_graph():
    from math import comb
    zero = (0,0,0,0)
    axes = [zero] + [tuple(int(i == j) for i in range(4)) for j in range(4)]
    jumps = {tuple(a-b for a,b in zip(e,f))
             for e in axes for f in axes if e != f}
    assert len(jumps) == 20

    def translate(z, subset):
        return {tuple(a+b for a,b in zip(z,d)) for d in subset}

    balls = [{zero}]
    for r in range(1,6):
        last = balls[-1]
        new = last | set.union(*(translate(z,jumps) for z in last))
        assert len(new) == ball_size(r)
        assert all(max(sum(max(0,x) for x in z), sum(max(0,-x) for x in z)) == r
                   for z in new-last)
        balls.append(new)
    assert [len(b) for b in balls] == [1,21,131,471,1251,2751]
    for L in range(1,251):
        m = shell_size(L)
        assert m == ball_size(L+1)-ball_size(L)
        assert 3*m == 35*(L+1)**3+25*(L+1)
        u = L//2
        assert ball_size(2*L+u) <= ball_size(5*u+2) <= 625*ball_size(u)
        assert 625*ball_size(u)-ball_size(5*u+2) == 494+1625*u*(u+1)
    assert shell_size(1) == 110
    assert F(110**110,109**109)*4 < 1200
    assert comb(110*5,5) <= F(110**110,109**109)**5

    # Work inside a lifted copy of the q-torus. All visited coordinates
    # stay strictly inside the chosen time half-period.
    examples = 0
    overlaps = [0,0,0,0]
    for L, steps in ((1,6),(2,4)):
        r = steps*(L+1)
        m = shell_size(L)
        shell = balls[L+1]-balls[L]
        near = {(0,)+p for p in product(range(-r,r+1),repeat=3)}
        for variant in range(8):
            z = zero
            fixed = {x for x in near if x < z} if variant % 2 else set()
            explored = set()
            candidates = set()
            idx_sum = 0
            seen = set()
            for j in range(steps):
                assert z not in fixed | explored
                inside = translate(z,balls[L])
                wall = translate(z,shell)
                assert not (inside & seen)
                seen.add(z)
                old_size = len(candidates)
                if j:
                    assert z in candidates
                    fixed.update(prefix)
                    assert not (fixed & {z})
                overlaps[0] += len(fixed & inside)
                overlaps[1] += len(fixed & wall)
                overlaps[2] += len(explored & wall)
                explored.update(inside)
                boundary = set.union(*(translate(p,jumps) for p in explored))-explored
                candidates = boundary-fixed
                overlaps[3] += len(fixed & boundary)
                assert wall <= explored | candidates | fixed
                assert max(abs(p[0]) for p in explored | boundary) <= (j+1)*(L+1)
                if j:
                    assert len(candidates) <= old_size-index+m
                else:
                    assert len(candidates) <= m
                if j == steps-1 or not candidates:
                    break
                table = sorted(candidates)
                index = 1+(len(table)-1)*(variant//2)//3
                prefix, z = table[:index-1], table[index-1]
                idx_sum += index
                assert idx_sum <= m*(j+1)
            examples += 1
    assert min(overlaps) > 0
    print("frontier", examples, "lifted paths, overlap counts", *overlaps)


def wilson_ring():
    # Spatial holonomies of the same 1+1 Wilson model form a binary ring.
    # Every conditional is computed by integrating unused arcs exactly.
    from functools import cache
    r = F(1,16)
    n, far = 16, 8
    steps = (n//2-1)//2

    def signs(sites):
        sites = sorted(sites)
        for spins in product((-1,1),repeat=len(sites)):
            yield dict(zip(sites,spins))

    @cache
    def weight(pairs):
        if not pairs:
            return F(1)
        arc = F(1)
        for (i,s),(j,t) in zip(pairs, pairs[1:]+pairs[:1]):
            length = (j-i) % n or n
            arc *= 1+r**length*s*t
        return arc/((1+r**n)*2**len(pairs))

    def prob(pins):
        return weight(tuple(sorted(pins.items())))

    def conditional(block, pins):
        ordered = sorted(block)
        return {tuple((a|pins)[i] for i in ordered): prob(a|pins)/prob(pins)
                for a in signs(set(block)-pins.keys())}

    def disc(p,q):
        assert p.keys() == q.keys() and sum(p.values()) == sum(q.values()) == 1
        return sum((p[x]-q[x])**2/(p[x]+q[x]) for x in p)/2

    def step(z, boundary, pins):
        past = {k:v for k,v in pins.items() if k != far}
        wall = {(z-2)%n,(z+2)%n}
        p, q = conditional(wall,pins), conditional(wall,past)
        mixed = {w:(p[w]+q[w])/2 for w in p}
        rows = {w:conditional({z},past|dict(zip(sorted(wall),w)))[(1,)]
                for w in p}
        bar = sum(mixed[w]*rows[w] for w in p)
        kappa = sum(mixed[w]*(rows[w]-bar)**2 for w in p)/(bar*(1-bar))
        assert 0 <= kappa <= 1
        assert sum(p[w]*rows[w] for w in p) == conditional({z},pins)[(1,)]
        a = disc(conditional({z},pins),conditional({z},past))
        b = disc(conditional(boundary,pins),conditional(boundary,past))
        assert a <= kappa*disc(p,q) <= kappa*b
        return kappa

    def paths(z, explored, fixed, history):
        inside = explored | {(z+d)%n for d in (-1,0,1)}
        boundary = {(x+d)%n for x in inside for d in (-1,1)}-inside-fixed
        assert z not in fixed and far not in inside | fixed | boundary
        history = history+[(z,boundary,fixed)]
        if len(history) == steps:
            yield history
            return
        order = sorted(boundary)
        for i,child in enumerate(order):
            yield from paths(child,inside,fixed|set(order[:i]),history)

    total = F(0)
    count = 0
    for path in paths(0,set(),set(),[]):
        last = path[-1][-1]
        for vals in signs(last|{far}):
            total += prob(vals)*prod(
                step(z,b,{k:v for k,v in vals.items() if k in f or k == far})
                for z,b,f in path)
        count += 1
    lhs = sum(prob(y)*disc(conditional({0},y),conditional({0},{}))
              for y in signs({far}))
    upper = total*4**steps
    assert 0 < lhs <= upper < 1
    assert (1-upper)**2*(1+r**n) <= 1
    print("Wilson ring", count, "paths, d and bound", float(lhs), float(upper))

    for L in (3,4,8,16,37):
        T = 4*(L+2)
        t = 1-F(1,16*(L+1))
        corr = (t**(4*(L+1))+t**(4*(T-L-1)))/(1+t**(4*T))
        assert corr**2 >= t**(8*(L+1)) >= F(1,2)
        offsets = {(-i) % 4 for i in range(L+2)}
        assert len(offsets) == 4
    print("pinned and unpinned contrast verified")


if __name__ == "__main__":
    growth()
    le_cam()
    geometry()
    screen()
    forest()
    root_graph()
    wilson_ring()
