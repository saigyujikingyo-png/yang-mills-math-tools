"""Integer checks for Models.md. No sampling or production inputs."""
from collections import Counter
from itertools import product



def bits(x):
    return x.bit_count()


def chain(n, m):
    """M3 and the exact M1 likelihood identity on all configurations."""
    size = 1 << (n*m)
    unit = (1 << m) - 1
    entries = range(size)
    public = unit | (unit << ((n-1)*m))
    endpoint = public & ~unit | (unit << m)
    start = unit
    full = size - 1
    def rule(word):
        result = 0
        for i in range(n):
            nxt = (word >> (m*((i+1) % n))) & unit
            result |= (((word >> (m*i)) & unit) ^ (nxt >> 1)) << (m*i)
        return result

    rules = list(map(rule, entries))
    assert sorted(rules) == list(entries)
    # X and Y each have a uniform marginal, Pr(error)=1/4.
    marg = Counter()
    projected = Counter()
    checks = [(z, a) for z in [public, full]
              for a in (0, start, endpoint, start | endpoint)]
    for x, y in product(entries, repeat=2):
        w = 3 ** (n*m - bits(x ^ rules[y]))
        for z, a in checks:
            marg[z, a, x & z, y & a] += w
        projected[x & public, y & 1, (y >> (m+1)) & 1] += w
    for z in (public, full):
        for x in entries:
            assert marg[z, 0, x & z, 0] == 4**(m*n) * 2**(m*n-bits(z))
    for y in entries:
        assert sum(3 ** (n*m-bits(x ^ rules[y])) for x in entries) == 4**(m*n)
    for x in set(x & public for x in entries):
        for a in (0,1):
            assert projected[x, a, a ^ (x & 1)] == 3*projected[x, a, 1 ^ a ^ (x & 1)]
    for x, y in product(entries, repeat=2):
        def w(z,a):
            return marg[z, a, x & z, y & a]
        # p(A|B,Z) = p(A|B,Z,F), exactly equivalent to M1.
        assert (w(public, start|endpoint)*w(full, endpoint)
                == w(full, start|endpoint)*w(public, endpoint))
    bad = sum(1 for x in entries if not (x & ~public))
    assert bad == 2**(2*m)
    print(f"甲 n={n} m={m} triangular bijection={size} M1 rows={size**2}"
          f" short conditional tables={bad} OK")


def corner_step():
    """Check the original five local weights before eliminating P or Q."""
    # Bits 0,1 at the lower endpoint, 2,3 at the upper, even positions x.
    hidden = [0b1010, 0b0101, 0b1100, 0b0011]
    projected = Counter()
    hist = Counter()
    for y, u, p, q in product(range(2), range(2), range(16), range(16)):
        err = ((y ^ u ^ (bits(p) & 1)) << 4) | (p ^ q)
        w = 3**(5 - bits(err))
        hist[err] += 1
        projected[y, u, q] += w
        for view in hidden:
            projected[y, u, p & view, q & view, view] += w
    assert set(hist.values()) == {32} and len(hist) == 32
    # Every unobserved complete pair eliminates dependence on y,u.
    for (y,u,q) in product(range(2),range(2),range(16)):
        phase = (-1)**(y ^ u ^ (bits(q)&1))
        assert projected[y,u,q] == 16 * (32+phase)
        for mask in hidden:
            for p in range(16):
                val = projected[y,u,p & mask,q & mask,mask]
                assert val == 2**(5+2)*3**(2-bits((p ^ q) & mask))
    # Conditioning on only Q^x or Q^y yields a constant kernel.
    for mask in (0b1010,0b0101):
        for x in set(q & mask for q in range(16)):
            for y,u in product(range(2), repeat=2):
                assert sum(projected[y,u,q] for q in range(16)
                           if (q & mask)==x) == 4*16*32
    print("乙 one-step states=1024 five-error patterns=32 single-wall tests=4096 OK")


def corner_loop(n):
    """M4 true closure after exact elimination, not an open approximation."""
    vals = range(1 << n)
    def shifted(y):
        return (y >> 1) | ((y & 1) << (n-1))
    weights = Counter()
    for q,y in product(vals, repeat=2):
        e = y ^ shifted(y) ^ q
        w = 33**(n-bits(e))*31**bits(e)
        weights[q, y & 1] += w
        weights["pair",q,y & 1,(y >> 2) & 1] += w
        weights["errors",e] += w
    for q in vals:
        for y0 in (0,1):
            assert weights[q,y0] == 2**(n-1)*(32**n + (-1)**bits(q))
        for a,b in product(range(2), repeat=2):
            left = (-1)**(a ^ b ^ (bits(q&3)&1))
            right = (-1)**(a ^ b ^ (bits(q>>2)&1))
            expected = 2**(n-2)*(32**2+left)*(32**(n-2)+right)
            assert weights["pair",q,a,b] == expected
    for e in vals:
        assert weights["errors",e] == (1 << n)*33**(n-bits(e))*31**bits(e)
    print(f"乙 cycle n={n} parity rows={4**n} exact closed two-arc marginals OK")


def transfer():
    """Two-step projected kernels after M5 single-site integrations."""
    tests = 0
    for n in (2,3):
        vals = range(1 << n)
        # x channel keeps both endpoint copies (n=1 cell with two indices
        # or arbitrary n marginal). t channel keeps P^x XOR P^y per z site.
        for role in ("x","t"):
            g = {}
            for left, right in product(vals, repeat=2):
                if role == "x":
                    g[left,right] = 3**(n-bits(left ^ right))
                else:
                    g[left,right] = 2**n+(-1)**bits(left ^ right)
            for s in vals:
                assert sum(g[s,t] for t in vals) == 4**n
                assert sum(g[t,s] for t in vals) == 4**n
            # Normalized densities use a factor 2^-n in g and uniform slices.
            pairs = list(product(vals, repeat=2))
            for (_,a), (d,_) in product(pairs, repeat=2):
                assert sum(g[a,b]*g[c,d] for b,c in pairs) == 16**n
                tests += 1
    print(f"乙 projected two-step kernel entries={tests} all unit OK")


def wall_positions(n):
    """All transverse offsets and signs with z the propagation axis."""
    walls = {0,2}
    total = [0,0,0]
    for x,y,t,sx,sy in product(range(n),range(n),range(n),(-1,1),(-1,1)):
        # z-normal P,Q positions for each of the four copy pairs.
        pairs = []
        for tt in (t,(t+1) % n):
            pairs += [((x,y,tt),((x+sx)%n,y,tt)), ((x,y,tt),(x,(y+sy)%n,tt))]
        for u in range(3):
            if u < 2 and (x,y)[u] in walls:
                total[0] += 1  # t-edge Y tangent on the wall
            else:
                assert any(i[u] not in walls and j[u] not in walls for i,j in pairs)
                total[1] += 1
        if x==y==1 and sx==sy==-1:
            assert all(i[0] not in walls and i[1] not in walls and
                       (j[0] in walls or j[1] in walls) for i,j in pairs)
            total[2] += 1
    print(f"乙 placements n={n} Y already given={total[0]} hidden pair={total[1]}"
          f" aligned corners={total[2]} OK")


if __name__ == "__main__":
    chain(3,2)
    chain(4,2)
    corner_step()
    corner_loop(4)
    corner_loop(6)
    transfer()
    wall_positions(6)
    wall_positions(8)
