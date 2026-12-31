"""Independent checks at finite size. All information ratios are rational."""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import prod


class Law:
    def __init__(self, weights):
        self.rows = weights
        self.total = sum(weights.values())

    @cache
    def margins(self, fields):
        ans = Counter()
        for row, weight in self.rows.items():
            ans[tuple(row[i] for i in fields)] += weight
        return ans

    def mass(self, row, fields):
        return self.margins(fields)[tuple(row[i] for i in fields)]

    def prob(self, row, target, given=()):
        return Q(self.mass(row, given + target), self.mass(row, given))

    def ratio(self, row, x, y, z=()):
        return self.prob(row, x, y+z) / self.prob(row, x, z)


def adaptive():
    # * is zero. The same word is masked after seeing both private draws.
    j, out, obs, msg, mask = (0, 1, 2), [(3,), (4,)], [(5,), (6,)], [(7,), (8,)], (9,)
    weights = {}
    for a, b, c, u, v in product(range(4), range(4), range(4), range(2), range(2)):
        m, n = (b+c) % 2, (a+c) % 2
        row = (a,b,c, (a, m if u else -1), (b,n if v else -1), a,b,m,n)
        weights[row] = (1+a+2*b+c+7*(a == b == c)) * (2+u) * (1+v)
    base, new = Law(weights), {}
    for row, wt in weights.items():
        word = tuple(row[i] if row[i] and
                     prod(max(1,4*base.prob(row,(i,),d)) for d in out) > 4 else 0
                     for i in j)
        new[row+(word,)] = wt
    law = Law(new)
    coin_used = 0
    moments = [Q(0), Q(0)]
    for row, wt in new.items():
        selected = [i for i,x in enumerate(row[-1]) if x]
        for k,(d,o,m) in enumerate(zip(out,obs,msg)):
            def ratio(x,y,z=()):
                return law.ratio(row,x,y,z)
            wordp = law.prob(row,mask,d)
            post = [law.prob(row,(i,),d) for i in selected]
            tail = prod(post) / wordp
            moments[k] += wt*tail/law.total
            assert prod(max(1,4*p) for p in post) == (
                ratio(mask,d) * law.prob(row,mask) * 4**len(selected)
                * tail * prod(max(1,1/(4*p)) for p in post))
            assert ratio(j,d,o+m) == 1
            assert ratio(mask,d)*ratio(mask,o+m,d) == (
                ratio(mask,o)*ratio(mask,m,o)*ratio(mask,d,o+m))
            hidden = ratio(mask,d,o+m) * ratio(j,d,o+m+mask)
            assert hidden == ratio(mask,d,o+m+j) <= 1/law.prob(row,mask,o+m+j)
            coin_used += hidden > 1
    assert max(moments) <= 2**len(j) and coin_used
    print("adaptive rows, nontrivial coin terms", len(new), coin_used)


def capped():
    # X, U0, U1, boundary B, wall Y, output W. Selection changes the joint.
    x, u, v, r, y, w = [(i,) for i in range(6)]
    allx = x+u+v+r+y
    wt = {(a,b,c,d,e,f):(2+a+5*(b == (c^d))) * (1+10*(e == (d^a))) *
          (1+12*(f == (e^c))) for a,b,c,d,e,f in product((0,1), repeat=6)}
    mu = Law(wt)
    p = Law({k:t for k,t in wt.items() if k[4] or k[2] or k[0]})
    cap = Q(3,2)
    active = [0,0,0]
    for row in p.rows:
        def f(a,b,c=()):
            return p.ratio(row,a,b,c)
        def g(a,b,c=()):
            return mu.ratio(row,a,b,c)
        delta = f(w,y,x+u) / f(w,y,x+u+v)
        gamma = f(w,allx)
        neg = [f(w,x+u), f(w,v+r,x+u+y), f(w,y,x+u+v)]
        assert delta == gamma / prod(neg)
        assert g(y,u+v,x+r) == 1
        change = f(y,v,x+u) / g(y,v,x+u)
        sub = [g(y,u,x), g(y,r,x+u+v), f(y,v,x+u+w)]
        raw = g(y,r,x)
        assert delta == raw * change / prod(sub)
        loss = max(1,gamma/cap)*max(1,change)*prod(max(1,1/a) for a in neg+sub)
        assert delta <= min(cap,max(1,raw)) * loss
        active[0] += gamma > cap
        active[1] += raw > cap
        active[2] += delta > cap
    assert min(active) > 0
    print("capped rows, active Gamma / wall / difference", len(p.rows), active)


def geometry():
    checks = 0
    # First line is the draft. Second uses a larger y spacing and the union core.
    for width, delta, dy, count, low, upper in [
        (256,24,1,4,12,244), (128,14,3,4,14,123)]:
        assert 0 < delta < Q(width,8)
        for off in range(0,count*dy,dy):
            assert off+dy < low and upper < width+off-dy
            assert low <= off+delta and upper >= off+width-delta
            for pos, step in product(range(width), (0,1)):
                supp = pos, pos+step
                near = all(delta <= (t-off)%width <= width-delta for t in supp)
                core = all(low <= t%width <= upper for t in supp)
                far = all(dy < (t-off)%width < width-dy for t in supp)
                assert (not near or core) and (not core or far)
                checks += 1
    print("closed edge supports", checks)
    for d in (2,3):
        keep = (1-Q(1,4))**(d-1)
        assert 4/keep == (Q(16,3) if d == 2 else Q(64,9))
        print("dimension, product, coefficient", d, keep, 4/keep)


if __name__ == "__main__":
    adaptive()
    capped()
    geometry()
