"""Finite checks for alternating windows and integrated prefix bounds."""
from fractions import Fraction as F
from itertools import product, permutations
from math import expm1, log, log1p, sqrt
from random import Random


def corridors():
    # Length unit w. Use dyadic perturbations of every centre, including the seam.
    count = contacts = 0
    for j in range(2, 14):
        m = 2**j
        nx, ny = 2 * ((3*m + 4)//5), (8*m + 6)//7
        assert nx % 2 == 0 and 8*nx*ny <= 15*m*m
        eps = F(1, 2**15)
        xi, eta, r = F(1, 6) - eps, F(1, 8) - 3*eps, eps
        amin, amax = xi + eps/2, F(1, 4) - xi/2 - eps/2
        assert xi < amin <= amax and eta + 2*r < F(1, 8)
        scale = 2**20

        def centre(i, n):
            return F((i*m*scale)//n, scale)

        for i in range(4*nx):
            x = centre(i, 4*nx)
            h = centre(i+4, 4*nx) - x
            assert centre(i+1, 4*nx)-x > xi
            assert h+xi < 1 and h/2-xi/2 > amax
            side = (i//4) % 2
            assert ((i-4) % (4*nx))//4 % 2 == 1-side
            count += 1
        for i in range(3*ny):
            y = centre(i, 3*ny)
            h = centre(i+3, 3*ny) - y
            assert centre(i+1, 3*ny)-y > F(1, 4)
            assert h+eta < 1
            count += 1
        # Endpoint choices on each side of one strip, at both extremes.
        for left, right, al, ar, side, yl, yr in product(*[
            [-xi/2, xi/2], [-xi/2, xi/2], [amin, amax], [amin, amax],
            [-1, 1], [-eta/2, eta/2], [-eta/2, eta/2],
        ]):
            assert left+al > xi/2 and right-ar < -xi/2
            assert min(side*(side*F(1,16)+y) for y in (yl,yr)) > r
            assert max(side*(side*F(1,16)+y) for y in (yl,yr))+r < F(1,8)
            contacts += 1
    # Binary high/low pattern. Every choice of two rows and two columns
    # separately within each selected row must contain a high slot.
    valid = [sum(mask) for mask in product((0, 1), repeat=12)
             if sum(sum(mask[i:i+3]) < 2 for i in range(0, 12, 3)) <= 1]
    assert min(valid) == 6
    print("dyadic centres", count, "edge cases", contacts,
          "binary supports", len(valid), "minimum", min(valid))


def prefixes():
    rng, count = Random(109300), 0
    for repeat in range(16):
        raw = {x: [rng.randrange(1, 100)**(1+repeat % 5) for _ in range(5)]
               for x in product((0, 1), repeat=3)}
        total = sum(map(sum, raw.values()))
        for order in permutations(range(3)):
            table = []
            for x, nums in raw.items():
                cost = 0
                for k in range(4):
                    rows = [r for z, r in raw.items()
                            if all(z[t] == x[t] for t in order[:k])]
                    moment = list(map(sum, zip(*rows)))
                    new = [a/sum(moment) for a in moment]
                    if k == 0:
                        prior = new
                    else:
                        cost += log(sum(a*a/b for a,b in zip(new, old)))
                    old = new
                for h, mass in enumerate(nums):
                    table.append((log(new[h]/prior[h]),cost,mass/total))
            for v in (0.2, 1, 1.2, 2, 4, 7):
                for parity in (False, True):
                    sub = [((1+cost)/v, mass)
                           for j,(i,cost,mass) in enumerate(table)
                           if i >= v and (not parity or j % 2)]
                    rho = sum(w for _, w in sub)
                    for s in sorted({x for x,_ in sub}):
                        f = sum(w for x,w in sub if x <= s)
                        g = sum(w*max(0,s-x) for x,w in sub)
                        u = min(rho, -expm1(-s))
                        cap = s*u - u - (1-u)*log1p(-u)
                        assert f+g <= s + 1e-11
                        assert g <= cap + 1e-11
                        count += 1
    print("posterior subevent thresholds", count)


def coupling():
    checked = 0
    for r in (0.02, 0.3, 0.6, 0.85):
        for n in (3, 15, 65, 256, 1024):
            for v in (0.01, 0.3, 0.5, 0.99):
                ys = [1/(-log1p(-r*(k+v)/n)) for k in range(n)]
                h = sum(1/k for k in range(1, n+1))
                assert h/r - 1 <= sum(ys)/n <= (h + 1/v)/r
                assert 1/max(ys) <= -log1p(-r/n)
                checked += 1
    print("cyclic quantile couplings", checked)


def ising():
    checks = 0
    for b in (1, 4, 16):
        for d in (16, 48, 64, 128, 512, 2048):
            delta = sqrt(b/d**3)
            rho = delta**(1/d)
            q = 2*rho/(1+rho*rho)
            atoms = list(product((-1, 1), repeat=3))

            def info(x, u, v):
                return log1p(delta*x*u)+log1p(delta*x*v)-log1p(delta**2*u*v)

            p = {(x,u,v): (1+delta*x*u)*(1+delta*x*v)*(1+delta**2*u*v)
                 / (8*(1+delta**4)) for x,u,v in atoms}
            assert abs(sum(p.values())-1) < 1e-13
            mean = sum(p[t]*info(*t) for t in atoms)
            var = sum(p[t]*(info(*t)-mean)**2 for t in atoms)
            cross = sum(p[x,u,v]*p[y,w,z]*info(x,w,z)
                        for (x,u,v),(y,w,z) in product(atoms, repeat=2))
            assert abs(mean/(delta**2)-1) < 4*delta**2 + 1e-9
            assert abs(var/(delta**2)-2) < 12*delta**2 + 1e-9
            assert abs(cross/(delta**2)+1) < 4*delta**2 + 1e-9
            # Action on the four-periodic row-sum vector.
            def colour(x, k):
                return [v if i != k else q*(x[i-1]+x[(i+1)%4])/2
                        for i,v in enumerate(x)]

            ones = [1]*4
            prod = ones
            for k in (0,1,2,3,2,1,0):
                prod = colour(prod, k)
            assert max(prod) <= q + 1e-14
            assert all(abs(sum(colour(ones, k)[i] for k in range(4))-3-q) < 1e-14
                       for i in range(4))
            checks += 1
    print("Ising moments and colour scans", checks)


if __name__ == "__main__":
    corridors()
    prefixes()
    coupling()
    ising()
