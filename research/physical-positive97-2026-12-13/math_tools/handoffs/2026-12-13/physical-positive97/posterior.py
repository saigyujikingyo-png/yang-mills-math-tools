"""Finite posterior experiments and truncated root tests. Natural logarithms."""
from math import comb, log, log1p, pi, sqrt
from fractions import Fraction as F


def entropy(p):
    p = min(p, 1 - p)
    return -p*log(p)-(1-p)*log1p(-p) if p > 0 else 0.


def affinity(p):
    return 2*sqrt(p*(1-p))


def envelope(p, u):
    if not 0 < u <= 1:
        raise ValueError("u outside (0,1]")
    p = min(p, 1-p)
    a = u*u/(1+u*u)
    lam = u/log1p(u*u)
    return (affinity(p) if p >= a
            else p/a*affinity(a)+lam*(entropy(p)-p/a*entropy(a)))


def fixed(p, n, u):
    return sum(comb(n, i)*p**i*(1-p)**(n-i)*envelope(i/n, u) for i in range(n+1))


def until_match(p, n):
    q = 1-p
    a, h, z, z2, count = 1., 0., 0., 0., 1.
    zz = 0.
    for j in range(n):
        t = p*q**(j+1) + q*p**(j+1)
        h += t/(j+1)
        dz = (4/pi)*a
        zz += t*dz
        z2 += t*dz*(2*z+dz)
        count += t
        z += dz
        a *= (2*j+2)/(2*j+3)
    # E[min(K,n)] accounts for branches already seen at the final decision.
    read = count+1
    if n:
        read -= t
    return h, zz, z2, read


def pair_factory(p, n):
    a = 2*p*(1-p)
    c, ready, score = 1., 0., 0.
    for j in range(n):
        ready += c*(1-a)**j
        score += sqrt(2)*a*c*(1-a)**j
        c *= (2*j+1)/(2*j+2)
    return score, c, ready


def fixed_exchange():
    # A symmetric finite joint experiment with 2 labels, 3 complete endpoints
    # and 4 report values. The opposite joint law is a simultaneous reflection.
    worst = peak = 0.
    total = 0
    for seed in range(1,31):
        f = [[1+((17+i+seed)*(41+j+seed*3)+7*i*j+seed)%71
              for j in range(4)] for i in range(3)]
        norm = sum(map(sum, f))
        d = 0.
        fund = [0., 0., 0., 0.]
        scores = [0.] * 4
        for j in range(4):
            a = sum(row[j] for row in f)
            b = sum(row[3-j] for row in f)
            total += 1
            r = a/(a+b)
            wt = (a+b)/(2*norm)
            for i, u in enumerate((1., .67, .31, .09)):
                scores[i] += wt * envelope(r, u)
            d += wt*entropy(r)
            for row,row2 in zip(f,reversed(f)):
                x, y = row[j], row2[3-j]
                d -= (x+y)/(2*norm)*entropy(x/(x+y))
                fund[0] += sqrt(x*y)/norm
            fund[1] += wt*affinity(r)
        for i, row in enumerate(f):
            fund[2] += sqrt(sum(row)*sum(f[2-i]))/norm
        assert d >= -1e-13 and fund[0] <= min(fund[1],fund[2])+1e-13
        for u,s in zip((1., .67, .31, .09),scores):
            assert s-d*u/log1p(u*u) <= fund[0]+1e-12
        assert fund[1]-sqrt(max(0.,d)/log(2)) <= fund[0]+1e-13
        # A kernel that keeps the label permanently has zero branch score.
        peak = max(peak, fund[2])
        worst = max(worst, d)
    return total, round(worst, 9), round(peak, 9)


def run():
    if not __debug__:
        raise ValueError("Python assertions required.")
    nc = na = nv = nf = 0
    for j in range(1,97):
        u = j/96
        a = u*u/(1+u*u)
        lam = u/log1p(u*u)
        # Tangency and mid-interval curvature.
        assert abs(a*((1-2*a)/sqrt(a*(1-a))-lam*log((1-a)/a))
                   -(affinity(a)-lam*entropy(a))) < 2e-13
        assert lam*affinity(a)>1
        vals = [envelope(i/500, u) for i in range(501)]
        lower = [v-lam*entropy(i/500) for i,v in enumerate(vals)]
        for i in range(1,500):
            assert min(vals[i],affinity(i/500)-vals[i]) >= -1e-11
            assert vals[i-1]+vals[i+1]-2*vals[i] <= 1e-11
            assert lower[i-1]+lower[i+1]-2*lower[i] >= -1e-11
            nc += 1
        for p in (0., 1.e-7, .001, .01, .04, .15, .24, .33, .48, .50, .7, 1.):
            lo, hi = 0., envelope(p, u)
            for n in (1, 2, 3, 5, 7, 16, 24, 40):
                f = fixed(p, n, u)
                assert lo-2e-12 <= f <= hi+2e-12
                assert hi-f <= lam/n+1e-12
                lo = f
                nf += 1
    for p in [i/256 for i in range(257)]+[1e-10,1-1e-11]:
        h = z = f = 0.
        for n in (1,2,3,4,6,8,12,16,32,64,128):
            hh, zz, sq, reads = until_match(p,n)
            ff, c, attempts = pair_factory(p,n)
            assert h-1e-12 <= hh <= entropy(p)+2e-12
            assert z-1e-12 <= zz <= affinity(p)+2e-12
            assert f-1e-12 <= ff <= affinity(p)+2e-12
            assert entropy(p)-hh <= 1/(n+1)+1e-12
            assert affinity(p)-zz <= 4/(pi*sqrt(n+1))+1e-12
            assert affinity(p)-ff <= sqrt(2)*c+1e-12
            assert zz**2 <= sq+2e-12 and sq <= 64/(pi*pi)+2e-12
            assert 2-2e-12 <= reads <= 3+2e-12
            assert 1-2e-12 <= attempts <= 2*n*c+2e-12
            h,z,f = hh,zz,ff
            nv += 1
    for n in range(1,151):
        a = F(4**n,(2*n+1)*comb(2*n,n))
        c = F(comb(2*n,n),4**n)
        assert a*a*(n+1) <= 1
        assert sum(F(comb(2*j,j),4**j) for j in range(n)) == 2*n*c
        na += 1
    p0 = .5
    return dict(envelope_rows=nc,root_trials=nf,truncated_trials=nv,
                rational_coefficients=na,exchange=fixed_exchange(),
                fair_rounds=[round(fixed(p0,n,1.),8) for n in (1,2,4,8,16,32,64)],
                note="All probabilities are analytical finite laws. No Wilson inference.")


if __name__ == "__main__":
    print(run())
