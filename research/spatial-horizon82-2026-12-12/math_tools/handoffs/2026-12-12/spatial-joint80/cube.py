"""Outward-rounded mixed action, lattice correction, flight time. See CUBE.md."""
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import runpy

lib = runpy.run_path(str(Path(__file__).resolve().parents[1] / "small-coulomb76" / "check.py"))
Box, D, PI = [lib[x] for x in ("Box", "D", "PI")]
cos_box, exp_box, ch, require = [lib[x] for x in ("cos_box", "exp_box", "cosh_grid", "require")]
N = 1280
CUT = 44
PAD = F(1, 10**28)
ZERO = Box.of(0)


@lru_cache(maxsize=None)
def kv(x2):
    arg = 2*PI*Box.of(x2).sqrt()
    require(arg.lo > D*29//10, "nonzero transverse frequency")
    terms = [ZERO]*5
    for i in range(81):
        factor = exp_box(-arg*ch(i)) * (2 if i else 1)
        for j in range(5):
            terms[j] += factor*ch(i*j)
    return [(b/32).pad(F(1, 10**43)) for b in terms]


def sector(k, a, b):
    """Accumulate summands of the same squared perpendicular length and phase."""
    z = (0, a, b)
    h = sum(z[:k])
    w = tuple(k*x-(h if i<k else 0) for i,x in enumerate(z))
    return h % k, sum(x*x for x in w), sum(x*x for x in w[:k]), sum(x**3 for x in w[:k]), sum(x**4 for x in w)


def cs(k, m):
    if m % k == 0:
        return 1, 0
    if k == 2:
        return -1, 0
    return F(-1, 2), Box.of(3).sqrt()*(1 if m % 3 == 1 else -1)/2


def coefficients(k):
    root = Box.of(k).sqrt()
    f = [ZERO]*(CUT+1)
    g = [ZERO]*(CUT+1)
    for n in range(1,CUT+1):
        d = CUT//n
        # Use the symmetry z -> -z and aggregate the remaining short coordinates.
        cache = {}
        for i in range(d+1):
            for j in range(-d if i else 1, d+1):
                j0,b,c,u,v = sector(k,i,j)
                totals = cache.setdefault((j0,b), [0]*4)
                for l, val in enumerate((1,c,u,v)):
                    totals[l] += 2*val
        A = F(n,k)
        scale = 2*PI/k
        for (j0,b),(count,c,u,v) in cache.items():
            cp, sp = cs(k,n*j0)
            t = PI*Box.of(F(b,k)).sqrt()/n
            H = [2*t**p*y for p,y in enumerate(kv(F(n*n*b,k**3)))]
            f[n] += cp*count*2*H[1]/(PI*root)
            p0 = count*k*A**4
            p1 = count*3*(k-1)*A**2
            p2 = count*F(3,4)*(1+F(1,k))-F(3,2)*A**2*c*scale**2
            p3 = -F(3,4)*(b*count-F(c,k))*scale**2
            p4 = F(v,16)*scale**4
            im = A*u*scale**3/2
            real = (p0*H[4]+p1*H[3]+p2*H[2]+p3*H[1]+p4*H[0])/12 - count*H[2]/2
            g[n] += 8*(cp*real+sp*im*H[1]/12)/(PI*root)
    return f, g


def norm(x):
    return F(max(abs(x.lo),abs(x.hi)),D)


def evaluate(k):
    root = Box.of(k).sqrt()
    f,g = coefficients(k)
    u = F(123,100)
    b = PI/root*sum(norm(x)*i**2*u**i for i,x in enumerate(f))
    c = sum(norm(x)*(1+u**i) for i,x in enumerate(g))
    require(b.hi < 9*D//10 and c < 50, 'analytic strip bound')
    vals=[ZERO]*3
    for i in range(N//4+1):
        weight = 2 if i in (0,N//4) else 4
        if i == 0:
            vals[1] += weight
            continue
        x = cos_box(2*i*PI/N)
        y = 1-x*x
        t = cos_box(PI*(1-x))
        csn = [Box.of(1),t]
        for j in range(2,CUT+1):
            csn.append(2*t*csn[-1]-csn[-2])
        one = [1-z for z in csn]
        corr = (2*sum(x*z for x,z in zip(f,one))/(root*PI*y)).pad(PAD)
        v2 = ((k+1)*root*PI**3*y*y/96 + sum(x*z for x,z in zip(g,one))).pad(PAD)
        q = (1+corr).sqrt()
        vals[0] += weight * y * q
        vals[1] += weight / q
        vals[2] += weight * v2 / q
    v0, v1, v2 = [(x/N).pad(PAD) for x in vals]
    a = (root*PI/2).sqrt()
    S = root*PI**2*a*v0
    T = root*PI**2*v1/(4*a)
    C = root*PI**2*v2/(2*a)
    return S,C,T,b


if __name__=="__main__":
    for k in range(1,4):
        S,C,T,b=evaluate(k)
        print(k,"S",S.line(),"S2",C.line(),"T/L",T.line(),"eta",b.line(6),flush=True)
