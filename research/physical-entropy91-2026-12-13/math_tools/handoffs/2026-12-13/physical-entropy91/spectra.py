"""Rational rows for the shape problem. Coordinates are spatial exponents."""
from fractions import Fraction as F
from itertools import combinations_with_replacement as cw
from functools import lru_cache


@lru_cache(maxsize=None)
def log_ball(x):
    """Rational enclosure by the atanh expansion with binary range reduction."""
    if x < 1:
        lo, hi = log_ball(1/x)
        return -hi, -lo
    if x > 2:
        a, b = log_ball(F(2))
        c, d = log_ball(x/2)
        return a+c, b+d
    z = (x-1)/(x+1)
    p = z
    a = F(0)
    for j in range(32):
        a += 2*p/(2*j+1)
        p *= z*z
    return a, a+2*p/(65*(1-z*z))


# A row is constant + coef*y + sum (p+q/(j+1)) (1-t/T)^j per Poisson cell j
class Row:
    def __init__(self, const=0, coef=0, terms=None):
        self.c, self.y = F(const), F(coef)
        self.a = {} if terms is None else terms

    def __add__(self, other):
        if not isinstance(other, Row):
            return Row(self.c+other, self.y, self.a)
        a = self.a.copy()
        for k, (u, v) in other.a.items():
            p, q = a.get(k, (0, 0))
            if p+u or q+v:
                a[k] = (p+u, q+v)
            elif k in a:
                del a[k]
        return Row(self.c+other.c, self.y+other.y, a)

    __radd__ = __add__

    def __neg__(self):
        return self*(-1)

    def __sub__(self, b):
        return self+(-b)

    def __rsub__(self, b):
        return (-self)+b

    def __mul__(self, b):
        return Row(self.c*b, self.y*b,
                   {k: (p*b, q*b) for k, (p, q) in self.a.items()} if b else {})

    __rmul__ = __mul__

    def __truediv__(self, b):
        return self*(F(1)/b)


def shapes(n):
    return list(cw(range(n+1), 2))


def rows(n, r, T, vel, depth=1):
    """Each row is >= 0. eq rows have exact zero, with a tiny interval constant."""
    assert T >= r**n and r > 1 and isinstance(r, F) and isinstance(T, int)
    S = shapes(n)
    flux = depth >= 10
    depth %= 10
    H = (0, 0)
    obj = Row(coef=1)
    rows0 = []
    def put(name, row, eq=False, pad=0):
        assert all(0 < t <= T for _, t in row.a)
        if row.c or row.y or row.a or pad:
            rows0.append((name, row, eq, pad))
    def u(d, t):
        return Row(terms={(d, F(t)): (F(1), F(0))})
    def g(d, t):
        return u(d, 1)-u(d, t)
    def w(d, t):
        if t == 1:
            return Row()
        return Row(terms={(d, t): (0, T-t), (d, F(1)): (t-1, 1-T)})

    k = {H: Row(1)}
    f = {H: Row()}
    def partial(t, d):
        return t*(k[d]+g(d, t))
    def value(t, d):
        return f[d]+(t-1)*k[d]+w(d, t)
    for i in range(1, n+1):
        x = r**i
        k[0,i] = (4-partial(x,H))/3
        f[0,i] = value(x,H)
    for i, j in S:
        if i == 0:
            continue
        x, y = r**i, r**j
        k[i,j] = (4-partial(x,(0,j))-partial(y,(0,i)))/2
        f[i,j] = value(x,(0,j))
        if i < j:
            put(('line',i,j), f[i,j]-value(y,(0,i)), True)
    for i,j,p in cw(range(1,n+1),3):
        x,y,z = r**i, r**j, r**p
        a = (j-i, p-i)
        axes = [(1/x,a),(x,(j,p)),(y,(i,p)),(z,(i,j))]
        put(('euler',i,j,p), sum(partial(t,d) for t,d in axes)-4, True)
        lo, hi = log_ball(x)
        base = value(1/x,a)+2*(hi+lo)
        last = 0
        for t,d in axes[1:]:
            if t == last:
                continue
            put(('axis',i,j,p,str(t)), value(t,d)-base, True, 2*(hi-lo))
            last = t

    put(('zero',), obj-u(H,1))
    for t in sorted(set([r**(-i) for i in range(1,n+1)]+
                        [F(1,8),F(1,16),F(1,5),F(8,25),F(2,5),F(1,2),F(5,8)])):
        put(('short',str(t)), (1+obj)*(t**(-3)-1)+2*log_ball(t)[1]+1-t-w(H,t))
    for a in S[1:]:
        i,j = a
        put(('cap',i,j), (1+obj)*r**(i+j)-k[a]-u(a,1))
        for b in S:
            if depth == 0 or (depth < 2 and b != H) or b == a:
                continue
            if depth == 2 and b != H and abs(i-b[0])+abs(j-b[1]) > 1:
                continue
            l,m,h = sorted([0,i-b[0],j-b[1]])
            top, bot = r**(h-m-l), r**(l-m-h)
            for t in vel:
                if t*bot >= F(3,50):
                    put(('up',a,b,str(t)), top*u(b,t*bot)-u(a,t))
                if t*top <= T and (b == H or depth >= 2):
                    put(('dn',a,b,str(t)),u(a,t)-bot*u(b,t*top))
    return obj, (with_flux(n,r,T,rows0,partial) if flux else rows0)


def species(n, depth):
    if depth < 10:
        return shapes(n)
    return [(i,j,b) for i,j in shapes(n) for b in sorted({0,i,j})]


def splits(row):
    extra = {}
    for (d,t),val in row.a.items():
        i,j = d
        for b in sorted({0,i,j}):
            extra[((i,j,b),t)] = val
    return Row(row.c,row.y,extra)


def with_flux(n,r,T,sheet,partial):
    """Split a remainder into positive measures, one per distinct spatial axis."""
    out = [(nm,splits(row),eq,pad) for nm,row,eq,pad in sheet]
    v = F(4,3)
    def other(labels, k):
        a = sorted(labels[:k]+labels[k+1:])
        return partial(r**(labels[k]-a[0]),(a[1]-a[0],a[2]-a[0]))
    for i,j in shapes(n):
        spatial = [0,i,j]
        if j == 0:
            continue
        for b in sorted(set(spatial)):
            k = spatial.index(b)+1
            base = other([0]+spatial,k)
            for p in range(j-n,n+1):
                if p == 0:
                    continue
                t = r**p
                goal = other([p]+spatial,k)
                z = splits(goal-v-t*(base-v))
                # D_i J(t)-4/3 = t * [D_i J(1)-4/3+int (e^-E-e^-tE) u_i dm]
                for h in sorted(set(spatial)):
                    u = F(2*(h==b),spatial.count(b))-1
                    for s, sign in [(F(1),-1),(t,1)]:
                        z += Row(terms={((i,j,h),s):(sign*u*t,0)})
                if z.a or z.c:
                    out.append((('flux',i,j,b,p),z,True,0))
    return out

