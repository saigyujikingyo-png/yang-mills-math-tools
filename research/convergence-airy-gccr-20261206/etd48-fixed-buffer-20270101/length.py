"""LX. Rational bounds for the axial comparison. Numbers are conditional on inputs."""
from fractions import Fraction as Q
from itertools import product
from checks import power, tr, check


def neglog(x, terms=25):
    """Outward interval on -log(x), 0 < x <= 1. Use string or Fraction inputs."""
    x = Q(x)
    if not 0 < x <= 1 or terms < 1:
        raise ValueError("need a positive affinity at most one")
    scale = max(0,x.denominator.bit_length()-x.numerator.bit_length()-1)
    y = (1/x)/(1 << scale)
    while y >= 2:
        y /= 2
        scale += 1
    def series(r):
        z = (r-1)/(r+1)
        lo = sum(2*z**(2*i+1)/(2*i+1) for i in range(terms))
        return lo,lo+2*z**(2*terms+1)/((2*terms+1)*(1-z*z))
    c,d = series(Q(2))
    a,b = series(y)
    return a+scale*c,b+scale*d


def axial_bounds(T0, rows):
    """Rows ordered s,2s,... : D_lower,D_upper,E(s)_upper,E(2s)_upper.
    None E(s)_upper is fine (disables that lower bound). Exact rational arithmetic.
    """
    T0 = Q(T0)
    if T0 <= 0 or not rows:
        raise ValueError("need positive base length and at least one row")
    lo = hi = Q(0)
    best = None
    for j,(left,right,ax,ax2) in enumerate(rows):
        left,right,ax2 = map(Q,(left,right,ax2))
        if not 0<=left<=right or ax2<0 or (ax is not None and Q(ax)<0):
            raise ValueError("invalid fee intervals")
        l = max(Q(0),left-2*Q(ax)) if ax is not None else Q(0)
        weight = Q(1,2**(j+1))
        lo += l*weight
        hi += (right+ax2)*weight
        u = hi/(1-weight)
        best = min(best,u) if best is not None else u
    if lo>best:
        raise ValueError("fees incompatible across orientations")
    return lo/T0,best/T0


def one_box(T0, ht, hx):
    return neglog(Q(ht)*Q(hx))[1]/Q(T0)


def ising(n):
    # positive integer weights per edge (2 for equal, 1 for different),
    # one spatial row of weights on the left of the step (PSD up to similarity).
    states = list(product(range(2),repeat=n))
    return [[2**(sum(a==b for a,b in zip(x,x[1:]+x[:1]))+
                 sum(a==b for a,b in zip(x,y))) for y in states] for x in states]


def three_boxes(shape, T0, rows):
    """Upper bound log K(s,T)/T for every T>=T0.
    shape=(s/a,T0/a,Ly/a,Lz/a). Start at u=0. Each row has
    u, lo1, hi1, lo2, hi2, lo3, hi3 for (s,T0),(2s,T0),(2s,2T0).
    All plaquette means require simultaneous coverage over the entire table.
    """
    T0 = Q(T0)
    rows = [tuple(map(Q,row)) for row in rows]
    if (T0 <= 0 or len(shape)!=4 or any(type(d) is not int or d<4 or d%2 for d in shape)
            or len(rows)<2 or rows[0][0]!=0):
        raise ValueError("even periodic geometry, T0>0 and initial node zero required")
    n,m,y,z = shape
    for row in rows:
        if (len(row)!=7 or any(not -1<=row[i]<=row[i+1]<=1 for i in (1,3,5))
                or (row[0]==0 and any(not row[i]<=0<=row[i+1] for i in (1,3,5)))):
            raise ValueError("invalid plaquette data")
    total = Q(0)
    for left,right in zip(rows,rows[1:]):
        if left[0]>=right[0] or any(left[i]>right[i+1] for i in (1,3,5)):
            raise ValueError("node order or monotonicity violation")
        total += (right[0]-left[0])*(right[2]+right[4]-2*left[5])
    if total < 0:
        raise ValueError("intervals contradict positivity of the two costs")
    return 12*n*m*y*z*total/T0


def test():
    rows = [(0,0,0,0,0,0,0),("0.25","0.2","0.3","0.1","0.2",0,"0.15")]
    check(three_boxes((4,8,8,32),8,rows)==1536)
    for bad in (rows[::-1], rows[1:], [rows[0],rows[0]]):
        try:
            three_boxes((4,8,8,32),8,bad)
        except ValueError:
            continue
        raise ArithmeticError("accepted invalid grid")
    check(neglog('1') == (0,0))
    a = one_box(8,'0.5','0.125')
    check(Q('0.34657') < a < Q('0.34658'))
    check(axial_bounds(8,[(2,4,1,2),(1,2,2,1)]) == (0,Q(5,8)))
    # Exact f via integer traces. Compare monotone ratios before logarithms.
    # D(2,T)=log d(T) and E(s,2)=log e(s). Spin axes can be interchanged.
    t,u = ising(2),ising(4)
    def z(m,n):
        return tr(power(m,n))
    check(z(t,4)==z(u,2))
    e = lambda m: Q(z(m,2)**2,z(m,4))
    d = lambda n: Q(z(t,n)**2,z(u,n))
    for n in range(2,33,2):
        check(d(n)**2 <= (d(2)*e(u))**n)
        check(d(n)**2*e(t)**(2*n) >= d(2)**n)
    # In addition, nontrivial positive lower slope at T0=16.
    def fee(h):
        return neglog(1/h)
    for base in (4,8,16):
        r,s = fee(d(base))
        x,y = [fee(Q(z(m,base)**2,z(m,2*base)))[1] for m in (t,u)]
        lo,hi = axial_bounds(base,[(r,s,x,y)])
        print("LX exact Ising slope enclosure, displayed floats",base,
              round(float(lo),10),round(float(hi),10))
    check(lo>0 and hi>lo)
    print("LX PASS | 16 rational axial checks, 2-level budget, log enclosure")


if __name__ == "__main__":
    test()
