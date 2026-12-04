"""Exact finite spatial stencil and two-source Maxwell negative witness."""
from fractions import Fraction as Q
from math import comb, factorial


def b(k):
    return Q(2, k*k*comb(2*k,k))


def spatial(order, spacing):
    vals = [Q(0)]*(2*order+1)
    for k in range(1,order+1):
        for j in range(-k,k+1):
            vals[order+j] += (-1)**abs(j)*b(k)*comb(2*k,k+j)/spacing**2
    return vals


def err(order, aperture=Q(1), h=Q(1)):
    n = 2*order+2
    e_lo = sum(Q(1,factorial(i)) for i in range(21))
    return 2*(aperture/order)**(2*order)*(n/(e_lo*h))**n / (comb(2*order,order)*(n-1)*n*(n+1))


def maxwell(v, z=Q(0)):
    return sum((-1)**j*comb(2,j)/((v+j)**2+Q(z)**2)**4 for j in range(3))


def curvature(v, order):
    r = Q(1, order)
    weights = spatial(order,r)
    return sum(w*maxwell(v,j*r) for j,w in zip(range(-order,order+1),weights))


def derivative(v):
    return 8*sum(Q((-1)**j*comb(2,j),(v+j)**10) for j in range(3))


def det(row):
    return row[0]*row[2]-row[1]**2


def signed(row,x):
    return x*x*row[0]+2*x*row[1]+row[2]


def calculate():
    for n in range(1,25):
        # The coefficients of (x²-b_n(a(x)))'' telescope.
        assert 2*b(1) == 2
        for k in range(1,n):
            assert k*k*b(k) == 2*(k+1)*(2*k+1)*b(k+1)
        assert n*n*b(n) == Q(2,comb(2*n,n))
        weights = spatial(n,Q(1,n))
        assert sum(weights)==0
        assert sum(map(abs,weights))==n*n*sum(b(j)*4**j for j in range(1,n+1)) < 10*n*n
    time = [(Q(2,5)*maxwell(6+i)-maxwell(7+i))/maxwell(6) for i in range(3)]
    matrices = [[curvature(7+i,j)/maxwell(6) for i in range(3)] for j in (1,2,4,8)]
    exact = [derivative(7+i)/maxwell(6) for i in range(3)]
    denom = [maxwell(6+i)/maxwell(6) for i in range(3)]
    for n,k in zip((1,2,4,8),matrices):
        remainder = [a-b for a,b in zip(exact,k)]
        upper = [err(n)*a-b for a,b in zip(denom,remainder)]
        assert remainder[0]>0 and det(remainder)>0 and upper[0]>0 and det(upper)>0
    shared = Q(33,500)
    coarse, refined = [[a-shared*b for a,b in zip(time,k)] for k in matrices[:2]]
    x = Q(-17,100)
    assert coarse[0]>0 and det(coarse)>0 and min(refined[0],refined[2])>0
    assert det(refined)<0 and signed(refined,x)<0
    old = [a-Q(1,5)*b for a,b in zip(time,matrices[0])]
    assert Q("-.00008967")<signed(old,Q(-1,6))<Q("-.00008966")
    return dict(common_multiplier=str(shared),direction=[str(x), "1"],
                coarse_determinant=float(det(coarse)),refined_determinant=float(det(refined)),
                old_frozen_direction=float(signed(old,Q(-1,6))),
                coarse_direction=float(signed(coarse,x)),refined_direction=float(signed(refined,x)),
                refined_direction_over_own_norm=float(signed(refined,x)/signed(denom,x)),
                fixed_aperture_errors={str(n):float(err(n)) for n in (1,2,4,8,16,32)})
