"""Outward rational bounds for the finite thermal, reflected one-star row."""
from fractions import Fraction as Q
from math import comb, factorial, prod
import json

def z(r):
    a=Q(1)
    out=[a]
    for j in range(1,81):
        a*=r*r/(4*j*(j+1));out.append(a)
    q=r*r/(4*81*82)
    assert 0<=q<1
    return sum(out),sum(out)+a*q/(1-q),out

def log2part(x):
    assert 1<=x<=2
    h=(x-1)/(x+1)
    s=sum(2*h**(2*j+1)/(2*j+1) for j in range(23))
    return s,s+2*h**47/(47*(1-h*h))
def logbounds(x):
    assert x>=1
    p=0
    while x>=2:x/=2;p+=1
    return tuple(i+p*j for i,j in zip(log2part(x),log2part(Q(2))))
def down(x,n=12):return (10**n*x.numerator//x.denominator)/10**n
def up(x,n=12):return -down(-x,n)
def cell(beta,degree):
    b=Q(beta);s=1/(4+6*b)
    L=2*(2*s+3*s/(3+12*b))/(3+12*b)
    N=Q(369,2)/b**2
    W=L**2/(L+N)
    zl,zh,v=z(b);a,h,y=z(6*b);j=degree//2
    p=zl**6/h
    low=sum(y[:j+1])/h
    # Product of six trivial electric channels. Chop only terms outside the tested window.
    c=[Q(1)]+[Q(0)]*j
    for _ in range(6):
        c=[sum(c[i]*v[n-i] for i in range(n+1)) for n in range(j+1)]
    high=sum(c)/zl**6
    assert 0<p<low<high<1
    # Round the CDF down before taking rational log bounds.
    rho=Q(int(low*10**12),10**12)
    # The weight multiplier after integration is nonnegative. Only pay for (M M')_+.
    pos=1+N/(2*L)
    def lower(rho,V,alpha):
        ent=2*logbounds(pos)[1]/V
        floor=(logbounds(1/(1-(1-alpha)*rho))[0]-ent)/logbounds(1/alpha)[1]
        assert floor>0
        return floor
    rows=[]
    for V,alpha in [(64,Q(229 if j==6 else 241,1000)),(216,Q(467 if j==6 else 468,1000))]:
        floor=lower(rho,V,alpha)
        rows.append(dict(volume_at_least=V,alpha=str(alpha),ratio_lower=down(floor,9),absolute_lower=down(W*floor,15)))
    volume=(64 if j==6 else 96)**3
    rho0=Q(int(10**14/h),10**14)
    floor0=lower(rho0,volume,Q(1,20))
    direct=dict(volume_at_least=volume,alpha="1/20",zero_order_probability_lower=down(rho0,14),
                zero_order_ratio_lower=down(floor0,13),normalized_deletion_ratio_lower=down(floor0*zl**6,12))
    return dict(beta=beta,D=degree,thermal_W0_floor=down(L),thermal_W1_floor=down(W,15),
                signed_cost_upper=up(pos,6),deletion_factor=[down(p),up(zh**6/a)],flat_cut_floor=down(low),
                all_states_ceiling=up(high),M=rows,full_deletion=direct)
def bessel_coeff(l,n):
    if n<l or (n-l)%2:return Q(0)
    j=(n-l)//2
    return Q(1,2**n*factorial(j)*factorial(j+l+1))
def coefficient_test():
    pairs=0
    for n in range(51):
        def term(l):return sum(bessel_coeff(l,i)*bessel_coeff(l,2*n-i) for i in range(2*n+1))
        assert term(1)*(n+3)==term(0)*n
        assert term(0)==Q(comb(2*n+2,n+1),4**n*factorial(n)*factorial(n+2))
        for l in range(21):
            k=2*n+l
            assert bessel_coeff(l+2,k)* (n+l+2)==n*bessel_coeff(l,k)
            pairs+=1
    return pairs
if __name__=='__main__':
    D=Q(24)**9*Q(10,9)**36*Q(5,2)**6
    assert D<2863*10**13 and Q(23,24)+Q(1,20)==Q(121,120)
    print(json.dumps(dict(cube_constant=str(D),adjacent_spin_checks=coefficient_test(),odd_pairs=51,
                          data=[cell("2.299188",12),cell("2.510363",14)]),indent=2))
