"""Integer Rodrigues tests and two-face character costs. No sampled data."""
from math import comb, factorial
from collections import defaultdict
from fractions import Fraction as Q
import json

def zm(s,n=50):
    t=Q(1)
    tot=t
    for k in range(1,n+1):
        t*=s*s/(4*k*(k+1))
        tot+=t
    ratio=s*s/(4*(n+1)*(n+2))
    assert ratio<1
    return tot,tot+t*ratio/(1-ratio)

def exp1(n=28):
    return sum(Q(1,factorial(i)) for i in range(n))+Q(1,factorial(n))/(1-Q(1,n+1))

def bits(x):
    assert x>0
    j=x.numerator.bit_length()-x.denominator.bit_length()
    return j+int(x>Q(2)**j)

def poly(m):
    a={(k,m-1-k):comb(m-1,k)*(-1)**(m-1-k) for k in range(m)}
    for j in range(m):
        b=defaultdict(int)
        for (i,k),v in a.items():
            if i:b[i-1,k]+=i*v
            b[i+1,k]-=(i+2*m+1-2*j)*v
        a=b
    assert max(i+k for i,k in a)==2*m-1
    return {ij:-x for ij,x in a.items() if x}

def character(m):
    # Integral orthonormal U_i basis. Convert using one denominator 2^(2m-1)(m-1)!.
    D=2*m-1
    transform=[[(i-2*k,comb(i,k)-(comb(i,k-1) if k>0 else 0))
        for k in range(i//2+1)] for i in range(D+1)]
    b=defaultdict(int)
    for (i,j),a in poly(m).items():
        for u,c in transform[i]:
            b[u,j]+=(a*c)<<(D-i-j)
    g=defaultdict(int)
    for (u,j),a in b.items():
        for v,c in transform[j]:
            g[u,v]+=a*c
    # Orthogonality of the t derivative to lower degree t.
    assert all(i>=m for (i,j),v in g.items() if v)
    assert all(i+j<=D for (i,j),v in g.items() if v)
    assert all((j,i) not in g or g[j,i]==0 for (i,j),v in g.items() if v)
    return {(i,j):a for (i,j),a in g.items() if a},2**D*factorial(m-1)

def gram(g,den,beta,m):
    # Upper bound after multiplying by unnormalised W. Count only one orientation.
    D=2*m-1
    p,q=(Q(2)/beta).as_integer_ratio()
    f=[factorial(i+1) for i in range(D+1)]
    assert beta<4
    weights=[p**(4*l)*q**(4*(D-l)) for l in range(D+1)]
    h=sum(a*a*(f[i]*f[j])**3*f[i+j]*weights[i+j] for (i,j),a in g.items())
    return Q(h,den*den*q**(4*D))

def independent_jump(g,den,m):
    # Independent integral on the two triangles theta<phi and theta>phi.
    # Cancel (2/pi)^2 before comparing with the derivative identity.
    def sine_cosine(i,j):
        if (i+j)%2==0:return Q(0)
        return Q(1,i+j)+Q(1,i-j)
    def part(i,j):
        return (sine_cosine(i,j)-sine_cosine(i,j+2))/i
    val=sum(a*(part(i,j)-part(i+2,j)) for (i,j),a in g.items())/(2*den)
    expected=Q(4)
    for k in range(1,m+2):expected*=Q(2*k,2*k+1)
    assert val==expected and val>Q(1,6)
    return str(val)

def check():
    m=82
    a=Q(4,10**9)
    r=Q(13,2)
    e=exp1()
    betas=(Q("2.299188"),Q("2.510363"))
    for b in betas:
        s=5*b
        assert (108/s-1)**2>1+(r+1)**2
        assert zm(s)[1]<6000
        assert 7*b<18
    assert e**18<2**26
    assert 4*m*Q(32,27)**(m-1)*e**108/r**m < Q(1,10**11)
    assert 2*Q(1,8)*(1-Q(m+1,256))>Q(1,6)
    assert Q(2,5)*(Q(1,6)-2*Q(1,10**11)/a)>Q(1,16)
    assert 16*6000**2<2**30
    assert a>Q(1,2**28)
    # Verify the odd frequency sign and that orientation subtraction is exact.
    for j in range(1,11):independent_jump(*character(j),j)
    spectrum,den=character(m)
    costs=[]
    for b in betas:
        upper=gram(spectrum,den,b,m)
        varbits=bits(upper)+26+60
        costs.append(dict(beta=str(b),character_bound_bits=bits(upper),
                   energy_loss_bits=varbits,residual_bits=varbits+28,
                   determinant_bits=varbits+84))
    return dict(order=m,total_degree=2*m-1,nonzero_characters=len(spectrum),
                unnormalised_jump=independent_jump(spectrum,den,m),
                haar_square_bits=bits(Q(sum(v*v for v in spectrum.values()),den*den)),
                costs=costs)

if __name__=='__main__':
    print(json.dumps(check(),indent=2))
