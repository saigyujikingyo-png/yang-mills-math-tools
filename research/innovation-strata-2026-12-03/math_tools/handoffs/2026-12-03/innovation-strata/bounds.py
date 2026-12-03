"""Exact scalar checks and outward rounding. All thresholds are total EVEN degrees."""
from fractions import Fraction as Q
from math import isqrt,comb,factorial,log10
from itertools import product
import json
def degree(lam,a=20):
    n=2
    while n<=lam or (n-lam)**2<=a*(n+lam):n+=2
    return n-2
def poisson_q(t,d):
    # cosine hyperbolic Taylor polynomial, t rational
    x=Q(1);p=x
    for i in range(2,d+1,2):
        x*=t*t/((i-1)*i)
        p+=x
    return p
def decimal_floor(x,digits):
    return (x*10**digits).__floor__()/10**digits
def scalar():
    a=Q(3,10**8);eps=Q(5,10**9);beta=Q('2.299188')
    assert Q(27,10)**20>2/eps
    assert Q('.9')**8>Q('.43')
    ans=[]
    for l,y in zip([4,6],['.0000078148','.0000044644']):
        s=Q(y);c=Q(isqrt(int(s*10**20)),10**10)
        assert c*c<=s<(c+Q(1,10**10))**2 and 0<c<Q(1,100)
        assert min(x+c/2-(x+c)**2 for x in [Q(0),Q(9,10)])>0
        assert 3*c/2-2*c*c-a>0
        M=3*l**3;lam=beta*M;D=degree(lam)
        assert D in (584,1744)
        # Gaussian-box proof of the original tolerance. sinh² x <= x²/(1-x²)^2.
        v=Q(1,6000)**2
        assert beta/10**8<v
        err=v/(1-v)**2+8*M/Q('2.7')**32
        assert err<a
        # Hellinger uses a product bin, no diameter of the D-dimensional cube.
        w=Q(1,100000 if l==4 else 200000)
        x=beta*M*w*w/4
        assert x<1 and x/(1-x)+8*M/Q('2.7')**32<a
        # Optional new rectangular width for endpoint-free coefficients.
        w0=Q(1,150000 if l==4 else 250000)
        x0=beta*M*w0*w0
        assert x0<1 and x0/(2*(1-x0))+8*M/Q('2.7')**32<a
        def gain(r):return c**3*(1-c)-r*c*c
        sn=Q(isqrt(int(s*10**22)),10**11)
        ans.append(dict(side=l,variance=y,lambda_value=str(lam),even_degree=D,
          maximal_star_degree=degree(6*beta,26),local_tail_total_upper=float(l**3/Q('2.7')**26),
          log10_size_upper=round(log10(comb(4*M+D,D)),3),
          log10_old_grid=round(4*M*log10(480000*M),3),
          tangent=str(c),permitted_box_width_conditional=str(w),permitted_box_width_global=str(w0),
          previous_Pz=decimal_floor(s*(sn/10-a),16),
          new_Pz_box=decimal_floor(gain(a),16),new_Pz_cut=decimal_floor(gain(eps),16),
          new_z_cut=decimal_floor(s/9-eps,15)))
    assert all(x['local_tail_total_upper']<5e-9 for x in ans)
    return ans
def controls():
    # Pairwise likelihood ratios and arbitrary-prior, two-output affinity.
    cases=0
    for j,k,h in product(range(1,15),repeat=3):
        p=Q(j,15);u=Q(k,15);v=Q(h,15)
        b=p*u+(1-p)*v
        post=u*v/b+(1-u)*(1-v)/(1-b)
        aa=u*v;bb=(1-u)*(1-v)
        assert post>=aa+bb and (post-aa-bb)**2>=4*aa*bb
        r=max(u/v,(1-u)/(1-v))/min(u/v,(1-u)/(1-v))
        assert (u-v)**2/(v*(1-v))<=(r-1)**2/(4*r)
        cases+=1
    # Noncommutation. Both K and P-K are positive forms on the two-dimensional space.
    # K=vv'/16, Delta=ww'/16.
    def dot(x,y):return sum(a*b for a,b in zip(x,y))
    def K(x):return [x[0]/16,Q(0)]
    def delta(x):return [(x[0]+x[1])/16]*2
    def add(x,y):return [a+b for a,b in zip(x,y)]
    def P(x):return add(K(x),delta(x))
    def sub(x,y):return [a-b for a,b in zip(x,y)]
    count=0
    for i,j in product(range(-7,8),repeat=2):
        x=list(map(Q,[i,j]));u=K(x);v=delta(x);p=P(x)
        assert dot(x,sub(p,P(p)))-(dot(x,u)-2*dot(p,u)+dot(u,u))==dot(x,v)-dot(v,v)
        count+=1
    assert K(delta([Q(1),Q(0)]))!=delta(K([Q(1),Q(0)]))
    # One pair of nested thresholds with identical conditional input signal but nonzero noise.
    p=Q(1,4);q=Q(3,4)
    assert min(p,q)-p*q==Q(1,16) and p*(1-p)==Q(3,16)
    # Odd product represented by two independent bits, zero on both linear probes.
    assert sum(i*j*i for i,j in product([-1,1],repeat=2))==0
    assert sum(i*j*j for i,j in product([-1,1],repeat=2))==0
    return dict(posterior_cases=cases,noncommuting_checks=count)
if __name__=='__main__':print(json.dumps(dict(bounds=scalar(),controls=controls()),indent=2))
