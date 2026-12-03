"""Wilson inverse-energy controls. All comparisons here use exact integers and fractions."""
from fractions import Fraction as Q
from itertools import product,combinations
from math import comb, factorial, prod
import json

def down(x,n=12):
    return str(x.numerator*10**n//x.denominator)

def bound(beta):
    t=1/beta
    s=1/(4+6*beta)
    c=3*s/(3+12*beta)
    costs=[t/c, t*(3+12*beta)+(6*t*t+3*t**3)/c]
    # Optimise the equivariant unbiased cubic extension. DF_radial = 1-lambda.
    # C(lambda)=t*(3+12 beta)*lambda*(2-lambda)
    #   + [t*(1-lambda)^2 + lambda^2*(6t^2+3t^3)]/c.
    a=t*(3+12*beta)
    b=t/c
    v=(6*t*t+3*t**3)/c
    lam=(b-a)/(b-a+v)
    assert 0<=lam<=1
    C=a+(b-a)*v/(b-a+v)
    assert C==a*lam*(2-lam)+(t*(1-lam)**2+lam**2*(6*t*t+3*t**3))/c
    assert C<=min(costs) and C<=284
    # E|Pi_U g|^2 per active z link >= 4(2s+c). There are V/2 active links.
    L=2*(2*s+c)/(3+12*beta)
    L0=4*s/(3+12*beta)
    assert L>=L0>=t*t/27
    # Two marked edges determine a unique face. The first derivative is a signed staple sum.
    assert beta>=2
    Nraw=24*t+48*t*t+128*t**3+128*t**4
    if beta<=3:
        assert Nraw<=216*t*t
    mu=1-Q(3,2)*t
    radial=beta*mu/(beta+2)
    xy=8*beta*(1-2*radial*mu+radial**2)+16*radial**2
    z=16*beta*(1-mu**2)
    assert xy==40-98/(beta+2) and z==48-36*t<=min(16*beta,48)
    F=xy+z+48+128*t+128*t**2
    N=F*t*t
    assert (379-2*F)*(beta+2)*beta**2==(beta-2)*(107*beta**2+440*beta+256)
    assert F<=Q(379,2) and N<=Nraw
    general=2*xy+24+64*t+64*t*t
    assert (104-general)*(beta+2)*beta**2==132*(beta-2)**2+336*(beta-2)+16
    assert general<104
    assert (486*beta**2*L-19)*(4+6*beta)*(3+12*beta)**2==18*(beta-2)*(384*beta**2+190*beta+19)
    assert beta**2*L>=Q(19,486)
    x=L/N
    assert x>=Q(19,92097) and x/(1+x)>=Q(19,92116)
    raw=L/Nraw
    cs=[]
    for k in [0,1,2,4]:
        p=L*x**(2*k+1)/(1+x)
        cs.append([k,down(p,48)])
    return dict(beta=str(beta),degree_one_factor=str(C),cubic_parameter=str(lam),
                Bz_floor_1em12=down(L),noise_upper=str(N),H2_over_noise_floor_1em12=down(x),
                gaussian_floor_1em48=cs,radial_parameter=str(radial),scaled_noise_cap=str(F),
                raw_multiaffine=dict(noise_upper=str(Nraw),H2_over_noise_floor_1em12=down(raw),
                    gaussian_floor_1em48=[[k,down(L*raw**(2*k+1)/(1+raw),48)] for k in (0,1,2,4)]))

def wick():
    # Hermite coefficients for U(3+6t-|U|^2)/2 on the axis e0.
    # Compute raw Gaussian moments independently of the derivative argument.
    def exp_mom(k,x,t):
        return sum(Q(factorial(k),factorial(k-2*j)*2**j*factorial(j))*x**(k-2*j)*t**j
                   for j in range(k//2+1))
    def unit(i):
        return tuple(int(j==i) for j in range(4))
    def add(a,b):
        return tuple(x+y for x,y in zip(a,b))
    count=0
    for t,lam in product([Q(1,2),Q(1,3),Q(1,12),Q(1,1000)],[Q(0),Q(1),Q(3,7)]):
        def moment(index):
            return prod(exp_mom(k,u,t) for k,u in zip(index,unit(0)))
        def poly(i):
            return [(unit(i),1+lam*(1+6*t)/2)]+[(add(unit(i),add(unit(j),unit(j))),-lam/2) for j in range(4)]
        for i in range(4):
            assert sum(v*moment(m) for m,v in poly(i))==(i==0)
            for j in range(4):
                cov=sum(a*b*moment(add(v,w)) for v,a in poly(i) for w,b in poly(j))-(i==j==0)
                expected=t*((1-lam)**2 if i==0 else 1)+lam**2*((6 if i==0 else 1)*t*t+3*t**3)
                assert cov==(i==j)*expected
                count+=1
    return count

def geometry():
    out={}
    for L in [4,6,8]:
        def sh(x,i,sgn=1):
            return tuple((r+sgn*(j==i))%L for j,r in enumerate(x))
        def face(x,i,j):
            return frozenset([(x,i),(x,j),(sh(x,i),j),(sh(x,j),i)])
        def color(e):
            x,i=e
            return (i,(sum(x)-x[i])%2)
        pairs=set()
        support={}
        signed={}
        for x in product(range(L),repeat=3):
            for i,j in combinations(range(3),2):
                F=face(x,i,j)
                assert len(set(map(color,F)))==4
                if j==2:
                    for e in F:
                        support[e]=support.get(e,0)+1
                        signed[e]=signed.get(e,0)+(1 if i==0 else -1)
                    for a,b in combinations(F,2):
                        z=frozenset([a,b])
                        assert z not in pairs
                        pairs.add(z)
            near=[(sh(x,i,t),2) for t in (-1,1) for i in (0,1)]
            assert len(set(near))==4 and all(color(e)!=color((x,2)) for e in near)
        assert sum(m*m for m in support.values())==24*L**3 and len(pairs)==12*L**3
        assert len(signed)==3*L**3 and all(k==(2,-2,0)[e[1]] for e,k in signed.items())
        assert sum(k*k for k in signed.values())==8*L**3
        out[L]=len(pairs)
    return out

def electric():
    # Pure electric, elementary square-free word. Outward bounds for I2/I1 from positive series.
    n=0
    for beta in map(Q,['2','2.299188','2.510363','8','32','64']):
        def bessel(j):
            x=(beta/2)**j/factorial(j)
            s=x
            for k in range(1,151):
                x*=beta**2/(4*k*(k+j))
                s+=x
            r=beta**2/(4*151*(151+j))
            return s,s+x*r/(1-r)
        a,b=bessel(1)
        c,d=bessel(2)
        lo,hi=c/b,d/a
        assert 0<lo<hi<1
        for r in (4,6,8,12,16):
            # E g^2=1/4, raw trial noise ((1+4/beta)^r-1)/4.
            assert 1/lo**r-lo**r <= (1+4/beta)**r-1
            assert 1/hi**r-hi**r>0
            n+=1
    return n

def stress():
    # Eigenvalue bookkeeping for the inverse moment and the degree recursion.
    n=0
    for r in [Q(1,20),Q(1,3),Q(4,5),Q(99,100)]:
        for k in range(1,19):
            x=r**k
            z=(1-x*x)/x
            assert (1-x*x)**2/(x*(1-x))-(1-x*x)==z
            assert (1+x)**k-1==sum(comb(k,j)*x**j for j in range(1,k+1))
            n+=1
    return n
def staple_checks():
    b=Q(32)
    lo=8*b*(1-Q(3,2)/b)**2
    assert lo==Q(3721,16)>216
    for i in range(401):
        bound(Q(2)+Q(i,10))
    assert Q(379,6)<64 and Q(379,12)<32
    return dict(signed_sums=[2,-2,0],raw_scaled_first_floor_beta32=str(lo),beta_checks=401,
                face_lower="19/1458",face_upper=104,gate=379,gram_cap="379/2")
if __name__=='__main__':
    print(json.dumps(dict(geometry=geometry(),wick=wick(),electric=electric(),scalar=stress(),
                          production=[bound(Q(b)) for b in ['2.299188','2.510363']],
                          staple=staple_checks(),uniform_limit='beta>=2',uniform_conditional_ratio='19/92097',
                          uniform_half_step='19/92116'),indent=2))
