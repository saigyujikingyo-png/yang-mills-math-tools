"""One cut, two normalizations. Directed rational certificates (no floating-point special functions)."""
from fractions import Fraction as Q
from math import isqrt, comb
import json
S=10**110
def floor(q,b=S): return Q(int(q*b//1),b)
def ceil(q,b=S): return -floor(-q,b)
def out(q,n=12):return f'{int(q*10**n//1)//10**n}.{int(q*10**n//1)%10**n:0{n}d}'
def upper(q,n=12):return out(ceil(q,10**n),n)
def powers(x,k):
    u=v=Q(1);a=floor(x);b=ceil(x)
    while k:
        if k%2:u=floor(u*a);v=ceil(v*b)
        a=floor(a*a);b=ceil(b*b);k//=2
    return u,v
def scaledI(r,l=0):
    # 2 I_{l+1}(r) / r
    a=Q(1)
    for i in range(1,l+1):a*=r/(2*(i+1))
    v=[a]
    for i in range(1,65):
        a*=r*r/(4*i*(i+l+1));v.append(a)
    tail=r*r/(4*65*(66+l))
    assert 0<tail<1
    return floor(sum(v)),ceil(sum(v)+a*tail/(1-tail)),v
def ln(q):
    assert q>=1
    def L(v):
        w=(v-1)/(v+1)
        x=sum(2*w**j/j for j in range(1,66,2))
        return floor(x),ceil(x+2*w**67/(67*(1-w*w)))
    i=0
    while q>=2:q/=2;i+=1
    return tuple(a+i*b for a,b in zip(L(q),L(Q(2))))
def root_hi(q):
    a=isqrt((q.numerator*S*S)//q.denominator)
    y=Q(a+1,S)
    assert (y-Q(1,S))**2<=q<y*y
    return y
def pospart(m,p,k):
    # upper/lower on E(k-Bin(m,p))_+ and Pr(Bin(m,p)<k)
    lo,hi=powers(1-p,m);l=h=c=d=Q(0)
    for j in range(k):
        l+=(k-j)*lo;h+=(k-j)*hi;c+=lo;d+=hi
        r=Q(m-j,j+1)*p/(1-p)
        lo=floor(lo*r);hi=ceil(hi*r)
    return l,h,c,d
def hinge(m,p,C,k):
    l,h,c,d=pospart(m,p,k)
    assert C*d<1<C*pospart(m,p,k+1)[2]
    win=(k-C*h)/m
    assert win>0
    return win
def cap(beta,D,loc,k0):
    b=Q(beta);R=6*b
    z,Z,v=scaledI(b);a,A,y=scaledI(R)
    p=floor(scaledI(b,1)[0]/Z)
    rho=floor(sum(y[:D//2+1])/A)
    z0=floor(1/A)
    pi=floor(z**6/A)
    low_old=2*(9+24*b)/((4+6*b)*(3+12*b)**2)
    c_old=1+Q(369,4)/(b*b*low_old)
    w_old=low_old**2/(low_old+Q(369,2)/b**2)
    # Exact rational reconstruction of the original endpoints from unrounded masses.
    def jensen(r,V,t):
        return (ln(1/(1-(1-t)*r))[0]-2*ln(ceil(c_old))[1]/V)/ln(1/t)[1]
    base=[]
    for V,i in ((64,(229,241)),(216,(467,468))):
        base.append(out(jensen(floor(rho,10**12),V,Q(i[D//2-6],1000)),9))
    d0=jensen(floor(z0,10**14),loc**3,Q(1,20))
    cap0=[Q(1)]
    for _ in range(6):
        cap0=[sum(cap0[j]*v[i-j] for j in range(min(i+1,len(cap0)))) for i in range(D//2+1)]
    upstream=dict(W1=out(w_old,15),M=base,degree_ceiling=upper(sum(cap0)/z**6),
                  deletion=out(d0*z**6),degree_zero=out(d0,13))
    # Lower bound for every one-edge conditional covariance and its tangent energy.
    t=(1-Q(3,2)/R)/R
    lam=floor(1/(root_hi(4*R*R+25)-2))
    assert t>lam and 1-3*t>t
    L=floor(2*lam*(2*t+3*t*lam))
    assert L>low_old
    mix=48+128/b+128/b**2
    mu=b*p/(b+2)
    assert 2*mu>6*b/(3+b*(2*p+Q(2,3)))**2
    F=ceil(16*b+mix-8*b*(mu*p+3/(3+b*(2*p+Q(2,3)))))
    assert 0<F<167
    W=L**2/(L+F/b**2)
    C=ceil(1+F/(2*L*b*b))
    assert C<c_old
    rows=[]
    for V,k in [(64,10 if D==12 else 12),(216,47 if D==12 else 55)]:
        h=hinge(V//2,rho,C,k)
        assert h>Q(base[V==216])
        rows.append(dict(V=V,k=k,ratio=out(h),absolute=out(W*h,16)))
    m=loc**3//2
    floor0=hinge(m,z0,C,k0)
    assert floor0*z**6>Q(upstream['deletion'])
    # Independent amplified void test. The Bernoulli variable carries the z^6 factor.
    tau=2/(1+z0)
    assert tau<z**6
    void=[]
    for Lbox in ([50,52,64] if D==12 else [72,74,96]):
        n=Lbox**3//2
        tail=powers(1-tau*z0,n)[1]
        vfloor=(1-(2*C-1)*tail)*z**6/(n*tau)
        vj=(ln(1/(1-tau*z0))[0]-ln(2*C-1)[1]/n)/ln(1/(1-tau/z**6))[1]
        if vfloor>0:
            assert vj>vfloor
            void.append(dict(side=Lbox,union=out(vfloor),jensen=out(vj)))
    # Bound the cost of omitting the eight faces that touch the six missing edges.
    r=5*b
    M2=1-3*(1-Q(3,2)/r)/r
    delta=3/(3+Q(23,9)*b)
    c=ceil(64*M2*(1-delta/2))
    N=24/b+mix/b**2
    direct=[]
    for l in (14,16,32,loc):
        V=l**3;U=L*(1-Q(4,V))
        assert c/V<L+U
        ratio=pi*(1-c/((2*V-4)*L))**2*U/(U+N)
        direct.append([l,out(ratio,17)])
    assert R<16 and Q(24,25)*(1-Q(3,128))**2>Q(19,20)**2
    return dict(beta=beta,D=D,old=upstream,spatial_p=out(p),lam=out(lam),L=out(L),
                rho=out(rho),F=upper(F),C=upper(C,8),W1=out(W,15),constant=out(pi),hinge=rows,
                deletion=dict(side=loc,k=k0,A0_W1=out(floor0),renormalized=out(z**6*floor0)),
                amplified_void=void,omitted_cost=upper(c),remote=direct)
if __name__=='__main__':
    print(json.dumps([cap('2.299188',12,64,1),cap('2.510363',14,96,2)],indent=2))
