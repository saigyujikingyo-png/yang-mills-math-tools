"""Additional yes/no witnesses for the last filter in SLIT, plus two controls.

Requires verify.py in this folder. No reads of the original manuscript or its
checker. All comparisons for the slit method are exact rationals.
"""
from fractions import Fraction as Q
from math import sin, pi, sqrt, log, expm1
import verify as v

def upper_f(v0,g):
    tl,th,_,_=v.CONSTANTS
    zl,zh,_=v.filter_point(v0,g)
    sl,_=v.root(v0)
    arcsin=sl*v.series(v0,Q(1,2),2)[0]
    return 4*th*g**3*zh/sl-2*arcsin/v.HIGH_PI

def prices(rho,g):
    p=rho+Q('.00001')
    b=3-rho-Q('.00002')
    b2=b-1
    assert 2*v.QMIN-p>b2 and 3*v.QMIN-p>b
    assert Q('.99')*b2>Q('.6') and Q('.3333')*b>Q('.6')
    hp=Q('24.99999')
    assert 10*b2>Q('7.4') and (Q('7.4')+b2)**2<4*Q('.97')*b2*hp
    assert hp-p+1>Q('7.4')
    for z in (Q('.5'),p):
        assert Q('4.5')**2 *2*z/25 > (z+Q('.005'))**2
    _,thi,Hlo,Hhi=v.CONSTANTS
    s=Hlo/g**3
    upper=4*v.root(3*Hhi,4)[1]/3
    short=v.root(Q(4,3),3)[0]+Q('.75')*s-upper
    long=b*(s+1-upper)-p+1
    assert p<b*s<b*Hhi<3 and g**3*thi<Q('.49')
    assert short>Q('.003') and long>Q('.05')
    return p,b

def yes(rho,g,w):
    p,b=prices(rho,g)
    zl,zh,fl=v.filter_point(w,g)
    # Final filter margins in AUDIT.md, in units of 1e-8.
    m1,m2={Q("1.1824"):(1731,738),Q("1.183"):(19112,7703),Q(71,60):(3433,1226)}[rho]
    assert b*zl-p>Q(m1,10**8) and fl/zh-1>Q(m2,10**8)
    print("positive",rho,"g",float(g),"v",float(w),"b*z-p, f/z-1",float(b*zl-p),float(fl/zh-1))

def no(rho,g,w):
    zl,zh,_=v.filter_point(w,g)
    fh=upper_f(w,g)
    margin={Q("1.18245"):782,Q("1.18331"):3700}[rho]
    assert 1-fh/zl>Q(margin,10**8) and zh<rho/(3-rho)
    print("negative",rho,"g",float(g),"v",float(w),"rho/(3-rho)-z, 1-f/z",float(rho/(3-rho)-zh),float(1-fh/zl))

def extra_row(target):
    g=v.ROWS[-1][-1]
    ell,h,z,r,R,delta=map(Q,('.21','1.728','.6504','.774','.749','.14695'))
    assert v.point_below(ell,g)>h*ell
    zl,zh,fl=v.filter_point(Q('.8345'),g)
    assert z<zl and fl>zh
    cap=min(ell*(h-r),z*(1-r))
    val=v.integral(g,ell,h,z,r,R)
    step=(1+delta)*v.root(r,3)[0]-target
    assert v.B*(1+delta)<3
    print("extra row",float(target),"int, H, delta, step",*map(float,(val,cap,delta,step)))
    assert cap==Q(".1469904") and val>Q(".14777563")
    assert step+target>Q("1.05307217")
    assert min(cap,val)>delta and step>0

def residue_control():
    # Every nonzero residue has weight 1. One exact zero and one nonzero
    # integer multiple of q share the remaining weight at residue zero.
    # Fourier transform = q^3 * 1_(l=0) + 1.
    q=5
    weights={(x,y,z):1 for x in range(q) for y in range(q) for z in range(q)}
    weights[(q,0,0)]=1
    # A residue class is a sum over actual momentum labels.
    r0=sum(w for n,w in weights.items() if all(u%q==0 for u in n))
    tot=sum(weights.values())
    assert r0==2 and tot==q**3+1
    for a in range(q):
        for b in range(q):
            for c in range(q):
                if (a,b,c)==(0,0,0):
                    continue
                counts=[0]*q
                for (x,y,z),w in weights.items():
                    counts[(a*x+b*y+c*z)%q]+=w
                assert counts==[q*q+1]+[q*q]*(q-1)
    # Second model: sum the three coordinate axes with weight one,
    # keeping the origin three times. F(l)=q * number of zero components.
    # It obeys every cubic modular inversion identity, yet D/q^3=1/q^2.
    def axes_fourier(angle):
        return q*angle.count(0)
    for a in range(q):
        for b in range(q):
            for c in range(q):
                angle=(a,b,c)
                for i,d in enumerate(angle):
                    if d==0:
                        continue
                    inv=pow(d,-1,q)
                    partner=tuple(inv if j==i else inv*x%q for j,x in enumerate(angle))
                    assert axes_fourier(partner)==axes_fourier(angle)
    diff=axes_fourier((0,0,0))-axes_fourier((1,0,0))
    assert diff==q and Q(diff,q**3)<1
    print("residue controls exact",tot,r0,Q(tot-1,q**3),Q(q,q**3))

def matching_control():
    # Exact time-product identity at k=4 for a rational squared mass.
    for M2 in (Q(1,4), Q(1), Q(9,4)):
        for k1 in (0,2,4,2):
            for k2 in (0,2,4,2):
                for k3 in (0,2,4,2):
                    x=M2+k1+k2+k3
                    prod=x*(x+2)**2*(x+4)
                    # 2*cosh(2w)=(2*cosh(w))^2-2 and 2*cosh(w)=x+2.
                    assert prod==((x+2)**2-2)**2-4
    # Numerical display only. At t=1 we report just the zero spatial mode.
    def G(beta):
        return beta-sqrt(beta)*sin(pi*sqrt(beta))**2
    h=1.25
    for n in (100,1000,10000,100000):
        z=n*n
        d=n+.5
        shiftA=G(z+h)-z
        shiftB=G(z+d+h)-z
        drift=G(z+d)-z
        S=-log(-expm1(-3**(-drift)))
        print("toy",n,"two shifts, escaped zero-mode term",shiftA,shiftB,S)

def main():
    if not __debug__:
        raise RuntimeError("Do not use -O")
    v.pi_check()
    v.CONSTANTS=v.beta_constants()
    g=v.ROWS[-1][-1]
    yes(Q('1.1824'),g,Q('.83463'))
    no(Q('1.18245'),g,Q('.83465'))
    extra_row(Q('1.053'))
    yes(Q('1.183'),Q('1.053'),Q('.83585'))
    no(Q('1.18331'),Q('1.053'),Q('.836'))
    extra_row(Q('1.05306'))
    yes(Q(71,60),Q('1.05306'),Q('.83616'))
    residue_control()
    matching_control()
    print("PASS")

if __name__=="__main__":
    main()
