"""Rational checks for the two-face Wilson estimator, the Gram bounds and a blind model."""
from fractions import Fraction as F
from itertools import product
import json
from math import comb, factorial, isqrt
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
BETA = F(574797,250000)
LAMBDA = F(152495694,268435456)

def bessel_z(x, terms=65):
    value = F(1)
    total = value
    for n in range(1, terms+1):
        value *= x*x / (4*n*(n+1))
        total += value
    ratio = x*x/(4*(terms+1)*(terms+2))
    assert ratio < 1
    return total, total + value*ratio/(1-ratio)

def sqrt_upper(x, places=36):
    den = 10**places
    return F(1+isqrt(x.numerator*den**2//x.denominator),den)

def angle(side):
    v=side**2
    p=F(v-1,2*v)
    x=4*BETA
    # Use short fixed decimal lower/upper enclosures before exponentiating.
    d=10**18
    z0=bessel_z(x)[0]*d
    z1=bessel_z(x/p)[1]*d
    lower=F(z0.numerator//z0.denominator,d)
    upper=F(z1.numerator//z1.denominator+1,d)
    epsilon=lower**(v-2)/upper**(v-1)
    cap=F("8.28e-64") if side==4 else F("7.67e-135")
    assert epsilon>cap
    return cap

def face_error():
    b=[1]
    for n in range(1,8):
        b.append(1+sum(comb(n,k)*b[n-k] for k in range(1,n+1)))
    err=F(1)
    cf=[]
    for j in range(55,0,-1):
        err*=F(36,(j+1)**2)
        if j<=20:cf.append(err)
    d=21*max(cf)
    coeff=[F(1)]
    for n in range(1,7):
        coeff.append(F(1,factorial(n))+sum((2*coeff[n-k]+F(b[n-k],factorial(n-k)))/factorial(k)
                                           for k in range(1,n+1)))
    assert sum(x/F(512)**k for k,x in enumerate(coeff))<512
    table=F(b[7],factorial(7)*512**7)+512*d
    a,bhi=F(0),F(1)
    g=F(1)
    for j in range(55,0,-1):
        a,bhi=12/(2*(j+1)+12*bhi),12/(2*(j+1)+12*a)
        if j<=13:g*=bhi
    assert g<F(1,1500)
    def cap(j):return F(6,5)**j/factorial(j) if j>=0 else F(0)
    def linear(j):return (cap(j-1)+cap(j+1))/2 if j>=0 else F(0)
    def both(j):return cap(j)+linear(j)+(linear(j-1)+linear(j+1))/2+LAMBDA*linear(j)
    total=sum((j+1)*both(j) for j in range(13))
    # For j>=13 every positive coefficient is bounded by 2*(6/5)^(j-2)/(j-2)!.
    assert LAMBDA<1 and F(15*6,14*5*12)<F(1,8)
    tail=g**4*28*cap(11)*F(8,7)
    beta_error=13**5*max(cf)*21
    component=tail+total*4*table*(1+table)**3+beta_error
    assert bessel_z(4*BETA)[0]>1
    s=F(23,5)
    exp_upper=sum(s**j/factorial(j) for j in range(40))+s**40/factorial(40)/(1-s/41)
    assert exp_upper<101 and component<F(1,101)-F(1,102)
    # Both observables have absolute value <2. The shear difference spans a range <2.
    face=3*102*component
    prod=8*6**3*face+4*6**3*face**2
    assert prod<F(1,10**9)
    # The first normalized harmonic of the centered quadratic under the tilted Haar law.
    # Write d_j=(j+1)I_(j+1)/I1. Divide exact moment algebra by the same positive Z.
    lo,hi=F(0),F(1); ratios={}
    for j in range(55,0,-1):
        lo,hi=BETA/(2*(j+1)+BETA*hi),BETA/(2*(j+1)+BETA*lo)
        if j<=3:ratios[j]=(lo,hi)
    result=[]
    for end in (0,1):
        q=F(1); dc=[F(1)]
        for j in range(1,4):
            q*=ratios[j][end]
            dc.append((j+1)*q)
        result.append(dc)
    l,u=result
    # E[u], E[u^2], E[u^3] via characters, U1=2u, U2=4u^2-1, U3=8u^3-4u.
    mean0,mean1=l[1]/2,u[1]/2
    m20,m21=(1+l[2])/4,(1+u[2])/4
    m30,m31=(l[3]+2*l[1])/8,(u[3]+2*u[1])/8
    cov0,cov1=m30-m21*mean1,m31-m20*mean0
    var0,var1=m20-mean1**2,m21-mean0**2
    star0,star1=cov0/var1,cov1/var0
    assert 0<star0<=star1 and max(abs(star0-LAMBDA),abs(star1-LAMBDA))<F(1,2**28)
    return float(prod)

def check_measured(side,report):
    data=report[str(side)]
    f=lambda x:F.from_float(float(x))
    radius=F(410585,100000)
    assert f(data["hotelling_radius"])<=radius+F(1,10**14)
    mu=[f(x) for row in data["response_work"] for x in row]
    cov=[[f(x) for x in a] for a in data["covariance_of_mean"]]
    means,widths=data["gram_means_A_global_cut"],data["gram_widths_A_global_cut"]
    mean=[[f(x) for x in row] for row in means]
    width=[[f(x)+F(1,10**16) for x in row] for row in widths]
    def bounds(k, upper):
        s=1 if upper else -1
        a,b,c=mean[k]; da,db,dc=width[k]
        return sp.Matrix([[a+s*(da+db),b],[b,c+s*(dc+db)]])
    # Exact bound for conditional endpoint corrections, both signs allowed.
    def endpoint(n2,sup,ell):
        h,r,z,y=((8,F(".420"),F(".898"),F(".804")) if side==4
                 else (6,F(".256"),F(".797"),F(".699")))
        tail=lambda k:r**(k//h)*z**(k%h)
        return sqrt_upper(4*y**(2*ell)*n2 +2*sup**2*(z**(2*ell)*tail(2*ell)+tail(4*ell)))
    rad0=F("1.022e-9") if side==4 else F("1.001e-9")
    vol=side**3
    dn=[mean[1][j]+width[1][j] for j in (0,2)]
    an=[mean[0][j]+width[0][j] for j in (0,2)]
    aw=[an[0],(sqrt_upper(an[1])+sqrt_upper(an[0])/256)**2]
    # The common pad covers relative heat-circle, integration and endpoint products.
    n,r,z=(8,F(".420"),F(".898")) if side==4 else (6,F(".256"),F(".797"))
    tail=lambda k:r**(k//n)*z**(k%n)
    vacuum_pad=4*vol*(tail(282)+tail(288))+F(1,10**9)
    ed=[endpoint(x,2*sqrt_upper(F(vol)),96) for x in dn]
    ef=[endpoint(x,2*sqrt_upper(F(vol))*a,96) for x,a in zip(aw,[1,F(75,64)])]
    pads=[[vacuum_pad*c+x*y for y,c in zip(ef,[1,F(75,64)])] for x in ed]
    assert all(pads[i][0]<rad0 and pads[i][1]<rad0*F(75,64) for i in (0,1))
    C=bounds(1,True)
    Cmin=bounds(1,False)-sp.eye(2)*sum(x*x for x in ed)
    kr=F(1064 if side==4 else 1057,1000)
    cap=kr*Cmin-bounds(2,True)
    assert Cmin[0,0]>0 and Cmin.det()>0 and cap[0,0]>0 and cap.det()>0
    results={}
    for name,v,si in (("PM",[1,0],0),("fstar",[F(1,256),1],1)):
        ray=[F(str(x)) for x in data["ends"]["96"]["directions"][name]["cost_direction"]]
        h=[a*b for a in ray for b in v]
        c=sum(a*b for a,b in zip(h,mu))
        var=sum(h[i]*cov[i][j]*h[j] for i in range(4) for j in range(4))
        systematic=sum(abs(h[i])*pads[i//2][i%2] for i in range(4))
        lower=max(0,c-radius*sqrt_upper(var)-systematic-F(1,10**15))
        total=sum(C[i,j]*ray[i]*ray[j] for i in range(2) for j in range(2))
        explain=F(lower**2/(total*an[si]))
        results[name]=float(explain)
        want={4:{"PM":F(".51916"),"fstar":0},6:{"PM":F(".56885"),"fstar":F("3.28e-9")}}[side][name]
        assert explain>=want
        if side==6 and name=="fstar":
            assert 1-want<F(".9999999983601")**2
            assert F(1,6)*F(2,3)*angle(6)*want/kr>F("2.64e-144")
    return results

def blind_model():
    q=lambda r:r/256-11*r*r/64+r**3
    a,b=F(1,64),F(3,64)
    theta=-q(b)/(q(a)-q(b))
    assert 0<theta<1 and theta*q(a)+(1-theta)*q(b)==0
    for side in (4,6):
        # All bits are independent fair signs. Integrated over a missing layer,
        # E[Y | J]=0, also conditionally on the Y-bit at every observed layer.
        norm_x=norm_y=cross=0
        cond={}
        for spins in product((-1,1),repeat=2*side):
            X=spins[:side]; W=spins[side:]
            x=sum(X); y=sum(W)
            for s in X:y*=s
            norm_x+=x*x;norm_y+=y*y;cross+=x*y
            key=X[:3]+W[:3]
            cond[key]=cond.get(key,0)+y
        count=2**(2*side)
        assert norm_x==norm_y==side*count and cross==0 and set(cond.values())=={0}
        assert 1-F(1,256)-2*side*(b-F(1,256))>0 and theta*(1-theta)*(q(a)-q(b))**2>0
    return str(theta)

def rank_one_joint(side, report):
    """An exact rank-one table together with all nine costs and the single-cut Gram."""
    data=report[str(side)]
    R=sp.Rational
    mu=sp.Matrix([y for row in data["response_work"] for y in row]).applyfunc(R)
    cov=sp.Matrix(data["covariance_of_mean"]).applyfunc(R)
    t=R(data["singular"]["kernel_work_slope"])
    B=sp.Matrix([[t,1,0,0],[0,0,t,1]])
    x=cov*B.T*(B*cov*B.T).inv()*B*mu
    assert (x.T*cov.inv()*x)[0]<R(410585,100000)**2
    contact=(mu-x).reshape(2,2)*sp.Matrix([[1,R(1,256)],[0,1]])
    def gram(u):
        a,b,c=map(R,u)
        return sp.Matrix([[a,b],[b,c]])
    A,C,K=map(gram,data["gram_means_A_global_cut"])
    def strictly_positive(m):
        return all(m[:i,:i].det()>0 for i in range(1,m.rows+1))
    assert contact*sp.Matrix([t-R(1,256),1])==sp.zeros(2,1)
    assert strictly_positive(C.row_join(contact).col_join(contact.T.row_join(A)))
    assert strictly_positive(K-C/side)
    # L interchangeable cut residuals can realize K-C/L on their diagonals and
    # -(K-C/L)/(L-1) off diagonal, so they average exactly to zero.
    return True

def translated_ends():
    # Exact L2 test. The full observed end label is rotated with the three central bits.
    labels=list(product((-1,1),repeat=3))
    states=[(e,x) for e in range(3) for x in labels]
    mass=sp.diag(*[8+2*x[e]+x[(e+1)%3]*x[e] for e,x in states])
    u=sp.zeros(24)
    for j,(e,x) in enumerate(states):
        u[j,states.index(((e+1)%3, x[-1:]+x[:-1]))]=1
    assert u.T*mass*u==mass
    avg=(sp.eye(24)+u+u**2)/3; S=(u+u**2)/2
    def project(key):
        groups=[key(*s) for s in states]
        h=sp.Matrix([[int(g==lab) for lab in dict.fromkeys(groups)] for g in groups])
        return h*(h.T*mass*h).inv()*h.T*mass
    pe=project(lambda e,x:e); p0=project(lambda e,x:(e,x[0]))
    raw=sp.Matrix([x[1]*x[2]+(e+1)*x[1]+x[0] for e,x in states])
    base=(sp.eye(24)-pe)*raw
    # T operates on the centered old space. Its extension by zero avoids invariant end directions.
    t=(p0-pe)*S*(p0-pe)
    w=(sp.eye(24)-t).inv()*p0*base
    centered=base+(S-sp.eye(24))*w
    assert p0*centered==sp.zeros(24,1)
    assert avg*centered==(sp.eye(24)-pe)*avg*raw and (p0*base).norm()>0
    # Holding e fixed under translation violates this law's weighted isometry.
    bad=sp.zeros(24)
    for j,(e,x) in enumerate(states):bad[j,states.index((e,x[-1:]+x[:-1]))]=1
    assert bad.T*mass*bad!=mass
    return len(states)

def main():
    report=json.loads((HERE/"report.json").read_text())
    print("two-face product error",face_error())
    print("true ends translated together",translated_ends(),"states; hidden parity mixture",blind_model())
    for side in (4,6):
        assert rank_one_joint(side,report)
        print(side,"one-layout area minorant",float(angle(side)),"checked explained fractions",
              check_measured(side,report))

if __name__=="__main__":main()
