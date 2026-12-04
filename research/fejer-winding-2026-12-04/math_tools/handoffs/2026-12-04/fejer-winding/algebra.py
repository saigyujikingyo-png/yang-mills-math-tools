"""Exact scalar, polynomial, and finite reversible-bridge checks."""
from fractions import Fraction as F
from math import comb, isqrt
import sympy as sy

X = sy.Symbol("x")
ALPHA = F(41,11664)

def cost(a,c):
    return 48*a + 6*(2*c + a*a) + 3*a*c + c*c

def additive_coeffs(n):
    # B(x)=2x/(1+x), anchored Chebyshev residual d(-1)=1.
    d = sy.chebyshevt(n,1-2*X) / sy.chebyshevt(n,3)
    quo, rem = sy.div(2*X*(1-d),1+X,X)
    assert rem == 0
    return [F(quo.expand().coeff(X,j)) for j in range(n+1)]

def floorlog10(q):
    n,d = q.numerator,q.denominator
    i = int((n.bit_length()-d.bit_length())*.30103)
    while F(10)**i > q:
        i -= 1
    while F(10)**(i+1) <= q:
        i += 1
    return i

def cheb_pair(n):
    if n == 0:
        return 1,3
    a,b = cheb_pair(n//2)
    return (2*a*b-3,2*b*b-1) if n%2 else (2*a*a-1,2*a*b-3)

def ceil_sqrt(q):
    k=isqrt(q.numerator//q.denominator)
    return k if k*k==q else k+1

def filter_tests():
    u=X
    a,c=8*(1-2*u),32+48*u+96*u**2
    az,cz=4*(1-2*u),8-8*u+16*u**2
    budget=2*(cost(a,c)+cost(az,cz))
    assert sy.expand(15040-budget-128*(1-2*u)*(74*u**3+68*u**2+131*u+63))==0
    for j,M,t in [(2,6,F(4,7)),(3,24,F(2,3)),(4,118,F(8,11))]:
        assert (j/t/F(1957,720))**(2*j) < M*M*(1-t)**3
    n=ceil_sqrt(12*15040/ALPHA)
    assert n==7166 and ceil_sqrt(12*52900/ALPHA)==13439
    for n0 in range(2,7):
        K=sy.div(1-sy.chebyshevt(n0,1-2*X),2*n0*n0*X,X)[0]
        y=1-(1-X)*K
        v0=F(cheb_pair(n0)[0]-1,n0*n0)-1
        for k in range(1,5):
            d=3*k//2
            poly=sy.Poly(sum(comb(d,i)*y**i*(1-y)**(d-i) for i in range(k,d+1)),X)
            assert poly.degree()<=n0*d and all(poly.nth(i)==0 for i in range(k))
            explicit=sum(comb(d,l)*comb(l-1,k-1)*v0**l for l in range(k,d+1))
            assert sum(abs(c) for c in poly.all_coeffs())==explicit
    t=cheb_pair(n)[0]
    v=F(t-1,n*n)-1
    return {"inverse_budget":15040,"n_inherited_J":13439,"n":n,"support_factor":3*n//2,
            "relative_fraction":str(ALPHA/(4*236)),"improvement":str(ALPHA*2239488/(4*236)),
            "coefficient_log10_floor_k1":floorlog10(v),
            "coefficient_log10_floor_k2":floorlog10(3*v*v+2*v**3)}

def endpoint_tests():
    S=sy.Rational
    # Three unequally moving states. Reflection interchanges the true endpoints.
    P=sy.Matrix([[S(3,4),S(1,6),S(1,12)],[S(1,6),S(1,2),S(1,3)],
                 [S(1,12),S(1,3),S(7,12)]])
    assert P.is_positive_definite and P*sy.ones(3,1)==sy.ones(3,1)
    f,g=sy.Matrix([2,-3,1]),sy.Matrix([1,-1,0])
    gp=P**2
    B=2*gp*(sy.eye(3)+gp).inv()
    examples=[]
    for sign in [-1,1]:
        h=sign*g
        u=(sy.eye(3)+gp).inv()*P*h
        true=add=variance=0
        for i in range(3):
            for j in range(3):
                p=gp[i,j]/3
                ff=sum(P[i,k]*P[k,j]*f[k] for k in range(3))/gp[i,j]
                hh=sum(P[i,k]*P[k,j]*h[k] for k in range(3))/gp[i,j]
                true+=p*ff*hh
                add+=p*ff*(u[i]+u[j])
                variance+=p*(hh-u[i]-u[j])**2
        assert add==(f.T*B*h)[0]/3 and variance>0 and (true-add)**2<=(f.dot(f)/3)*variance
        examples.append(str(true-add))
    assert F(examples[0])*F(examples[1])<0
    for n in range(1,13):
        coeff=additive_coeffs(n)
        t=cheb_pair(n)[0]
        deriv=int(sy.diff(sy.chebyshevt(n,X),X).subs(X,3))
        assert sum(map(abs,coeff))==F(4*deriv,t)
        for k in range(65):
            x=F(k,64)
            p=sum(v*x**j for j,v in enumerate(coeff))
            exact=2*x/(1+x)
            assert abs(exact-p)<=exact/t
    return {"nonadditive_signed_cross_fixture":examples,"degree5":list(map(str,additive_coeffs(5))),
            "denominator5":cheb_pair(5)[0],"absolute_coeff_cost5":str(sum(map(abs,additive_coeffs(5))))}

def long_endpoint():
    # Exact same four-box .017 event; rational rounded sides.
    A=F(5516,10**9)
    c=F(37199,10**9)
    gamma=F(2,3)*F(828,10**66)
    sqrtA=F(234862,10**8)
    assert sqrtA*sqrtA >= A
    result={}
    for ell in range(4,97):
        S=F(42,100)**(2*ell//8)*F(898,1000)**(2*ell%8)
        u=c-8*S*12*sqrtA
        result[ell]=gamma*max(F(0),u)**2/(144*A)
    return {"first_positive":next(i for i,v in result.items() if v>0),
            "first_above_old_target":next(i for i,v in result.items() if v>F(799,10**72)),
            "lower":{str(i):float(result[i]) for i in [40,41,44,48,52,96]}}

def joint_checks():
    R=sy.Rational
    base=sy.Matrix([[R(3,4),R(1,6),R(1,12)],[R(1,6),R(1,2),R(1,3)],
                    [R(1,12),R(1,3),R(7,12)]])
    checks=0
    for a in (R(1,4),R(2,3),R(5,6)):
        kernel=a*base+(1-a)*sy.eye(3)
        for ell in (1,2,3,6,12):
            arm=kernel**ell
            D=arm**2
            S=sy.trace(D)-1
            for g,f in ((sy.Matrix([1,-1,0]),sy.Matrix([2,-3,1])),
                        (sy.Matrix([5,-6,1]),sy.Matrix([0,1,-1]))):
                trial=(sy.eye(3)+D).inv()*arm*g
                v=joint=mean2=fullvar=scan=0
                retain=R(5,8)**4
                for i,j in ((i,j) for i in range(3) for j in range(3)):
                    weight=D[i,j]/3
                    nu=[arm[i,k]*arm[k,j]/D[i,j] for k in range(3)]
                    mg=sum(q*x for q,x in zip(nu,g))
                    mf=sum(q*x for q,x in zip(nu,f))
                    joint+=weight*mg*mf
                    v+=weight*(mg-trial[i]-trial[j])**2
                    mean2+=weight*mg**2
                    fullvar+=weight*sum(q*(x-mg)**2 for q,x in zip(nu,g))
                    scan+=weight*sum(q*(mg+retain*(x-mg))**2 for q,x in zip(nu,g))
                sup=max(map(abs,g))
                assert v<=36*S*S*sup**2
                assert joint**2<=64*S*S*(f.dot(f)/3)*sup**2
                assert scan-mean2==retain**2*fullvar and scan>=mean2
                checks+=1
    return checks
