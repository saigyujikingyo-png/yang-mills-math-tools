"""Exact angular moment and signed alternatives checks, and Abelian red controls."""
import json
from fractions import Fraction as F
from math import factorial

def rise(x,k):
    a=1
    for i in range(k):
        a*=x+i
    return a

def moment(i,j):
    # E[X0^i X1^j] for X uniform on the unit 3-sphere.
    if i%2 or j%2:
        return F(0)
    return rise(F(1,2),i//2)*rise(F(1,2),j//2)/rise(2,(i+j)//2)

def coeff(k,j=0,i=0):
    return moment(k+i,j)/factorial(k) if k>=0 else F(0)

def currents():
    count=0
    for n in range(81):
        a2=coeff(n-1,i=1)
        a4=coeff(n-2)-4*a2
        assert coeff(n-2,j=2)==a2
        assert coeff(n-4,j=4)==3*a4
        assert -coeff(n-3,j=2,i=1)==-a4
        assert coeff(n-2,i=2)==a4+a2
        assert a4>=0 and a2>=0
        for diag in [(2,1,4),(1,0,-1),(1,1,1),(0,0,1),(-3,4,0)]:
            exact=2*a4*sum(u*u for u in diag)+a2*sum(diag)**2
            cap=(2*coeff(n-2)-5*a2)*sum(u*u for u in diag)
            assert 0<=exact<=cap
            count+=1
    return count

def budgets():
    # q*d=2^(-4m). Use L=2 sqrt(l) 2^m in (A1).
    count=0
    for m in range(1,17):
        for r in range(7):
            q=2**r
            d=F(1,2**(4*m+r))
            for j in range(-18,18):
                root=F(2)**j
                ell=root**2
                L=2*root*2**m
                h=F(1,2**(2*m))
                assert q*d==h*h
                assert min(F(1),ell,d+2*ell/L+L*h)<=4*root/2**m
                count+=1
    return count

def marker():
    generators=[[1,0,0],[0,1,0],[0,0,1],[3,4,0],[0,-2,2]]
    def bracket(x,y):
        return [2*(x[(i+1)%3]*y[(i+2)%3]-x[(i+2)%3]*y[(i+1)%3]) for i in range(3)]
    def square(z):
        return sum(i*i for i in z)
    cases=0
    for x in generators:
        for y in generators:
            assert all(z==0 for z in bracket([x[0],0,0],[y[0],0,0]))
            assert square(bracket(x,y))==4*(square(x)*square(y)-sum(a*b for a,b in zip(x,y))**2)
            cases+=1
    # Unlike a forward difference, the centred difference changes sign under reflection.
    # Average forward differences at j and j-1 to centre at site j.
    for k in range(2,39):
        s=[j*j+3*j+1 for j in range(k)]
        d=[s[(j+1)%k]-s[j] for j in range(k)]
        assert all(d[j]+d[j-1]==s[(j+1)%k]-s[j-1] for j in range(k))
    return cases

if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    print(json.dumps(dict(taylor_rows=currents(),signed_prices=budgets(),
                          lie_markers=marker()),indent=2))
