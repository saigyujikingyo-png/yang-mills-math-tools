from itertools import product
from fractions import Fraction as Q
import sympy as s
t,l,p,y,h,b=s.symbols("t l p y h b")
R=1-2*t*y
gen=R**(-16)*s.exp(4*y/R)*(p+((1+4*t*R)**4-1)/4)
z=1+l*(2+12*t)
A2=sum(a*gen.diff(y,j).subs(y,0) for j,a in enumerate([z*z,-z*l,l*l/4]))
f=s.factor((A2-p).subs(p,1))
g=s.factor(A2.subs(p,0)-f)
assert s.expand(A2-p-f-g*(1-p))==0
f,g=[s.cancel(a.subs(l,1/(1+15*t))) for a in [f,g]]
u=t/6
T=1-s.Rational(3,2)*u+s.Rational(3,8)*u**2+u**3/2
v=s.factor(1-3*u*T-T**2)
c=v+s.Rational(6,5)*(18-16*T-2*T**2)*u**2/36+(u-3*u*u)*(2*u-3*u*u+v)/18
K=9/(4*t)
d=3*K/(K*K+3*K+1)
B0=1+(3+12/t)*((4+6/t)*f/3+g)
B1=1+f/c+(3+12/t)*g
B2=1+(f+g*d)*(3+(K-1)*d)/d**2
for fun,M in [(B0,2639),(B1,1681),(B2,533)]:
    num,den=s.cancel((M-fun).subs(t,1/(2+b))).as_numer_denom()
    assert all(a>0 for a in s.Poly(num,b).all_coeffs()+s.Poly(den,b).all_coeffs())
for r in [s.Integer(2),s.Rational('2.299188'),s.Rational('2.510363')]:
    print(r,*(float(fun.subs(t,1/r)) for fun in [B0,B1,B2]))
# Enclose t(7) = z'(7)/z(7) and check both Riccati comparison signs.
a=Z=Q(1)
D=Q(0)
for n in range(1,49):
    a*=Q(49,4*n*(n+1)); Z+=a; D+=2*n*a/7
q=Q(49,4*48*50)
x=Q(1,7)
t0=1-3*x/2+3*x*x/8
assert D/(Z+a*q/(1-q))>t0
assert (D+96*a*q/(7*(1-q)))/Z<t0+x**3/2
r=1-s.Rational(3,2)*h+s.Rational(3,8)*h**2
for T0,eps in [(r,-1),(r+h**3/2,1)]:
    cmp=s.cancel(eps*(-h**2*T0.diff(h)-1+3*h*T0+T0**2)/h**3)
    num,den=s.cancel(cmp.subs(h,1/(7+b))).as_numer_denom()
    assert all(a>0 for a in s.Poly(num,b).all_coeffs()+s.Poly(den,b).all_coeffs())
T0=r+h**3/2
V0=1-3*h*T0-T0**2
slope=s.cancel(((2*T0+3*h)*V0-3*h*h*T0)/h**3)
assert all(a<0 for a in s.Poly(slope.diff(h),h).all_coeffs())
assert slope.subs(h,s.Rational(1,7))>s.Rational(12,5)
for L,m,B in [(12,6,440),(24,12,395)]:
    pts=[v for v in product(range(L),repeat=3) if (v[0]+2*v[1]+3*v[2])%6==0]
    N=len(pts)
    assert N==L**3//6 and sum(all(i%2==0 for i in v) for v in pts)==N//4
    faces=set()
    for x,y,z in pts:
        S={(0,(x+i)%L,(y+j)%L,z) for i,j in [(0,0),(1,0),(-1,0),(0,1),(0,-1)]}
        S|={(1,x,(y+i)%L,(z-j)%L) for i,j in product(range(2),repeat=2)}
        S|={(2,(x+i)%L,y,(z-j)%L) for i,j in product(range(2),repeat=2)}
        assert len(S)==13 and not S&faces
        faces|=S
    print(L,N,float(Q(N,1+B**m)),float(Q(N-4,B**m)))
