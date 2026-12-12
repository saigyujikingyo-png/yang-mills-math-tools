"""Exact identities for the fixed momentum formulas. Run without -O."""
from itertools import combinations
import sympy as s


def algebra():
    num = s.Integer
    a,b,c,r,C,R = s.symbols("a b c r C R", positive=True)
    x = a,b,r-a-b
    g = 1/s.sqrt(r*(r+4))
    gp, gpp = g.diff(r), g.diff(r,2)
    cs = [1-h/2 for h in x]
    ss = [h*(1-h/4) for h in x]
    M = [(1-h/r)*(num(1)/12+(1-h/4)/r) for h in x]
    A = [(C/12-R/2)*(r-x[i])*g+C*(r+2)*g*(M[i]/2-4*ss[i]*g**4)
         for i in range(3)]
    def zero(expr):
        assert s.cancel(expr/g)==0
    result = 0
    for i,j in combinations(range(3),2):
        w,v=x[i]+x[j],x[i]*x[j]
        sigma,tau=ss[i]+ss[j],ss[i]*cs[j]+ss[j]*cs[i]
        # REDUCE (3), kinetic term excludes the constant on the full grid.
        z=C*(gp*cs[i]*cs[j]/6+gpp*tau/3)-g*(R*w+C*(cs[i]+cs[j]))/4
        z+=C*gp*(-sigma/4+(4-x[i])*(4-x[j])/8)+C*g*(M[i]+M[j])
        z-=C*((cs[i]+cs[j])*g/r+2*sigma*(gp/r-g/r**2))/2
        term=A[i]+A[j]+2*z
        # PAIR (1160), then the strictly integrable form (1162).
        J=(r+2)*g/4+(4-w/2)*g/r+gp*(8-7*w/6+v/3+4*g**2*sigma)+2*gpp*tau/3
        Js=(r+2)*g/4-4*r*g**3+((2*r+1)*w-(r+2)*v)*g**3/3
        Js+=num(4)/3*(r*(r+1)*sigma-(r*r+4*r+6)*v*(1-w/8))*g**5
        zero(term+R*r*g-C*(J-11*gp/3))
        zero(J-Js)
        result+=term/3
    u=4*g**3/9+g/18
    div=sum((cs[i]*gp+2*ss[i]*gpp)*(sum(cs)-cs[i])/9+cs[i]*u+
            2*ss[i]*u.diff(r) for i in range(3))
    zero(result+R*r*g-C*(div+(r/4+num(13)/18)*g-14*r*g**3/3-11*gp/3))
    zero((g+r*gp)/2-r*g**3)
    print('REDUCE and PAIR, all three pairs and two derivative identities verified')


def weights():
    nodes = [1,2,3,4]
    weights = s.Matrix([[s.Rational(1,i**k) for i in nodes] for k in range(1,5)])
    assert weights.inv()[:,3] == s.Matrix([4,-96,324,-256])
    print('bare scales', list(weights.inv()[:,3]))


if __name__ == "__main__":
    assert __debug__
    algebra()
    weights()
