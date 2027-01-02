"""Finite test with stacks of positive two-state transfers, not Wilson samples."""
from itertools import product
from math import log, log1p, tanh, exp, expm1, cosh, prod, inf, isclose

def g(t,b):
    return 0.0 if t==inf else log1p(tanh(b)**t)/t

# Four independent systems of straight Ising rings, normalized spin prior.
def p(L,b):
    return 4*(log(cosh(b))-b)+sum(g(t,b) for t in L)

def z(L,b):
    return prod(L)*p(L,b)

def d(L,b):
    u=tanh(b)
    return 4*(1-u)-sum(u**(t-1)*(1-u*u)/(1+u**t) for t in L)

def cube(r,b):
    return 16*z((r,)*4,b)-z((2*r,)*4,b)

def A(j,L,b):
    return 2*j**4*(g(j,b)-g(2*j,b))

def pos(a):
    return sum(max(y-x,0) for x,y in zip(a,a[1:]))

def grid(r,R,rows):
    lo=hi=0.
    for (a,u,v),(b,x,y) in zip(rows,rows[1:]):
        assert b>a and x[0]<=u[1] and y[0]<=v[1]
        lo+=(b-a)*(y[0]-u[1])
        hi+=(b-a)*(v[1]-x[0])
    return lo*R**4,hi*R**4

def check():
    count=0
    for r,b in product([4,5,9,12],[.6,1.5,2.5,3.5]):
        R=2*r
        c=cube(r,b)
        K=r**4*4*g(r,b)
        tol=1e-7
        assert c/16-tol<=K<=c+tol
        for k in range(1,5):
            f=lambda t:p((t,)*k+(r+1,)*(4-k),b)
            assert f(R)<=.5**k*f(inf)+(1-.5**k)*f(r)+tol
            assert f(r)-f(inf)<=2**k*(f(r)-f(R))+tol
        logs=[z((R,)*i+(r,)*(4-i),b) for i in range(5)]
        costs=[2*x-y for x,y in zip(logs,logs[1:])]
        assert min(costs)>=-tol and isclose(sum(2**(3-i)*u for i,u in enumerate(costs)),c,abs_tol=tol)
        V=r**3
        F=r*V*g(r,b)
        assert F<=costs[0]+tol<=2*K+2*tol
        assert costs[0]+costs[1]<=4*r**4*c/R**4+tol
        e=-log(tanh(b))
        assert log(1+V)<=r*e+F+tol
        assert log(V)<=r*e+K+log(-expm1(-K))+tol
        rows=[]
        for i in range(1025):
            x=b*i/1024
            y,w=[d((t,)*4,x) for t in (r,R)]
            rows.append((x,(y,y),(w,w)))
        lo,hi=grid(r,R,rows)
        assert lo-tol<=c<=hi+tol
        count+=1
    print("four-axis positive transfers and signed pressure integration",count)
    for b in [1.,2.,3.,4.]:
        for M in range(1,9):
            J=4*2**M
            L=(J,2*J,3*J)
            X=[]; al=[]; W=0.
            for i in range(M+1):
                j=4*2**i
                H=(1+M-i)**2
                h=j*H
                # Evaluate differences analytically before subtracting large constants.
                K=j**4*4*g(j,b)
                W+=16*j**4*4*(g(j,b)-g(2*j,b))/H
                x=j**4*(g(j,b)-g(h,b))
                y=j**4*g(j,b)
                assert abs(x-y)<=4*K/H+1e-11
                X.append(x); al.append(A(j,L,b))
                for h0 in [j,2*j]:
                    if h0>J:
                        continue
                    bh=3*(g(h0,b)-g(2*h0,b))
                    drop=3*g(h0,b)-sum(g(t,b) for t in L)
                    assert -1e-12<=drop<=8*bh+1e-12
                    assert abs(A(j,(h0,)*3,b)-al[-1])<=16*j**4*bh+1e-12
            U=[2*x-y/8 for x,y in zip(X,X[1:]+[0])]
            assert pos(U)<=2*pos(X)+(pos(X)+X[0])/8+1e-10
            assert 15*pos(X)/16<=pos(U)/2+1e-10
            assert abs(pos(U)-pos(al))<=60*W+1e-10
    # Coupled lengths: independent two-state factors on each coordinate plane.
    def p2(t,L):
        a=(t,)+L
        return sum(g(x*y,3.4) for i,x in enumerate(a) for y in a[:i])
    for j,h in product([4,8,16],[16,32]):
        L=(41,52,63)
        drop=lambda t:p2(t,(h,)*3)-p2(t,L)
        B=lambda t:p2(t,(h,)*3)-p2(t,(2*h,)*3)
        diff=2*j**4*(drop(j)-drop(2*j))
        assert -16*j**4*B(2*j)-1e-10<=diff<=16*j**4*B(j)+1e-10
        assert abs(diff)<=6*(j/h)*j**4*p2(j,(j,)*3)+1e-10
    print("VA2 chains 32, coupled VA1 comparisons 6")
if __name__=="__main__":
    check()
