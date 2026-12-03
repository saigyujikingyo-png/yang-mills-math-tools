"""Exact projection by two positive rays and long-circle swap critics."""
from fractions import Fraction as F
from itertools import product
import json,random
from math import sqrt

def dot(x,y):return sum(u*v for u,v in zip(x,y))
def norm(x):return dot(x,x)
def det(a,b):return norm(a)*norm(b)-dot(a,b)**2

def project(seed):
    r=random.Random(seed)
    def v():return [F(r.randrange(1,20)) for _ in range(5)]
    a,b,x=v(),v(),v()
    k=det(a,b)
    if k==0:raise AssertionError('singular input')
    lam=(dot(a,x)*norm(b)-dot(a,b)*dot(b,x))/k
    mu=(dot(b,x)*norm(a)-dot(a,b)*dot(a,x))/k
    u=[i+max(0,-lam)*j+max(0,-mu)*h for i,j,h in zip(x,a,b)]
    z=[max(0,lam)*j+max(0,mu)*h for j,h in zip(a,b)]
    e=[i-lam*j-mu*h for i,j,h in zip(x,a,b)]
    assert norm(z)>0 and dot(e,a)==dot(e,b)==0 and dot(u,z)==norm(z)
    assert det(u,z)/norm(z)==norm(e)
    l,g=(F(r.randrange(6),3) for _ in range(2))
    t=[i+l*j+g*h for i,j,h in zip(x,a,b)]
    assert det(t,a)/norm(a)>=norm(e)
    return min(lam,mu)<0

def upper(seed):
    r=random.Random(156+seed)
    n=3+seed%3
    # M is a symmetric, positive-entry positive definite half kernel.
    K=[[F(0)]*n for i in range(n)]
    for i in range(n):
        for j in range(i):
            K[i][j]=K[j][i]=F(r.randrange(1,6))
        K[i][i]=F(7*n)
    Z=sum(norm(v) for v in K)
    truth=sum(dot(x,y)**2 for x in K for y in K)/Z**2
    cap=F(1+seed%8)
    def row(weights):
        plain=clipped=0
        for i,j,k,l in product(range(n),repeat=4):
            a=K[i][j]*K[k][l];b=K[i][l]*K[k][j]
            z=weights[i][l]*weights[k][j]/(weights[i][j]*weights[k][l])
            t=min(cap,max(1/cap,z))
            plain+=a*a*z
            clipped+=a*a*t
            assert a*a*t+b*b/t>=2*a*b
        return plain/Z**2,clipped/Z**2
    exact,truncated=row(K)
    assert exact==truth and truth<=truncated<=truth+1/cap
    assert row([[F(r.randrange(1,12)) for j in range(n)] for i in range(n)])[1]>=truth
    # Same labels: coarsen both ends, fit the scalar swap critic on the label table.
    M=[[sum(K[i][j]**2 for i in range(n) for j in range(n) if i%2==u and j%2==v)/Z
        for v in range(2)] for u in range(2)]
    C=[[sqrt(y) for y in x] for x in M]
    coarse=sum(dot(x,y)**2 for x in C for y in C)
    fitted=sum(M[i][j]*M[k][l]*C[i][l]*C[k][j]/(C[i][j]*C[k][l])
               for i,j,k,l in product(range(2),repeat=4))
    assert float(truth)<=coarse+1e-12 and abs(fitted-coarse)<1e-12
    return n**4

def run():
    a,b,x=[2,1,1],[1,2,1],[7,2,3]
    assert x==[4*i-j for i,j in zip(a,b)]
    assert F(det(x,a),norm(a)*norm(x))==F(11,372)
    assert dot(x,b)*norm(a)-dot(x,a)*dot(a,b)<0
    return dict(projections=256,negative_optima=sum(project(i) for i in range(256)),
                swap_tables=48,ordered_pairs=sum(upper(i) for i in range(48)),
                cone_residual='11/372',signed_residual='0',long_wilson_upper=None)
if __name__=='__main__':print(json.dumps(run(),indent=2))
