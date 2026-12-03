"""Exact fair signs and constants, plus numerical stress tests of the matrix identities."""
from fractions import Fraction as F
from itertools import product
import numpy as np


def signs():
    # Full information before masks is (x,y,t). Wall projection forgets t.
    rows=[]
    for x,y,t,i,j in product((-1,1),(-1,1),(-1,1),(0,1),(0,1)):
        g=x*y
        s=g*(1+F(t,2))
        Q=x+2*y+s
        c=(i+j)*s
        union=F(4,3)*max(i,j)*s
        corrected=union-(s-g)
        optimal=F(4,3)*max(i,j)*g
        values=(c,union,corrected,(i+j)*g,optimal)
        rows.append(((x,y,t,i,j),values,s,g,Q))
    def avg(x):return sum(x,F())/len(x)
    def average(fn):return avg([fn(*v) for v in rows])
    for a in range(5):
        assert average(lambda k,v,s,g,Q:k[0]*v[a])==0
        assert average(lambda k,v,s,g,Q:g*v[a])==1
        for x,y,t,i,j in product((-1,1),(-1,1),(-1,1),(0,1),(0,1)):
            xy=[v[a] for k,v,*_ in rows if k[:3]==(x,y,t)]
            assert avg(xy)==(x*y*(1+F(t,2)) if a<2 else x*y)
            b=[v[a] for k,v,*_ in rows if k[3:]==(i,j) and (i or x==k[0]) and (j or y==k[1])]
            assert avg(b)==0
    assert average(lambda k,v,s,g,Q:s*s)==F(5,4)
    assert average(lambda k,v,s,g,Q:k[0]*Q)==1
    assert average(lambda k,v,s,g,Q:k[1]*Q)==2
    costs=[average(lambda k,v,s,g,Q:v[a]**2) for a in range(5)]
    assert costs==[F(15,8),F(5,3),F(17,12),F(3,2),F(4,3)]
    print("sign costs",*costs)


def constants():
    for beta,raw,hit in [(F("2.299188"),8084212,10194788),(F("2.510363"),7045225,8884549)]:
        r=F(128,5)/(4+6*beta)**2
        assert r>F(raw,10**8) and r/(1-F(91,200)**2)>F(hit,10**8)
    # Continued fraction for I_2/(r I_1). At each step use positive lower
    # denominators. At level 41 the tail lies in [0,1/82].
    gap=F(1,82)
    for j in range(40,1,-1):gap*=F(14**2,(2*j)**2)
    assert gap<F(1,10**26)
    print("continued fraction analytic truncation bound for r<=14",float(gap))


def matrix_checks():
    from tangent import mat,q
    rng=np.random.default_rng(12032026)
    B=mat(np.eye(4))
    tensor=q(B[:,None]@B[None,:])
    def O(a):return np.einsum("ijk,k->ij",tensor,a)
    def orth():return np.linalg.qr(rng.normal(size=(4,4)))[0]
    def cov():
        a=rng.normal(size=(4,4))
        return np.eye(4)+a@a.T
    worst=0.
    for _ in range(128):
        c,d,k,l=cov(),cov(),cov(),cov()
        A=np.kron(d,k)
        B1=np.kron(c,l)
        inv=np.linalg.inv(np.kron(c,k))
        err=(A+B1)@inv@(A+B1)-(A-B1)@inv@(A-B1)-4*np.kron(d,l)
        assert abs(err).max()<1.e-9
        u,v=orth()[:,0],orth()[:,0]
        a,b=orth(),orth()
        n,m=a[:,0],b[:,0]
        x,y=(u@n)**2,(v@m)**2
        U=np.eye(4)-np.outer(u,u)
        V=np.eye(4)-np.outer(v,v)
        uv=q(mat(u)@mat(v))
        row=np.zeros(3)
        for i,j in product(range(1,4),repeat=2):
            l0,r0=a[:,i],b[:,j]
            P=U@np.outer(l0,r0)@V
            R=U@O(q(mat(l0)@mat(r0)))@V
            row+=np.array([(P*P).sum(),(P*R).sum(),(R*R).sum()])
        ref=np.array([(2+x)*(2+y),3+3*(x+y)+uv@q(mat(u-n*(u@n))@mat(v-m*(v@m))),20+(n@O(uv)@m)**2])
        worst=max(worst,abs(row-ref).max())
        assert row[0]-row[1]**2/row[2]>=16/5-1e-12
    assert worst<1e-11
    print("128 noncommuting and quaternion controls, maximum orientation error",worst)


def run():
    signs()
    constants()
    matrix_checks()


if __name__=="__main__":run()
