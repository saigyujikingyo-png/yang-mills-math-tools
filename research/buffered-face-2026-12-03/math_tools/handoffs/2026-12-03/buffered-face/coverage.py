"""A four-edge conditional bound, inverse-budget examples, and independent exact checks."""
from fractions import Fraction as Q
from math import factorial as fac, comb, isqrt
from itertools import product
import json


def exp_up(x):
    length=64+4*int(x)
    term=s=Q(1)
    for i in range(1,length+1):
        term=term*x/i
        s+=term
    return s+term*x/(length+1)/(1-x/(length+2))


def cuts(beta,n,K,eps,s=2):
    # beta is rational. n is the number of base faces before d_y.
    # K bounds ||g||/||P^(s/2)target||. s >= 2.
    x=5*beta
    assert s in (1,2)
    cost=8*n*exp_up(beta)**(20-4*s)*K**2
    r=Q(1)
    for ell in range(1,1200):
        # Upper bound on I_(ell+1)/I_ell at x, using two levels of recurrence.
        r*=min(Q(1),x/(2*(ell+1)+x*x/(2*(ell+2)+x)))
        rho=Q(ell+2,ell+1)**2*(x/(2*(ell+2)))**4
        if rho>=1:continue
        b=(ell+1)**2*r**4/(1-rho)
        err2=cost*b**s
        if err2<=eps**2:
            a=err2*10**36
            return dict(beta=str(beta),base_faces=n,raw_to_target=K,eps=str(eps),total_buffer=s,
                        sufficient_degree=ell-1,columns=n*(ell-1),
                        norm_error_1e18_upper=isqrt(a.numerator//a.denominator)+1)
    raise ArithmeticError('degree range insufficient')


def compact():
    q=0
    for N in range(51):
        nodes=[j*(j+2) for j in range(N+1)]
        inv=[]
        for j,x in enumerate(nodes):
            p=1
            for y in nodes:
                if x!=y:p*=x-y
            assert 2*(j+1)**2*abs(p)==fac(N-j)*fac(N+j+2)
            inv.append(Q(1,p))
        assert sum(map(abs,inv))==Q(4**N,fac(2*N+1))
        for ell in (N+1,N+2,2*N+3,3*N+5):
            x=ell*(ell+2)
            v=1
            for y in nodes:v*=x-y
            row=[c*(v//(x-y)) for y,c in zip(nodes,inv)]
            assert sum(row)==1
            assert sum(map(abs,row))<=Q(4**N*(ell+1)**(2*N),fac(2*N+1))
            q+=1
    return q


def triangular():
    for j in range(1,65):
        v=j*(j+2)
        d=1
        for l in range(j):d*=v-l*(l+2)
        assert (j+1)*d==fac(2*j+1)
    return 64


def anti(k,x,v):
    # Inverse flat heat on a monomial, evaluated at x.
    return sum(Q(fac(k),fac(a)*fac(k-2*a))*(-v/2)**a*x**(k-2*a)
               for a in range(k//2+1))


def gm(k,v):
    return 0 if k%2 else v**(k//2)*Q(fac(k),2**(k//2)*fac(k//2))


def wick(i,j,X,Y,v):
    # Expand both translated anti-heat factors against one Gaussian.
    lhs=sum(comb(i,a)*comb(j,b)*anti(i-a,Y,v)*anti(j-b,X,v)*gm(a+b,v)
            for a in range(i+1) for b in range(j+1) if (a+b)%2==0)
    rhs=sum(comb(i,a)*comb(j,a)*fac(a)*v**a*Y**(i-a)*X**(j-a)
            for a in range(min(i,j)+1))
    return lhs,rhs


def crossing():
    total=0
    for v in (Q(1,2),Q(1,3),Q(11,37)):
        for X,Y in [(Q(1),Q(-2,3)),(Q(-4,9),Q(3,8)),(Q(0),Q(2,3))]:
            for i,j in product(range(10),repeat=2):
                a,b=wick(i,j,X,Y,v)
                assert a==b
                total+=1
    # Q(X,Y)=X Y^2. Pair Q(Y,X), Q(X,Y) at X=1, Y=2.
    assert 1**2*2**2!=4*1**2*2**2
    return total


def finite_controls():
    # Uniform three-atom source. g fixed. Mixed residual can vanish at one buffer.
    x=[Q(1,4),Q(1,2),Q(3,4)]
    # sum_{i<j} x_i^s x_j^s (x_i-x_j)(g_i-g_j)=0 at s=1.
    g=[Q(0),Q(1),Q(1,3)]
    def calculation(s):
        W=[k**s for k in x]
        avg=lambda a:sum(i*j for i,j in zip(W,a))/sum(W)
        pair=lambda a,b:avg([i*j for i,j in zip(a,b)])-avg(a)*avg(b)
        return pair(x,g)**2/(pair(x,x)*pair(g,g))
    ans=[calculation(k) for k in (0,1,2)]
    assert ans[0]>0 and ans[1]==0 and ans[2]>0
    # Hyperplane a^perp, a_n=1/n. Approximate e_1 by e_1-N e_N.
    rows=[]
    for N in (8,16,32,64,128):
        assert 1-N*Q(1,N)==0
        rows.append([N,str(Q(N*N,2**(N-1)))])
    return dict(three_atom_gain=list(map(str,ans)),relative_squared_error=rows)


def main():
    return dict(compact_rows=compact(),triangular_identities=triangular(),
                Wick_entries=crossing(),controls=finite_controls(),
                half_step_arms=[cuts(Q('2.299188'),n,k,Q(1,10**6),1)
                                for n,k in [(4,1),(6,1),(4,10**4),(6,10**4)]],
                cutoffs=[cuts(Q(b),n,k,Q(1,10**6)) for b,n,k in [
                  ('2.299188',4,1),('2.299188',6,1),('2.299188',36,10**4),
                  ('2.510363',144,10**4),(5,2**20,10**8),(10,2**40,10**16),(50,2**100,10**40)]])

if __name__=='__main__':print(json.dumps(main(),indent=2))
