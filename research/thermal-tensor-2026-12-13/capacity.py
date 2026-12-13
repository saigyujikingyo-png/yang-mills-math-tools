"""Exact checks for tagged signs, full covariance, and the overlap argument."""
import json
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import product

SIGNS=(-1,1)


@lru_cache(None)
def logbox(x):
    """Rational inward and outward natural-log estimates."""
    x=F(x)
    assert x>0
    if x<1:
        lo,hi=logbox(1/x)
        return -hi,-lo
    if x>2:
        k=x.numerator.bit_length()-x.denominator.bit_length()
        if x<1<<k:
            k-=1
        a,b=logbox(2)
        c,d=logbox(x/(1<<k))
        return k*a+c,k*b+d
    z=(x-1)/(x+1)
    r=z*z
    y=z
    lo=F(0)
    for j in range(17):
        lo+=2*y/(2*j+1)
        y*=r
    return lo,lo+2*y/(35*(1-r))


def signs():
    # Real eigen-expansion using columns of a normalized four-by-four Hadamard.
    counts=0
    for values in product((F(0),F(1,64),F(1,16)),repeat=4):
        signs=[[F((-1)**bin(i&k).count("1"),2) for k in range(4)] for i in range(4)]
        pi=[F(1,15),F(2,15),F(4,15),F(8,15)]
        for i,j in product(range(4),repeat=2):
            bij=sum(w*signs[i][k]*signs[j][k] for k,w in enumerate(values))
            mass=0
            for x,y in product(SIGNS,repeat=2):
                v=1-sum(values)
                for k,w in enumerate(values):
                    v+=sum(w/2*(1+s*x*signs[i][k])*(1+s*y*signs[j][k]) for s in SIGNS)
                assert v==1+x*y*bij and v>=0
                mass+=pi[i]*pi[j]*v/4
                counts+=1
            assert mass==pi[i]*pi[j]
    return counts


def covariance():
    count=strict=0
    for n in (2,3,4,5):
        pi=[F(2*(i+1),n*(n+1)) for i in range(n)]
        for seed in range(9):
            h=[[F(s*(((i+5)*(w+1)+seed)%13-6),12) for i in range(n)]
               for s,w in product(SIGNS,range(4))]
            for width in (1,2,4,8):
                groups=[h[r:r+width] for r in range(0,8,width)]
                rows=[tuple(sum(c)/width for c in zip(*g)) for g in groups]
                a=[row for row in rows for z in range(width)]
                e=[[u-v for u,v in zip(f,b)] for f,b in zip(h,a)]
                B=lambda d,i,j:sum(r[i]*r[j] for r in d)/len(d)
                lhs=rhs=partial=0
                for i,j in product(range(n),repeat=2):
                    b,b0,v=B(h,i,j),B(a,i,j),B(e,i,j)
                    assert v==b-b0
                    delta=pi[i]*pi[j]*v*v
                    lhs+=delta
                    X=sum(F(1,4)*(x*y*v)**2/(1+x*y*b) for x,y in product(SIGNS,repeat=2))
                    assert X==v*v/(1-b*b) and X<=F(4,3)*v*v
                    for g,row in zip(groups,rows):
                        A,D=row[i],row[j]
                        z=B(g,i,j)-A*D
                        den=(1-A*A)*(1-D*D)
                        check=sum(F(1,4)*z*z/((1+x*A)*(1+y*D))
                                  for x,y in product(SIGNS,repeat=2))
                        assert check==z*z/den and check<=F(16,9)*z*z
                        partial+=pi[i]*pi[j]*z*z/len(groups)
                for r,t in product(e,repeat=2):
                    rhs+=sum(u*v*p for u,v,p in zip(r,t,pi))**2/64
                assert lhs==rhs and partial>=lhs
                strict+=partial>lhs
                count+=1
    assert strict>0
    return dict(joint=count,conditional_square_strict=strict)


def linear_form(*items):
    out=defaultdict(F)
    for w,a in items:
        for p,v in a.items():
            out[p]+=w*v
    return {k:v for k,v in out.items() if v}


@lru_cache(None)
def factors(n):
    assert n>0
    d=defaultdict(int)
    p=2
    while p*p<=n:
        while n%p==0:
            d[p]+=1
            n//=p
        p+=1
    if n>1:
        d[n]+=1
    return dict(d)


def log_form(x):
    return linear_form((1,factors(x.numerator)),(-1,factors(x.denominator)))


def box(a):
    bounds=[F(0),F(0)]
    for p,v in a.items():
        b=logbox(p)
        for i in (0,1):
            bounds[i]+=v*b[i if v>0 else 1-i]
    return bounds


def ent(rows,cols):
    marginal=defaultdict(F)
    for z,p in rows:
        marginal[tuple(z[i] for i in cols)]+=p
    return linear_form(*[(-p,log_form(p)) for p in marginal.values() if p])


def conditional(rows,cols,given):
    return linear_form((1,ent(rows,cols+given)),(-1,ent(rows,given)))


def chain():
    # Log-linear identities are checked as vectors of rational prime coefficients.
    total=strict=0
    for seed in range(1,9):
        for N in (2,3):
            weights=[(w,1+((seed*int(''.join(str((x+1)//2) for x in w),2)+sum(w)**2)%13))
                     for w in product(SIGNS,repeat=1+2*N)]
            den=sum(w for z,w in weights)
            law=[(z,F(w,den)) for z,w in weights]
            x=tuple(range(1,1+2*N,2))
            y=tuple(range(2,1+2*N,2))
            j=(0,)
            qp=F(seed,32)
            ell=linear_form(*[(-p,log_form((1+qp*z[u]*z[v])/4))
                              for z,p in law for u,v in zip(x,y)])
            a=linear_form((1,ent(law,x+y)),(-1,conditional(law,x+y,j)))
            b=linear_form((1,ell),(-1,ent(law,x+y)))
            c=linear_form((1,conditional(law,x,j)),(1,conditional(law,y,j)),
                          (-1,conditional(law,x+y,j)))
            # Z_I followed by I,J and the two-sided prefix. Missing entries use 0.
            one=[((z[x[i]],z[y[i]],i,z[0])+z[1:1+2*i]+(0,)*(2*(N-i-1)),p/N)
                 for z,p in law for i in range(N)]
            jj=tuple(range(2,2*N+2))
            a1=linear_form((1,ent(one,(0,1))),(-1,conditional(one,(0,1),jj)))
            b1=linear_form((F(1,N),ell),(-1,ent(one,(0,1))))
            c1=linear_form((1,conditional(one,(0,),jj)),(1,conditional(one,(1,),jj)),
                           (-1,conditional(one,(0,1),jj)))
            assert not linear_form((1,a),(1,b),(-N,a1),(-N,b1))
            for t,v in ((b,b1),(c,c1)):
                diff=linear_form((1,t),(-N,v))
                if diff:
                    assert box(diff)[0]>0
                    strict+=1
            total+=1
    return dict(joint_laws=total,strict_steps=strict)


def binary():
    count=0
    for k in range(1,33):
        root=F(k,64)
        q=root*root
        def d(x):
            return linear_form(((1+x)/2,log_form(1+x)),((1-x)/2,log_form(1-x)))
        W=linear_form((2,d(root)),(-1,d(q)))
        A=linear_form((1/(2*root),log_form((1+root)/(1-root))))
        B=linear_form((F(1,2),log_form((1+q)/(1-q))))
        assert box(W)[0]>F(3,4)*q and box(W)[1]<2*q
        assert 0<box(B)[1]<box(A)[0]<=box(A)[1]<F(4,3)
        for s,t in product(SIGNS,repeat=2):
            assert sum((1+j*root*s)*(1+j*root*t)/8 for j in SIGNS)==(1+q*s*t)/4
        count+=1
    return count


def main():
    return dict(sign_law_cells=signs(),residual=covariance(),overlap=chain(),
                wyner_binary=binary(),log_mode="rational prime coefficients, 17 terms plus geometric tail")


if __name__=="__main__":
    print(json.dumps(main(),indent=2))
