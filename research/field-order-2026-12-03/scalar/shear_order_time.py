"""Alternating physical-time test for the upper conditional-order tail, with rational bounds."""
from fractions import Fraction as Q
import json


def exp_bounds(x,terms=88):
    assert 0<=x<terms+1
    a=s=Q(1)
    for j in range(1,terms+1):
        a=a*x/j
        s+=a
    return s,s+a*x/(terms+1)/(1-x/(terms+2))


def rounded(x):
    return float((x*10**12).__ceil__()/10**12)


def slice_cap(beta):
    a,b=exp_bounds(2*Q(beta))
    lo,hi=(a-1)/(a+1),(b-1)/(b+1)
    # 2 max x²(1−x)/(1+x) = 5 sqrt(5)-11 at x=(sqrt(5)-1)/2.
    L,H=Q('0.18033988749894848'),Q('0.18033988749894849')
    assert (L+11)**2<125<(H+11)**2
    e0,e1=exp_bounds(Q(1))
    def test(u,v):
        crit=(1-4*v)/(1+4*v)
        p=Q(1)
        for k in range(1,1000):
            p=p*hi
            if p<crit:
                prev=lo**(k-1)
                assert prev>(1-4*u)/(1+4*u)
                return dict(first=k,cap=rounded(v*(1+p)/(1-p)),
                            preceding_formula_lower=float((u*(1+prev)/(1-prev)*10**10).__floor__()/10**10))
        raise AssertionError
    return dict(d_one=test(L,H),all_d=test(1/(2*e1),1/(2*e0)),universal_K=b.__ceil__())


def matmul(X,Y):
    return [[sum(a*b for a,b in zip(row,col)) for col in zip(*Y)] for row in X]


def transpose(X):
    return list(map(list,zip(*X)))


def plus(X,Y,s=1):
    return [[x+s*y for x,y in zip(a,b)] for a,b in zip(X,Y)]


def lin(X,v):
    return [sum(a*b for a,b in zip(row,v)) for row in X]


def norm(x):
    return sum(v*v for v in x)


def block_check():
    # Two-dimensional components with changing, noncommuting contractions.
    n=6
    I=[[Q(i==j) for j in range(2*n)] for i in range(2*n)]
    cases=0
    for r in (Q(0),Q(1,8),Q(2,3),Q(49,50)):
        R=[[Q(0)]*(2*n) for _ in range(2*n)]
        for i in range(n-1):
            X=([[Q(3,5),Q(-4,5)],[Q(4,5),Q(3,5)]] if i%2==0 else [[Q(0),Q(1,3)],[Q(1),Q(0)]])
            for j in range(2):
                for k in range(2):R[2*i+j][2*i+2+k]=r*X[j][k]
        D=plus(I,R,-1)
        G=U=I
        for _ in range(n-1):
            U=matmul(U,R)
            G=plus(plus(G,U),transpose(U))
        assert matmul(matmul(transpose(D),G),D)==plus(I,matmul(transpose(R),R),-1)
        for j in range(1,14):
            v=[Q((i*7+j*j+3*j*i)%17-8,j) for i in range(2*n)]
            h=lin(D,v)
            assert norm(lin(R,v))<=r*r*norm(v)
            assert sum(a*b for a,b in zip(h,lin(G,h)))>=(1-r)/(1+r)*norm(h)
            cases+=1
    return cases


def fejer():
    count=0
    for n in (2,4,6,12,24):
        for i in range(11):
            t=Q(i,10)
            # Stationary sign process. Formula includes the atom at one.
            direct=sum((-1)**(j+k)*t**abs(j-k) for j in range(n) for k in range(n))/n
            via=(1-t)/(1+t)+2*t*(1-t**n)/(n*(1+t)**2)
            assert direct==via and 0<=via-(1-t)/(1+t)<=Q(1,2*n)
            count+=1
    return count


def universal():
    e,E=exp_bounds(Q(1))
    upper=(e*e+1)/(2*e*(e*e-1))
    assert upper<Q('0.241519343534') and Q(1,4)-upper>Q('0.008480656466')
    return dict(cap=rounded(upper),necessary_middle='>0.008480656466 minus the vanishing low tail',
                exact='coth(1)/(2e)')


if __name__=='__main__':
    print(json.dumps(dict(noncommuting_cases=block_check(),alternating_cases=fejer(),universal=universal(),
                          beta={b:slice_cap(b) for b in ('2.299188','2.510363')}),indent=2))
