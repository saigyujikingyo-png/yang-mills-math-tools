"""Projective plane support counts and trace bounds for (65)."""
from fractions import Fraction as F
from math import isqrt
from itertools import product
import json

S=10**15


def finite(q,p):
    def mul(x,y):
        w=0
        while y:
            if y&1: w^=x
            y>>=1
            x<<=1
            if x>=q: x^=p
        return w
    a=range(q)
    b=[[mul(i,j) for i in a] for j in a]
    assert all(set(row[1:])==set(range(1,q)) for row in b[1:])
    d=isqrt(q)
    assert d*d==q
    m=q+1+d
    pts=[(1,i,j) for i in a for j in a]+[(0,1,i) for i in a]+[(0,0,1)]
    N=q*q+q+1
    assert len(pts)==N
    rows=[{t for t,(u,v,w) in enumerate(pts) if b[x][u]^b[y][v]^b[z][w]==0}
          for x,y,z in pts]
    assert all(len(s)==q+1 for s in rows)
    loops=sum(i in r for i,r in enumerate(rows))
    modified=[r|{i} for i,r in enumerate(rows)]
    count=0
    min_w=0
    for x,row in enumerate(rows):
        assert all(x in rows[j] for j in row)
        # X squared. Every other point occurs once.
        seen=set()
        for z in row:
            assert seen.isdisjoint(rows[z]-{x})
            seen.update(rows[z]-{x})
        assert len(seen)==N-1
        for u in row-{x}:
            common=modified[x]&modified[u]
            assert len(common)<=3
            for y,v in product(common,repeat=2):
                if y==v: continue
                prod1=(int(y in row)+d*(x==y))*(int(v in rows[u])+d*(u==v))
                prod2=(int(v in row)+d*(x==v))*(int(y in rows[u])+d*(u==y))
                assert min(prod1,prod2)==1
                count+=1
                min_w+=min(prod1,prod2)
    assert count<=6*N*(q+1)
    diagonal=sum((int(j in rows[i])+d*(i==j))**2 for i,row in enumerate(modified) for j in row)
    # Include x=u and y=v, subtract the doubly counted diagonal.
    exact=2*N*m*m-diagonal+min_w
    assert exact<=2*N*m*m+6*N*(q+1)
    if q<=4:
        M=[[int(j in row)+d*(i==j) for j in range(N)] for i,row in enumerate(rows)]
        full=sum(min(M[i][j]*M[k][l],M[i][l]*M[k][j])
                 for i,j,k,l in product(range(N),repeat=4))
        assert exact==full
    return {'q':q,'N':N,'loops':loops,'nondegenerate':count,
            'min_total':str(F(exact,m*m))}


def asymptotic(q):
    N=q*q+q+1
    d=isqrt(q)
    assert d*d==q
    n=q+1+d
    e=F(1,N*N)
    a=(1-2*e)*F(2*d,n)+e
    k1lo=(1-2*e)*F(N*d,n)+(N+1)*e
    k1hi=(1-2*e)*F(N*(d+1),n)+(N+1)*e
    k6hi=1+(N-1)*a**6
    t_hi=(F(1,N)+a**5)**2*(2*N+F(6*N*(q+1),n*n)+16)
    assert t_hi>=F(1,2*N)
    if q>=4096:
        assert 2*t_hi*k1hi<1
    return {'q':q, 'K6_upper':-int((-k6hi*S)//1),'K1_lower':int(k1lo),
            '2tK1_upper':-int((-t_hi*2*k1hi*S)//1)}


if __name__=='__main__':
    if not __debug__: raise RuntimeError('assertions required')
    print(json.dumps(dict(support=[finite(q,p) for q,p in [(4,7),(16,19),(64,67)]],
                      asymptotic=[asymptotic(4**k) for k in (6,7,8,16,32)],scale=S),sort_keys=True))
