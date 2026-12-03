"""Integer lattice walks and certified Maxwell determinants on an electric cut."""
from fractions import Fraction as F
from functools import lru_cache
from math import comb,isqrt
import json
zero=(0,0,0,0)
def shift(v,i,s=1):
    return tuple(a+s*(j==i) for j,a in enumerate(v))
one=shift(zero,0)
shared=(zero,0)
def star(v):return {(w,i) for i in range(3) for w in (v,shift(v,i,-1))}
def edges(v,i):
    return (v,shift(v,i))
def diff(a,b):return tuple(x-y for x,y in zip(a,b))
def det(A):
    # Bareiss elimination with a single denominator for all matrix entries.
    from math import lcm
    d=lcm(*(x.denominator for row in A for x in row))
    n=len(A)
    b=[[int(d*x) for x in row] for row in A]
    last=1
    for i in range(n-1):
        pivot=b[i][i]
        assert pivot>0
        for j in range(i+1,n):
            for k in range(i+1,n):
                v=b[j][k]*pivot-b[j][i]*b[i][k]
                assert v%last==0
                b[j][k]=v//last
        last=pivot
    return F(b[-1][-1],d**n)
@lru_cache(None)
def ways(offset,N):
    # One of eight stationary colours, or one of eight directed unit moves.
    if not offset:return tuple(8**n for n in range(N+1))
    r=offset[0];prev=ways(offset[1:],N)
    return tuple(sum(comb(n,k)*comb(k,(k+r)//2)*prev[n-k] for k in range(r,n+1,2)) for n in range(N+1))
def key(v):return tuple(sorted(map(abs,v),reverse=True))
@lru_cache(None)
def green(k,N):
    return F(sum(n<<(4*(N-1-i)) for i,n in enumerate(ways(k,N)[:N])),16**N)
def entry(e,f,N):
    x,i=e;y,j=f
    d=diff(x,y)
    def g(v):return green(key(v),N)
    def dd(a,b):
        return g(shift(shift(d,a),b,-1))-g(shift(d,a))-g(shift(d,b,-1))+g(d)
    P=dd(i,j)+(dd(3,3) if i==j else 0)
    walk=F(ways(key(d),N)[N],16**N) if i==j else 0
    # I-P_N-Q_N is the Nth lazy walk. On electric faces d2 gives spatial curls.
    Q=(sum(dd(a,a) for a in range(3)) if i==j else 0)-dd(i,j)
    assert Q+P+walk==int(e==f)
    return P,Q
def matmul(A,B):return [[sum(x*y for x,y in zip(row,col)) for col in zip(*B)] for row in A]
def ata(A):return matmul(list(zip(*A)),A)
def add(A,B,sgn=1):return [[a+sgn*b for a,b in zip(r,s)] for r,s in zip(A,B)]
def proj(E,C):
    D=[[int(w in comp)-int(x in comp) for comp in C] for x,i in E for w in [shift(x,i)]]
    if not C:return [[0]*len(E) for _ in E],1
    gram=ata(D);d=det(gram)
    if len(C)==1:inv=[[1/d]]
    else:
        (x,y),(u,v)=gram
        inv=[[v/d,-y/d],[-u/d,x/d]]
    return matmul(matmul(D,inv),list(zip(*D))),d
def atan(q,n):
    return sum(F((-1)**i,(2*i+1)*q**(2*i+1)) for i in range(n))
pi_lo=16*atan(5,32)-4*atan(239,11)
pi_hi=16*atan(5,33)-4*atan(239,10)
def root(x):return isqrt((10**16*x.numerator)//x.denominator)
def bounds(E,C,N,isolated=True):
    E=sorted(E);k=len(E)
    I=[[int(a==b) for b in E] for a in E]
    P=[[entry(a,b,N)[0] for b in E] for a in E]
    Q=[[entry(a,b,N)[1] for b in E] for a in E]
    Pi,D=proj(E,C)
    assert matmul(Pi,Pi)==Pi and all(not any(x) for x in matmul(Q,Pi))
    J=add(I,Pi,-1)
    low=det(add(Q,Pi));high=det(add(matmul(matmul(J,add(I,P,-1)),J),Pi))
    assert 0<low<=high<=1
    out=dict(k=k,c=len(C),power=str(F(3*(k-len(C)),2)),
             det_low=int(low*10**12)/10**12,det_high=(int(high*10**12)+1)/10**12)
    if isolated:
        def square(pi,q):return (2/pi)**(k-len(C))*(D/q)**3
        out.update(gram_det=int(D),constant_lower=root(square(pi_hi,high))/1e8,
                   constant_upper=(root(square(pi_lo,low))+1)/1e8)
    return out
def forest():
    # Every deletion from the two-star union. Remaining neighbours all reach infinity.
    from collections import Counter
    E=sorted(star(zero)|star(one)); counts=Counter()
    for mask in range(1<<len(E)):
        B={e for i,e in enumerate(E) if mask>>i&1}
        if shared in B:C=[{v} for v in (zero,one) if star(v)<=B]
        else:C=[{zero,one}] if len(B)==10 else []
        a,b,h=int(star(zero)-{shared}<=B),int(star(one)-{shared}<=B),int(shared in B)
        cost=min(a+b,a+h,b+h)
        assert cost==len(C)
        counts[cost]+=1
    return dict(sorted(counts.items()))
def suite(N):
    E=star(zero)|star(one)
    return dict(edge=bounds({shared},[],N),star=bounds(star(zero),[{zero}],N),
                adjacent=bounds(E,[{zero},{one}],N),joined=bounds(E-{shared},[{zero,one}],N,False))
if __name__=='__main__':
    a,b=suite(32),suite(192)
    for k in a:
        assert a[k]['det_low']<=b[k]['det_low']<=b[k]['det_high']<=a[k]['det_high']
    assert b['star']['gram_det']==6 and b['adjacent']['gram_det']==35
    assert b['edge']['constant_lower']**2<16/pi_hi<16/pi_lo<b['edge']['constant_upper']**2
    print(json.dumps(dict(deletion_forest=forest(),N32=a,N192=b),indent=2))
