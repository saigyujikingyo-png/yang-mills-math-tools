"""Outward rational certificate for EXCESS.md. Uses DLMF 10.31.2 and 10.25.2."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import permutations
from math import floor,ceil
if not __debug__:raise ValueError('Assertions required')
def add(a,b):return a[0]+b[0],a[1]+b[1]
def scale(a,t):
    x,y=t*a[0],t*a[1]
    return min(x,y),max(x,y)
def mul(a,b):
    v=[x*y for x in a for y in b]
    return min(v),max(v)
def sub(a,b):return add(a,scale(b,-1))
def pt(x):return (x,x)
def rnd(a):
    m=10**36
    return Q(floor(m*a[0]),m),Q(ceil(m*a[1]),m)
def small(x):
    assert 1<=x<=2
    w=(x-1)/(x+1)
    v=sum(2*w**(2*i+1)/(2*i+1) for i in range(48))
    return rnd((v,v+2*w**97/(97*(1-w*w))))
def log(x):
    n=0
    while x<1:x*=2;n-=1
    while x>2:x/=2;n+=1
    return add(small(x),scale(small(Q(2)),n))
# F_k(n) = H_n - log(n) - 1/(2n) + 1/(12n^2) - 1/(120n^4) + 1/(252n^6) - k/(240n^8).
# The derivatives of F_k(n+1)-F_k(n) for k=0,1 after H cancels
# are (63n^4+126n^3+98n^2+35n+5)/(210n^7(n+1)^7) and
# -(175n^6+525n^5+709n^4+543n^3+247n^2+63n+7)/(210n^9(n+1)^9).
# Both differences tend to zero. Hence F_1(n) < gamma < F_0(n).
n=4096
c=sum(Q(1,i) for i in range(1,n+1))-Q(1,2*n)+Q(1,12*n*n)
c+=Q(1,252*n**6)-Q(1,120*n**4)
gam=rnd(sub((c-Q(1,240*n**8),c),log(Q(n))))
@lru_cache(None)
def K(x):
    # x = argument^2 / 4. Tail terms I_0 and H_j I_{0,j} have ratio < 1/2.
    assert 0<x<=22
    a=Q(1);h=Q(0);v=Q(0);u=Q(1)
    for j in range(1,49):
        a*=x/j**2;h+=Q(1,j);v+=h*a;u+=a
    a*=x/49**2;h+=Q(1,49)
    return rnd(sub((v,v+2*h*a),mul(add(scale(log(x),Q(1,2)),gam),(u,u+2*a))))
@lru_cache(None)
def shell(t,m):
    if not m:return scale(log(1+Q(4,t*t)),Q(1,2))
    return sub(K(Q(t*t,4)*m*m),K(Q(t*t+4,4)*m*m))
def det(a,k):
    d=pt(0)
    for p in permutations(range(k)):
        t=pt((-1)**sum(p[i]>p[j] for i in range(k) for j in range(i+1,k)))
        for i in range(k):t=mul(t,a[i][p[i]])
        d=add(d,t)
    return d
def signs(m,q):
    r=(1,2,4)
    a=[[sub(scale(shell(i+j,m),q),shell(i+j+1,m)) for i in r] for j in r]
    return [det(a,i) for i in (1,2,3)]
for m,u in [(Q(0),852672130659),(Q(1,10),793746430891),(Q(1,4),689855039543),(Q(1),331071597762)]:
    lo,hi=Q(u-1,10**12),Q(u+2,10**12)
    assert signs(m,lo)[-1][1]<0 and all(x[0]>0 for x in signs(m,hi))
    print('mass',m,'strict largest-root bounds',lo,hi)
