"""Sharper one-face and conditional moments, using the radial insertions."""
from interpolate import F,theta,ceilq,sqrtceil,end
from field import radial
from mag import f,scale,UNIT,upper
from sharp import fsq
from math import factorial,comb
from functools import lru_cache
from collections import Counter
from short import grid_checks,geom,classes,lists,expense,exact


def corrections(b,k):
    a=theta(1,3*b)
    d=theta(2,3*b)
    D=E=F(0)
    for j in range(1,14):
        v=2*(3*b/2)**(j-1)/factorial(j+1)
        x=(j+1)**2*(b/2)**j/factorial(j+1)*v**k
        D+=x
        if j>1:E+=j*x/b
    assert F(15,14)**2*b/30*F(14,13)<F(1,2) and 3*b<30
    D+=x
    E+=j*x/b
    den=1-a**k*D
    root=sqrtceil((1+3*d**(4-k))/4)
    assert den>0
    return den,root+E


def factor(b,k,j,degree=4):
    # Maximize f(y)^k/y^j on [0,Y]. Its logarithmic derivative times a positive factor
    # is (k-j)(y^2+768)-64 j y. If not decreasing, the minimum on [0,Y]
    # is either positive or its second root is outside [0,Y].
    Y=degree**2*b*b
    assert Y*Y<768 and k>=j
    if k==j:return F(1,16**k)
    def p(y):return (k-j)*(y*y+768)-64*j*y
    if p(Y)>=0:return f(Y)**k/Y**j
    x,y=F(0),Y
    for _ in range(40):
        mid=(x+y)/2
        if p(mid)>0:x=mid
        else:y=mid
    assert x>0
    return y**(k-j)*((48+x)/(192+12*x))**(2*k)


@lru_cache(None)
def bound(b,verbose=False):
    # The previous verification also checks the rational bound f Q <= .0166 y.
    upper(b)
    A,C,*tail=[radial(b,j)[0] for j in range(1,7)]
    M=[1,A,C]+tail
    cap=theta(2,4*b)
    H=theta(1,4*b)**2
    a=F(10,7)
    q=ceilq(F(1,4)+3*A/(4*(24+a*A)))
    o=ceilq(f(A))
    O=ceilq(F('.0166')*A)
    z=C/A
    assert 0<z<=16
    Q=ceilq(F(1,4)+F(3,4)*A*z/(24+a*z)**2)
    # These moments include the probability of the deactivated electric face.
    T=[1]+[radial(b,j,3)[0] for j in range(1,5)]
    powers=[1,o,fsq(T[1],T[2])]
    for k in (3,4):
        best=min([powers[-1]*theta(1,3*b)**2]+[T[j]*factor(b,k,j,3) for j in range(2,k+1)])
        powers.append(ceilq(best,10**20))
    x1=ceilq(b*b*(3*q+6*o+A/(48+A))/16)
    t=end(b)[0]
    assert q>2*t*t
    xs=[q-t*t,x1]
    for k in (2,3,4):
        d,m=corrections(b,k)
        y=ceilq(m*m*powers[k]/d)
        xs.append(min(y,xs[-1]))
    B=[Q,O,fsq(A,C)]
    for k in range(3,42):
        best=min([B[-1]*H]+[M[j]*factor(b,k,j) for j in range(2,min(k,6)+1)])
        B.append(ceilq(best,10**20))
    R=[q,o]+B[2:]
    assert 0<O<o<Q<q<1 and B==sorted(B,reverse=True) and R==sorted(R,reverse=True)
    spare=[scale(w*(1+3*cap)/4) if k>=2 else scale(w) for k,w in enumerate(B)]
    if verbose:
        print('radial',*[float(x) for x in M])
        print('B',*[float(x) for x in B[:10]])
        print('faces',*[float(x) for x in xs])
    return tuple(map(scale,B)),tuple(map(scale,R)),tuple(spare),tuple(map(scale,xs))


def shortcost(b,verbose=False):
    t,gamma,extra=end(b)
    B,R,spare,X=bound(b)
    params=B,spare,X
    adj=grid_checks()
    data=geom()
    amount=F(0)
    for h,graphs in data.items():
        piles=[]
        for (A,B),(n,d,w,P),maps in classes(h,graphs):
            a,goods=lists(A,B,P,params,adj,maps)
            piles.append((a,goods,n,d,w,2*len(B)))
        W=Counter()
        for n in (4,6,8):
            total=sum(w*len(v) for a,v,j,d,w,l in piles if n==j)
            repeated=10*240 if n==8 and h==0 else 0
            assert total+repeated==exact(h)[0][n//2][0]
        for j,(a,v,n,d,w,s) in enumerate(piles):
            for k,(c,g,m,e,r,z) in enumerate(piles[:j+1]):
                cost=expense(c,v)*len(g) if len(v)<=len(g) else expense(a,g)*len(v)
                W[n+m,d+e,s+z]+=cost*w*r*(1 if k==j else 2)
        for (n,d,l),v in W.items():
            amount+=F(v*comb(3,h.bit_count()),UNIT**2)*t**n*gamma**d*extra**l
    if verbose:print('short',float(amount),flush=True)
    return ceilq(amount)


if __name__=='__main__':
    for b in map(F,['.84','.85','.86']):bound(b,True)
