"""Three-direction exact cost and determinant audit. Fractions on input, no fitted quantiles."""
from fractions import Fraction as Q
import json,sys
from itertools import product,combinations
from math import factorial as fac
from rational import matrix,tr,mul,sq,require,psd,add


def dot(a,b):
    return sum(u*v for u,v in zip(a,b,strict=True))


def cross(a,b):
    return [a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3] for i in range(3)]


def determinant(a):
    return dot(cross(a[0],a[1]),a[2])


def hankel(c,j):
    return [[c[i+k+j] for k in range(3)] for i in range(3)]


def read(data):
    c=[Q(x) for x in data['c']]
    mode=data['mode']
    if mode not in ('circle','vacuum') or len(c)!=(7 if mode=='circle' else 6):
        raise ValueError('use seven circle or six vacuum moments, starting at zero')
    C=hankel(c,0)
    A=hankel(c,1)
    if not psd(C) or not psd(A):
        raise ValueError('not nonnegative moment matrices')
    if mode=='circle':
        D=hankel(c,2)
        H=A
        if not psd(D):
            raise ValueError('negative reflection Gram')
    else:
        D=C
        H=add(C,A,-1)
        require(C,A)
    z=cross(H[0],H[1])
    if not any(z):
        raise ValueError('old two rows do not have rank two')
    N=sq(D,z)
    det=determinant(H)
    assert dot(z,H[0])==dot(z,H[1])==0 and dot(z,H[2])==det
    if N<0 or (not N and det):
        raise ValueError('invalid direction denominator')
    out=dict(direction=z,det=det,denominator=N)
    if mode=='circle':
        pivot=C[0][0]*C[1][1]-C[0][1]**2
        if pivot<=0:
            raise ValueError('old two columns are singular')
        cost=determinant(C)/pivot
        if cost*N<det**2:
            raise ValueError('inconsistent residual response')
        out.update(new_cost=cost,share=det**2/(cost*N) if cost*N else None)
    else:
        assert sq(H,z)==z[2]*det
        out.update(loss=sq(H,z)/N if N else None)
    return out


def scalar():
    r=Q(1,10648)
    eps=Q(1,44)
    ell=Q(3,484)
    assert r==(ell-4*eps**2)/44
    C=(7+2*eps*sum(Q(fac(12),fac(12-k))**2*2**k/fac(k) for k in range(13))**2)**2
    margins=[]
    for U,L in ((Q(5,2),Q(2)),(Q(3),Q(5,2))):
        def bound(j):
            return sum((U/2)**k/fac(k)/(1-U**2/(4*k+4)) for k in (j,j+2))
        gap=eps/2*(1+L**2/8+L**4/192-bound(24))-(bound(11)+bound(13))/2
        gap-=(1+eps)*bound(12)+3*(2+2*eps)*bound(12)/r
        assert gap>Q(1,1250)
        margins.append((gap*10**9)//1)
    j0=(r/1250)**2/(2*3**42)
    bstar=r*ell*j0**2/(9*C)
    assert ell*j0/900>Q(1,10**40) and bstar**2/2500>Q(1,10**260)
    j=(r/250)**2/3**42
    lam=(ell/3)**2/44*j**2/C/10
    assert lam**2/800>Q(1,10**255) and lam*2**420<10<=lam*2**421
    return margins


def audit():
    same=0
    for x,y,z in product(range(1,8),repeat=3):
        atoms=[(Q(x,8),Q(1,7)),(Q(y,8),Q(2,7)),(Q(z,8),Q(4,7))]
        c=[sum(w*t**i for t,w in atoms) for i in range(8)]
        s=[u-v for u,v in zip(c,c[1:])]
        a=s[2]/s[1]
        w={1:-a,2:1+a,3:-1}
        original=sum(co*c[i-1] for i,co in w.items())
        mistaken=sum(co*c[i] for i,co in w.items())
        reflected=sum(b*d*c[i+j-1] for i,b in w.items() for j,d in w.items())
        assert original==s[1]-a*s[0] and mistaken==0
        assert reflected==sum(m*t*(1-t)**2*(t-a)**2 for t,m in atoms)
        assert 0<=reflected<=s[3]-a*s[2]
        same+=1
    full=0
    for n in range(4,12):
        for x,y in combinations(range(1,9),2):
            # A circle with reciprocal pairs and an equal-energy node.
            t=Q(x,y)
            c=[(1+t**i+t**(2*n-i))/(2+t**(2*n)) for i in range(7)]
            out=read(dict(c=c,mode='circle'))
            assert out['det']>0 and 0<out['share']<=1
            # Off-diagonal-only two-state circle. All two-column determinants are positive.
            c=[(t**i+t**(2*n-i))/(1+t**(2*n)) for i in range(7)]
            ans=read(dict(c=c,mode='circle'))
            assert ans['det']==ans['denominator']==0 and ans['share'] is None
            full+=1
    late=[]
    for j in [0,1,2,4,16,32,100,2000]:
        def c(i):
            n=2*j+i
            return (Q(1,4)**n+Q(1,2)**n)/4+Q(360,1)/prod6(n)
        out=read(dict(c=[c(i) for i in range(6)],mode='vacuum'))
        assert out['det']>0 and out['loss']>0
        late.append([j,(out['loss']*10**12)//1])
    return dict(same_arm=same,reciprocal_controls=full,positive_triples=full,
                margins_floor_1e9=scalar(),gapless_residual_loss_floor_1e12=late)


def prod6(n):
    x=1
    for i in range(n+1,n+7):
        x*=i
    return x


if __name__=='__main__':
    result=read(json.load(sys.stdin)) if sys.argv[1:]==['row'] else audit()
    print(json.dumps(result,sort_keys=True,default=str,indent=2))
