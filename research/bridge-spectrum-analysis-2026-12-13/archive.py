"""Read-only extraction of original SU(2) staples. Rational enclosures of unit quaternions."""
from hashlib import sha256
from pathlib import Path
from fractions import Fraction as F
from math import isqrt
from struct import unpack_from
import json
import harmonic

BASE=Path(__file__).resolve().parent
HASH='9186d8b9a221b50823d28de5e673fb8b5655d1f3951141043da0ca6897edaad4'
B=F("2.299188")
G=harmonic.Grid(192)
U=G.scale
AX=(0,3,2,1)
SIZE=(6,12,12,12)


def shift(x,mu,step=1):
    c=list(x)
    j=AX[mu]
    c[j]=(c[j]+step)%SIZE[j]
    return tuple(c)


def link(raw,x,mu):
    t,z,y,i=x
    pos=((((12*t+z)*12+y)*12+i)*4+mu)*16
    v=[F(q) for q in unpack_from('<4f',raw,pos)]
    norm=sum(w*w for w in v)
    assert F('0.99999')<norm<F('1.00001')
    lo=isqrt((norm*U*U)//1)
    s=G.reciprocal(harmonic.Box(lo,lo+1))
    return tuple(G.mul(G.scalar(q),s) for q in v)


def conj(x):
    return (x[0],)+tuple(G.neg(r) for r in x[1:])


def mul(x,y):
    w=[G.scalar(0) for _ in range(4)]
    for i,a in enumerate(x):
        for j,b in enumerate(y):
            z=G.mul(a,b)
            if (i==j and i) or (i,j) in ((1,3),(3,2),(2,1)):
                z=G.neg(z)
            w[i^j]=G.add(w[i^j],z)
    return tuple(w)


def transport(raw,x,v,inverse=False):
    a=link(raw,x,0)
    b=link(raw,shift(x,1),0)
    if inverse:
        return mul(mul(conj(a),v),b)
    return mul(mul(a,v),conj(b))


def staples(raw,x,excluded):
    v=[]
    for i in (0,2,3):
        if i or excluded!=1:
            v.append(mul(mul(link(raw,x,i),link(raw,shift(x,i),1)),
                         conj(link(raw,shift(x,1),i))))
        if i or excluded!=-1:
            y=shift(x,i,-1)
            v.append(mul(mul(conj(link(raw,y,i)),link(raw,y,1)),link(raw,shift(y,1),i)))
    assert len(v)==5
    return tuple(G.mul(G.scalar(B),G.sum(*w)) for w in zip(*v))


def pin(raw,other,x):
    y=shift(x,0)
    left=staples(raw,x,1)
    right=transport(raw,x,staples(raw,y,-1))
    d=transport(raw,x,link(other,y,1))
    e=transport(raw,x,transport(other,x,link(other,x,1),True))
    def centre(v,h):
        ans=[]
        for a in v:
            # Truncate to 112 fractional bits toward zero at the inner endpoint.
            z=max(0,a.lo)//2**80-max(0,-a.hi)//2**80
            assert max(abs(z*2**80-a.lo),abs(z*2**80-a.hi))<2**81
            ans.append(h*z)
        return ans
    return [centre(v,s) for v,s in zip([left,right,d,e],[1,1,-1,-1])]


def extract(root):
    data=Path(root)
    total=sha256()
    rows=[]
    for c in range(8):
        paths=[]
        for i in (16,48):
            raw=(data/f'chain{c}_draw{i}.f32').read_bytes()
            assert len(raw)==6*12**3*64
            total.update(raw)
            paths.append(raw)
        for i in (0,1):
            x=((c+(16,48)[i])%3,(2*c)%12,(4*c+2*i)%12,(c+5*i)%12)
            rows.append(dict(chain=c,draw=(16,48)[i],tzyx=x,fields=pin(paths[i],paths[1-i],x)))
    assert total.hexdigest()==HASH
    return json.loads(json.dumps(dict(sha256=HASH,bits=112,beta=str(B),rows=rows)))


def rows():
    data=json.loads((BASE/'pins.json').read_text(encoding='utf-8'))
    assert data['sha256']==HASH and data['bits']==112 and len(data['rows'])==16
    for r in data['rows']:
        a,b,d,e=[[F(x,2**112) for x in v] for v in r['fields']]
        yield B,a,b,B,d,e,F(1)


def check(root=None):
    if root:
        assert extract(root)==json.loads((BASE/'pins.json').read_text(encoding='utf-8'))
    entries=[]
    for beta,a,b,g,d,e,k in rows():
        (lo,hi),meta=harmonic.adapt(beta,12,a,b,g,d,e,k)
        # 2^-111 per coordinate, norm on R^4 costs at most twice this.
        err=F(2,2**111)*(2+3*2)
        entries.append(dict(lo=(lo-err)*10**24//1,hi=-((-(hi+err))*10**24//1),
                            bits=meta['bits'],degree=meta['degree']))
        assert (hi-lo+2*err)*48*beta**2*12**6<F(1,10**14)
    return entries


if __name__=='__main__':
    import sys
    if len(sys.argv)==3 and sys.argv[1]=='--extract':
        print(json.dumps(extract(sys.argv[2]),ensure_ascii=False,indent=1))
    else:
        print(check(sys.argv[1] if len(sys.argv)>1 else None))
