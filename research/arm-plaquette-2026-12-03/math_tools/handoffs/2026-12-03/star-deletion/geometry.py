"""Independent exact SU(2) test of the three-dimensional cell estimates."""
from fractions import Fraction as F
from itertools import product,combinations
from math import prod
from random import Random
import json

def mul(x,y):
    a,b,c,d=x
    e,f,g,h=y
    return a*e-b*f-c*g-d*h,a*f+b*e+c*h-d*g,a*g-b*h+c*e+d*f,a*h+b*g-c*f+d*e
def inv(x):return x[0],-x[1],-x[2],-x[3]
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def audit(L,seed):
    gen=Random(seed)
    def unit():
        a,b,c=[gen.randrange(-4,5) for _ in range(3)]
        d=a*a+b*b+c*c
        return tuple(F(x,1+d) for x in (1-d,2*a,2*b,2*c))
    field={}
    def shift(x,e):
        i=abs(e)-1
        return x[:i]+((x[i]+(1 if e>0 else -1))%L,)+x[i+1:]
    def walk(x,steps):
        q=(1,0,0,0);keys=[]
        for e in steps:
            y=shift(x,e);key=(x if e>0 else y,abs(e))
            if key not in field:field[key]=unit()
            h=field[key]
            q=mul(q,h if e>0 else inv(h))
            x=y;keys.append(key)
        return q,frozenset(keys)
    def face(x,i,j):
        q,k=walk(x,[i,j,-i,-j])
        assert dot(q,q)==1 and len(k)==4
        return k,1-q[0]
    dirs=[1,-1,2,-2,3,-3]
    centres=list(product(*([range(0,L-3,4)]*3)))
    used=set();squares=0
    for centre in centres:
        x=centre+(0,)
        top=shift(x,4)
        v={i:walk(x,[i,4,-i])[0] for i in dirs}
        u=walk(x,[4])[0]
        main=dict(face(x,i,4) for i in dirs)
        assert len(main)==6 and sum(main.values())==sum(1-dot(v[i],u) for i in dirs)
        E={};M={};pairs=0
        for i,j in combinations(dirs,2):
            if abs(i)==abs(j):continue
            a,b=face(shift(x,i),j,4),face(shift(x,j),i,4)
            c,d=face(x,i,j),face(top,i,j)
            assert 2-2*dot(v[i],v[j])<=8*sum(p[1] for p in [a,b,c,d])
            E.update([a,b]);M.update([c,d]);pairs+=2-2*dot(v[i],v[j]);squares+=1
        assert len(E)==24 and len(M)==24
        allfaces=set(main)|set(E)|set(M)
        assert len(allfaces)==54 and not (used & allfaces)
        used.update(allfaces)
        total=tuple(sum(t) for t in zip(*v.values()))
        free=6-dot(total,total)/6
        assert free<=pairs/4<=2*sum([*M.values(),*E.values()])
        assert dot(total,total)>=(6-sum(main.values()))**2
    return squares,len(used)
def annealed():
    # Three independent cuts under two mixed sectors. The original V can exceed one.
    base=[(F(1,5),[F(3,2),F(1,4),F(1,3)]),(F(4,5),[F(1,4),F(1,2),F(1,4)])]
    law={bits:sum(w*prod(x if flag else 1-x for x,flag in zip(val,bits)) for w,val in base)
         for bits in product((0,1),repeat=3)}
    assert min(law.values())>0 and sum(law.values())==1
    for t in [F(i,10) for i in range(-9,10)]:
        lhs=sum(w*(1+t)**sum(key) for key,w in law.items())
        assert lhs==sum(w*prod(1+t*x for x in val) for w,val in base)
    return 19
if __name__=='__main__':
    z=[audit(L,seed) for L in (4,6,8) for seed in range(12)]
    print(json.dumps(dict(cells=sum(k for k,n in z),faces=sum(n for k,n in z),configurations=len(z),
                          signed_product_checks=annealed()),indent=2))
