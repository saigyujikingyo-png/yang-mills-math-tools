"""Independent exact checks of folded laws, orders, switch times and Wilson floors."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from hashlib import sha256
import gzip,json

def caps():
    rev=lambda x:1/x
    def gamma(a):
        return sum(abs(x-y)*a[x]*a[y] for x in a for y in a)/2
    cases=0
    for values in product([1,3,4,7],repeat=5):
        # Includes non-reciprocal support and an atom at one.
        x=list(map(F,['1/9','2/7','1','5/4','13/3']))
        mu=dict(zip(x,[F(i,sum(values)) for i in values]))
        u=sum(a*mu[a] for a in x)
        m={}
        for a in x:
            m[a]=m.get(a,0)+mu[a]/(1+u)
            m[1/a]=m.get(1/a,0)+a*mu[a]/(1+u)
        assert sum(m.values())==1 and all(m[rev(k)]==k*v for k,v in m.items())
        assert gamma(m)>=gamma(mu)/u
        fold={}
        for k,v in m.items():
            h=min(k,1/k)
            fold[h]=fold.get(h,0)+v
        assert 1-gamma(m)==sum(2*min(i,j)*a*b/(1+min(i,j)) for i,a in fold.items() for j,b in fold.items())
        cases+=1
    return cases
def order():
    for j,r in product(range(65),range(1,65)):
        assert 2*(2*r-1)*max(0,j-r)<=j*(j-1)
        assert r*(r+1)-2*j*r+j*(j-1)==(j-r)*(j-r-1)>=0
    return 65*64
def floors():
    out=[]
    for l,n,b,minimum in [(3,3,F('2.299188'),F('2.05565e-15')),(6,6,F('2.510363'),F('3.21578e-29'))]:
        m=l*l*(l//2)
        c=3/((4+6*b)*(3+12*b))
        a=4/b+b/6
        C=max(a+2,abs(a-2*(b*b+F(9,4))/(3*b)))
        low=(c*(m-3)/(m*C**4))**n
        assert low>minimum
        inside=(4**6*c**8/((33*l**3)**2*C**8))**n
        assert inside>F('1.45387e-76' if l==3 else '9.22108e-166')
        out.append(dict(L=l,third=float(low),inner_fourth=float(inside)))
    return out
def pilot():
    p=Path(__file__).resolve().parent.parent/'shear-third-floor/switch.json.gz'
    assert sha256(p.read_bytes()).hexdigest()=='f6442d7a5f20239f3fde5d213031255ec3b99576c580ffde758f623ef187c0e2'
    table=json.loads(gzip.decompress(p.read_bytes()))
    direct={3:0,6:0}
    ladders=[]
    total=0
    for key,stream in sorted(table.items()):
        typ,l,i=key.split('.')
        l=int(l)
        a=[list(map(int,t.split()[:8 if typ=='ladder' else 3])) for t in stream.splitlines()]
        total+=len(a)
        if typ=='single':
            assert not any(prev//8!=now//8 for _,prev,now in a)
            direct[l]+=len(a)
            continue
        active=[z for z in a if z[1]]
        start=active[0][0]
        last_visit={}
        resets=set()
        tags=[]
        trips=0
        for t,_,rev,mask,id,label,reset,bot in active:
            tags.append(label//8)
            if reset>=start:resets.add((id,reset))
            if id in last_visit and last_visit[id]<reset<=t:trips+=1
            last_visit[id]=t
        changes=sum(a!=b for a,b in zip(tags,tags[1:]))
        ladders.append([l,int(i),changes,len(resets),trips])
    assert len(table)==20 and total==12800 and direct=={3:768,6:768}
    assert sum(v[-1] for v in ladders[:4])==110
    assert sum(v[2] for v in ladders[4:6])==310 and sum(v[3] for v in ladders[4:6])==0
    assert [v[-1] for v in ladders[6:]]==[6,8]
    return dict(streams=len(table),rows=total,direct=direct,walks=ladders)
if __name__=='__main__':
    print(json.dumps(dict(fold=caps(),orders=order(),heat=floors(),labels=pilot()),indent=2))
