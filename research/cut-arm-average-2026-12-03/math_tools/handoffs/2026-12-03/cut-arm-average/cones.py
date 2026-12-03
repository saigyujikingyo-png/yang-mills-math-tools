"""Backward supports of every term of the averaged product, including an illegal extension."""
from itertools import product
from fractions import Fraction as F
import json
J=(1,5,9)
def cone(s,k,phase):
    # Keep complete time slices, including lateral dependence within the sweep order.
    space=set(range(s,s+3))
    time={s,s+1}
    touched=set()
    for h in reversed(range(1,k+1)):
        if h%2:
            space|=time|{t+1 for t in time}
        sites={t for t in space if (t-h-phase)%2==0}
        touched|=sites
        time|=sites|{t-1 for t in sites}
        space|={t+e for t in sites for e in (-1,1)}
    return space,time,touched
def audit():
    pairs=bad=0
    for b,l,r,phase in product((0,1,4),J,J,(0,1)):
        for i,j in product(range(l+1),range(r+1)):
            a,u,p=cone(-l-2,i,phase)
            c,v,q=cone(b+1+r,j,phase)
            assert max(a)<=0 and min(c)>=b+1
            assert max(u)<0 and min(v)>=b+1
            assert all(t<0 for t in p) and all(t>b+1 for t in q)
            assert not ((u|v)&{0,b})
            assert max(c)-min(a)+2<288
            pairs+=1
        a,u,p=cone(-l-2,l+1,phase)
        c,v,q=cone(b+1+r,r+1,phase)
        bad+=int(bool(({0,b}&(u|v)) or (0 in p) or (b+1 in q)))
    assert pairs==1944 and bad>0
    # Correlated signs, q positive. Updating an observed boundary can bias the product.
    r=F(3,5);before=after=F(0)
    for x,y,X,Y in product((-1,1),repeat=4):
        w=(1+r*x*y)/4*(1+r*y*X)/2*(1+r*X*Y)/2
        before+=w*(1+x)*y/2
        after+=w*(1+x)*Y/2
    assert before==r/2 and after==r**3/2
    return dict(legal=pairs,overdeep=bad,overdeep_tried=54,correct=str(before),biased=str(after),lost=str(before-after))
if __name__=='__main__':print(json.dumps(audit(),indent=2))
