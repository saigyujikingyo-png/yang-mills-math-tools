"""Positive series enclosures and geometry of the two-slice plaquette test."""
from fractions import Fraction as F
import json

def z(t):
    assert 0<=t<=3
    a=F(1);v=a;s=t*t/4
    for j in range(1,30):
        a*=s/(j*(j+1));v+=a
    a*=s/(30*31)
    return v,v+a/(1-s/(31*32))

def eup(t):
    assert 0<=t<1
    a=F(1);v=a
    for j in range(1,22):
        a*=t/j;v+=a
    return v+a*t/22/(1-t/23)

def geometry(L,n):
    # Two disjoint transverse trees are repeated at every x, oriented outwards from (0,0).
    touched=set();edges=set()
    for s in [0,n//2]:
        for x in range(L):
            nodes=set()
            for y in range(L):
                for h in range(L):
                    a=(x,y,h,s)
                    if (y,h)==(0,0):
                        nodes.add(a);continue
                    b=(x,y,h-1,s) if h else (x,y-1,h,s)
                    assert b in nodes and a not in nodes
                    nodes.add(a)
                    assert a not in touched
                    touched.add(a)
                    face=(a,b)
                    assert face not in edges;edges.add(face)
            assert len(nodes)==L**2
    assert len(edges)==2*L*(L*L-1)
    return len(edges)

def up(q,d=10**12):
    return F((q.numerator*d)//q.denominator+1,d)
def line(b,L,n):
    beta=F(b);M=geometry(L,n)
    def bound(t,eps=F(0)):
        return up(z(t)[1]*z(beta-t)[1]/z(beta)[0]*eup(t*eps))
    u=bound(beta/2);m=bound(F(1,5),F(2,5))
    def order(q):
        r=q**M
        # integer logarithm without a floating logarithm or huge decimal strings
        lo=0;hi=M+1
        while hi>lo+1:
            k=(hi+lo)//2
            if 10**k*r<1:lo=k
            else:hi=k
        assert r*10**lo<1<=r*10**(lo+1)
        return lo
    return dict(beta=b,L=L,n=n,M=M,ratio_upper=str(u),order=order(u),
                moved_ratio_upper=str(m),restricted_order=order(m))
def run():
    rows=[line('2.299188',12,10),line('2.299188',12,6),line('2.510363',24,12)]
    assert rows[0]['order']==415 and rows[0]['restricted_order']>=11
    assert rows[1]==dict(rows[0],n=6)
    # A^2 >= .97077. The common mass of the event where the increment is <= .4 M
    # is below sqrt(1e-11), hence under BOTH laws its complement has mass > .9707.
    assert F('.98527')**2<F('.97077')
    assert F('.000004')**2>F(1,10**11)
    assert (F('.98527')-F('.000004'))**2>F('.9707')
    return dict(bounds=rows,paired_cost_ceiling='.02923',necessary_mass_floor='.9707',
                restriction='initial Haar vs target, endpoint statistic only')
if __name__=='__main__':print(json.dumps(run(),indent=2))
