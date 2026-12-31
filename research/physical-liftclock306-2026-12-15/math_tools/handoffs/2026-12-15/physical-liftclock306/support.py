"""Exact affine exponent certificates and combinatorics. No simulation."""
from fractions import Fraction as F
from itertools import product
from collections import Counter

half = F(1,2)
quarter = F(1,4)
def budget(nu, improved=False):
    """All exponents, after division by their target. Each entry affine."""
    w = (nu-1/F(16 if improved else 14))/8
    y = w/20
    a = quarter-3*nu/2+w
    z = half-4*nu+3*w
    l = z+w
    d = -half+l+6*y
    e = -half+y
    f = -half+2*y
    q = a-nu
    t = -2*a+3*q/2
    H = {
        'n/R': nu-a,
        'R/s': a-z,
        's/r': z-l,
        'r/D': -w,
        'd0 b^3/d': e+l+3*y-d,
        'd0 b^6 r': e+2*l+6*y,
        'b^3 r d': 3*y+l+d,
        'd^2/f': 2*d-f,
        'e/f': e-f,
        'f r^2': f+2*l,
        'sd': z+d,
        'Dse': l+w+z+e,
        'operator remainder': f+d+3*l,
        'flat denominator': 4*l-1,
        'wall': 2*z+4*(l-z)-2,
        'HT3 v f^2 J': 4*l+2*f,
    }
    if not improved:
        H['resolvent'] = l-3*nu
        H['E22'] = q-nu
        H['cross (untruncated)'] = f+d+2*l+(3*l+nu)/2
        assert H['resolvent']==-52*w
        assert H['E22']==-27*w
        assert H['cross (untruncated)']==-F(608,5)*w
        if nu==F(2,25): assert f+d+4*l<0
    else:
        H.update({
            'resolvent B r^2 / beta': 4*l-1,
            'v B^2/beta': 4*l-1,
            'v e_1 d r^3/v': f+d+3*l,
            'v d^2 BJ/beta': 2*d+6*l-1,
            'v B^2 d^4 r^4/beta': 4*d+8*l-1,
            'G27 d^2 (short B=1)': 2*d+2*l,
            'E22 convolution': -3*nu,
        })
    H.update({
        'E4 smooth pair': 2*t-a+half,
        'E17 image': half-z-4*nu,
        'E21 QR/s': q+a-z,
        'E7': -half+2*a-t,
        'E9': -half+2*a-3*nu,
        'E14 temporal line': q-2*nu,
        'E20 T': t,
        'E20 eps^2 R^4': -1+4*a,
        'E20 eps R^2': -half+2*a,
        'E21 RT': a+t,
        'E21 eps R^3': -half+3*a,
        'E21 eps^2 R^5': -1+5*a,
        'E21 eps Q R^2': -half+q+2*a,
        'E21 Qmu1': q-2*nu,
        'E21 Qmu2': q-half+2*a,
        'E21 Qmu3': q-half+3*nu/2,
        'E21 Qmu4': 2*q-half+nu,
        'E23': q-a,
        'E23b': t+3*a-half,
        'E24': 3*q-z-4*a+half,
        'E25 cov': a-5*nu,
        'E25 dyadic': a/2-5*nu,
    })
    assert [H[k] for k in ('E4 smooth pair','E17 image','E21 QR/s')]==[-2*w,-3*w,-w]
    return H

def checkaff():
    tot=0
    for improved in [False,True]:
        x=1/F(16 if improved else 14)
        y=F(2,25)
        a,b,c=budget(x,improved),budget(y,improved),budget((x+y)/2,improved)
        for k,v in a.items():
            assert v<=0 and b[k]<0 and c[k]==(v+b[k])/2,(k,v,b[k])
            tot+=1
        # At threshold, only weak bounds; ensure an actual obstruction.
        assert a['E17 image']==0
        assert a['flat denominator' if improved else 'resolvent']==0
        print('affine rows',x,len(a),'saturated at excluded end',sum(v==0 for v in a.values()))
    return tot

def split():
    masks=ages=0
    for k in range(1,11):
        for row in product((0,1),repeat=k):
            t=sum(row)
            for h in range(1,k+1):
                pairs=sum(x*y for x,y in zip(row,row[h:]))
                assert pairs<=t
                counts=Counter(a%h for a,x in enumerate(row) if x)
                assert sum(counts.values())==t and len(counts)<=h
                ages+=1
            masks+=1
    return masks,ages

def seams():
    trials=0
    # SU(2) centre at one seam. In every orthogonal plaquette the
    # two crossing factors cancel. Compare adjacent crossings at all offsets.
    for m in range(4,37):
        for k in range(m):
            for x in range(m):
                edge=lambda i:1-2*(i%m==k)
                assert edge(x)*edge(x)==1
                v=1
                for i in range(m):
                    v*=edge(x+i)
                assert v==-1
                trials+=1
    return trials

if __name__=='__main__':
    print('affine total',checkaff())
    print('supports, lags',split())
    print('fundamental seam',seams())
