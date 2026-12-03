"""Exact controls for the cubic benchmark and its signed spatial deductions."""
from fractions import Fraction as F
from itertools import product
import json

from .shear_tail_benchmark import B, PAIRS, K, benchmark, contact_polynomials, contact_row


def ev(poly,x):
    return sum(y*x**j for j,y in enumerate(poly))


def exact():
    count=0; equal_points=0
    for b in (F(1,2),F(2,3),B):
        for a in (b/9,b/3,3*b/4):
            for x in [F(i,120) for i in range(121)]+[a,b]:
                delta=K(x,a)-(K(b,a) if x>=b else 0)
                assert delta>=0
                for weighted in (False,True):
                    r=(x-a)*(x-b)
                    if weighted:
                        r*=x+2*a; s=max(b*b,(1+2*a)*(1-b))*(x+2*a)
                    else: s=max(b*b/(2*a),1-b)
                    assert s>0 and r*r<=s*delta
                    if x in (a,b):
                        assert r==0 and delta==0
                        equal_points+=1
                    count+=1
    a=F(benchmark()['tangent'])
    x=(a,F(1,3),B,F(9,10))
    v=(F(1,2),F(2,3),F(1,3),F(1,4))
    h=((F(1),F(1),F(-1),F(2)),(F(0),F(3,2),F(1),F(-1)),
       (F(1,4),F(1),F(0),F(0)),(F(0),F(-1),F(1,3),F(1,7)))
    raw=[]
    for j in range(3):
        raw.extend(sum(h[u][i]*h[w][i]*z**j for i,z in enumerate(x)) for u,w in PAIRS)
    for j in range(4):
        raw.extend(sum(g[i]*v[i]*z**j for i,z in enumerate(x)) for g in h)
    for j in range(4): raw.append(sum(w*w*z**j for w,z in zip(v,x)))
    assert len(raw)==50
    signed=0
    c=[F(1,7),-F(1,5),F(3,7),F(1,11)]
    H=[sum(w*g[k] for w,g in zip(c,h)) for k in range(4)]
    for weighted in (False,True):
        r,s=contact_polynomials(a,weighted)
        direct=sum(2*u*w*ev(r,z)-u*u*ev(s,z) for u,w,z in zip(H,v,x))
        compiled=sum(u*w for u,w in zip(contact_row(a,weighted,c),raw))
        assert direct==compiled
        true_slow=sum(w*w for z,w in zip(x,v) if z>=B)
        assert K(B,a)*true_slow+direct<=sum(w*w*K(z,a) for w,z in zip(v,x))
        signed+=1
    # A true spatial word with support away from the two extremal nodes.
    r,s=contact_polynomials(a,False)
    witness_gain=v[1]**2*ev(r,x[1])**2/ev(s,x[1])
    assert witness_gain>0
    # Difference between the orientation-averaged old traceless source
    # and each original axis difference is a factor of 3 in the raw covariance.
    for u,w in product(((1,2,-3),(0,2,-2),(3,-1,-2)),repeat=2):
        assert sum((u[i]-u[(i+1)%3])*(w[i]-w[(i+1)%3]) for i in range(3))==3*sum(i*j for i,j in zip(u,w))
    return {'pointwise_psd_checks':count,'zeros_on_contact_nodes':equal_points,
            'signed_expansions_on_four_nonorthogonal_words':signed,'positive_control_raw_deduction':str(witness_gain),
            'traceless_source_normalizations':9}


if __name__=='__main__':
    print(json.dumps(exact(),indent=2))
