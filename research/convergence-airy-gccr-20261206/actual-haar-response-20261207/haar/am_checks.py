#!/usr/bin/env python3
"""Exact finite checks for AM1–AM3; standard library only.

Accepted inequalities use Fraction/integer arithmetic. Decimal strings are display.
No MC, no model invocation, no spectral or continuum assertion.
"""
import hashlib
import json
from decimal import Decimal, localcontext
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path

BASE = Path(__file__).resolve().parent


def z4_enclosure(x, terms=60):
    x = F(x)
    assert x >= 0
    a = F(1)
    s = a
    for k in range(terms):
        a *= x*x/F(4*(k+1)*(k+2))
        s += a
    first = a*x*x/F(4*(terms+1)*(terms+2))
    ratio = x*x/F(4*(terms+2)*(terms+3))
    assert ratio < 1
    return s, s+first/(1-ratio)


def decimal(x, places=35):
    with localcontext() as c:
        c.prec = places
        return str(Decimal(x.numerator)/Decimal(x.denominator))


def rational_ceiling(x, denominator=10**12):
    y=x*denominator
    return F((y.numerator+y.denominator-1)//y.denominator, denominator)


def am1():
    rows=[]
    for b in [F(1,2),F(3,4),F(1),F(5,4)]:
        zz={i:z4_enclosure(i*b) for i in [1,2,4,6]}
        num=(zz[6][1]-6*zz[4][0]+15*zz[2][1]-10)/32
        den=6*zz[1][0]-5+3*b**4/16
        upper=rational_ceiling(num/den,10**15)
        rows.append({'beta':str(b),'rational_upper':str(upper),'decimal_upper':decimal(upper)})
    # Sixth Haar moment on S3: (1*3*5)/(4*6*8).
    assert F(1*3*5,4*6*8)==F(5,64)
    # Coefficient of beta^6 in M6 from the exact positive Bessel series.
    import math
    assert F(6**6-6*4**6+15*2**6,32*4**3*math.factorial(3)*math.factorial(4))==F(5,64)
    return rows


def sites(shape):
    return product(*(range(n) for n in shape))


def shift(x,d,shape):
    y=list(x); y[d]=(y[d]+1)%shape[d]; return tuple(y)


def face_edges(x,a,b,shape):
    return ((x,a),(shift(x,a,shape),b),(shift(x,b,shape),a),(x,b))


def selected(edge):
    x,d=edge;a,b,c,e=(v%2 for v in x)
    return [(b==c==e),(c!=a and e==a),(b==a and e!=a),(c==a and b!=a)][d]


def star_kernel(L):
    shape=(L,)*4;edge=((0,0,0,0),0)
    star=[]
    for x in sites(shape):
        for a,b in combinations(range(4),2):
            if edge in face_edges(x,a,b,shape):star.append((x,a,b))
    assert len(star)==6
    idx={p:i for i,p in enumerate(star)}
    rows=[]
    for x in sites(shape):
        for a,b,c in combinations(range(4),3):
            faces=[(x,a,b),(shift(x,c,shape),a,b),(x,a,c),(shift(x,b,shape),a,c),(x,b,c),(shift(x,a,shape),b,c)]
            row=0
            for p in faces:
                if p in idx:row^=1<<idx[p]
            if row:rows.append(row)
    kernel=[s for s in range(64) if all((s&r).bit_count()%2==0 for r in rows)]
    assert kernel==[0,63]
    return {'shape':shape,'star_size':6,'closed_masks':kernel,'equations':len(rows)}


def geometry(shape):
    assert all(n%2==0 and n>=2 for n in shape)
    full_count=0;marked_count=0;stars={};perstack={}
    for x in sites(shape):
        for a,b in combinations(range(4),2):
            free=[e for e in face_edges(x,a,b,shape) if selected(e)]
            assert len(free)==1
            full_count+=1
            if (a,b)==(2,3) and x[2]%2==0 and x[3]%2==0:
                key=(x[2],x[3]);e=free[0]
                assert e not in stars
                stars[e]=key;perstack[key]=perstack.get(key,0)+1
                marked_count+=1
    A=shape[0]*shape[1];K=shape[2]*shape[3]//4
    assert len(perstack)==K and all(n==A for n in perstack.values())
    assert marked_count==A*K
    return {'shape':shape,'all_faces_checked':full_count,'marked_faces':marked_count,'stacks':K,'faces_per_stack':A,'max_marked_faces_in_private_star':1}


def cocycle_and_relocation_check(shape=(4,4,4,4)):
    # Every marked stack is a closed 2-cochain. Explicit 3-link segment moves
    # stack (0,0) to (a,0); a 2-link segment then moves it to (a,b).
    def twist(x,mu,nu,a,b):
        return int((mu,nu)==(2,3) and x[2]==a and x[3]==b)
    def cochain(x,d,a,b):
        # First move x2=0 to a at x3=0 using positive 3-links x2=1..a.
        # Then move x3=0 to b at x2=a using positive 2-links x3=1..b.
        return int((d==3 and 1<=x[2]<=a and x[3]==0) ^ (d==2 and x[2]==a and 1<=x[3]<=b))
    checks=0
    for a in range(shape[2]):
        for b in range(shape[3]):
            for x in sites(shape):
                for mu,nu in combinations(range(4),2):
                    delta=0
                    for y,d in face_edges(x,mu,nu,shape):delta^=cochain(y,d,a,b)
                    expected=twist(x,mu,nu,0,0)^twist(x,mu,nu,a,b)
                    assert delta==expected
                    checks+=1
            for x in sites(shape):
                for mu,nu,rho in combinations(range(4),3):
                    cubefaces=[(x,mu,nu),(shift(x,rho,shape),mu,nu),(x,mu,rho),(shift(x,nu,shape),mu,rho),(x,nu,rho),(shift(x,mu,shape),nu,rho)]
                    assert sum(twist(y,u,v,a,b) for y,u,v in cubefaces)%2==0
    return {'shape':shape,'exact_coboundary_face_checks':checks,'all_stacks_closed':True,'temporal_planes_unchanged':True}


def collapse_check():
    # Exact algebra on a generic positive base-sector pair, including unequal scalars.
    out=[]
    for K in range(2,9):
        w0,w1=F(17,3),F(2,7)
        den=sum((w0 if mask.bit_count()%2==0 else w1) for mask in range(1<<K))
        total=sum((1 if mask.bit_count()%2==0 else -1)*(w0 if mask.bit_count()%2==0 else w1) for mask in range(1<<K))/den
        assert total==(w0-w1)/(w0+w1)
        for character in range(1,(1<<K)-1):
            val=sum((-1 if (mask&character).bit_count()%2 else 1)*(w0 if mask.bit_count()%2==0 else w1) for mask in range(1<<K))
            assert val==0
        out.append({'marks':K,'total_parity':str(total),'proper_nonempty_characters_zero':(1<<K)-2})
    return out


def certificate(beta,n):
    lo4,_=z4_enclosure(4*beta)
    _,hi6=z4_enclosure(6*beta)
    ratio=rational_ceiling(hi6/lo4)
    r=(ratio**4-1)/(ratio**4+1)
    K=(n//2)**2
    upper=r**K
    assert 40000*upper.numerator<upper.denominator
    display_upper={F(3,10):F(2873,10**10),F(1,2):F(2089,10**9),F(3,4):F(125,10**7),F(1):F(1837,10**8)}[beta]
    assert upper < display_upper < F(1,40000)
    # Store compact exact inputs; the accepting rational power is reproducible.
    return {'beta':str(beta),'shape':[2,2,n,n],'K':K,'R_upper':str(ratio),'r_upper':str(r),'b_upper_decimal':decimal(upper),'outward_display_upper':decimal(display_upper),'accepted_exact_integer_comparison':True}


def main():
    certs=[certificate(b,n) for b,n in [(F(3,10),8),(F(1,2),14),(F(3,4),32),(F(1),82)]]
    result={
      'status':'PASS',
      'scope':'Exact finite conditional/original Wilson parity, not physical spectrum or continuum',
      'AM1_rational_bounds':am1(),
      'AM2_star_closed_cochains':[star_kernel(L) for L in [2,3,4]],
      'AM2_private_collapse':collapse_check(),
      'AM3_cocycles':cocycle_and_relocation_check(),
      'AM3_geometry':[geometry(tuple(c['shape'])) for c in certs],
      'AM3_exact_certificates':certs,
      'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
      'method':'Fraction/integers and exact cell incidence; Decimal for display only; no Monte Carlo'
    }
    print(json.dumps(result,indent=2))


if __name__=='__main__':main()
