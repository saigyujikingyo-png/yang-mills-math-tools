"""Independent deterministic finite checks for OR. No Wilson sampling."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import math
import os
import re
import subprocess
import sys

import numpy as np


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / 'VerifiedCore'
    release = (core / 'lean-toolchain').read_text().strip()
    assert release == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake' / 'packages').glob('*/.lake/build/lib/lean'))
    if not libs:
        raise RuntimeError("Mathlib cache required for --lean")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    path = here / 'Audit.lean'
    proc = subprocess.run(['elan', 'run', release, 'lean', '-j2',
                           '-DwarningAsError=true', str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end='')
    proc.check_returncode()
    results = re.findall(r"'Orbit224\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Orbit224\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 45
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)

def close(x, y, scale=3.e-9):
    assert np.allclose(x, y, atol=scale, rtol=scale), (x, y)



from itertools import combinations

def orphan(l,w):
    """Enumerate all free y- and x-link source bits, with end labels fixed.
    Pick every row's first horizontal jump. Test the actual incidence
    matrix of the mixed plaquette turns on bottom vertices modulo 2.
    """
    b = (2*l-1)*w
    full=1<<b
    ncert=0
    singular=0
    for start in range(0,full,8192):
        n=min(8192,full-start)
        rows=np.arange(start,start+n,dtype=np.uint32)
        bits=((rows[:,None] >> np.arange(b))&1).astype(np.int8).reshape(n,2*l-1,w)
        y=np.concatenate([np.zeros((n,1,w),np.int8), bits[:,:l-1,:],
                          np.ones((n,1,w),np.int8)],axis=1)
        x=bits[:,l-1:,:]
        jump=y[:,:l,:]^y[:,1:,:]
        assert (jump.sum(axis=1)%2==1).all()
        col=jump.argmax(axis=1)
        t=np.arange(n)[:,None]
        j=np.arange(w)
        left=y[t,col,j]
        right=y[t,col+1,j]
        bot=x[t,col,j]
        top=x[t,col,(j+1)%w]
        assert np.all(left+right==1)
        xbot=col+(bot==left)
        xtop=col+(top==left)
        assert np.all((bot^left)+(bot^right)==1)
        assert np.all((top^left)+(top^right)==1)
        # row j has pivots exactly (xbot[j],j), (xtop[j],j+1 mod w)
        m=np.zeros((n,w,w),np.uint8)
        m[:,j,j]=1
        m[:,j,(j+1)%w]=(xtop==np.roll(xbot,-1,axis=1))
        assert np.all(m[:,:-1,:-1]==np.triu(m[:,:-1,:-1]))
        # eliminating the bottom pivots in order leaves a single entry
        for i in range(w-1):
            assert (m[:,i,i]==1).all()
            m[:,-1,:] ^= m[:,-1,i:i+1]*m[:,i,:]
        assert not np.any(m[:,-1,:-1])
        singular+=np.count_nonzero(m[:,-1,-1]==0)
        ncert+=n
    assert ncert==full and 0<singular<ncert
    return ncert, int(singular)


def two_sided():
    # finite two-end identity, without assuming a normalized crossed law
    trials=0
    for d,c in product(range(1,6),repeat=2):
        for x,y,s,t in product(range(1,7),repeat=4):
            p=F(d*x,s)
            q=F(c*y,t)
            sub=min(p,q)
            # price both ends at once
            z=F(s*y,t*x)
            assert sub**2 <= (p*z)*(q/z)
            assert sub/2 <= p*q/(p+q) <= sub
            trials+=1
    return trials


def trace_count():
    # Cubical cell complex T=1. Keep the ty,tz strip first, a seam tree,
    # one bottom disk with a plaquette omitted and a temporal spanning tree.
    trials=0
    for t,y,z in product(range(3,9),range(3,10),range(3,10)):
        V=t*y*z
        A=y*z
        terms=V-1+A-1+2*(V-A)+A-1
        assert terms==3*V-3
        assert 8*V-(2*V-1)-2*terms==7
        # explicit bottom yz dual tree elimination, no hidden wrap edge
        alive={(i,j) for i in range(y) for j in range(z)}
        alive.remove((0,0))
        used=set()
        for i,j in product(range(y),range(z)):
            if (i,j)==(0,0):
                continue
            parent=(i-1,j) if i else (0,j-1)
            edge=('z',i,j) if i else ('y',i,j)
            assert parent not in alive and edge not in used
            used.add(edge)
            alive.remove((i,j))
        assert len(used)==A-1 and not alive
        trials+=1
    return trials


def threshold():
    exact=robust=0
    grid=8
    for a,b,c,d in product(range(grid+1),repeat=4):
        s=sum(int(a>i)-int(b>i) for i in range(grid))
        t=sum(int(c>j)-int(d>j) for j in range(grid))
        assert s*t==(a-b)*(c-d)
        exact+=1
    # Giving a local letter its own reversal costs nothing in an
    # interior product of adjacent signs. Independently shuffling the
    # bits of the two words need not have this property.
    vectors=list(product((-1,0,1),repeat=3))
    def dot(x,y):
        return sum(a*b for a,b in zip(x,y))
    for a,b,c in product(vectors,repeat=3):
        f=dot(a,b)*dot(b,c)
        rev=tuple(-s for s in b)
        assert f==dot(a,rev)*dot(rev,c)
        for i in range(3):
            flip=tuple(s if i!=j else -s for j,s in enumerate(b))
            if f*dot(a,flip)*dot(flip,c)<0:
                robust+=1
    assert robust>0
    return exact,robust

# Exact integer rays: positive scalar multiples of a quaternion are identified.
def mul(a,b):
    t,x,y,z=a
    h,i,j,k=b
    return (t*h-x*i-y*j-z*k,t*i+h*x+y*k-z*j,
            t*j+h*y+z*i-x*k,t*k+h*z+x*j-y*i)

def bar(a):
    t,x,y,z=a
    return (t,-x,-y,-z)

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

def same(a,b):
    return dot(a,b)>0 and dot(a,b)**2==dot(a,a)*dot(b,b)

def perpendicular(v):
    if not any(v):
        return (1,0,0,0)
    i=next(i for i in range(4) if v[i])
    j=(i+1)%4
    return tuple(v[i]*(q==j)-v[j]*(q==i) for q in range(4))

def solve(x,y):
    # Uses equal lengths input, all intermediate values are integer rays.
    assert dot(x,x)==dot(y,y)
    g3=perpendicular([i-j for i,j in zip(x,bar(y))])
    u=mul(x,bar(g3))
    v=mul(y,g3)
    assert u[0]==v[0] and dot(u,u)==dot(v,v)
    a=tuple(i+j for i,j in zip(bar(u)[1:],v[1:]))
    if not any(a):
        if not any(v[1:]):
            g1=(1,0,0,0)
        else:
            # spatial vector orthogonal to v
            i=next(i for i in range(3) if v[i+1])
            j=(i+1)%3
            g1=(0,)+tuple(v[i+1]*(q==j)-v[j+1]*(q==i) for q in range(3))
    else:
        g1=(0,)+a
    g2=mul(bar(g1),u)
    return g1,g2,g3

def pairs():
    count=two=no=base=0
    for norm in (1,2,3,4,5,9,15,25):
        h=math.isqrt(norm)
        values=[p for p in product(range(-h,h+1),repeat=4) if dot(p,p)==norm]
        for x,y in product(values,repeat=2):
            g,h,k=solve(x,y)
            assert same(x,mul(mul(g,h),k))
            assert same(y,mul(mul(bar(g),bar(h)),bar(k)))
            count+=1
            two+=x[0]==y[0]
            no+=x==bar(y)
            # Apply the gauge-assisted swap to a star, both orientations
            a=mul(bar(x),g)
            b=mul(y,h)
            for orig in (True,False):
                l,r=(a,b) if orig else (bar(a),bar(b))
                u=mul(g,l)
                v=mul(bar(g),r)
                if not orig:
                    u,v=bar(u),bar(v)
                # τ, G^-1, τ, G in time order, only replica 1 has gauge changed
                u1=mul(g,a) if orig else mul(a,bar(g))
                v1=mul(bar(g),b) if orig else mul(b,g)
                assert same(u1,u) and same(v1,v)
                base+=1
    return count,two,no,base

def commutators():
    total=0
    for t,s in product(range(-15,16),range(1,13)):
        g,h=(t,s,0,0),(t,0,s,0)
        k=bar(mul(h,g))
        a=mul(mul(g,h),k)
        assert a[0]==(s*s+t*t)**2-2*s**4
        b=mul(mul(bar(g),bar(h)),bar(k))
        assert b[1:]==(0,0,0) and b[0]>0
        total+=1
    return total

def measure():
    # Compare radial law to every sine character (Gauss-Chebyshev
    # of second kind in s, Gauss-Legendre in direction cosine).
    n=96  # degree in cos(s) reaches 158 for the 80th character
    s=np.arange(1,n+1)*np.pi/(n+1)
    q,w=np.polynomial.legendre.leggauss(n)
    vals=np.cos(s[:,None])**2+np.sin(s[:,None])**2*q
    weight=w*np.sin(s[:,None])**2/(n+1)
    prev=np.zeros_like(vals)
    curr=np.ones_like(vals)
    # f3= (pi-theta)/(2 sin theta). Under Haar, n-th character
    # integrates to (1/pi) int_0^pi (pi-theta)*sin(n*theta)=1/n.
    for j in range(1,81):
        close((curr*weight).sum(),1/j,3.e-12)
        prev,curr=curr,2*vals*curr-prev
    t=np.arange(1,4096)*np.pi/4096
    d=(np.pi-t)/(2*np.sin(t))
    assert np.min(d)>.5
    return 80,len(t)

def repair():
    # Check OR8 on every Q8 choice for each endpoint gauge,
    # the normal links, and the tangential boundary link.
    G=[x for x in product((-1,0,1),repeat=4) if dot(x,x)==1]
    trials=0
    for s,t,l,r,a in product(G,repeat=5):
        kernel=mul(bar(s),t)
        b,c=mul(kernel,r),mul(bar(kernel),l)
        assert mul(kernel,c)==l and mul(bar(kernel),b)==r
        # Both at the same site in the temporary gauge
        assert mul(s,b)==mul(t,r)
        assert mul(t,c)==mul(s,l)
        # exactly conjugate the neighbor transport back after a gauge
        assert mul(bar(s),mul(mul(s,a),bar(t)))==mul(a,bar(t))
        trials+=1
    return trials


if __name__=='__main__':
    print('OR3/25 prices',two_sided())
    for l,w in ((2,3),(2,4),(3,3),(2,6),(3,4)):
        print('OR4-5 grid, masks, last redundant',l,w,*orphan(l,w))
    print('OR6a tree sizes',trace_count())
    print('OR8 paired Q8 updates',repair())
    print('OR12-16 thresholds, bitwise counterexamples',*threshold())
    print('OR18-19 targets, two eligible, inverse pairs, star checks',*pairs())
    print('OR20 commutators',commutators())
    print('OR22 sine moments, radial lower bound tests',*measure())
    if '--lean' in sys.argv:
        lean()
    print('OR passed. Independent finite checks and scalar lemmas only.')
