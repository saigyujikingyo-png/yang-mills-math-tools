"""Independent deterministic finite checks for PA. No Wilson sampling."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import math
import os
import re
import runpy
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
    results = re.findall(r"'Path213\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Path213\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 59
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)

def close(x, y, scale=3.e-9):
    assert np.allclose(x, y, atol=scale, rtol=scale), (x, y)

from collections import Counter
from functools import lru_cache


def combine(*terms):
    c = Counter()
    for sign, term in terms:
        for k, v in term.items():
            c[k] += sign*v
    return {k: v for k, v in c.items() if v}


def info(x, y, w):
    assert x & y == x & w == y & w == 0
    c = Counter([x | y | w, w])
    c.subtract([x | w, y | w])
    return {k: v for k, v in c.items() if v}



def comb(*args):
    return combine(*[(1,t) if not isinstance(t,tuple) else t for t in args])


def chain_coefficients():
    # Full L*,R* include each end wall. Strip F is independent of outside | X,Y.
    # Randomize which portions of the two end walls also serve as known seams.
    masks = [1 << i for i in range(12)]
    x,x0,l1,l2,y,y0,r1,r2,f0,f1,f2,f3 = masks
    l, r, f = l1 | l2, r1 | r2, f0 | f1 | f2 | f3
    X,Y = x | x0,y | y0
    xl,yr = X | l, Y | r
    n = 0
    for i in range(1,16):
        for j in range(1,16):
            a,b = i,j << 4
            for z in [0,x0,y0,x0|y0]:
                a0,b0 = a & ~z,b & ~z
                for F0 in [f,f0 | f1,f3]:
                    c = z | F0
                    d = comb(info(X & ~z,Y & ~z,c),
                             info(xl & ~z,yr & ~z,z),(-1,info(X & ~z,Y & ~z,z)),
                             (-1,info(l,F0,X|z)),(-1,info(r,F0,Y|z)),
                             (-1,info(xl & ~(a|z),yr & ~z,a | c)),
                             (-1,info(a0,yr & ~(b|z),b | c)),
                             info(l|r,F0,X | Y))
                    assert d == info(a0,b0,c)
                    aa = a0 & (l2 | x0)
                    bb = b0 & (r1 | y0)
                    assert comb(info(aa,b0,c),info(a0 ^ aa,bb,c|aa),
                                info(a0 ^ aa,b0 ^ bb,c|aa|bb)) == d
                    n += 1
    return n


def contour(n):
    # Number each side with n bins, each has left, centre and right subinterval.
    # On both axes physical coordinates increase to the right/up.
    W = 3*n
    N = 4*W
    full = (1 << N)-1
    sides = [((1 << W)-1) << (s*W) for s in range(4)]
    A,B,C,D = sides

    def cell(side,coord):
        return 1 << ((side%4)*W+(coord if side in [1,2] else W-1-coord))

    def axis(bit):
        return (bit.bit_length()-1)//W

    def coord(bit):
        s = axis(bit)
        k = (bit.bit_length()-1)%W
        return k if s in [1,2] else W-1-k

    def mid(s,k):
        return cell(s,3*k+1)

    def hole(x):
        return x | (x << 1) | (x >> 1)

    def step(x,d):
        return 1 << ((x.bit_length()-1 + d) % N)

    def walk(x,y,d=1):
        assert x and y and not x & y
        start = [1 << i for i in range(N) if x>>i & 1 and not x&step(1<<i,d)]
        assert len(start)==1
        z = step(start[0],d)
        out = 0
        while not z & y:
            assert not z & (x | out)
            out |= z
            z = step(z,d)
        return out

    def U(x,y):
        assert not x & y
        return info(x,y,full ^ (x|y))

    negative = []
    positive = []
    charges = []
    def pay(s,b,t,d):
        # d is traversal from old s through gap towards new b then t.
        past, gap, other = walk(s,b,d), walk(b,t,d),walk(t,s,d)
        assert gap and other and (past|s|gap|other|b|t)==full
        X = past | s
        assert not X & (b|t|gap|other)
        plus = info(X,t,gap|other)
        minus = info(past|b,t,gap|other)
        assert comb(U(b,t),plus,(-1,minus))==U(s,t)
        f = cell((axis(b)+2)%4,coord(b))
        assert f & other == f and coord(f) == coord(b)
        assert step(f,1) & other and step(f,-1) & other
        left,right = walk(f,b,d),walk(b,f,d)
        assert left & X == X and right & t == t
        z1,z2 = left ^ X,right ^ t
        assert z1 | z2 | f == gap | other
        assert not (z1|z2) & f
        # Check no point of either arc crosses through the other end wall.
        def projected_side(bit):
            return (0 if axis(bit)==0 else W-1 if axis(bit)==2 else coord(bit)) if axis(b)%2 else (
                0 if axis(bit)==1 else W-1 if axis(bit)==3 else coord(bit))
        ll = [projected_side(1<<k) for k in range(N) if left>>k & 1]
        rr = [projected_side(1<<k) for k in range(N) if right>>k & 1]
        assert max(ll)<coord(f)<min(rr) or max(rr)<coord(f)<min(ll)
        pos = info(left,right,f)
        neg = [info(z1,right,f),info(X,z2,z1|f),minus]
        assert comb(pos,*[(-1,q) for q in neg]) == comb(U(s,t),(-1,U(b,t)))
        positive.append(pos)
        negative.extend(neg)
        charges.append(axis(b)%2)

    def switch():
        positive.extend([info(A,C,B),info(A,C,D),info(B,D,0)])
        negative.extend([info(A,C,0),info(B,D,A),info(B,D,C)])
        charges.extend([1,1])

    def compute(b,d):
        negative.clear()
        positive.clear()
        charges.clear()
        # Simultaneous translation/reflection used only in selecting positions.
        # For mixed sides, C -> b, A -> aux, aux -> d.
        if axis(b)==1 and axis(d)==2:
            assert coord(b)>3
            p = mid(3,0)
            pay(C,b,A,-1)
            pay(A,p,b,-1)
            pay(p,d,b,-1)
            assert charges==[1,1,0]
        elif axis(b) in [1,2] and axis(d)==axis(b):
            s=axis(b)
            if s==2:
                switch()
            left,right=sides[s-1],sides[s+1]
            assert coord(b)<coord(d)
            pay(left,b,right,1)
            pay(right,d,b,-1)
        elif axis(b) in [1,2] and axis(d)==(axis(b)+2)%4:
            s=axis(b)
            if s==2:
                switch()
            left,right=sides[s-1],sides[s+1]
            assert coord(b)>coord(d)
            pay(right,b,left,-1)
            pay(left,d,b,-1)
        else:
            raise ValueError("bad geometry")
        assert comb(U(b,d),*positive,*[(-1,q) for q in negative]) == U(A,C)
        # Enlarge both target arcs with arbitrary guards. Use cyclic order.
        assert not hole(b) & hole(d)
        m = min(walk(hole(b),hole(d)).bit_count(),walk(hole(d),hole(b)).bit_count())
        saved = len(negative)
        reps=0
        for k in [0,min(1,m//3),m//3]:
            x,y = hole(b),hole(d)
            for _ in range(k):
                x |= ((x<<1)|(x>>1)|(x<<(N-1))|(x>>(N-1))) & full
                y |= ((y<<1)|(y>>1)|(y<<(N-1))|(y>>(N-1))) & full
            assert not x&y
            negative[saved:] = [info(x^b,d,full^(x|d)),info(y^d,x,full^(y|x))]
            assert comb(U(x,y),*positive,*[(-1,q) for q in negative])==U(A,C)
            assert charges.count(1)==2 and charges.count(0)<=2
            assert 2*len(positive)+len(negative)+5*len(charges)<=45
            assert len(positive)+len(negative)+5*len(charges)<=40
            reps+=1
        return reps

    counts = Counter()
    for i,j in product(range(n), repeat=2):
        if i>j:
            for s in [1,2]:
                counts['same']+=compute(mid(s,j),mid(s,i))
                counts['opposite']+=compute(mid(s,i),mid((s+2)%4,j))
        if i>0:
            counts['mixed']+=compute(mid(1,i),mid(2,j))
    return counts


def columns():
    n=0
    for m in range(2,26):
        X,Y=1,2
        F=(1<<(m+3))-4
        Z=X|Y|4
        words = [1<<(3+i) for i in range(m)]
        assert Z | sum(words) == X|Y|F
        U = info(X,Y,F)
        for i in range(m):
            for j in range(m):
                if i==j:
                    continue
                h,g=words[i],words[j]
                r=F^(h|g)
                assert comb(info(X,Y,h|r),info(X,g,Y|r),
                            (-1,info(X,g,h|r)),(-1,info(h,g,Y|r)),
                            info(h,g,X|Y|r))==U
                n+=1
        full = F|X|Y
        lhs = Counter({full:m-1,Z:1})
        lhs.subtract([full^i for i in words])
        rhs = [info(i,sum(words[j+1:]),Z|sum(words[:j])) for j,i in enumerate(words[:-1])]
        assert comb(*rhs) == dict(lhs)
        for j,i in enumerate(words[:-1]):
            assert comb(info(i,words[-1],full^(i|words[-1])),
                        info(i,sum(words[j+1:-1]),Z|sum(words[:j])))==rhs[j]
    return n

def marg(arr,*keep):
    return arr.sum(axis=tuple(i for i in range(arr.ndim) if i not in keep),keepdims=True)


def normalize(arr):
    return arr/arr.sum()


def ilog(p,x,y,z):
    f=lambda s:np.log(marg(p,*s))
    return f(x+y+z)+f(z)-f(x+z)-f(y+z)


def circle():
    rng = np.random.default_rng(3231407)
    n,tail=0,0
    for l in [2,3]:
        # Bit x0/y0 glued at the wall. Real return R is generally nonconstant.
        for _ in range(24):
            left = np.exp(rng.normal(size=(l,2,l,1,1,1,1)))
            middle=np.exp(rng.normal(size=(l,2,1,l,2,l,1)))
            right=np.exp(rng.normal(size=(1,1,1,l,2,1,l)))
            ret=np.exp(rng.normal(size=(1,1,l,1,1,1,l)))
            p=normalize(left*middle*right*ret)
            L,X,Y,R,F=(2,),(0,1),(3,4),(6,),(5,)
            xl,yr=X+L,Y+R
            i=lambda x,y,z:ilog(p,x,y,z)
            for z in [(),(1,),(4,),(1,4)]:
                cut=lambda arg:tuple(j for j in arg if j not in z)
                G=F+z
                w=i(cut(X),cut(Y),G)
                ext=i(cut(xl),cut(yr),z)-i(cut(X),cut(Y),z)
                val=w+ext-i(L,F,X+cut_if(z,1))-i(R,F,Y+cut_if(z,4))
                close(i(cut(xl),cut(yr),G),val)
                close(i(L,R,G),val-i(cut(X),cut(yr),G+L)-i(L,cut(Y),G+R))
                assert (p*ext).sum()>=-1.e-10
                n+=p.size
                tail += int(np.max(ext)>0.1)
    assert tail>120
    return n,tail


def cut_if(z,i):
    return tuple(h for h in z if h!=i)


def generator():
    rng=np.random.default_rng(917043)
    counts=0
    for n,m in product((2,3),range(2,7)):
        shape=(n,)*m
        axes=tuple(range(m))
        for _ in range(32):
            p=normalize(np.exp(rng.normal(size=shape)))
            prod=np.ones(shape)
            for j in axes:
                prod*=p/p.sum(axis=j,keepdims=True)
            d=np.log(prod/p)
            # Non-independent conditional law, true auxiliary variable.
            r=1+int(rng.integers(6))
            post=np.exp(rng.normal(size=(r,)+shape))
            post/=post.sum(axis=0,keepdims=True)
            joint=post*p[None]
            expect=0.
            reconstruct=np.zeros(shape)
            weights=[]
            for part in joint:
                w=part.sum()
                given=part/w
                ref=np.ones(shape)
                for j in axes:
                    ref*=marg(given,j)
                ell,extra=np.log(given/p),np.log(given/ref)
                expect+=float((part*np.exp((d-ell-(m-1)*extra)/m)).sum())
                reconstruct+=w*ref
                weights.append(w)
            assert expect<=1.+1.e-11
            a=1-1/m
            lhs=(np.exp(d/m)*p**(1/m)*reconstruct**a).sum()
            rhs=sum(w**a for w in weights)
            assert lhs<=rhs+1.e-11 and rhs<=r**(1/m)+1.e-11
            tv=np.abs(reconstruct-p).sum()/2
            # Simultaneous check for all thresholds in the finite support.
            idx=np.argsort(-d.ravel())
            mass=np.cumsum(p.ravel()[idx])
            overlap=np.cumsum(np.minimum(p,reconstruct).ravel()[idx])
            bound=rhs*np.exp(-d.ravel()[idx]/m)
            assert (mass<=tv+bound+1.e-11).all()
            assert (overlap<=bound+1.e-11).all()
            counts+=d.size
    return counts


def sharp():
    counts=0
    for m in range(2,19):
        for n in (2,3,4,7,8,11,16,23,32,64):
            # Rational enumeration after quotient by total residue.
            for err in (F(0),F(1,n),F(1,n*n),F(1),F(3,5)):
                base=F(1,n**m)
                hi=(1-err)*n+err
                p=hi*base
                low=err*base
                q=F(n)**(m-1)
                assert q*(p+(n-1)*low)==1
                assert (p/(base*n))**m/p==hi**(m-1)
                # PA24 for a positive uniform background and a codebook
                # supported on r compatible words with unequal weights.
                for r in sorted(set([1,max(1,int(q)//4),int(q)])):
                    prod_mass=min(F(1),r*p)
                    assert prod_mass**m*hi**(m-1)<=r
                    assert (1-err+err/n)==q*p
                    counts+=1
    for b,m in [(1,5),(2,4),(3,3),(4,2)]:
        n=2**b
        for seq in product(range(n),repeat=m):
            val=0
            for a in seq:
                val^=a
            fourier=sum(math.prod(-1 if (a&b0).bit_count()%2 else 1 for a in seq)
                        for b0 in range(n))
            assert fourier==n*(val==0)
    return counts


def central():
    # For each missing row, a bijection between its possible completions
    # and the omitted row's effect on all remaining column sums.
    total=0
    for m in [2,3,4,5]:
        rng=np.random.default_rng(43210+m)
        a=rng.integers(4,size=(m,m))
        np.fill_diagonal(a,0)
        for i in range(m):
            others=[j for j in range(m) if i!=j]
            hits=Counter()
            for row in product(range(4),repeat=m-1):
                a[i,others]=row
                s=tuple((a.sum(axis=0)[others]%4).tolist())
                hits[s]+=1
                total+=1
            assert len(hits)==4**(m-1) and max(hits.values())==1
        assert math.prod([4**(m-1)]*m)==4**(m*(m-1))
    # Check PA27 directly, without using its special model.
    rng=np.random.default_rng(122)
    for m in (2,3,4,5):
        p=normalize(np.exp(rng.normal(size=(2,)*2*m)))
        mass=marg(p,*range(m))
        d=-np.log(p)
        o=-np.log(mass)
        rhs=(m-1)*np.log(p/mass)
        for i in range(m):
            p0=p.sum(axis=(i,i+m),keepdims=True)
            p1=mass.sum(axis=i,keepdims=True)
            d+=np.log(p/p0)
            o+=np.log(mass/p1)
            rhs-=np.log(p0/p1)
        close(d-o,rhs)
    return total


def matching():
    rng=np.random.default_rng(9271)
    tests=0
    for m in range(2,8):
        dims=(2,)*m
        for _ in range(15):
            p=normalize(np.exp(rng.normal(size=dims)))
            z=tuple(np.arange(m))
            for msk in range(1,2**m-1,2):
                S=tuple(j for j in z if msk>>j & 1)
                F=tuple(j for j in z if j not in S)
                u,v=marg(p,*S),marg(p,*F)
                rat=p/(u*v)
                close(np.sum(u*rat,axis=S),1.)
                # Remaining columns need not have their true joint law.
                err=np.any((u*(rat>2.)).sum(axis=S)>.5000000001)
                assert not err
                i,j=S[0],F[-1]
                a,b=S[1:],F[:-1]
                close(np.log(rat),ilog(p,a,F,())+ilog(p,(i,),b,a)+ilog(p,(i,),(j,),a+b))
                tests+=2**len(F)
    return tests


def main():
    print("PA3/5 coefficient tests",chain_coefficients())
    print("PA7-10 contour and endpoint checks",
          sum((contour(n) for n in (2,4,5,8,15,20)),Counter()))
    print("PA12-16 two columns, order and sign", columns())
    print("PA3 return, points and nonzero cases",circle())
    print("PA17-22 mixtures and joint charges",generator())
    print("PA23-24 exact comparisons",sharp())
    print("PA27 two centre bits per column",central())
    print("PA32-33 conditional tests",matching())
    runpy.run_path(str(Path(__file__).resolve().with_name('rows.py')),run_name='__main__')
    if '--lean' in sys.argv:
        lean()
    print("Path213 OK")


if __name__ == '__main__':
    main()
