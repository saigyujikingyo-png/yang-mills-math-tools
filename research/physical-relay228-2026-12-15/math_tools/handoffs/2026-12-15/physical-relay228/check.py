"""Independent deterministic finite checks for RL. No Wilson sampling."""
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
    results = re.findall(r"'Relay228\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Relay228\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 12
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)

from itertools import permutations, combinations


def case(idx, n, m):
    """A strictly positive binary reciprocal chain with an external link."""
    def edge(i, a, b):
        return 1 + ((idx+5*i+7*a+3*b+idx*a*b+2*i*a*b) % 11)
    def unit(x, y):
        return 1 + (3*x + 2*y + idx + (2+idx)*x*y) % 9
    H = {}
    for i, j in combinations(range(m+1), 2):
        for a, b in product(range(2), repeat=2):
            H[i, j, a, b] = sum(math.prod(edge(i+s, z[s], z[s+1])
                                         for s in range(j-i))
                for tail in product(range(2), repeat=j-i-1) for z in [(a, *tail, b)])
    states = list(product(range(2), repeat=m+1))
    def open_mass(x):
        return math.prod(edge(i,x[i],x[i+1]) for i in range(m))
    def mass(x):
        return open_mass(x)*unit(x[0],x[m])
    # d0 dm = 9, probability P and proxy Q
    Z = sum(map(mass, states))
    Zq = sum(map(open_mass, states))
    h = F(9*Zq, Z)
    cost = sum(F(81*open_mass(x),Z*unit(x[0],x[m])) for x in states)
    assert 1 <= h*h <= cost
    borders = range(2)
    mat = {(a,b):H[0,m,a,b]*unit(a,b) for a,b in product(borders, repeat=2)}
    row = [sum(mat[a,b] for b in borders) for a in borders]
    col = [sum(mat[a,b] for a in borders) for b in borders]
    W = {(a,b):F(Z*z,row[a]*col[b]) for (a,b),z in mat.items()}
    assert all(sum(W[a,b]*col[b] for b in borders)==Z for a in borders)
    assert all(sum(W[a,b]*row[a] for a in borders)==Z for b in borders)
    L = {}
    for i in range(1,m+1):
        for a,b in product(borders, repeat=2):
            t = sum(open_mass(x) for x in states if x[0]==a and x[i]==b)
            ta = sum(open_mass(x) for x in states if x[0]==a)
            tb = sum(open_mass(x) for x in states if x[i]==b)
            L[i,a,b]=F(t*Zq,ta*tb)
    ex = sum(F(mat[a,b],Z)*W[a,b]/L[m,a,b] for a,b in mat)
    assert h*ex<=cost
    menu = list(combinations(range(m+1),2))
    cuts = {J: F(2+(idx+3*J[0]+J[1])%6,3) for J in menu}
    def cross(I,J):
        a,b=I
        c,d=J
        return a<c<b<d or c<a<d<b
    B = max(sum(1/cuts[J] for J in cl) for l in range(1,m+1)
            for cl in combinations(menu,l) if all(cross(I,J) for I,J in combinations(cl,2)))
    odds, pairs = {}, {}
    for i,j in menu:
        for x in product(borders, repeat=n):
            for y in product(borders, repeat=n):
                d = [H[i,j,x[r],y[r]] for r in range(n)]
                pairs[i,j,x,y] = sum(F(H[i,j,x[0],y[r]]*H[i,j,x[r],y[0]],d[0]*d[r])
                                      for r in range(1,n))
    def perm(i,j,x,y,left,right):
        key=i,j,x,y,left,right
        if key not in odds:
            z=[0,0]
            for s in permutations(range(n)):
                z[int(s[0]!=0)]+=math.prod(H[i,j,x[r],y[s[r]]]*unit(left[r],right[s[r]]) for r in range(n))
            odds[key]=F(z[1],z[0])
        return odds[key]
    charge = [F(0)]*3
    # test functions for both exterior changes of measure
    A={J:[F(0)]*4 for J in menu}
    for paths in product(states, repeat=n):
        table=list(zip(*paths))
        l,t=table[0],table[m]
        prob=F(math.prod(map(mass,paths)),Z**n)
        w=W[l[0],t[0]]
        protect=any(L[i,l[0],y]>=L[i,l[0],table[i][0]]
                    for i in range(1,m+1) for y in table[i][1:])
        charge[0]+=protect*prob*w
        failed, missed=False,False
        proxy=F(math.prod(map(open_mass,paths[:2]))*math.prod(map(mass,paths[2:])),
                Zq**2*Z**(n-2))
        for J in menu:
            i,j=J
            x,y=table[i],table[j]
            T=perm(i,j,x,y,l,t)
            C=pairs[i,j,x,y]
            failed |= T>=cuts[J]
            missed |= C>=cuts[J]
            # Test also on asymmetric exteriors. Only the right mark can change in RL12.
            g=lambda r:(1+t[r]+2*y[r]+3*x[0]+5*l[1])*(2+sum(y)*sum(t))
            A[J][0]+=prob*T*g(0)
            A[J][1]+=prob*sum(g(r) for r in range(1,n))
            rho=F(H[i,j,x[0],y[1]]*H[i,j,x[1],y[0]], H[i,j,x[0],y[0]]*H[i,j,x[1],y[1]])
            f=lambda a,b: g(a)*(2+t[b]+3*y[b])
            A[J][2]+=proxy*rho*f(0,1)
            A[J][3]+=proxy*f(1,0)
        charge[1]+=prob*w*failed
        charge[2]+=prob*w*missed
    for p,q,v,z in A.values():
        assert p==q and v==z
    assert charge[0]<=(n-1)*cost
    assert charge[1]<=(n-1)*(cost+B)
    assert charge[2]<=(n-1)*cost*(1+B)
    return len(states)**n,2*len(A)


def common():
    # Unnormalised two-wall transfer with a common D. Divide by the leading
    # eigenvalue exactly using symmetric matrices of constant row sum.
    checks=0
    for j in range(1,9):
        T=np.array([[j+1.,1.],[1.,j+1.]])/(j+2)
        for l in range(2,8):
            H=np.linalg.matrix_power(T,l)
            den=np.sum(H**2)
            p=H**2/den
            W=p/np.outer(p.sum(1),p.sum(0))
            for d in range(1,l):
                E=np.linalg.matrix_power(T,d)
                G=np.linalg.matrix_power(T,l-d)
                R=np.trace(E)*np.trace(G)/den
                joint=np.einsum('xy,yd,dx->xyd',H,E,G)/den
                donor=H*np.sqrt(np.outer(G.diagonal(),E.diagonal()))
                donor/=donor.sum()
                q=np.sqrt(E.diagonal()*G.diagonal())
                q/=q.sum()
                assert np.max(joint-R*donor[:,:,None]*q)<1.e-12
                ax=joint.sum(1)/(joint.sum((0,1))[None,:]*p.sum(1)[:,None])
                assert np.sum(np.sqrt(ax)*joint.sum(1))<=math.sqrt(R)+1.e-12
                for i in range(2):
                    pc=joint[:,:,i]/joint[:,:,i].sum()
                    assert abs(np.sum(W/ax[:,i,None]*np.outer(pc.sum(1),pc.sum(0)))-1)<1.e-11
                    checks+=1
    return checks


def cycle():
    for t in range(2,102):
        M=[[1 if a==b else (t if (b-a)%3==1 else F(1,t**2)) for b in range(3)] for a in range(3)]
        total=[F(0),F(0)]
        for s in permutations(range(3)):
            total[int(s[0]!=0)]+=math.prod(M[i][s[i]] for i in range(3))
        assert sum(M[0][i]*M[i][0] for i in (1,2))==F(2,t)
        assert total[0]==1+F(1,t) and total[1]>=t**3
    return 100


if __name__=='__main__':
    cases=[case(k,n,m) for k in range(1,5) for n,m in [(2,3),(3,2),(2,4)]]
    print('RL: reciprocal batches / exterior identities',tuple(map(sum,zip(*cases))))
    print('RL: common D checks / longer cycles',common(),cycle())
    if '--lean' in sys.argv:
        lean()
