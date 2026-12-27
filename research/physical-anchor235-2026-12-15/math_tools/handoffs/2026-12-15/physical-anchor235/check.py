"""Offline checks of the ANC finite estimates. No production sampling."""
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
    results = re.findall(r"'Anchor235\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Anchor235\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 43
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)





stats = {}
def record(name, count=1):
    stats[name] = stats.get(name, 0) + count


def close(a, b=0., tol=5e-11):
    err = float(np.max(np.abs(np.asarray(a)-b)))
    assert err <= tol, (err, tol)
    stats['worst'] = max(stats.get('worst', 0.), err)


def incidence(R, H):
    """No periodic identifications. Embed an extra layer of idle edges."""
    from itertools import combinations
    grid = (2*H+1, R+3, R+2, R+2)
    xyz = tuple(product(range(R), repeat=2))
    ids = {v:i for i,v in enumerate(xyz)}
    edges = [(a,b,w) for a,b in xyz for w in (0,1)
             if (a+(w==0), b+(w==1)) in ids]
    EI = {e:i for i,e in enumerate(edges)}
    grad = np.zeros((len(edges),len(xyz)))
    for i,(a,b,w) in enumerate(edges):
        grad[i,ids[(a,b)]] = -1.
        grad[i,ids[(a+(w==0),b+(w==1))]] = 1.
    faces = list(product(range(R-1), repeat=2))
    curl = np.zeros((len(faces),len(edges)))
    for i,(y,z) in enumerate(faces):
        curl[i,[EI[y,z,0],EI[y+1,z,1],EI[y,z+1,0],EI[y,z,1]]] = 1,1,-1,-1
    close(curl@grad)
    vals, basis = np.linalg.eigh(grad.T@grad)
    vals2,basis2 = np.linalg.eigh(curl@curl.T)
    Long = np.eye(R) - np.eye(R,k=-1)
    ws,us = np.linalg.eigh(Long.T@Long)
    allmodes = [(grad@f/math.sqrt(q), f,q) for q,f in zip(vals[1:],basis.T[1:])]
    allmodes += [(curl.T@f/math.sqrt(q), None,q) for q,f in zip(vals2,basis2.T)]
    val_log = 0.
    for ev, phi, q in allmodes:
        for w,u in zip(ws,us.T):
            s, a = w+q, w if phi is not None else w+q
            kap = math.acosh(1+s/2)
            rho = 2*math.sinh(kap)
            tau = rho/math.tanh(H*kap)
            expected = tau*a/s
            val_log += math.log(expected)
            # V - d psi.  m(psi) below accounts for missing neighbors.
            pt = np.zeros((R+1,R,R))
            if phi is not None:
                pt[1:] = np.outer(u,phi).reshape(R,R,R)*math.sqrt(q)/s
            arr = np.zeros((3,)+pt.shape)
            for j,(y,z,d) in enumerate(edges):
                arr[1+d,1:,y,z] = ev[j]*u
            par = np.zeros_like(arr)
            for i in range(3):
                sl = [slice(None)]*3
                sl[i]=slice(-1)
                par[(i,)+tuple(sl)] = np.diff(pt,axis=i)
            per = arr-par
            close(np.sum(per**2), a/s)
            B = np.zeros((4,)+grid)
            B[0,H-1,1:-1,1:-1,1:-1] = pt
            B[0,H,1:-1,1:-1,1:-1] = -pt
            side = 0.
            for axis in range(3):
                for end in (0,-1):
                    side += 2*np.sum(np.take(pt,end,axis=axis)**2)
            for l in range(1,2*H):
                z = math.sinh(min(l,2*H-l)*kap)/math.sinh(H*kap)
                tan = z*per + (l==H)*par
                B[1:,l,1:-1,1:-1,1:-1] = tan
                for axial in range(3):
                    for other in range(3):
                        if axial != other:
                            for end in (0,-1):
                                side += np.sum(np.take(tan[axial],end,axis=other)**2)
            close(B[1:,H,1:-1,1:-1,1:-1],arr)
            Q = 0.
            for i,j in combinations(range(4),2):
                c = np.roll(B[j],-1,axis=i)-B[j]-np.roll(B[i],-1,axis=j)+B[i]
                Q += np.sum(c*c)
            close(Q,expected+side)
            record('four dimensional modes')
            # Compute the central conditional variance by finite precision inversion.
            J = np.diag(np.full(2*H+1,s+2))
            J[0,0]=J[-1,-1]=s+2-math.exp(-kap)
            J -= np.eye(len(J),k=1)+np.eye(len(J),k=-1)
            C = np.linalg.inv(J)
            close(C,np.exp(-kap*np.abs(np.subtract.outer(np.arange(len(J)),
                                                         np.arange(len(J)))))/rho)
            row = [0,-1]
            v = np.linalg.solve(C[np.ix_(row,row)],C[row,H])
            close(v,1/(2*math.cosh(H*kap)))
            close((C[H,H] - v@C[row,H])*tau,1.)
            record('two-end regressions')
    off = 4*np.sin(np.arange(R)*math.pi/(2*R))**2
    sym_log = 0.
    for w in ws:
        for i,j in xyz[1:]:
            s = w+off[i]+off[j]
            tau = math.sqrt(s*(s+4))/math.tanh(H*math.acosh(1+s/2))
            sym_log += math.log(tau*w/s)
            if i*j:
                sym_log += math.log(tau)
    close(np.sum(np.log(ws)))
    close(sym_log,val_log)
    record('open determinants')


def thermal():
    def integrals(p,h):
        ab,wt=np.polynomial.legendre.leggauss(p)
        phi=(ab+1)*math.pi/2
        v=4*np.sin(phi/2)**2
        J=c=0.
        for x,t in zip(v,wt):
            s=x+np.add.outer(v,v)
            a=2*np.arcsinh(np.sqrt(s)/2)
            r=np.exp(-2*h*a)
            f=np.log1p(r)-np.log1p(-r)
            J+=t*(wt@f@wt)
            c+=t*(wt@np.log(4+s)@wt)
        return c/16+(2/3)*math.log(2*math.pi**2)-math.log(2*math.pi*math.e),J/8
    C,scores=[],[]
    for h in [2,3,5,8,16,32,64]:
        c,j=integrals(128,h)
        c2,j2=integrals(80,h)
        assert abs(c-c2)<1e-12 and abs(j-j2)<3e-9
        C.append(c)
        scores.append(j)
        record('profile checks')
    assert np.all(np.diff(scores)<0) and min(scores)>0
    assert abs(scores[-1]*64**3/(math.pi**2/384)-1)<.003
    print('numerical only',C[0],scores,'tail',scores[-1]*64**3)
    for h,s in product([1,2,5,8,12,15],[F(1,9),F(2,5),F(1,2),F(3,4)]):
        r=s**h
        coef = r/(1+r*r)
        residual=1-4*coef*r+2*coef*coef*(1+r*r)
        assert residual*(1+r*r)==1-r*r
        record('exact partial residuals')

def finite_groups():
    """Noncommuting rotations of a shared tree, one-site separated model."""
    from collections import Counter
    # Quaternion group encoded by {1,i,j,k} and sign bit.
    def mul(x,y):
        i,j=x%4,y%4
        neg = (i*j>0 and (j-i)%3!=1)
        return int(x^y^(4 if neg else 0))
    def inv(x):
        return x if x%4==0 else x^4
    for a,b,c in product(range(8),repeat=3):
        assert mul(mul(a,b),c)==mul(a,mul(b,c))
    path={(0,1):2,(1,2):7,(1,3):1,(3,4):5}
    count=Counter()
    for rot in product(range(8),repeat=4):
        g=(0,)+rot
        k=tuple(mul(mul(g[a],e),inv(g[b])) for (a,b),e in path.items())
        count[k]+=1
    assert len(count)==8**4 and set(count.values())=={1}
    record('quaternion tree changes',len(count))
    # A product of group-symbol kernels with an active shared index.
    for h in [F(1,3),F(1,11),F(11,15)]:
        T=lambda x,y: 1-h+8*h*(x==y)
        exact=lambda x,y: 1-h*h+8*h*h*(x==y)
        for x,y in product(range(8),repeat=2):
            assert sum(T(x,i)*T(y,i) for i in range(8))==8*exact(x,y)
        left=np.array([[float(T(x,i)) for i in range(8)] for x in range(8)])
        middle=np.kron(left,left)
        for j in [1,8,64]:
            N=8**2
            # 0,1,2 shares. Each conditional law has exact uniform margins.
            proj={1:np.ones((N,1)),8:np.tile(left,(8,1)),64:middle}[j]
            joint=proj@proj.T/(j*N*N)
            close(joint.sum(axis=0),1/N)
            assert np.linalg.matrix_rank(joint)==j
            assert np.min(joint)>0
            assert np.max(joint)<=j/N**2+1e-14
            record('shared tree laws')
    # Two-column Hellinger bound with cancellations and negative amplitudes.
    rng=np.random.default_rng(2352026)
    for nx,ny,r in product(range(2,9),range(3,10),range(1,6)):
        x=rng.normal(size=(nx,2,r))
        y=rng.normal(size=(ny,3,r))
        H=np.einsum('iar,jbr->iajb',x,y)
        H/=np.linalg.norm(H)
        Q=np.sum(H**2,axis=(1,3))
        uu,ss,vv=np.linalg.svd(H.reshape(2*nx,-1),full_matrices=False)
        n0=min(len(ss),r)
        v=np.sum(vv[:n0].reshape(n0,ny,3)**2,axis=(0,2))
        assert np.max(Q-Q.sum(axis=1)[:,None]*v[None,:])<1e-12
        law=rng.uniform(size=Q.shape)**8
        law/=law.sum()
        base=np.outer(law.sum(axis=1),law.sum(axis=0))
        assert (law*np.sqrt(Q/base)).sum()**2<=r+1e-11
        record('signed purifications')


def counters():
    for l in range(2,13):
        for mask in range(1,2**(l-1)):
            cuts=[0]+[i+1 for i in range(l-1) if mask&(1<<i)]+[l]
            for sites in [12,20,64]:
                c=len(cuts)-2
                size=[a-b for a,b in zip(cuts[1:],cuts)]
                full=(2*l-1)*sites
                obs=2*(size[0]-1+size[-1])*sites
                obs+=sum(2*(q-1)*sites+sites-1 for q in size[1:-1])
                assert full-obs==c*(sites-1)+2*c-1
                record('unequal slab counts')
    for ny,nz in product(range(2,7),repeat=2):
        def idx(y,z,d):
            return (y%ny)*nz+z%nz+d*(ny*nz)
        A=np.zeros((ny*nz,2*ny*nz))
        for y,z in product(range(ny),range(nz)):
            A[y*nz+z,[idx(y,z,0),idx(y+1,z,1),idx(y,z+1,0),idx(y,z,1)]]=1,1,-1,-1
        # For a dual spanning tree, removing root gives determinant one in modulus.
        es=[]
        for y,z in product(range(ny),range(nz)):
            if y>0:
                es.append(idx(y,z,1))
            elif z>0:
                es.append(idx(y,z,0))
        close(abs(np.linalg.det(A[1:,es])),1.)
        record('dual tree minors')


def conditioning():
    # Finite counterexample to subtracting shell information twice.
    for r in range(2,33):
        W=np.eye(r)*.8+np.ones((r,r))*.2/r
        full=np.einsum('ij,ik->ijk',W,W)/r
        two=full.sum(axis=0)
        wrong=(full*np.log(two/(full*r))).sum()
        info=(full*np.log((full*r)/two)).sum()
        assert wrong<0<info
        close(wrong,-info)
        record('different conditions')
    # KL after augmenting by a closest index, then deleting the index.
    rng=np.random.default_rng(160022)
    for n,j in product(range(3,23),range(2,10)):
        f=rng.uniform(.02,1.,size=(n,j))
        f/=f.sum()
        q=rng.uniform(.1,1.,size=(n,j))
        q/=q.sum(axis=0)
        p=f.sum(axis=1)
        KLaug=np.sum(f*np.log(f*j/q))
        KL=np.sum(p*np.log(p/q.mean(axis=1)))
        assert KL<=KLaug+1e-14
        cond=np.sum(f*np.log(f/p[:,None]))
        assert -math.log(j)<=cond<=0
        close(KLaug,np.sum(f*np.log(p[:,None]/q))+math.log(j)+cond)
        record('augmented laws')


def main():
    for r,h in product(range(2,6),range(2,5)):
        incidence(r,h)
    thermal()
    finite_groups()
    counters()
    conditioning()
    for k,v in stats.items():
        print(k, v)
    if '--lean' in sys.argv[1:]:
        lean()
    print('ANC checks passed')


if __name__ == '__main__':
    main()
