"""Offline checks of the CNY finite estimates. No production sampling."""
from fractions import Fraction as F
from itertools import product, combinations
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
    results = re.findall(r"'Canopy268\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Canopy268\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 36
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)


def exact_controls():
    count=0
    for a,b,c,d in product(range(1,10),repeat=4):
        p=F(a,a+b); z=F(c,c+d); v=F(a,a+c); w=F(b,b+d)
        for f1,f2 in [(z,v),(1-z,1-w),(w,z)]:
            x=min(p,f1); y=min(v,f2)
            m=x*w+y*(1-w)
            n=x*x*w+y*y*(1-w)
            k=x**3*w+y**3*(1-w)
            assert m*m<=n and n**3<=k*k
            assert min(f1,p)<=min(v,p)+max(f1-v,0)
            count+=1
    print("capped domination and cubic bound",count)

def lazy(t,p):
    # Continuous-time reversible heat in the square-root density representation.
    a=math.exp(-t)
    return np.eye(len(p))*a+(1-a)*np.sqrt(np.outer(p,p))


def weighted_rows():
    rng=np.random.default_rng(268124)
    count=0
    err=0.
    comparison=0
    for i in range(96):
        blocks=rng.integers(2,6)
        hidden=rng.integers(2,6)
        public=rng.integers(2,5)
        n=public*hidden
        k=n*blocks
        weights=rng.uniform(.1,1,blocks);weights/=sum(weights)
        loc=rng.uniform(.15,2,(blocks,hidden));loc/=loc.sum(1,keepdims=True)
        pp=rng.uniform(.2,1,public);pp/=sum(pp)
        tau=rng.uniform(.15,1,blocks)
        def heat(t):
            result=np.zeros((k,k))
            for j in range(blocks):
                sl=slice(j*n,(j+1)*n)
                result[sl,sl]=np.kron(lazy(.8*t,pp),lazy(t*tau[j],loc[j]))
            return result
        E=np.zeros((k,public))
        label=np.repeat(np.arange(blocks),n)
        size=np.bincount(label)
        assert min(size)==n
        axis=np.tile(np.repeat(np.arange(public),hidden),blocks)
        E[np.arange(k),axis]=np.sqrt((loc*weights[:,None])[:,None,:]*
                                        np.ones((blocks,public,1))).reshape(-1)
        R=E@E.T
        H=heat(4)
        assert np.max(abs(R@H-H@R))<1e-12
        K=np.trace(H)
        p=np.diag(H)/K
        theta=np.trace(R@H)/K
        mass=np.zeros(public)
        for j in range(public):
            mask=axis==j
            mass[j]=np.min(p[mask]/(E[mask,j]**2))
        alpha=sum(mass)
        w=E@np.sqrt(mass)
        z=w**2/p
        assert np.max(z)<1+1.e-11
        for j in range(blocks):
            assert abs(np.sum(w[label==j]**2)-weights[j]*alpha)<1e-11
        for h in (.004,.5,1.25,1.999,2.,2.13,3.9):
            W=np.sqrt(heat(h)*heat(4-h)/K)
            err=max(err,np.max(np.abs((W**2).sum(axis=1)-p)))
            assert np.sum((R@W)**2)<=theta+1e-10
            if h==2: err=max(err,abs(np.sum((R@W)**2)-theta))
            pred=W**2/p[:,None]
            new=(w[:,None]**2/alpha)*pred
            base=np.zeros((public,k))
            detailed=np.zeros((blocks,public,k))
            for j in range(public):
                base[j]=new[axis==j].sum(axis=0)/sum(w[axis==j]**2)*alpha
                for l in range(blocks):
                    rows=(axis==j)&(label==l)
                    detailed[l,j]=new[rows].sum(axis=0)/sum(w[rows]**2)*alpha
            select=detailed[label,axis]
            g=base[axis]
            mix=detailed.mean(0)[axis]
            assert np.all(mix*blocks+1e-11>=select)
            def info(g):
                nz=pred>0
                return np.dot(new[nz],np.log(pred[nz]/g[nz]))
            J=info(g)
            err=max(err,abs(J-info(select)+weights@np.log(weights)))
            assert J>=math.log(alpha/theta)-1e-10
            R0=np.divide(pred,select,out=np.zeros_like(pred),where=select>0)
            for threshold in (.05,.6,1.,1.5,3.,6.):
                small=(R0*blocks<=threshold)
                assert np.sum(new[small])<=math.sqrt(threshold*theta/alpha)+1e-10
            for guess in (mix,g,np.broadcast_to(p,(k,k))):
                A=np.sqrt(pred*guess).sum(1)
                assert (p*np.sqrt(z))@A<=math.sqrt(alpha*theta)+1e-10
                for thresh in (.1,.35,.65,1.,2.,4.):
                    D=np.sum(pred*(pred<=thresh*guess),1)
                    assert (p@np.minimum(z,D))**3<=thresh*theta*alpha+1.e-11
                    comparison+=1
            count+=1
    assert err<1e-10
    print("nonuniform heat/conditional rows",count,"tests",comparison,
          "worst identity error",err)


def pressure():
    rng=np.random.default_rng(312668)
    count=0
    for n in range(2,14):
        a=rng.choice(np.arange(18),n)/5
        T=np.arange(1,7)
        b0=min(a)
        for s in (2.25,3,3.75,3.99):
            H4=np.exp(-4*a).sum()
            Hs=np.exp(-s*a).sum()
            for z in T:
                f=rng.uniform(-1.,1.)
                k=H4/z
                m=rng.uniform(.1,.9)*H4/k
                y=-4*b0-math.log(k)
                lo=(4*math.log(m)+s*math.log(k)-4*math.log(Hs))/(4-s)
                assert y+1e-10>=lo
                # Test cancellation of arbitrary common volume shifts.
                hi=(4*math.log(m)+s*(math.log(k)-4*f)-4*(math.log(Hs)-s*f))/(4-s)
                assert abs(lo-hi)<1.e-10
                count+=1
    print("pressure elimination and common shift",count)


if __name__=='__main__':
    exact_controls()
    weighted_rows()
    pressure()
    for name in ('column_check.py','cycles_check.py'):
        subprocess.run([sys.executable,'-IB',str(Path(__file__).with_name(name))],check=True)
    if '--lean' in sys.argv[1:]:
        lean()
    print('CNY finite checks passed. No continuum limit or physical gap certified.')
