"""Independent deterministic finite checks for SP1–30. No Wilson sampling."""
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
    results = re.findall(r"'Split182\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Split182\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 44
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)




def le(a,b):
    assert a <= b+4e-10*(1+abs(a)+abs(b)), (a,b)


def near(x,y):
    np.testing.assert_allclose(x,y,rtol=4e-10,atol=4e-10)


def arms():
    """A positive short step. Include one exceptional low mode and nonorthogonal f."""
    rng=np.random.default_rng(221182)
    cnt=0
    for m in (2,3,4,5):
        for trial in range(6):
            n=2*m
            f=np.zeros((n,m))
            for i in range(m):
                f[2*i:2*i+2,i]=1/math.sqrt(2)
            z=np.zeros(n)
            z[:2]=[1/math.sqrt(2),-1/math.sqrt(2)]
            p=f@f.T
            q=np.outer(z,z)
            proj=p+q
            eta=0.17
            a=0.93
            w=(a*p + 0.78*q + eta*(np.eye(n)-proj)+(1-a)/n)
            near(w.sum(axis=1),np.ones(n))
            assert w.min()>0
            near(proj@proj,proj)
            t=np.linalg.matrix_power(w,8)
            # positive rank-one approximations from the Perron vectors of H_i
            labels=np.arange(n)//2
            modes=np.empty_like(f)
            for i in range(m):
                mask=(np.minimum(labels[:,None],labels[None,:])==i)
                h=t*mask
                val,vec=np.linalg.eigh(h)
                assert val[-1]>0.5
                modes[:,i]=abs(vec[:,-1])
                near(h@modes[:,i],val[-1]*modes[:,i])
                fi=modes[:,i]
                rank=np.outer(fi,fi)
                le(np.sum(rank[t<rank/2]**2),4*np.sum((h-rank)**2))
            gram=modes@modes.T
            near(np.square(p-gram).sum(),
                 np.square(modes.T@modes-np.eye(m)).sum()
                 +2*np.square((np.eye(n)-p)@modes).sum())
            # test SP4 with all subsets, each independently optimized
            hh=np.array(list(product((0.,1.),repeat=n)))
            maxsq=sum(np.max(np.square((hh*col)@q).sum(axis=1)) for col in modes.T)
            le(maxsq,np.linalg.eigvalsh(gram)[-1])
            ww=np.kron(w,w)
            low=np.kron(proj,proj)
            for fi in modes.T:
                psi=np.kron(fi,fi)
                pi=np.outer(fi,fi)
                di=np.sqrt(np.max(np.square((hh*fi)@(proj-pi)).sum(axis=1)))
                mon=np.linalg.matrix_power(ww,2)
                for it in (1,2,3,4):
                    event=rng.uniform(size=n*n)<(trial+1)/8
                    mask=1.-event
                    theta=np.dot(event,psi*psi)
                    k=(ww*mask)@ww
                    v=psi.copy()
                    env=psi.copy()
                    for j in range(it):
                        le(np.max(v-env),0)
                        vv=(ww@v)*mask
                        env1=ww@env
                        le(np.max(vv-env1),0)
                        small=np.minimum(vv,psi)
                        rem=low@small-psi*(psi@small)
                        le(np.linalg.norm(rem),2*di)
                        le(np.linalg.norm(vv-small),np.linalg.norm(env1-psi))
                        bound=(math.sqrt(1-theta)+eta)*np.linalg.norm(v)+2*di+np.linalg.norm(env1-psi)
                        v=k@v
                        le(np.linalg.norm(v),bound)
                        env=mon@env
                    # independent oriented bridge contraction on every first-to-last pair
                    first=ww@psi
                    y=first*mask
                    for _ in range(2*it-1):
                        y=mask*(mon@y)
                    near(v@v,y@first)
                    cnt+=1
    return cnt


def cycles():
    """Contractions CR27–28 with both an absent-label and an unexpected-list event."""
    rng=np.random.default_rng(11446)
    cnt=0
    for n in (2,3,4):
        for i in range(30):
            joint=1.+rng.integers(0,700,(n*n,n))
            joint/=joint.sum()
            r=joint.sum(axis=1)
            p=joint.sum(axis=0)
            y=np.indices((n,n))[0].reshape(-1)
            marg=np.zeros((n,n))
            np.add.at(marg,y,joint)
            post=marg/marg.sum(axis=1,keepdims=True)
            R=post[y]
            rgrid=np.broadcast_to(p,joint.shape)
            for c in (0.73,1.,1.15,1.5):
                e=post>c/n
                mu=marg.T/p[:,None]
                ty=mu@e
                strong=np.diag(ty)>=0.4
                hits=e[y]&e[np.tile(np.arange(n),n)]
                absent=(~hits)&strong
                surpris=(hits.astype(int)@(ty.T<0.24).astype(int))>0
                flag=absent|surpris
                direct=joint[:,:,None,None]*joint[None,None,:,:]
                cross=joint[:,None,None,:]*joint.T[None,:,:,None]
                ratio=direct/cross
                near((direct/ratio).sum(),1.)
                fun=R/rgrid
                wt=fun[:,:,None,None]*fun[None,None,:,:]
                flags=flag[:,None,None,:]&flag.T[None,:,:,None]
                lhs=(direct*np.sqrt(wt/ratio)*flags).sum()
                rhs=np.sum(joint*flag)
                le(lhs,rhs)
                a=np.sqrt(joint*fun)
                b=np.sqrt(joint)*flag
                near(np.trace((a@b.T)@(a@b.T)),lhs)
                le(np.linalg.norm(a,ord=2),1)
                cnt+=1
    return cnt


def costpairs():
    """Exact integer LP checks, including conditional dependence and endpoint masses."""
    m=9
    laws=[(i,j,k,m-i-j-k) for i in range(m+1) for j in range(m+1-i)
          for k in range(m+1-i-j)]
    vals=np.array([0,2,4,6],dtype=int)
    cost=vals[:,None]+vals[None,:]
    large=np.maximum(vals[:,None],vals[None,:])
    small=np.minimum(vals[:,None],vals[None,:])
    z1=np.where(large>0,12+cost,0)
    z2=np.where(large<6,24-cost,np.where(small<6,12-small,0))
    cnt=0
    for a,b in ((13,20),(14,17),(15,17),(16,18),(17,17),(17,18),(17,15),
                (12,23),(11,23),(16,16),(16,19),(17,13)):
        for i in range(0,len(laws),4):
            p=np.array(laws[i])
            q=np.array(laws)
            u=p+q
            v=p-q
            independent=u[:,:,None]*u[:,None,:]
            cond=independent+v[:,:,None]*v[:,None,:]
            mass=4*m*m
            assert np.all(cond>=0)
            assert np.all(independent.sum(axis=(1,2))==mass)
            assert np.all(cond.sum(axis=(1,2))==mass)
            assert np.all((independent*z1+cond*z2).sum(axis=(1,2))>=mass*24)
            tail=(independent*(z1>a)+cond*(z2>b)).sum(axis=(1,2))
            if 2*a+b<48:
                assert np.all(tail>=mass)
            if a+b<36:
                assert np.all(3*tail>=2*mass)
            cnt+=len(q)
    return cnt


def variable():
    rng=np.random.default_rng(152632)
    number=0
    for m in (2,3,4):
        f=np.ones(m)/np.sqrt(m)
        for n in (3,8,15):
            for j in range(12):
                z=rng.random((m,m))
                h=z+z.T
                vals,vec=np.linalg.eigh(np.diag(h.sum(axis=1))-h)
                widths=np.arange(n,0,-1,dtype=float)**(-6/5)
                widths/=4*widths.sum()
                mask=(rng.random((m,m))>.3).flatten().astype(float)
                root=np.kron(f,f)
                k=np.eye(m*m)
                z=0.
                for t in widths:
                    step=(vec*np.exp(-t*vals))@vec.T
                    assert step.min()>-1e-13
                    w=np.kron(step,step)
                    k=(w*mask)@w@k
                    z+=t
                near(z,.25)
                direct=root.copy()
                for t in np.r_[widths,widths[::-1]]:
                    step=(vec*np.exp(-t*vals))@vec.T
                    w=np.kron(step,step)
                    direct=w@(mask*(w@direct))
                near(direct@root,(k@root)@(k@root))
                number+=1
    return number


def bins():
    def theta(j,k):
        v=j[:,:,None,None]*j[None,None,:,:]
        return np.maximum(v-k*v.transpose(0,3,2,1),0).sum()
    g=np.random.default_rng(116401)
    number=0
    for dim in (2,4,6):
        for n in range(4,24):
            probs=g.uniform(.1,1,n)
            probs/=probs.sum()
            ref=g.uniform(.1,2,(dim,dim))
            j=ref*np.exp(g.uniform(-.02,.02,(n,dim,dim)))
            j/=j.sum(axis=(1,2),keepdims=True)
            marg=np.tensordot(probs,j,axes=(0,0))
            tv=probs@np.abs(j-marg).sum(axis=(1,2))/2
            for k in (1,1.01,1.2,3.3,10):
                le(abs(probs@[theta(a,k) for a in j]-theta(marg,k)),2*(1+k)*tv)
                number+=1
    return number


if __name__=='__main__':
    if '--lean' in sys.argv:
        lean()
    print('SP2–9 positive paired arms',arms(),'SP12–15 four-cycles',cycles(),
          'SP16–20 exact thresholds',costpairs())
    print('SP21–27 variable widths',variable(),'SP28–30 conditional tables',bins())
    print('OK. Finite comparisons only. No Wilson shell upper bound.')
