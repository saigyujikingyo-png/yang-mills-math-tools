"""Independent deterministic finite checks for WN. No Wilson sampling."""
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
    results = re.findall(r"'Window202\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Window202\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 50
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)










def close(x,y,tol=2.e-10):
    assert np.allclose(x,y,atol=tol,rtol=tol), (x,y)


def rings(rng):
    cases=steps=0
    wrong=0
    for n in (12,16,20,28,36,48):
        for size in (2,3,5,8):
            for z in range(6):
                v=rng.uniform(.15,1,(size,size))
                M=v@v.T/(1+z)+np.diag(rng.uniform(.1,7,size))
                ev,H=np.linalg.eigh(M)
                M/=ev[-1]
                psi=abs(H[:,-1])
                s=[np.eye(size)]
                for _ in range(n):s.append(M@s[-1])
                K=np.trace(s[n])
                mu=np.diag(s[n])/K
                f=[np.nan]
                info=[np.nan]
                for j in range(1,n):
                    p=s[j]*s[n-j].T/K
                    close(p.sum(axis=1),mu)
                    f.append(np.sum(p*np.log(s[j])))
                    info.append(np.sum(p*np.log(p/np.outer(mu,mu))))
                    base=s[n-j]*psi[None,:]/psi[:,None]
                    close(base.sum(axis=1),1.)
                f.append(mu@np.log(np.diag(s[n])))
                assert min(np.diff(f[1:],n=2))>=-3e-11
                assert min(f[1:])>=f[n]-1e-11
                for a in range(1,n):
                    close(info[a],f[a]+f[n-a]-2*f[n]+math.log(K))
                for b in range(4,n//2+1):
                    for l in range(1,b//4+1):
                        p=np.einsum('ij,jk,ik->ijk',s[l],s[b-l],s[n-b])/K
                        independent=p.sum(axis=1)[:,None,:]*p.sum(axis=2)[:,:,None]/mu[:,None,None]
                        c=np.sum(p*np.log(p/independent))
                        close(c,f[b-l]-f[b]+f[n]-f[n-l])
                        if abs(f[n]-f[n-l])>1e-8:
                            wrong+=1
                        assert -.0000000001<c<=2*l/b*info[b//2]+1e-10
                        assert .5*abs(p-independent).sum()<=math.sqrt(l*max(info[b//2],0.)/b)+1e-8
                        steps+=1
                cases+=1
    assert wrong>0
    return cases,steps,wrong


def four():
    k=0
    for a,b,c,d in product(range(1,6),repeat=4):
        p=[F(t,a+b+c+d) for t in [a,b,c,d]]
        x=[-1,-1,1,1]
        y=[-1,1,-1,1]
        mx=sum(v*r for v,r in zip(p,x))
        my=sum(v*r for v,r in zip(p,y))
        co=sum(v*r*s for v,r,s in zip(p,x,y))-mx*my
        v=sum(p[i]*p[j]*(x[i]-x[j])*(y[i]-y[j])
              for i,j in product(range(4),repeat=2))
        assert (v/4)**2==co**2/4
        k+=1
    return k


def projections(rng):
    count=0
    for size in (4,6,9,16,27):
        for d in (2,3,7,18):
            for _ in range(6):
                m=rng.random((size,d))
                m/=np.linalg.norm(m,axis=1,keepdims=True)
                mu=rng.random(size)+.3
                mu/=mu.sum()
                b=(m+.08*rng.random(m.shape))
                b/=np.linalg.norm(b,axis=1,keepdims=True)
                b*=np.expand_dims(rng.uniform(.1,1,size),axis=1)
                C=b.T@(mu[:,None]*b)
                mass=np.trace(C)
                v=rng.random((size,size))+.1
                L=np.diag((v+v.T).sum(axis=1))-v-v.T
                K=L/np.sqrt(np.outer(mu,mu))
                en=np.sum(b*(L@b))
                W,P=np.linalg.eigh(K)
                S=np.linalg.eigvalsh(C)[::-1]
                D=P.T@(b*np.sqrt(mu)[:,None])
                close(en,W@np.sum(D*D,axis=1))
                for n in range(1,size):
                    t=(W[n-1]+W[n])/2
                    assert np.linalg.norm(D[:n])**2<=S[:n].sum()+3e-11
                    assert mass<=S[:n].sum()+en/t+3e-11
                    count+=1
                h=2.1/np.median(W[1:])
                Z=(P*np.exp(-h*W))@P.T
                J=Z*np.sqrt(np.outer(mu,mu))
                assert np.min(J)>0
                err=np.sum(mu*np.sum((m-b)**2,axis=1))
                diff=np.sum(J*np.sum((m[:,None]-m[None,:])**2,axis=2))
                assert diff<=6*err+6*h*en+1e-10
    return count


def mixtures(rng):
    n=0
    for q,r,d,m in product((3,8),(1,2,4),(5,11),(1,2,3)):
        # Preserve the full Y marginal when reassigning an exceptional piece.
        for _ in range(12):
            def prob(a):
                return a/a.sum(axis=-1,keepdims=True)
            A=prob(rng.random((r,q)))
            N=prob(rng.random(r))[:,None]*prob(rng.random((r,d)))
            table=A.T@N
            W=prob(rng.random((d,q))).T*N.sum(axis=0)
            P=.962*table+.038*W
            ys=rng.normal(size=(d,2*d))
            ys/=np.linalg.norm(ys,axis=1,keepdims=True)
            spec=lambda a: np.linalg.eigvalsh(ys.T@(a[:,None]*ys))[::-1]
            value=sum(spec(row)[:m].sum() for row in P)
            K=spec(P.sum(axis=0))
            tv=.5*abs(table-P).sum()
            assert value<=K[:min(r*m,len(K))].sum()+tv+1e-9
            assert value<=math.sqrt(r*m*(K@K))+tv+1e-9
            n+=1
    return n


def truncation(rng):
    count=0
    removed=0
    useful=0
    for length in (5,8,17):
        for _ in range(20):
            mu=rng.random(length)+.3
            mu/=mu.sum()
            V=rng.random((length,length+3))**4
            V/=V.sum(axis=1)[:,None]
            pi=mu@V
            f=np.sqrt(V/pi[None,:])
            ph=rng.uniform(.4,1.5,size=V.shape)*(1-2*(rng.random(V.shape)<.01))
            # Deliberately overweight one conditional column to exercise WN22.
            ph[:,0]*=5.
            b=f*ph
            b/=np.maximum(1,np.sqrt((b*b)@pi))[:,None]
            costs=mu@(abs(b*b-f*f)@pi)
            err2=mu@((b-f)**2@pi)
            assert costs<=2*math.sqrt(err2)+1e-12
            for t in (1.2,1.6,2.,4.,7.):
                d=mu@(f*f)
                mask=(mu@(b*b)<=2*d)
                h=np.maximum(0,abs(b)-np.sqrt(t*d)[None,:])*mask
                mass=mu@(h*h)
                ref=mu@(np.maximum(0,f-np.sqrt(t*d)[None,:])**2)
                assert np.max(mu@(h!=0))<=2/t+1e-12
                assert mass@pi>=ref@pi-3*costs-1e-11
                assert abs((d-mass)*pi).sum()<=costs+1-mass@pi+1e-10
                for j in range(V.shape[1]):
                    if mass[j]>1e-10:
                        use=h[:,j]>0
                        l=h[use,j]**2
                        ent=mu[use]@(l*np.log(l/mass[j]))
                        assert ent>=math.log(t/2)*mass[j]-1e-10
                        useful+=int(t>2)
                count+=1
            removed+=int((~mask).sum())
    assert useful>0 and removed>0
    return count,removed,useful

def race_exact():
    # Enumerate all three-label clocks on grids containing zero masses.
    n=0
    m=0
    hashes=0
    for D in (5,8,12):
        prob=[(F(i,D),F(j,D),F(D-i-j,D)) for i in range(D+1) for j in range(D+1-i)]
        for p in prob:
            for q in prob:
                tv=sum(abs(a-b) for a,b in zip(p,q))/2
                u=sum(1/sum(max(a/p[i],b/q[i]) for a,b in zip(p,q))
                      for i in range(3) if p[i]*q[i])
                assert (1-tv)/(1+tv)<=u<=1-tv
                n+=1
            for M in (2,3,4):
                err=0
                for h in product(range(M),repeat=3):
                    err+=sum((sum(a for a,v in zip(p,h) if v==j)-F(1,M))**2 for j in range(M))
                    hashes+=1
                assert err/M**3==(1-F(1,M))*sum(a*a for a in p)
            for e in map(F,('1/2','1/3','1/9','1/32','1/77')):
                R=1/(1-e)**2-1
                for i,j in product(range(3),repeat=2):
                    if i==j:continue
                    d=p[i]*p[j]*R/(1+R*(1-p[i]))
                    assert 0<=d<=6*e*p[i]*p[j]
                    m+=1
    return n,m,hashes


def soft_clocks(rng):
    n=0
    active=0
    for dim in (2,3,11,44):
        for eps in (.5,.31,.1,.02):
            for _ in range(250):
                x=rng.uniform(.0001,1.,dim)
                v=rng.normal(size=dim)
                d=np.sqrt(rng.exponential(size=dim))
                def H(y):
                    scores=y/d
                    i,j=np.argsort(-scores)[:2]
                    z=np.zeros(3)
                    z[i%3]=np.linalg.norm(y)*min(1.,(1-scores[j]/scores[i])/eps)
                    return z
                i,j=np.argsort(-x/d)[:2]
                r=(x[j]/d[j])/(x[i]/d[i])
                y=np.linalg.norm(x)
                der=x@v/y*min(1.,(1-r)/eps)
                sq=2*(x@v/y)**2
                if 1-r<eps:
                    der+=y/eps*r*(v[i]/x[i]-v[j]/x[j])
                    sq+=4*y**2/eps**2*((v[i]/x[i])**2+(v[j]/x[j])**2)
                    active+=1
                close((H(x+1e-7*v)-H(x-1e-7*v))/(2e-7),
                      np.eye(3)[i%3]*der,1e-6)
                assert der**2<=sq+1.e-9
                p=(x/y)**2
                expected=2*(x@v/y)**2+4*y*y/eps**2*12*eps*(p@((v/x)**2))
                assert expected<=(2+48/eps)*(v@v)+1.e-7
                n+=1
    assert active>50
    return n,active


def split_hash(rng):
    cases=0
    for dim in (2,3,7,15):
        for k in (1,2,3,5):
            for _ in range(50):
                b=rng.random((2,k,dim))**4
                b/=np.linalg.norm(b,axis=-1,keepdims=True)
                p,q=(b*b).sum(axis=1)
                over=2*np.minimum(p,q).sum()
                assert over<=2*np.sum(b[0]@b[1].T)+2e-9
                old=rng.exponential(size=dim)
                fresh=rng.exponential(size=dim)
                first,second=np.where(p>=q,old,fresh),np.where(q>p,old,fresh)
                for x,t,ex in ((b[0],first,q>p),(b[1],second,p>=q)):
                    i=np.argmax(x**2/old,axis=1)
                    j=np.argmax(x**2/t,axis=1)
                    assert ((i==j)|ex[i]|ex[j]).all()
                cases+=1
    return cases


def selection(rng):
    count=0
    drops=0
    for dim in (2,4,7,12):
        for _ in range(100):
            f=rng.normal(size=(dim,5))
            x=f.copy()
            s=0.
            for i in range(10):
                M=rng.normal(size=(dim,dim))
                P=M@M.T
                P/=np.linalg.norm(P,2)
                s+=np.sum(f*(f-P@f))
                x=P@x
                assert np.sum(f*(f-x))<=2*s+1.e-9
                drops+=1
            # Cut after observing both labels. Use several competing partitions.
            W=rng.uniform(size=(4,dim,dim))
            W+=np.eye(dim)*rng.uniform(1.,250.)
            W/=W.sum()
            p=1-np.trace(W.sum(axis=0))
            for labels in (2,3):
                routes=rng.integers(labels,size=W.shape)
                err,rank,loss=0.,0.,0.
                for j in range(labels):
                    bins=rng.integers(3,size=4)
                    for b in range(3):
                        if b not in bins: continue
                        marginal=W[bins==b]
                        u=marginal.sum()
                        loss+=.5*abs(marginal.sum(axis=(0,2))-u/dim).sum()
                        C=((routes==j)*W)[bins==b].sum(axis=0)
                        r=int(rng.integers(0,dim+1))
                        U,s,V=np.linalg.svd(C)
                        B=(U[:,:r]*s[:r])@V[:r,:]
                        rank+=u*r
                        err+=abs(C-B).sum()
                assert rank>=dim*(1-2*p-err-loss)-2.e-9
                count+=1
    return count,drops


def structure():
    here = Path(__file__).parent.resolve()
    raw = (here/'README.md').read_text()
    tags = [int(s) for s in re.findall(r'\\tag\{WN(\d+)\}',raw)]
    assert tags == list(range(1,1+len(tags))) and len(tags) >= 49
    assert raw.count(r'\[')==raw.count(r'\]')
    loc = [s for s in re.findall(r'\]\(([^)]+\.md)\)',raw) if '://' not in s]
    for s in loc:
        assert (here/s).is_file(), s
    return len(tags), len(set(loc))


def check():
    rng = np.random.default_rng(20261221)
    print("positive rings, band lengths, nonzero Jensen corrections", rings(rng))
    print("four-window laws",four(),"conditional weighted ranks",projections(rng))
    print("mixture joint rank tests",mixtures(rng),"trimmed fibres, deletions, rare witnesses",truncation(rng))
    print("exact races, near ties, hashes",race_exact())
    print("soft clocks and active tangents",soft_clocks(rng),"shared-table splits",split_hash(rng))
    print("adaptive selectors and positive products",selection(rng))
    print("equations and links",structure())


if __name__ == '__main__':
    assert sys.flags.optimize==0
    assert not sys.argv[1:] or sys.argv[1:]==['--lean']
    if '--lean' in sys.argv:
        lean()
    check()
