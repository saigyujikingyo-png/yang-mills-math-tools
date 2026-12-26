"""Independent deterministic finite checks for WC. No Wilson sampling."""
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
    results = re.findall(r"'Windowcut214\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Windowcut214\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 25
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)

def close(x, y, scale=3.e-9):
    assert np.allclose(x, y, atol=scale, rtol=scale), (x, y)

def i(p, a, b, c=''):
    # Axis names are single characters. Marginals retain all singleton axes.
    def marginal(s):
        return p.sum(axis=tuple(d for d in range(p.ndim) if str(d) not in s),
                     keepdims=True)
    return np.log(marginal(a+b+c)) + np.log(marginal(c)) - \
        np.log(marginal(a+c)) - np.log(marginal(b+c))


def base():
    rng = np.random.default_rng(249047)
    num = 0
    for j in range(120):
        a = rng.normal(size=(2, 3, 4, 3, 2, 2, 2))
        p = np.exp(np.clip((j % 7 + 1) * a, -13, 13))
        p /= p.sum()
        for x, y, z, r in [('0','2','1','34'), ('26','34','15','0'),
                            ('2','3','4','5'), ('1','06','2','34')]:
            f = i(p, x,y,z+r)-i(p,x,y,z)
            close(f, i(p,x,r,y+z)-i(p,x,r,z))
            close(f, i(p,y,r,x+z)-i(p,y,r,z))
            close(f, i(p,x+y,r,z)-i(p,x,r,z)-i(p,y,r,z))
            g, h = '5', '6'
            w = ''.join(d for d in '01234' if d not in x+y)
            if '6' in x+y:
                g,h='4','5'
                w=''.join(d for d in '01236' if d not in x+y)
            if g in x+y or h in x+y:
                continue
            close(i(p,x,y,w+g+h), i(p,x,y,w)+i(p,g,y,w+x)
                  +i(p,h,y,w+x+g)-i(p,g+h,y,w))
            num += 1
    return num


def folded():
    # Conditional on a fixed short floor, the two arms share the same exterior.
    rng = np.random.default_rng(327999)
    count = 0
    for j in range(240):
        k = j % 10 + 1
        a = np.exp(np.clip(k*rng.normal(size=(3,4)), -12, 12))
        b = np.exp(np.clip(k*rng.normal(size=(4,2)), -12, 12))
        m = a@b
        p = np.einsum('gv,ve,gw,we->gevw',a,b,a,b)
        p /= p.sum()
        close(p.sum((2,3)), m*m/(m*m).sum())
        d0 = i(p,'0','1','2') - .5*i(p,'0','1')
        assert (p*np.exp(d0/2)).sum() <= 1+1.e-11
        # Exterior noisy observations can see both the frame and the fixed endpoints.
        t = np.exp(np.clip(k*rng.normal(size=(2,4,2,3)), -12,12))
        t /= t.sum(axis=(2,3),keepdims=True)
        q = np.einsum('gevw,evxy->gevwxy', p, t)
        close(i(q,'0','45','12'),0.)
        u = i(q,'0','1')
        n = i(q,'0','2','1')
        score = i(q,'0','2')
        close(u/2,score+d0[...,None,None]-n)
        for x,y in (('4','5'),('5','4'),('45',''),('4','1')):
            target=i(q,'0',x,y)
            close(target,2*score+2*d0[...,None,None]-n
                  -i(q,'0',y)-i(q,'0','12',x+y))
            assert (q*np.exp((target-2*score)/7)).sum() <= 1+1.e-11
            assert (q*target).sum() <= (q*(2*score-n-i(q,'0',y))).sum()+1.e-10
            count+=1
    return count


def mirror():
    # Nonconstant stationarity and nonuniform direct-sum components.
    count=0
    for size in (2,3,4,5,6):
        for length in (4,8,12,16,20,24):
            for seed in range(12):
                rng=np.random.default_rng(77*length+seed)
                r=rng.uniform(.02,2.,(size,size+1))
                r[:,0] *= (1+seed)
                mat = r@r.T
                mat /= np.linalg.eigvalsh(mat)[-1]
                s=np.linalg.matrix_power(mat,length//4)
                w=np.einsum('ab,bc,cd,da->abcd',s,s,s,s)
                w/=w.sum()
                gaps = (w.sum((1,3)) - w.sum((1,3)).mean()<=0.)
                low = np.diag(gaps).astype(float)
                conditional=(s@np.diag(low)@s)/(s@s)
                u=(w*low[:,None,None,None]).sum()
                v=(w*low[:,None,None,None]*low[None,None,:,None]).sum()
                close(v,(w.sum((0,2))*conditional**2).sum())
                assert v+1.e-12>=u*u
                count+=1
    return count

def spectral():
    # A strictly positive nonsymmetric defect. Use two independent constructions
    # of the root norm: singular values and direct conditional integration.
    rng=np.random.default_rng(900214)
    tally=0
    for size in range(2,8):
        for zcount in range(1,6):
            for _ in range(7):
                b=rng.random((size,size))
                s=b.T@b+np.diag(rng.uniform(.5,11.,size))
                s/=np.linalg.eigvalsh(s)[-1]
                r=rng.normal(size=(size,size,zcount,3,4))
                t=rng.uniform(.1,12.)
                pp=np.exp(np.clip(r*t,-8,8))
                pp/=pp.sum(axis=(2,3,4),keepdims=True)
                f=pp*s[:,:,None,None,None]
                bf=np.sqrt(f)
                cap=np.linalg.svd(bf,compute_uv=False)[...,0]**2
                n=s-cap.sum(axis=2)
                assert (n>=-1.e-12).all() and (n<=s).all()
                root=np.sqrt(pp/pp.sum(axis=(3,4),keepdims=True))
                h=root.swapaxes(-2,-1)@root
                mass=pp.sum(axis=(3,4))
                est=np.sum(mass*(h*h).sum(axis=(3,4)),axis=2)
                g=1-n/s
                assert (est<=g+1.e-12).all()
                close(g,(mass*np.linalg.eigvalsh(h)[...,-1]).sum(axis=2))
                score=np.log(pp*mass[:,:,:,None,None] /
                             (pp.sum(axis=3,keepdims=True)*pp.sum(axis=4,keepdims=True)))
                close(((np.exp(-score)*pp).sum(axis=(2,3,4))),1.)
                for d in [0., .6, 1., 2., 4.]:
                    low=(pp*(score<=d)).sum(axis=(2,3,4))
                    assert (g+1.e-10 >=np.exp(-d)*low**2).all()
                    assert (g<=low+2*np.exp(-d/2)+1.e-12).all()
                assert np.linalg.norm(n,2)<=np.linalg.norm(s,2)+1.e-11
                ns=np.linalg.svd(n,compute_uv=False)
                for power in (1,2,3,5):
                    z=np.trace(np.linalg.matrix_power(s,2*power))
                    c=np.trace(np.linalg.matrix_power(s,4*power))/z**2
                    nr=(ns**(2*power)).sum()
                    cost=((s-n)*np.linalg.matrix_power(s,2*power-1)).sum()
                    assert cost<=z-nr+1.e-10
                    assert nr/z+1.e-10>=c*ns[0]**(2*power)
                    prod=np.eye(size)
                    for k in range(2*power):
                        prod=prod@(s*(1-g if k%2==0 else 1-g.T))
                    close(np.trace(prod),nr)
                    if power==1:
                        close(1-nr/z,((2*g-g*g)*s*s).sum()/z)
                    tally+=1
    return tally


def endpoint_tails():
    # Two components, explicit limiting loss of exactly one singular value.
    for bulk in (2,5,9,17):
        s0=np.diag([1,1]+[.25]*bulk)
        for k in (10,20,30,40):
            ep=2.**(-k)
            s=s0+ep*np.ones_like(s0)
            s/=np.linalg.eigvalsh(s)[-1]
            n=s.copy()
            n[0,:]*=(1-ep)
            n[1,:]*=.2
            def ratio(p):
                return (np.linalg.svd(n,compute_uv=False)**(2*p)).sum()/(
                        np.linalg.eigvalsh(s)**(2*p)).sum()
            assert np.linalg.svd(n,compute_uv=False)[0] > .99
            assert ratio(8)<.51
            if k>=30:
                close(ratio(32),.5,2.e-7)
    return 16


def few_or_many():
    # Counting measure. Test of a noisy parity code.
    for m in (2,3,5,7,11,13,16,23,29):
        u,v,w=np.indices((m,m,m))
        p=np.where((u+v+w)%m==0,1.-1./m,0.)+m**(-2)
        p/=p.sum()
        close(i(p,'0','1'),0.)
        close(i(p,'0','2'),0.)
        truth=(u+v+w)%m==0
        close(np.exp(i(p,'0','1','2'))[truth],m-1.+1./m)
        close(p[truth].sum(),1-1/m+1/(m*m))
        rep=(1.-1./m)*np.eye(m)+m**(-2)
        redundant=rep[:,:,None]*rep[:,None,:]/m
        for law in [p,redundant]:
            full=i(law,'0','12')
            no=i(law,'0','1')
            yes=i(law,'0','1','2')
            close(full,no+i(law,'0','2','1'))
            for d in (.1,.33,.5,.6,.8):
                d*=math.log(m)
                prob=lambda mask: law[mask+np.zeros(law.shape, dtype=bool)].sum()
                assert prob(no>d)+prob(yes>d)+1.e-12>=prob(full>2*d)
        assert abs(i(redundant,'0','1','2')[0,0,0])<2/m
    return 9


def concurrent():
    # Eight scores on one sample, with and without common visibility.
    menu=8
    agree=0
    for q in (2,3,5,7,11,19,29,41,101):
        # I is public and selects a single pair whose conditional law is
        # strictly positive correlated. All other pairs are independent.
        threshold=math.log(q)/2.
        diag=F(q-1,q)+F(1,q*q)
        off=1-diag
        odds=diag*q
        assert math.log(float(odds))>threshold
        assert math.log(float(off*q/(q-1)))<0
        single=diag/menu
        assert sum([single]*menu)==diag
        assert (1-diag)**2 < 1-single
        agree+=1
    n=0
    rng=np.random.default_rng(48834)
    for size in range(2,10):
        for _ in range(18):
            b=rng.uniform(.04,1.,(size,size))
            s=b.T@b
            s/=np.linalg.eigvalsh(s)[-1]
            # Gaps along x, opening inside: use same walls, compare root
            # conditional fits averaged over discrete public labels.
            p=s**2/(s*s).sum()
            c=rng.uniform(.05,.98,(size,size))
            c=(c+c.T)/2.
            v=(1-c)**2
            hits=p*v
            assert hits.sum()>(p*(1-c)).sum()**2+1.e-10
            first=s*(1-c)
            second=s*c
            per_wall=(np.minimum(first,second)**2).sum()
            choose_globally=min((first**2).sum(),(second**2).sum())
            assert per_wall<=choose_globally+1.e-12
            sv=np.linalg.svd(np.minimum(first,second),compute_uv=False)
            close(per_wall,(sv**2).sum())
            n+=1
    return agree,n


if __name__ == '__main__':
    assert sys.argv[1:] in ([], ['--lean'])
    counts = (base(), folded(), mirror(), spectral(), endpoint_tails(), few_or_many())
    assert counts == (360, 960, 360, 840, 16, 9)
    assert concurrent() == (9,144)
    print('WC214 common samples, endpoint pairs: 9, 144')
    print('WC214 finite checks | identities, arms, mirror, traces, rank loss, parity:',counts)
    if '--lean' in sys.argv:
        lean()
