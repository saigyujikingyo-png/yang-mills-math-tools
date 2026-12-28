"""Offline checks of the TCU finite estimates. No production sampling."""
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
    results = re.findall(r"'Tracecut251\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Tracecut251\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 28
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)






def check_edges():
    # Include arbitrary projective endpoints, a bias, degeneracies and the two-edge digon.
    rng = np.random.default_rng(251)
    loops = 0
    dose = 0
    wrong = 0
    for m in range(2, 8):
        states = list(product((-1, 1),repeat=m))
        vectors = [[((i+j+11) % 9)+1 for j in range(2*m)]
                   for i in range(m)]
        for _ in range(39):
            vectors.append(rng.integers(1,51,size=2*m).tolist())
        for marks in vectors:
            ab = list(zip(marks[::2],marks[1::2]))
            prob = [math.prod(row[0 if t[i-1]==t[i] else 1]
                              for i,row in enumerate(ab)) for t in states]
            z = sum(prob)
            theta = [F(a-b,a+b) for a,b in ab]
            assert z == math.prod(a+b for a,b in ab)*(1+math.prod(theta))
            for cut in range(1,m):
                p = math.prod(theta[1:cut+1])
                q = math.prod(theta[cut+1:])*theta[0]
                real = F(sum(w*t[0]*t[cut] for t,w in zip(states,prob)),z)
                assert real == (p+q)/(1+p*q)
                assert abs(real) <= abs(p)+abs(q)
                wrong += (real != p+q)
                loops += 1
            dose += len(states)
    assert wrong > 100
    print('two-direction exact laws',loops,'orientations',dose,
          'omitted-denominator failures',wrong)


def check_pair():
    # Exact marginal contraction for two independent conditionally drawn samples.
    rng = np.random.default_rng(20261228)
    counted = strict = 0
    for n,m in product(range(2,6),repeat=2):
        for step in range(22):
            p = rng.integers(1,10,size=(n,m))
            if step==0:
                p = np.outer(p[:,0],p[0,:])
            z = int(p.sum())
            d = np.abs(z*p-np.outer(p.sum(axis=1),p.sum(axis=0))).sum()
            raw = sum(abs(int(p[i,j]*p[k,l])-int(p[i,l]*p[k,j]))
                      for i,k,j,l in product(range(n),range(n),range(m),range(m)))
            assert d <= raw
            assert raw <= 2*d
            total = 0
            for i in range(n):
                for k in range(i+1,n):
                    for j in range(m):
                        for l in range(j+1,m):
                            a,b = int(p[i,j]*p[k,l]),int(p[i,l]*p[k,j])
                            total += 2*(a+b)*abs(F(a-b,a+b))
            assert total*2 == raw
            counted += 1
            strict += int(total > int(d)/2)
    print('unordered pair contraction',counted,'strict',strict)


def check_rooms():
    # A correlated common wall, two rooms with correlated hidden ends and an external bit.
    rng = np.random.default_rng(25112)
    ks = ts = 0.
    for step in range(140):
        law = rng.integers(1,20,size=(2,2,2,2)).astype(float)
        law /= law.sum()
        k,j = [rng.integers(1,35,size=(2,2,3)).astype(float) for _ in range(2)]
        for x in (k,j):
            x /= x.sum(axis=2,keepdims=True)
        p = np.einsum('wdab,wax,wby->wdabxy',law,k,j)
        w = p.sum(axis=(1,2,3,4,5))
        wd = p.sum(axis=(2,3,4,5))
        wdxy = p.sum(axis=(2,3))
        wx = wdxy.sum(axis=(1,3))/w[:,None]
        wy = wdxy.sum(axis=(1,2))/w[:,None]
        prod = np.einsum('wd,wx,wy->wdxy',wd,wx,wy)
        kld = lambda x,y: (x*np.log(x/y)).sum()
        tv = lambda x,y: abs(x-y).sum()*.5
        cost = kld(wdxy,prod)
        err = tv(wdxy,prod)
        cap = cap2 = low = 0.
        for a,b,r in [(p.sum(axis=(1,3,5)),wx,wdxy.sum(axis=3)),
                      (p.sum(axis=(1,2,4)),wy,wdxy.sum(axis=2))]:
            ref = a.sum(axis=2)[:,:,None]*b[:,None,:]
            cap += kld(a,ref)
            cap2 += tv(a,ref)
            low += kld(r,wd[:,:,None]*b[:,None,:])
        assert low <= cost+1e-12 and cost <= cap+1e-12
        assert err <= cap2+1e-12
        ks += cost
        ts += err
    print('two-room KL and TV',step+1,round(ks,8),round(ts,8))


def check_windows():
    count = 0
    for n in range(1,38):
        for k in range(1,24):
            for a in range((k+1)//2):
                length = 2*k
                keep = {j*length+x for j in range(n)
                        for x in range(2*a+1)} | {n*length}
                translated = {x+k for x in keep}
                assert not (keep & translated)
                count += 1
    print('common slits, endpoints included',count)


def check_trace():
    worst = 0.
    for L in range(4,12,2):
        p = np.arange(L)
        def tr(z):
            a = np.zeros((L,L))
            for i in p:
                for j in p:
                    if i==j:
                        a[i,j] = 1-2*z
                    elif (i-j)%L in (1,L-1):
                        a[i,j] = z
            return a
        x = tr(.184)
        for h in (1,2,3):
            mat = np.linalg.matrix_power(x,h)
            for width in (1,2,4):
                t = np.linalg.matrix_power(x,width)
                rem = np.linalg.matrix_power(x,h+2*width)
                norm = np.trace(mat@rem)
                p0 = np.einsum('ab,bc,cd,da->abcd',t,mat,t,mat)/norm
                for w in range(L):
                    p1 = np.roll(p0,(w,w),axis=(2,3))
                    real = abs(p0-p1).sum()
                    rhs = 2*np.linalg.norm(mat-np.roll(mat,w,axis=0))*np.linalg.norm(rem)/norm
                    assert real <= rhs+1e-11
                    hard = np.linalg.norm(mat-np.roll(mat,w,axis=0))**2
                    val = 1-.368*(1-np.cos(p*(2*math.pi/L)))
                    assert abs(hard-(4*np.sin(p*math.pi*w/L)**2*val**(2*h)).sum())<1e-11
                    if rhs:
                        worst = max(worst,real/rhs)
    print('finite periodized channel displacement ratio',round(worst,10))


def check_stop():
    rng = np.random.default_rng(245109)
    hit = 0
    for ex in range(480):
        # States consist of the entire past. Include rare likelihood jumps.
        d = 1 + ex % 9
        p = q = stopped = np.ones(1)
        live = np.ones(1,dtype=bool)
        loss = used = 0.
        for step in range(d):
            def random_rows():
                a = np.exp(rng.uniform(-9,9,size=(p.size,2)))
                return a/a.sum(axis=1,keepdims=True)
            v, w = random_rows(), random_rows()
            delta = 1-np.sqrt(v*w).sum(axis=1)
            loss += p@delta
            used += (p*stopped*live)@delta
            p = (p[:,None]*v).ravel()
            q = (q[:,None]*w).ravel()
            live = np.repeat(live,2)
            stopped = np.where(live,np.sqrt(q/p),np.repeat(stopped,2))
            hit += int(np.count_nonzero(live & (stopped>2)))
            live &= (stopped<=2)
        a = p@(stopped-1)**2
        assert abs(a-2*used)<1e-11 and a <= 4*loss+1e-12
        tv = np.abs(p-q).sum()*.5
        hh = 2*(1-np.sqrt(p*q).sum())
        assert tv*tv<=hh+1e-12 and hh<=20*loss+1e-12
    print('finite stopped trees',ex+1,'threshold jumps',hit)


if __name__ == '__main__':
    assert sys.argv[1:] in ([],['--lean'])
    check_edges()
    check_pair()
    check_rooms()
    check_windows()
    check_trace()
    check_stop()
    if '--lean' in sys.argv:
        lean()
    print('TCU finite checks OK')
