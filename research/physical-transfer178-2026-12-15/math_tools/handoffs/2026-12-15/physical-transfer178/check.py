"""Independent deterministic finite checks for TF1–30. No Wilson sampling."""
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
    results = re.findall(r"'Transfer178\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Transfer178\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 24
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)



def transfer(rng):
    # Disjoint output events in one finite Markov circle. Kernels need not be symmetric.
    loops = 0
    for _ in range(120):
        n, m = int(rng.integers(3, 10)), int(rng.integers(5, 14))
        k = int(rng.integers(2, 10))
        d = rng.random((n,n))
        d /= np.linalg.norm(d,2)
        p = np.linalg.norm(d,axis=1)
        q = np.linalg.norm(d,axis=0)
        table = rng.dirichlet(np.ones(4),size=m)
        dist = np.linalg.norm(np.sqrt(table)[:,None]-np.sqrt(table),axis=-1)
        rad = float(rng.uniform(.1,.8))
        v = rng.random((k,m,n,n))**3
        v /= np.linalg.norm(v.sum(axis=1),2,axis=(1,2))[:,None,None,None]
        inside = dist <= rad
        mats = d @ np.einsum('ab,ibxy->iaxy',inside,v) @ d
        norms = np.linalg.norm(mats,2,axis=(2,3))
        tau = float(np.quantile(norms.max(axis=0),.62))
        crowded = np.flatnonzero(norms.max(axis=0)>tau)
        centres = []
        for i in crowded:
            if all(dist[i,j]>2*rad for j in centres):
                centres.append(i)
        hs = (d*d).sum()
        assert len(centres)*tau**2 <= k*hs+1e-11
        for rows in mats:
            assert np.sum(rows[centres]**2) <= hs+1e-11
        acc = 0.
        for a in range(m):
            if a in crowded:
                continue
            mid = np.eye(n)
            for i in range(1,k):
                mid = mid @ mats[i,a]
            tail = d @ mid @ d
            assert np.max(tail - tau**(k-1)*np.outer(p,q)) < 1e-11
            acc += np.trace(v[0,a] @ tail)
            loops += 1
        assert acc <= tau**(k-1)*hs+1e-11
    return loops


def score(rng):
    # Exact finite independent null via likelihood-ratio sorting after channel noise.
    count = 0
    for m in range(2,26):
        for r in range(2,6):
            for _ in range(6):
                prob = rng.dirichlet(np.ones(m)*15)
                table = rng.dirichlet(np.ones(3)*.5,size=m)
                dist = np.linalg.norm(np.sqrt(table)[:,None]-np.sqrt(table),axis=-1)
                delta = float(rng.uniform(.03,.26))
                eps = .25
                centres = []
                for i in range(m):
                    if all(dist[i,j]>delta for j in centres):
                        centres.append(i)
                classes = np.argmin(dist[:,centres],axis=1)
                cols = np.asarray(list(product(range(3), repeat=r))).T
                rows = table[:,cols].prod(axis=1)
                same = prob @ rows
                ind = (prob @ table)[cols].prod(axis=0)
                assert abs(ind.sum()-1)<1e-12 and abs(same.sum()-1)<1e-12
                order = np.argsort(-same/ind)
                start = np.r_[0.,np.cumsum(ind[order])[:-1]]
                tau = 1.
                f = np.zeros_like(same)
                f[order] = np.clip((tau/m**(r-1)-start)/ind[order],0.,1.)
                hit = rows @ f
                cost = price = lost = 0.
                for a in range(len(centres)):
                    sub = np.flatnonzero((classes==a) & (abs(prob*m-1)<=eps))
                    if len(sub):
                        win = max(0.,hit[sub].mean()-2*r*delta)
                        cost += len(sub)**r * win
                        price += len(sub)*win
                        sublaw = prob[sub] @ table[sub]
                        paid = sublaw[cols].prod(axis=0) @ f
                        assert paid+1e-14 >= ((1-eps)*len(sub)/m)**r * win
                lost = np.count_nonzero(abs(prob*m-1)>eps)/m
                assert cost <= tau*m/(1-eps)**r + 1e-9
                assert same @ f <= price/m+lost+2*r*delta+.5*abs(prob-1/m).sum()+1e-9
                for j in range(1,9):
                    slope = (j+1)**r-j**r
                    assert price*slope <= cost+len(centres)*(j*slope-j**r)+1e-8
                    count += 1
    return count


def check_trace(rng):
    n = 0
    for m in range(4,60):
        for _ in range(5):
            prob = rng.dirichlet(np.full(m,30.))
            basis = rng.random((m,3))
            basis /= np.linalg.norm(basis,axis=1)[:,None]
            dist = np.linalg.norm(basis[:,None]-basis,axis=-1)
            delta = float(rng.uniform(.08,.8))
            # exact stationary symmetric compression from a conditional resampling
            table = rng.dirichlet(np.ones(m//2),size=m)*prob[:,None]
            W = (table/table.sum(axis=0)) @ table.T
            P = W/np.sqrt(np.outer(prob,prob))
            assert np.linalg.eigvalsh(P)[0] > -1e-11 and np.max(abs(W.sum(axis=1)-prob)) < 1e-10
            chosen = []
            for j in range(m):
                if all(dist[j,l]>delta for l in chosen):
                    chosen.append(j)
            g = np.maximum(1-4*dist[chosen]/delta,0)
            cols = g.T*np.sqrt(prob[:,None])
            cols /= np.linalg.norm(cols,axis=0)
            assert np.allclose(cols.T@cols,np.eye(len(chosen)))
            assert np.trace(P)+1e-10 >= np.trace(cols.T@P@cols)
            assert abs(np.trace(P)/m-np.trace(W)) <= .5*abs(prob-1/m).sum()+1e-10
            losses = np.trace(cols.T@(np.eye(m)-P)@cols)
            assert losses <= 16*(W*dist**2).sum()/(prob.min()*delta**2)+1e-10
            n += 1
    return n


def exact():
    n = 0
    for r in range(2,22):
        for q in range(1,45):
            D = (q+1)**r-q**r
            cap = D*q-q**r
            for k in range(137):
                assert D*k-k**r <= cap
                assert (D*k-k**r == cap) == (k in (q,q+1))
                n += 1
    for m in range(12,1201,12):
        classes = [1]*(2*m//3)+[2]*(m//12)+[m//6]
        assert sum(classes)==m
        assert F(sum(classes[:-1]),m)==F(5,6)
        assert F(sum(x*x for x in classes[:-1]),m*m)==F(1,m)
        assert F(len(classes),m)==F(3,4)+F(1,m)
    return n


if __name__ == '__main__':
    assert sys.argv[1:] in ([],['--lean'])
    rng = np.random.default_rng(340178)
    print("TF6 anchor kernels", transfer(rng))
    print("TF20-22 projection tests", check_trace(rng))
    print("TF24-28 detector envelopes", score(rng))
    print("TF27 integer supports", exact(), "TF30 tight tables",100)
    if '--lean' in sys.argv:
        lean()
    print("PASS TF1-30 scalar and finite controls")
