#!/usr/bin/env python3
"""Exact finite twist identities plus continuous Haar kernel diagnostics."""
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
import hashlib
import json
import math
import random
import numpy as np
from scipy.special import ive


def qm(a,b):
    x,y,z,t=a; A,B,C,D=b
    return (x*A-y*B-z*C-t*D, x*B+y*A+z*D-t*C,
            x*C-y*D+z*A+t*B, x*D+y*C-z*B+t*A)


def mt(A): return [list(x) for x in zip(*A)]
def mm(A,B): return [[sum(a*b for a,b in zip(r,c)) for c in zip(*B)] for r in A]
def add(A,B): return [[a+b for a,b in zip(r,s)] for r,s in zip(A,B)]
def scale(a,A): return [[a*x for x in r] for r in A]
def sub(A,B): return add(A,scale(-1,B))
I=[[F(int(i==j)) for j in range(4)] for i in range(4)]
ZERO=scale(0,I)
BASIS=[tuple(F(int(i==j)) for i in range(4)) for j in range(4)]


def left(a): return mt([qm(a,b) for b in BASIS])
def right(a): return mt([qm(b,a) for b in BASIS])


def rational_unit(rng,dim):
    t=[F(rng.randrange(-3,4),rng.randrange(1,5)) for _ in range(dim-1)]
    n=sum(x*x for x in t)
    return ((1-n)/(1+n),*(2*x/(1+n) for x in t))


def rank(A):
    A=[list(map(F,r)) for r in A]
    k=0
    for j in range(len(A[0])):
        p=next((i for i in range(k,len(A)) if A[i][j]),None)
        if p is None: continue
        A[k],A[p]=A[p],A[k]
        d=A[k][j]; A[k]=[x/d for x in A[k]]
        for i in range(len(A)):
            if i!=k and A[i][j]:
                d=A[i][j]; A[i]=[x-d*y for x,y in zip(A[i],A[k])]
        k+=1
        if k==len(A): break
    return k


def exact_rotations():
    rng=random.Random(731019)
    for _ in range(120):
        O=mm(left(rational_unit(rng,4)),right(rational_unit(rng,4)))
        Jv=left((F(0),*rational_unit(rng,3)))
        Jw=(left if rng.randrange(2) else right)((F(0),*rational_unit(rng,3)))
        assert add(mt(Jv),Jv)==ZERO and mm(Jv,Jv)==scale(-1,I)
        assert add(mt(Jw),Jw)==ZERO and mm(Jw,Jw)==scale(-1,I)
        t=F(rng.randrange(0,11),rng.randrange(1,6)); cv=(1-t*t)/(1+t*t); sv=2*t/(1+t*t)
        t=F(rng.randrange(0,11),rng.randrange(1,6)); cw=(1-t*t)/(1+t*t); sw=2*t/(1+t*t)
        Rvp=add(scale(cv,I),scale(sv,Jv)); Rvm=sub(scale(cv,I),scale(sv,Jv))
        Rwp=add(scale(cw,I),scale(sw,Jw)); Rwm=sub(scale(cw,I),scale(sw,Jw))
        assert mm(mt(Rvp),Rvp)==I and mm(mt(Rwm),Rwm)==I
        avg=sub(scale(F(1,2),add(mm(mm(mt(Rvp),O),Rwp),mm(mm(mt(Rvm),O),Rwm))),O)
        rhs=add(scale(cv*cw+sv*sw-1,O),scale(sv*sw,mm(sub(mm(O,Jw),mm(Jv,O)),Jw)))
        assert avg==rhs
    return 120


def holonomy_rank():
    skew=[]
    for i,j in combinations(range(4),2):
        B=[r[:] for r in ZERO]; B[i][j]=F(1); B[j][i]=F(-1); skew.append(B)
    ii=BASIS[1]; jj=BASIS[2]
    def constraints(Hs):
        rows=[]
        for H in Hs:
            cs=[sub(mm(H,J),mm(J,H)) for J in skew]
            rows.extend([[C[i][j] for C in cs] for i in range(4) for j in range(4)])
        return rows
    r_left=rank(constraints([left(ii),left(jj)]))
    r_both=rank(constraints([left(ii),left(jj),right(ii),right(jj)]))
    r_axis=rank(constraints([left(ii),right(ii)]))
    assert (r_left,r_both,r_axis)==(3,6,4)
    return dict(left_only_skew_kernel=6-r_left,both_sides_skew_kernel=6-r_both,
                common_axis_skew_kernel=6-r_axis)


def exact_capacity():
    rng=random.Random(272631)
    tests=0; rows=[]
    for n0,n1,w,beta in [(4,4,2,F(3,2)),(4,5,5,F(7,3)),(6,4,8,F(11,2))]:
        V=list(product(range(n0),range(n1),range(w+1)))
        edges=[]
        for x,y,t in V:
            if t<w: edges.append(((x,y,t),(x,y,t+1),beta))
            for z in [((x+1)%n0,y,t),(x,(y+1)%n1,t)]:
                edges.append(((x,y,t),z,F(rng.randrange(0,11),rng.randrange(1,6))))
        h={v:F(v[2],w) for v in V}
        def energy(f): return sum(c*(f[v]-f[z])**2 for v,z,c in edges)
        cap=beta*n0*n1/w
        assert energy(h)==cap
        for v in V:
            if 0<v[2]<w:
                kirch=sum(c*(h[v]-h[z]) for a,z,c in edges if a==v)
                kirch+=sum(c*(h[v]-h[a]) for a,z,c in edges if z==v)
                assert kirch==0
        for _ in range(24):
            g={v:(F(rng.randrange(-3,4),rng.randrange(1,6)) if 0<v[2]<w else F(0)) for v in V}
            f={v:h[v]+g[v] for v in V}
            assert energy(f)==cap+energy(g)
            tests+=1
        rows.append(dict(transverse=[n0,n1],width=w,beta=str(beta),capacity=str(cap)))
    return dict(exact_energy_decompositions=tests,networks=rows)


def random_q(rng):
    q=rng.normal(size=4); return q/np.linalg.norm(q)


def nleft(q): return np.array(left(q),dtype=float)
def nright(q): return np.array(right(q),dtype=float)


def logf(h):
    if h<1e-6: return math.log1p(h*h/8+h**4/192)
    return math.log(2*ive(1,h)/h)+h


def mean_u(H):
    h=np.linalg.norm(H)
    return H/4 if h<1e-7 else H/h*(ive(2,h)/ive(1,h))


def floating_controls():
    rng=np.random.default_rng(716826)
    max_matrix_error=0.; max_jensen_violation=0.
    for _ in range(600):
        O=nleft(random_q(rng)) @ nright(random_q(rng))
        n=rng.normal(size=3); n/=np.linalg.norm(n); Jv=nleft([0,*n])
        n=rng.normal(size=3); n/=np.linalg.norm(n); Jw=nright([0,*n])
        tv,tw=rng.uniform(0,math.pi,2); cv,sv=math.cos(tv),math.sin(tv); cw,sw=math.cos(tw),math.sin(tw)
        Rp=cv*np.eye(4)+sv*Jv; Rm=cv*np.eye(4)-sv*Jv
        Sp=cw*np.eye(4)+sw*Jw; Sm=cw*np.eye(4)-sw*Jw
        M=(Rp.T@O@Sp+Rm.T@O@Sm)/2-O
        rhs=(math.cos(tw-tv)-1)*O+sv*sw*(O@Jw-Jv@O)@Jw
        max_matrix_error=max(max_matrix_error,float(np.max(np.abs(M-rhs))))
        budget=1-math.cos(tw-tv)+abs(sv*sw)*np.linalg.norm(O@Jw-Jv@O,2)
        u,v=random_q(rng),random_q(rng)
        assert abs(u@M@v)<=budget+1e-12
        assert np.linalg.norm(M,2)<=budget+1e-12
    for _ in range(240):
        O0=nleft(random_q(rng))@nright(random_q(rng)); O1=nleft(random_q(rng))@nright(random_q(rng))
        a,b=random_q(rng),random_q(rng)
        g0,g1=10**rng.uniform(-2,2,2); th=rng.uniform(0,math.pi); c=math.cos(th)
        H0=g0*O0.T@a+g1*O1@b; H1=g0*O0.T@a-g1*O1@b
        lr=logf(np.linalg.norm(H1))-logf(np.linalg.norm(H0))
        u0,u1=mean_u(H0),mean_u(H1)
        B0=g0*(c-1)*(a@O0@u0)+g1*(-c-1)*(u0@O1@b)
        B1=g0*(c-1)*(a@O0@u1)+g1*(-c-1)*(u1@O1@(-b))
        budget=g0*(1-c)+g1*(1+c)
        assert B0<=lr+2e-10 and lr<=-B1+2e-10 and abs(lr)<=budget+2e-10
        max_jensen_violation=max(max_jensen_violation,B0-lr,lr+B1)
    return dict(operator_budget_cases=600,continuous_one_spin_kernels=240,
                max_matrix_error=max_matrix_error,max_positive_jensen_violation=max(0.,max_jensen_violation))


if __name__=='__main__':
    out=dict(status='PASS',exact_rotation_cases=exact_rotations(),holonomy=holonomy_rank(),
             capacity=exact_capacity(),floating=floating_controls(),
             wilson_sampling=False,interval_arithmetic=False)
    here=Path(__file__).resolve().parent
    out['script_sha256']=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    txt=json.dumps(out,indent=2)+'\n'; (here/'twist_capacity_checks.json').write_text(txt)
    print(txt,end='')
