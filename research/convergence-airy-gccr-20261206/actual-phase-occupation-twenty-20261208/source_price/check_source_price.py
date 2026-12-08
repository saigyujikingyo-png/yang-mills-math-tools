#!/usr/bin/env python3
"""Deterministic diagnostics for SP1--SP5; not interval or Gibbs certification."""
from pathlib import Path
import json
import math
from fractions import Fraction
import mpmath as mp
import numpy as np

mp.mp.dps = 90
OUT = Path(__file__).resolve().parent

def inverse_fraction(a):
    n = len(a)
    b = [list(row) + [Fraction(i == j) for j in range(n)] for i, row in enumerate(a)]
    for j in range(n):
        p = next(i for i in range(j, n) if b[i][j])
        b[j], b[p] = b[p], b[j]
        z = b[j][j]
        b[j] = [x / z for x in b[j]]
        for i in range(n):
            if i != j:
                z = b[i][j]
                b[i] = [x - z*y for x,y in zip(b[i], b[j])]
    return [row[n:] for row in b]

def mm(q):
    return mp.mpf(q.numerator)/q.denominator

p1 = 2*mp.exp(-mp.mpf('0.5'))/(3*mp.sqrt(mp.pi))*mp.mpf('0.5')**mp.mpf('1.5')
p2 = 2*mp.exp(-mp.mpf('1.5'))/(3*mp.sqrt(mp.pi))*(mp.mpf('1.5')**mp.mpf('1.5')-1)
c1 = min(mp.exp(-2), p1*p2/5, 2*p2/3)
constants = {0: mp.mpf(1), 1: c1}
exact_matrices = []
for L in range(1,7):
    candidates = []
    for ell in range(L+1):
        n = L-ell
        alpha = Fraction(2*ell+1,2)
        C = [[1/(Fraction(i+j+1)+alpha) for j in range(n+1)] for i in range(n+1)]
        inv = inverse_fraction(C)
        assert all(sum(C[i][k]*inv[k][j] for k in range(n+1)) == (i == j)
                   for i in range(n+1) for j in range(n+1))
        q = 1/sum(inv[i][i] for i in range(n+1))
        U = sum(Fraction(2**(2*j+1),2*j+1) for j in range(n+1))
        candidates.append(mp.exp(-1)/mp.sqrt(2/mp.pi)*mm(q/U))
        exact_matrices.append({'L':L,'ell':ell,'q':str(q),'U':str(U)})
    if L >= 2:
        constants[L] = min(mp.exp(-2), *candidates)

def ratio_A(h):
    return mp.besseli(2,h)/mp.besseli(1,h) if h else mp.mpf(0)

def fundamental(h):
    A = ratio_A(h)
    ah = A/h if h else mp.mpf(1)/4
    G = mp.eye(5)
    G[0,1] = G[1,0] = 2*A
    G[1,1] = 4*(1-3*ah)
    for i in range(2,5): G[i,i] = 4*ah
    return G

fundamental_rows = []
for h in map(mp.mpf,['0','0.01','0.1','1','3','10','100','10000','1000000']):
    eig = mp.eigsy(fundamental(h),eigvals_only=True)[0]
    lower = c1/(1+h)**2
    assert eig >= lower
    fundamental_rows.append({'h':str(h),'lambda_min':mp.nstr(eig,18),
                             'ratio_to_proved_lower':mp.nstr(eig/lower,15),
                             'h2_lambda':mp.nstr(h*h*eig,18)})

def radial_moment(k,alpha,h):
    # Integral_0^2 exp(-hx) x^(k+alpha) (2-x)^alpha dx.
    return 2**(k+2*alpha+1)*mp.beta(k+alpha+1,alpha+1)*mp.hyp1f1(k+alpha+1,k+2*alpha+2,-2*h)

cap_rows = []
for L in range(7):
    for ell in range(L+1):
        n = L-ell
        alpha = mp.mpf(ell)+mp.mpf('0.5')
        H = mp.matrix([[radial_moment(i+j,alpha,0) for j in range(n+1)] for i in range(n+1)])
        chol = mp.cholesky(H)
        invchol = chol**-1
        for h in map(mp.mpf,['0','0.01','0.1','1','3','10','100','10000']):
            z = mp.hyp1f1(mp.mpf('1.5'),3,-2*h)
            G = mp.matrix([[radial_moment(i+j,alpha,h)/z for j in range(n+1)] for i in range(n+1)])
            S = invchol*G*invchol.T
            eig = mp.eigsy((S+S.T)/2,eigvals_only=True)[0]
            lower = constants[L]/(1+h)**(2*L)
            assert eig >= lower*(1-mp.mpf('1e-65'))
            cap_rows.append({'L':L,'ell':ell,'h':str(h),'ratio':mp.nstr(eig/lower,14)})

# Exact invariant-moment Gram matrix of the actual cap-cancelled Wilson
# domino in PG1 with w=1. This is a correlated continuous two-link law.
domino_rows = []
for h in map(mp.mpf,['0','0.1','1','5','20','100']):
    A = ratio_A(h)
    ah = A/h if h else mp.mpf(1)/4
    b = 1-4*ah
    G = mp.zeros(25)
    G[0,0] = 1
    for i in range(4):
        G[1+i,1+i] = G[5+i,5+i] = 1
        G[1+i,5+i] = G[5+i,1+i] = A
        G[0,9+4*i+i] = G[9+4*i+i,0] = A
    for i in range(4):
        for j in range(4):
            for k in range(4):
                for l in range(4):
                    G[9+4*i+j,9+4*k+l] = 4*ah*(i==k)*(j==l)+mp.mpf(2)/3*b*((i==k)*(j==l)+(i==j)*(k==l)+(i==l)*(k==j))
    eig = mp.eigsy(G,eigvals_only=True)[0]
    lower = c1*c1/(1+h)**4
    assert eig >= lower
    domino_rows.append({'coupling':str(h),'lambda_min':mp.nstr(eig,16),
                        'source_lower':mp.nstr(lower,16),
                        'E_4u0v0':mp.nstr(A,16)})

source_rows = []
for h in map(mp.mpf,['0','0.01','0.1','1','5','20','100','10000']):
    z = radial_moment(0,mp.mpf('0.5'),h)
    x = [radial_moment(k,mp.mpf('0.5'),h)/z for k in range(4)]
    t = [mp.mpf(1),1-x[1],1-2*x[1]+x[2],1-3*x[1]+3*x[2]-x[3]]
    M = 1+2*t[1]+t[2]
    derivative = t[1]+2*t[2]+t[3]-t[1]*M
    response = -4*derivative/M
    assert response < 0
    source_rows.append({'h':str(h),'M':mp.nstr(M,18),'R_source_at_D0':mp.nstr(response,18)})
assert abs(mp.mpf(source_rows[0]['R_source_at_D0'])+mp.mpf(8)/5)<mp.mpf('1e-16')

def qmul(a,b):
    return np.concatenate(([a[0]*b[0]-np.dot(a[1:],b[1:])],a[0]*b[1:]+b[0]*a[1:]+np.cross(a[1:],b[1:])))

def qc(a):
    return a*np.array([1,-1,-1,-1])

def gauge_test(dims,seed):
    rng = np.random.default_rng(seed)
    vertices = list(np.ndindex(*dims))
    idx = {x:i for i,x in enumerate(vertices)}
    def move(x,mu):
        y=list(x); y[mu]=(y[mu]+1)%dims[mu]; return tuple(y)
    edges=[(x,mu) for x in vertices for mu in range(4)]
    ends=[(idx[x],idx[move(x,mu)]) for x,mu in edges]
    eid={e:i for i,e in enumerate(edges)}
    U=rng.normal(size=(len(edges),4)); U/=np.linalg.norm(U,axis=1)[:,None]
    source=[eid[((t,0,0,0),0)] for t in range(dims[0])]
    parent=list(range(len(vertices)))
    def find(v):
        while parent[v]!=v:
            parent[v]=parent[parent[v]]; v=parent[v]
        return v
    tree=[]
    for e in source[:-1]+list(range(len(edges))):
        a,b=map(find,ends[e])
        if a!=b:
            parent[a]=b; tree.append(e)
    assert len(tree)==len(vertices)-1 and len(set(source)-set(tree))==1
    adj=[[] for _ in vertices]
    for e in tree:
        a,b=ends[e]; adj[a].append((b,e,1)); adj[b].append((a,e,-1))
    frames=np.zeros((len(vertices),4)); frames[0]=[1,0,0,0]
    seen={0}; stack=[0]
    while stack:
        a=stack.pop()
        for b,e,direction in adj[a]:
            if b not in seen:
                frames[b]=qmul(frames[a],U[e] if direction==1 else qc(U[e]))
                seen.add(b); stack.append(b)
    W=np.array([qmul(qmul(frames[a],U[e]),qc(frames[b])) for e,(a,b) in enumerate(ends)])
    terr=float(np.max(np.abs(W[tree]-np.array([1,0,0,0]))))
    perr=0.; count=0
    for x in vertices:
        for mu in range(4):
            for nu in range(mu+1,4):
                es=[eid[(x,mu)],eid[(move(x,mu),nu)],eid[(move(x,nu),mu)],eid[(x,nu)]]
                def face(field):
                    return qmul(qmul(qmul(field[es[0]],field[es[1]]),qc(field[es[2]])),qc(field[es[3]]))[0]
                perr=max(perr,abs(face(U)-face(W))); count+=1
    hol=np.array([1.,0,0,0])
    for e in source: hol=qmul(hol,U[e])
    serr=abs(hol[0]-W[source[-1],0])
    assert max(terr,perr,serr)<2e-12
    return {'periods':dims,'plaquettes':count,'tree_error':terr,'plaquette_trace_error':perr,'loop_chord_error':serr}

gauge_rows=[gauge_test((N,4,4,4),1700+N) for N in [4,8,12]]
result={
 'status':'PASS; deterministic rational subchecks and high-precision/floating diagnostics, not interval or Gibbs certification',
 'mpmath_decimal_digits':mp.mp.dps,
 'c1':mp.nstr(c1,22),
 'degree_constants':{str(k):mp.nstr(v,20) for k,v in constants.items()},
 'exact_rational_cauchy_inverses':exact_matrices,
 'fundamental':fundamental_rows,
 'angular_gram_cases':len(cap_rows),
 'minimum_angular_gram_ratio':min(float(x['ratio']) for x in cap_rows),
 'angular_gram_diagnostics':cap_rows,
 'actual_conditional_correlated_domino':domino_rows,
 'internal_source_counterexample':source_rows,
 'full_lattice_tree_gauge':gauge_rows,
 'total_original_plaquettes_compared':sum(x['plaquettes'] for x in gauge_rows),
 'interpretation':'No interacting Wilson ensemble was sampled. Domino is the exact conditional of PG1, and gauge tests use arbitrary continuous fields.'
}
(OUT/'CHECKS.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({k:result[k] for k in ['status','c1','degree_constants','angular_gram_cases','minimum_angular_gram_ratio','total_original_plaquettes_compared']},indent=2))
