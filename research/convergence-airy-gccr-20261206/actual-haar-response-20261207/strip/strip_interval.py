#!/usr/bin/env python3
"""Integer-enclosed positive transfer powers for an Ising slab envelope.
All acceptance comparisons use Fraction or bounded int64 arithmetic.
The sole decimal displays are non-certifying. No Wilson Monte Carlo.
"""
from fractions import Fraction as F
import numpy as np
import json, math, itertools
from pathlib import Path

S=1<<27

def exp_upper(x, terms=48):
    x=F(x); t=F(1); z=t
    for k in range(1,terms+1):
        t*=x/k; z+=t
    nxt=t*x/(terms+1)
    return z+nxt/(1-x/(terms+2))

def geometry(a,b):
    A=a*b; n=1<<A
    spins=1-2*((np.arange(n,dtype=np.int64)[:,None]>>np.arange(A))&1)
    c=[]
    for k in (0,1):
        cc=np.zeros(n,dtype=np.int64)
        for x0 in range(a):
            for x1 in range(b):
                u=x0*b+x1
                v=((x0+1)%a)*b+x1
                sig=-1 if k and x0==a-1 else 1
                cc+=(spins[:,u]==sig*spins[:,v])
                v=x0*b+(x1+1)%b
                cc+=(spins[:,u]==spins[:,v])
        c.append(cc)
    matches=(A+spins@spins.T)//2
    return A,n,c,matches,np.arange(n,dtype=np.int64)^(n-1)

def initial(a,b,x):
    A,n,c,matches,flip=geometry(a,b)
    assert n*S*S < 1<<63
    assert isinstance(x,F) and x>=1
    tablo=[]; tabhi=[]
    for d in range(3*A+1):
        z=F(S,x**d)
        lo=z.numerator//z.denominator
        hi=-(-z.numerator//z.denominator)
        tablo.append(lo);tabhi.append(hi)
    tablo=np.array(tablo,dtype=np.int64);tabhi=np.array(tabhi,dtype=np.int64)
    lows=[]; highs=[]
    for k in (0,1):
        d=3*A-c[k][:,None]-matches
        lows.append(tablo[d]);highs.append(tabhi[d])
    return (lows,highs),flip

def multiply(AA,BB):
    # Each entry of exact represented matrix belongs to [L/S,U/S],
    # times a common positive scalar shared by BOTH temporal twists.
    # Rescaling by same d is essential for the final ratio.
    l=[];u=[]
    for k in (0,1):
        n=AA[0][k].shape[0]
        assert max(int(AA[1][k].max()),int(BB[1][k].max()))<=S
        assert n*S*S<1<<63
        l.append(AA[0][k]@BB[0][k])
        u.append(AA[1][k]@BB[1][k])
        assert np.all(l[-1]<=u[-1]) and int(l[-1].min())>=0
    top=max(int(v.max()) for v in u)
    d=max(1,(top+S-1)//S)
    LL=[v//d for v in l]
    UU=[(v+d-1)//d for v in u]
    assert all(int(v.max())<=S for v in UU)
    return LL,UU

def power(base,n):
    dim=base[0][0].shape[0]
    eye=np.eye(dim,dtype=np.int64)*S
    ans=([eye.copy(),eye.copy()],[eye.copy(),eye.copy()])
    while n:
        if n&1: ans=multiply(ans,base)
        n//=2
        if n: base=multiply(base,base)
    return ans

def certificate(a,b,n,j,x):
    j=F(j);x=F(x)
    assert exp_upper(2*j)<=x
    base,flip=initial(a,b,x)
    lohi=power(base,n)
    p=[sum(int(np.trace(lohi[s][k])) for k in (0,1)) for s in (0,1)]
    w=[sum(sum(int(lohi[s][k][i,flip[i]]) for i in range(len(flip))) for k in (0,1)) for s in (0,1)]
    rl=F(p[0]-w[1],p[0]+w[1]);ru=F(p[1]-w[0],p[1]+w[0])
    assert 0<=rl<=ru<=1
    out={'cross':[a,b], 'n3':n,'n2':n,'beta':str(j),'x':str(x),'matrix_dimension':1<<(a*b),
         'p_interval':p,'w_interval':w,'r_lower':str(rl),'r_upper':str(ru),
         'r_interval_display':[float(rl),float(ru)],'b_upper_display':float(ru**n),
         'b_less_1_over_40000':40000*ru.numerator**n<ru.denominator**n,
         'int64_dot_max_bound':(1<<(a*b))*S*S,'scale':S}
    return out

def exact_power(A,n):
    A=np.array(A,dtype=object);ans=np.eye(len(A),dtype=object)
    while n:
        if n&1:ans=ans@A
        n//=2
        if n:A=A@A
    return ans

def exact_r(a,b,n,x):
    A,N,c,m,flip=geometry(a,b)
    den=x.denominator;num=x.numerator
    vals=[]
    for k in (0,1):
        M=[[num**int(c[k][u]+m[u,v])*den**int(3*A-c[k][u]-m[u,v]) for v in range(N)] for u in range(N)]
        P=exact_power(M,n)
        vals.append((sum(P[i,i] for i in range(N)),sum(P[i,flip[i]] for i in range(N))))
    p=sum(v[0] for v in vals);w=sum(v[1] for v in vals)
    return F(p-w,p+w)

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--scan',action='store_true');args=p.parse_args()
    checks=[]
    for a,b,n,j,x in [(2,2,6,F(3,10),F(183,100)),(2,2,16,F(1,2),F(68,25)),(2,3,4,F(1,2),F(68,25))]:
        r=certificate(a,b,n,j,x); q=exact_r(a,b,n,x)
        assert F(r['r_lower'])<=q<=F(r['r_upper'])
        checks.append({'cross':[a,b],'n':n,'exact_r_inside':True})
    rows=[]
    cases=[(F(3,10),F(183,100),[8,10,12]),(F(1,2),F(68,25),[96,98]),(F(3,4),F(9,2),[920,940])]
    for j,x,ns in cases:
        for n in ns:
            z=certificate(2,4,n,j,x);rows.append(z)
            print(json.dumps(z),flush=True)
            if z['b_less_1_over_40000']:break
    result={'scheme':'positive integer interval powers with shared temporal-twist rescaling','exact_regressions':checks,'certificates':rows,
        'scope':'original Wilson GR1/MT1 finite anisotropic charged-sector bound; no neutral/physical/continuum theorem'}
    Path(__file__).with_name('SE1-CHECKS.json').write_text(json.dumps(result,indent=2)+'\n')
