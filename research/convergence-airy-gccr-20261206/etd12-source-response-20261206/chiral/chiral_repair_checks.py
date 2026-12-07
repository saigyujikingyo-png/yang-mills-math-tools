#!/usr/bin/env python3
"""Exact finite checks for CR1-CR3. Standard library only; not a Wilson simulation."""
from fractions import Fraction as F
from itertools import product
from math import comb
import hashlib, json
from pathlib import Path

out={"scope":"Exact finite algebra/surrogate checks; continuum and SU(2) cap proof are analytical, not certified by this script."}

# CR1: every weight is positive, but one represented Fourier eigenvalue is negative.
r=3; G=range(1<<r); eps=F(1,7); character=5
chi=lambda k,j: 1 if (k&j).bit_count()%2==0 else -1
w={k:1-eps*chi(k,character) for k in G}
fw={j:sum(w[k]*chi(k,j) for k in G)/len(G) for j in G}
assert min(w.values())>0 and fw[0]==1 and fw[character]==-eps
assert all(fw[j]==0 for j in G if j not in (0,character))
# Apply the actual finite-center operator to its character vector.
v=[F(chi(k,character)) for k in G]
Qv=[sum(w[h]*v[k^h] for h in G)/len(G) for k in G]
qf=sum(v[k]*Qv[k] for k in G)
assert qf==-eps*len(G)
out['CR1']={'weights':list(map(str,w.values())), 'Fourier_eigenvalues':{str(j):str(x) for j,x in fw.items()}, 'character_quadratic_form':str(qf)}

# CR2: moving decoder costs, no marked field in the Gibbs weight.
margins=[F(-1),F(5,8),F(2)]; masses=[F(1,4),F(1,2),F(1,4)]
partition0=[]; partition1=[]
for k in range(5):
    shift=F(k,4)
    z0=sum(p for p,m in zip(masses,margins) if m>=shift)
    partition0.append(z0); partition1.append(1-z0)
assert partition0==[F(3,4)]*3+[F(1,4)]*2
products=[]
for zs in (partition0,partition1):
    ratio=F(1)
    for k,z in enumerate(zs): ratio*=z**(((-1)**(4-k))*comb(4,k))
    products.append(ratio)
assert products==[F(27),F(1,27)] and products[0]/products[1]==729
# Check the exact moving/frozen identity and finite overlap payment, both classes.
payment_checks=0
for cls,zs in enumerate((partition0,partition1)):
    old=[m>=0 if cls==0 else m<0 for m in margins]
    pold=sum(p for p,a in zip(masses,old) if a)
    for k in range(5):
        new=[m>=F(k,4) if cls==0 else m<F(k,4) for m in margins]
        a=sum(p for p,n,o in zip(masses,new,old) if n and not o)/pold
        b=sum(p for p,n,o in zip(masses,new,old) if o and not n)/pold
        ratio=zs[k]/pold
        assert ratio==1+a-b and b<1
        paid=(1+a)/(1-b)
        assert max(ratio,1/ratio)<=paid
        payment_checks+=1
out['CR2']={'class0_masses':list(map(str,partition0)),'exp_fourth_log_difference_class0':str(products[0]),'exp_fourth_log_odds_difference':'729','exact_payment_cases':payment_checks}

# CR3: exhaustive minimum-cardinality repair in all 3x4 binary syndrome maps.
def synd(e,cols):
    s=0
    for i,c in enumerate(cols):
        if e>>i&1: s^=c
    return s
repair_cases=0
max_union_ratio=F(0)
for cols in product(range(8),repeat=4):
    minima={}
    for cand in range(16):
        key=synd(cand,cols)
        if key not in minima or (cand.bit_count(),cand)<(minima[key].bit_count(),minima[key]): minima[key]=cand
    for e in range(16):
        rep=minima[synd(e,cols)]
        assert rep.bit_count()<=e.bit_count()
        assert (rep|e).bit_count()<=2*e.bit_count()
        if e: max_union_ratio=max(max_union_ratio,F((rep|e).bit_count(),e.bit_count()))
        repair_cases+=1
assert repair_cases==65536 and max_union_ratio==2
# Counterexample: restricting a global minimum to a sub-block is not locally minimal.
cols=(1,1); e=2; rep=1
assert synd(e,cols)==synd(rep,cols) and e.bit_count()==rep.bit_count()==1
assert (e&1).bit_count()==0 and (rep&1).bit_count()==1

# Exact finite Gibbs surrogate of the action-moment proof; beta=4 log 2,
# t=log 2, gamma=1/2. Positive exterior sources are arbitrary rational mixtures.
cols=(1,2,3,1)
minima={}
for cand in range(16):
    key=synd(cand,cols)
    if key not in minima or (cand.bit_count(),cand)<(minima[key].bit_count(),minima[key]): minima[key]=cand
rows=[]
for exterior in range(3):
    Z=F(0); Mnum=F(0)
    for e in range(16):
        A=e.bit_count()+exterior*(e&1)
        u=(e|minima[synd(e,cols)]).bit_count()
        assert u<=2*A
        wgt=F(1,16)*F(16)**(-A)
        Z+=wgt; Mnum+=wgt*(2**u)
    M=Mnum/Z
    assert M*M<=1/Z # Jensen payment, exact arithmetic.
    assert Z>=F(1,16) and M<=4
    rows.append((Z,Mnum,M))
source_weights=[F(1,1000),F(7),F(1000000)]
combined=sum(h*num for h,(Z,num,M) in zip(source_weights,rows))/sum(h*Z for h,(Z,num,M) in zip(source_weights,rows))
assert combined<=4
out['CR3']={'exhaustive_repair_cases':repair_cases,'max_union_to_error_ratio':str(max_union_ratio),'global_to_local_guard_counterexample':{'e':2,'r':1,'inside_error':0,'inside_repair':1},'finite_Gibbs_moments':[str(M) for Z,num,M in rows],'arbitrary_exterior_source_mixture_moment':str(combined),'source_moment_upper_bound':'4'}

out['script_sha256']=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
print(json.dumps(out,indent=2,sort_keys=True))
