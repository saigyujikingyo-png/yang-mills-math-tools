#!/usr/bin/env python3
"""Exact checks for EC1--EC3. No Monte Carlo and no physical RG claim."""
from fractions import Fraction as F
from itertools import product
from math import factorial
from functools import lru_cache
import json


def dfact(n):
    ans = 1
    for k in range(n, 0, -2):
        ans *= k
    return ans


@lru_cache(None)
def spherical_monomial(powers):
    if any(k % 2 for k in powers):
        return F(0)
    n = sum(powers) // 2
    den = 2**n * factorial(n + 1)
    num = 1
    for k in powers:
        num *= dfact(k - 1)
    return F(num, den)


def transpose(A):
    return list(map(list, zip(*A)))


def mm(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(4)) for j in range(4)] for i in range(4)]


def trace(A):
    return sum(A[i][i] for i in range(4))


def qleft(q):
    a,b,c,d = map(F,q)
    return [[a,-b,-c,-d],[b,a,-d,c],[c,d,a,-b],[d,-c,b,a]]


I = [[F(i == j) for j in range(4)] for i in range(4)]
D = [[F((1,1,-1,-1)[i] if i == j else 0) for j in range(4)] for i in range(4)]
NEG = qleft((F(-3,5), F(4,5), 0, 0))
assert mm(NEG,transpose(NEG)) == I
assert trace(NEG) == F(-12,5)
assert trace(NEG) / 4**4 == F(-3,320)

@lru_cache(None)
def pairing_delta_count(indices):
    if not indices:
        return 1
    ans=0
    for j in range(1,len(indices)):
        if indices[0]==indices[j]:
            ans+=pairing_delta_count(indices[1:j]+indices[j+1:])
    return ans


mom_checks = 0
for p in product(range(5), repeat=4):
    if sum(p) <= 8 and sum(p) % 2 == 0:
        got = spherical_monomial(p)
        n=sum(p)//2
        indices=tuple(i for i,nn in enumerate(p) for _ in range(nn))
        assert got * (2**n * factorial(n+1)) == pairing_delta_count(indices)
        mom_checks += 1

quats = [qleft(q) for q in [(1,0,0,0),(0,1,0,0),(F(3,5),F(4,5),0,0),
         (F(3,5),0,F(4,5),0),(F(-3,5),0,0,F(4,5))]]
gauge_checks = 0
for idx in product(range(5), repeat=2):
    O0,O1 = quats[idx[0]],quats[idx[1]]
    R = [NEG,I,I,I]
    O = [O0,O1,quats[(idx[0]+idx[1])%5],I]
    Rp = [mm(mm(O[j],R[j]),transpose(O[(j+1)%4])) for j in range(4)]
    H=I
    for A in Rp:
        H=mm(H,A)
    assert trace(H)==trace(NEG)
    gauge_checks += 1

# Two four-edge cycles sharing vertex 0.
edges=[(0,1),(1,2),(2,3),(3,0),(0,4),(4,5),(5,6),(6,0)]


def diag_graph_moment(signs, edge_ids):
    degree=[0]*7
    for e in edge_ids:
        x,y=edges[e]
        degree[x]+=1; degree[y]+=1
    if any(d==1 for d in degree):
        return F(0)
    ans=F(0)
    for cols in product(range(4), repeat=len(edge_ids)):
        p=[[0]*4 for _ in range(7)]
        sign=1
        for e,c in zip(edge_ids,cols):
            x,y=edges[e]
            p[x][c]+=1; p[y][c]+=1
            sign*=signs[e][c]
        term=F(sign)
        for v in range(7):
            term*=spherical_monomial(tuple(p[v]))
            if not term:
                break
        ans+=term
    return ans


figures=[]
for h,k in [(tuple([1]*4),tuple([1]*4)),((1,1,-1,-1),(1,1,-1,-1)),
            ((1,1,-1,-1),(-1,-1,1,1))]:
    signs=[(1,1,1,1)]*8
    signs[3]=h; signs[7]=k
    a=diag_graph_moment(signs, list(range(8)))
    hc=diag_graph_moment(signs,list(range(4)))
    kc=diag_graph_moment(signs,list(range(4,8)))
    H=[[F(h[i] if i==j else 0) for j in range(4)] for i in range(4)]
    K=[[F(k[i] if i==j else 0) for j in range(4)] for i in range(4)]
    formula=(trace(H)*trace(K)+trace(mm(H,K))+trace(mm(H,transpose(K))))/(24*4**6)
    assert a==formula
    conn=a-hc*kc
    expect=F(0) if h==(1,1,1,1) else (F(1,12288) if h==k else F(-1,12288))
    assert conn==expect
    figures.append({'traces':[str(trace(H)),str(trace(K))], 'moment':str(a),'connected':str(conn)})

# Exact multivariable cumulant verification: nonempty proper edge subsets
# with no leaf are exactly the individual cycles in this graph.
leafless=[]
for mask in range(1,255):
    deg=[0]*7
    for e,(x,y) in enumerate(edges):
        if mask>>e&1:
            deg[x]+=1; deg[y]+=1
    if not any(d==1 for d in deg):
        leafless.append(mask)
assert leafless == [15,240]

# Period-two parallel positive bonds remain distinct. Two-dimensional
# subtorus used solely to exhaust the cocycle/coboundary support lemma.
V=list(product(range(2),repeat=2))
vid={x:i for i,x in enumerate(V)}
tedges=[]
for x in V:
    for j in range(2):
        y=list(x); y[j]=(y[j]+1)%2; y=tuple(y)
        tedges.append((vid[x],vid[y],int(j==1 and x[1]==1)))
cob_checks=0
marked=0
for mask in range(1,1<<len(tedges)):
    es=[e for i,e in enumerate(tedges) if mask>>i&1]
    brute=any(all((g[x]^g[y])==t for x,y,t in es) for g in product(range(2),repeat=4))
    assigned={}
    consistent=True
    for start in range(4):
        if start in assigned:
            continue
        assigned[start]=0; todo=[start]
        while todo:
            x=todo.pop()
            for a,b,t in es:
                if a!=x and b!=x:
                    continue
                y=b if a==x else a
                wanted=assigned[x]^t
                if y in assigned:
                    consistent &= assigned[y]==wanted
                else:
                    assigned[y]=wanted; todo.append(y)
    assert brute==consistent
    if not brute:
        marked+=1
        assert len(es)>=2
        assert any(V[x][1]==0 or V[y][1]==0 for x,y,t in es)
    cob_checks+=1


def exp_upper(x, n=100):
    term=F(1); total=term
    for k in range(1,n+1):
        term*=x/k; total+=term
    nxt=term*x/(n+1)
    ratio=x/(n+2)
    assert ratio<1
    return total+nxt/(1-ratio)


def bessel_scaled_interval(order,beta,n=36):
    x=beta*beta/4
    term=F(1,factorial(order)); total=term
    for k in range(1,n+1):
        term*=x/(k*(order+k)); total+=term
    nxt=term*x/((n+1)*(order+n+1))
    ratio=x/((n+2)*(order+n+2))
    assert ratio<1
    return total,total+nxt/(1-ratio)


ROUND=10**40
def down(x):
    return F(x.numerator*ROUND//x.denominator,ROUND)
def up(x):
    return F((x.numerator*ROUND+x.denominator-1)//x.denominator,ROUND)
def fixed_round(x, upper=False, digits=12):
    den=10**digits
    num=x.numerator*den//x.denominator
    if upper and F(num,den)<x:
        num+=1
    return F(num,den)


def figure_imbalance(beta,L=14,p=4,q=4):
    dlow,dup=bessel_scaled_interval(1,beta)
    lambdas=[]
    for l in range(L+1):
        if l==0:
            lambdas.append((F(1),F(1)))
            continue
        sl,su=bessel_scaled_interval(l+1,beta)
        ll=(beta/2)**l*sl/dup
        lu=(beta/2)**l*su/dlow
        lambdas.append((ll,lu))
    coeffs=[]; tails=[]
    for power in (p,q):
        coeffs.append([(down((l+1)*ll**power),up((l+1)*lu**power))
                       for l,(ll,lu) in enumerate(lambdas)])
        # Uniform harmonic tail sum (l+1)^2 lambda_l^power.
        first=L+1
        f=F((first+1)**2,factorial(first+1)**power)*(beta/2)**(power*first)
        ratio=(beta/2)**power/F((first+1)**2*(first+2)**(power-2))
        assert ratio<1
        tails.append(up(exp_upper(power*beta*beta/8)*f/(1-ratio)))
    bounds=[]
    for parity in (0,1):
        low=F(0); high=F(0)
        ids=list(range(parity,L+1,2))
        Ms=[sum((l+1)*coeff[l][1] for l in ids) for coeff in coeffs]
        for l in ids:
            for m in ids:
                G=sum(F(1,l+m-2*k+1) for k in range(min(l,m)+1))
                low+=coeffs[0][l][0]*coeffs[1][m][0]*G
                high+=coeffs[0][l][1]*coeffs[1][m][1]*G
        high+=Ms[0]*tails[1]+Ms[1]*tails[0]+tails[0]*tails[1]
        bounds.append((low,high))
    Al,Au=bounds[0]; Bl,Bu=bounds[1]
    assert 0<Bl<=Bu<Al
    low=Bl/Au; high=Bu/Al
    lo,hi=fixed_round(low),fixed_round(high,True)
    assert lo<=low<=high<=hi
    return {'beta':str(beta),'loop_lengths':[p,q],'lmax':L,'series_terms':37,
            'imbalance_interval':[str(lo),str(hi)],
            'decimal_interval':[float(lo),float(hi)],
            'tail_uppers':list(map(str,tails)),
            'strictly_positive_all_spin_certified':True}


intervals=[figure_imbalance(b,p=p,q=q) for p,q in ((4,4),(2,6)) for b in (F(1,2),F(1),F(2))]

# Actual 2^3 transverse embedding with winding types 10 and 11.
loopC=[(0,0,0),(1,0,0),(0,0,0)]
loopD=[(0,0,0),(0,1,0),(1,1,0),(1,1,1),(0,1,1),(0,0,1),(0,0,0)]
assert set(loopC[:-1]) & set(loopD[:-1]) == {(0,0,0)}
grades=[]
for path in (loopC,loopD):
    grade=[0,0]
    for x,y in zip(path,path[1:]):
        dirs=[i for i in range(3) if x[i]!=y[i]]
        assert len(dirs)==1
        j=dirs[0]
        assert (x[j]+1)%2 == y[j]
        if j==0 and x[j]==1:
            grade[0]^=1
        if j==2 and x[j]==1:
            grade[1]^=1
    grades.append(grade)
assert grades==[[1,0],[1,1]]
assert [grades[0][i]^grades[1][i] for i in range(2)]==[0,1]

# Conservative degree-six marked-polymer acceptance.
x=F(198,499)
assert exp_upper(F(1))<F(11,4)
kp=F(11,4)*x*x/(1-x)
assert kp==F(107811,150199)<1
# Compatibility-sensitive FP check: three mutually incompatible polymers.
rho=[F(1,10),F(1,5),F(1,4)]
s=sum(rho); mu=[r/(1-s) for r in rho]
phi=1+sum(mu)
assert all(r*phi==m for r,m in zip(rho,mu))
fp_patterns=0
for signs in product((-1,1),repeat=3):
    xi=1+sum(a*r for a,r in zip(signs,rho))
    assert xi>0
    assert 1/xi<=1/(1-s)
    fp_patterns+=1

out={
 'base_commit':'381d76408692ff6cf1a804bfe19ef8db49d34b57',
 'status':'EXACT-FINITE-CERTIFICATE for displayed rational tests, not physical RG',
 'spherical_moment_checks':mom_checks,
 'rational_gauge_checks':gauge_checks,
 'negative_cycle_coefficient':'-3/320',
 'figure_eight_coefficients':figures,
 'proper_leafless_supports':leafless,
 'coboundary_support_checks':cob_checks,
 'marked_supports':marked,
 'figure_eight_all_spin_intervals':intervals,
 'neutral_figure_eight_grades':grades,
 'kp_calibration':{'max_degree':6,'Jmax':'1/500','exp_kappa':'2','norm_upper':str(kp)},
 'fp_compatibility_check':{'rho_sum':str(s),'patterns':fp_patterns,'passed':True},
 'physical_mass_gap':'OPEN'
}
print(json.dumps(out,indent=2))
