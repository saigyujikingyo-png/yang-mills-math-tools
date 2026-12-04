"""Retrospective joint work bounds. Recompute with rational endpoints on stored binary rows."""
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
import json
import numpy as np
from rational import matrix, tr, mul, psd, add, sc
here=Path(__file__).resolve().parent
BETA=Q(2299188,10**6)
D=10**14
STEP=Q(13,256)
Z=Q(29,64)
M=matrix([[1,-Z],[0,0],[0,1],[0,-1]])
S=matrix([[1,-STEP],[0,1]])
T=Q(17,5)
pur=Q(43,100)
thermal=2*pur**27
face={'K':3+6*BETA,'E':4*BETA}
def down(x,k=D):return int(x*k//1)
def up(x,k=D):return -down(-x,k)
def fs(x,k=10**14):return down(x,k)/k
def rt(x):
    q=10**26
    t=Q(isqrt(down(x,q*q)),q)
    assert t*t<=x<(t+Q(1,q))**2
    return t+Q(1,q)

def vstat(x):
    n=len(x)
    avg=sum(x)/n
    return avg,rt(sum((z-avg)**2 for z in x)/(n*(n-1)))
def stat(x,mult):
    a,se=vstat(x)
    pad=mult*thermal+Q(1,10**12)
    lo=down(a-T*se-pad)
    hi=up(a+T*se+pad)
    return [lo,hi,down(a),up(se),up(pad)]
def read(path):
    x=np.load(path,allow_pickle=False)['x']
    assert x.shape[1:]==(56,154)
    def average(chain):
        # The data are the 154 rounded observations per frame. Average exactly.
        return [sum(map(Q.from_float,v))/len(v) for v in chain.T]
    return [extract(average(chain)) for chain in x]
def sub(a,i,h,w):
    return [a[i+j*w:i+(j+1)*w] for j in range(h)]
def extract(a):
    A=sub(a,0,3,3)
    U=sub(a,42,4,3)
    V=sub(a,54,4,3)
    G=sc(Q(1,2),add(U,V,-1))
    # The two forms at j=0 use different x summation orders. They never enter the fit.
    assert max(abs(q[0]) for q in G)<Q(1,10**14)
    K=sub(a,82,4,4)
    # Pairing averages both signs. Symmetrize summation-roundoff differences.
    K=sc(Q(1,2),add(K,tr(K)))
    W=sc(Q(1,2),add(A,tr(A)))
    K2=mul(tr(M),mul(K,M))
    A2=mul(tr(S),mul([v[1:] for v in W[1:]],S))
    E2=mul(tr(M),mul([v[1:] for v in G],S))
    out={}
    l=[Q(1),2+Z]; s=[Q(1),1+STEP]
    for i in range(2):
        for j in range(2):
            out[f'E{i}{j}']=E2[i][j],face['E']*l[i]*s[j]
            if j>=i:
                out[f'A{i}{j}']=A2[i][j],4*s[i]*s[j]
                out[f'K{i}{j}']=K2[i][j],face['K']**2*l[i]*l[j]
    out.update(product1=(G[1][1],face['E']),product2=(G[1][2],face['E']),
               productK=(K[1][1],face['K']**2),C0=(W[0][0],4),C1=(W[0][1],4))
    assert len(out)==15
    return out

def plus(a,b):return (a[0]+b[0],a[1]+b[1])
def minus(a,b):return (a[0]-b[1],a[1]-b[0])
def times(a,b):
    z=[x*y for x in a for y in b]
    return min(z),max(z)
def scale(a,z):return times(a,(z,z))
def mag(a):return max(abs(x) for x in a)
def gap(a):return max(Q(0),a[0],-a[1])
def letter(x,L):
    return [[x[L+str(i)+str(j)] if L=='E' or i<=j else x[L+'01'] for j in range(2)] for i in range(2)]
def adj(U):return [[U[1][1],scale(U[0][1],-1)],[scale(U[1][0],-1),U[0][0]]]
def ps(U,V):
    return [[plus(times(U[i][0],V[0][j]),times(U[i][1],V[1][j])) for j in range(2)] for i in range(2)]
def det(U):return minus(times(U[0][0],U[1][1]),times(U[1][0],U[0][1]))
def diag(K):return [K[0][0][1],K[1][1][1]]
def price(x):
    A,E,K=[letter(x,L) for L in 'AEK']
    d=det(E)
    v=ps(ps(adj(A),tr(E)),ps(adj(K),E))
    ceiling=plus(v[0][0],v[1][1])[1]
    assert ceiling>0 and A[0][0][1]>0 and K[0][0][1]>0
    assert min(diag(A)+diag(K))>0
    # A,K are population Grams. A nonzero determinant of E forces both positive definite.
    floor=gap(d)**2/ceiling
    # A separate, old plus new, one-column energy readout.
    first=A[0][0]
    second=plus(plus(A[1][1],scale(A[0][1],2*STEP)),scale(first,STEP**2))
    z=minus(scale(E[0][0],1-STEP),E[0][1])
    assert first[1]>0 and second[1]>0 and x['productK'][1]>0
    d0=minus(x['C0'],x['C1'])
    d1=minus(x['C1'],first)
    assert d0[0]>0 and d1[0]>0 and E[0][0][0]>0
    extra=(gap(z)+d1[0]*E[0][0][0]/d0[1])**2 if z[0]>0 else gap(z)**2*0
    return dict(det_1e18=[down(d[0],10**18),up(d[1],10**18)],
        trace_upper_1e18=up(ceiling,10**18),space_min=fs(floor),
        time_net_min_using_purity=fs(floor/10),
        first_fold_space=fs(gap(E[0][0])**2/K[0][0][1]/first[1]),
        second_fold_space=fs(gap(plus(E[0][1],scale(E[0][0],STEP)))**2/K[0][0][1]/second[1]),
        product_space=[fs(gap(x[f'product{i+1}'])**2/x['productK'][1]/v[1]) for i,v in enumerate((first,second))],
        time_one_direct=fs(gap(z)**2/K[0][0][1]/first[1]),
        time_one_old=fs(d1[0]**2/d0[1]/first[1]),
        time_one_added=fs(extra/K[0][0][1]/first[1]),
        time_one_joint=fs((d1[0]**2/d0[1]+extra/K[0][0][1])/first[1]))
def analyze(path):
    raw=read(path)
    assert len(raw)==40
    stats={k:stat([v[k][0] for v in raw],raw[0][k][1]) for k in raw[0]}
    bounds={k:(Q(v[0],D),Q(v[1],D)) for k,v in stats.items()}
    groups=[]
    for r in (0,1):
        groups.append({k:down(sum(v[k][0] for v in raw[r::2])/20) for k in stats})
    return dict(rows=len(raw),frame_count=len(raw)*56,tails=2*len(stats),student=str(T),
                columns_1e14=['lower','upper','mean down','SE up','thermal and numerical pad up'],
                bounds=stats,cold_hot_means_1e14=groups,certificate=price(bounds),
                status='old seeds, retrospective chain model with old purity, no continuum claim')
if __name__=='__main__':
    import sys
    print(json.dumps(analyze(Path(sys.argv[1]) if len(sys.argv)>1 else here/'hold.npz'),sort_keys=True,indent=2))
