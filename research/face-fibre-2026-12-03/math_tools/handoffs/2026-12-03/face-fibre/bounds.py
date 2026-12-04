"""Rational simultaneous enclosure arithmetic for two target columns."""
from fractions import Fraction as Q
from itertools import combinations,product
from pathlib import Path
import sys
import numpy as np
here=Path(__file__).resolve().parent
sys.path.append(str(here.parent/'net-time'))
from net import STEP, Z, D, BETA, down,up,rt,vstat,thermal
def pt(v):return (Q(v),Q(v))
def add(x,y):return (x[0]+y[0],x[1]+y[1])
def sub(x,y):return (x[0]-y[1],x[1]-y[0])
def times(x,y):
    ends=[a*b for a in x for b in y];return min(ends),max(ends)
def sc(x,c):return times(x,pt(c))
def gap(x):return max(0,x[0],-x[1])
def sq(x):return (gap(x)**2,max(abs(x[0]),abs(x[1]))**2)
def isum(items):
    lo=hi=0
    for a,b in items:lo+=a;hi+=b
    return lo,hi
def centre(x):return sum(x)/2
def lower_upper(A,sgn):
    return [[centre(x)+(sgn*sum((v-u)/2 for u,v in row) if i==j else 0)
             for j,x in enumerate(row)] for i,row in enumerate(A)]
def ld(A):
    n=len(A);L=[[Q(i==j) for j in range(n)] for i in range(n)];d=[]
    for i in range(n):
        v=A[i][i]-sum(L[i][k]**2*d[k] for k in range(i))
        if v<=0:raise ValueError('matrix lacks a strictly positive pivot')
        d.append(v)
        for j in range(i+1,n):L[j][i]=(A[j][i]-sum(L[j][k]*L[i][k]*d[k] for k in range(i)))/v
    return L,d
def inverse(A):
    L,d=ld(A);n=len(A);B=[[Q(i==j) for j in range(n)] for i in range(n)]
    for i in range(n):
        for j in range(i):B[i]=[x-L[i][j]*y for x,y in zip(B[i],B[j])]
    return [[sum(B[k][i]*B[k][j]/d[k] for k in range(n)) for j in range(n)] for i in range(n)]
def inverval(G):
    pos=inverse(lower_upper(G,1))
    try:neg=inverse(lower_upper(G,-1))
    except ValueError:
        g=8/(6*(4+6*BETA)*(3+12*BETA))
        neg=[[Q(i==j)/g for j in range(len(G))] for i in range(len(G))]
    delta=[(neg[i][i]-pos[i][i])/2 for i in range(len(G))]
    return [[(v-rt(delta[i]*delta[j]),v+rt(delta[i]*delta[j])) for j,v in enumerate(
        (a+b)/2 for a,b in zip(neg[i],pos[i]))] for i in range(len(G))],neg
def bil(x,A,y):
    return isum(times(times(a,A[i][j]),b) for i,a in enumerate(x) for j,b in enumerate(y))
def whitener(C,E,weight=1):
    L,d=ld(C);rows=[]
    for i in range(len(C)):
        x=E[i][:]
        for j,y in enumerate(rows):x=[sub(a,sc(b,L[i][j])) for a,b in zip(x,y)]
        rows.append(x)
    return [(row,Q(weight)/cost) for row,cost in zip(rows,d)]
def floor(x): return down(x,D)/D
def certificate(A,rows):
    # The determinant expansion and the trace upper do not use a sample inverse of A.
    det=sum(w*v*gap(sub(times(a[0],b[1]),times(a[1],b[0])))**2
            for (a,w),(b,v) in combinations(rows,2))
    tr=sum(w*(A[1][1][1]*sq(a[0])[1]+A[0][0][1]*sq(a[1])[1]
              -2*times(A[0][1],times(a[0],a[1]))[0]) for a,w in rows)
    assert tr>0
    lower=floor(det/tr)
    directions=[]
    for p in [(1,0),(0,1),(STEP,1)]:
        e=isum(sc(A[i][j],p[i]*p[j]) for i in range(2) for j in range(2))[1]
        assert e>0
        directions.append(floor(sum(w*gap(add(sc(a[0],p[0]),sc(a[1],p[1])))**2 for a,w in rows)/e))
    return {'min':lower,'Pv':directions[0],'centred':directions[1],'P2v':directions[2]}
def quad_min(C,box):
    """Enumerate the faces of the box and minimize the quadratic exactly on each affine hull."""
    n=len(C)
    best=None
    for tags in product((-1,0,1),repeat=n):
        free=[i for i,v in enumerate(tags) if not v]
        fixed=[i for i,v in enumerate(tags) if v]
        x=[Q(0)]*n
        for i in fixed:x[i]=box[i][int(tags[i]>0)]
        if free:
            B=inverse([[C[i][j] for j in free] for i in free])
            rhs=[sum(C[i][j]*x[j] for j in fixed) for i in free]
            for i,r in zip(free,B):x[i]=-sum(a*b for a,b in zip(r,rhs))
        if all(u<=v<=w for (u,w),v in zip(box,x)):
            cost=sum(C[i][j]*a*b for i,a in enumerate(x) for j,b in enumerate(x))
            best=cost if best is None else min(best,cost)
    assert best is not None
    return best
def intact(A,C,E):
    rows=whitener(C,E)
    out=certificate(A,rows)
    L,d=ld(C)
    def minor(i,j):return sub(times(E[i][0],E[j][1]),times(E[i][1],E[j][0]))
    if len(C)==2:detlo=gap(minor(0,1))**2/(d[0]*d[1])
    else:
        assert len(C)==3
        v=[minor(1,2),sc(minor(0,2),-1),minor(0,1)]
        detlo=quad_min(C,v)/(d[0]*d[1]*d[2])
    trhi=sum(w*(A[1][1][1]*sq(a[0])[1]+A[0][0][1]*sq(a[1])[1]
               -2*times(A[0][1],times(a[0],a[1]))[0]) for a,w in rows)
    out['min']=max(out['min'],floor(detlo/trhi))
    return out
def mean_raw(x):
    return [[sum(map(Q.from_float,col))/len(col) for col in row.T] for row in x]
def estimate(data,amp,student):
    m,se=vstat(data);r=student*se+amp*thermal+Q(1,10**12)
    return (Q(down(m-r),D),Q(up(m+r),D)),[float(m),float(se)]
def convert_bounds(report):
    def cell(n):return tuple(Q(a,D) for a in report['bounds'][n][:2])
    A=[[cell('A'+str(min(i,j))+str(max(i,j))) for j in range(2)] for i in range(2)]
    E=[[cell('E'+str(i)+str(j)) for j in range(2)] for i in range(2)]
    return A,E
def cases():
    n=0
    for l,b,c in product(range(-1,2),range(1,4),range(1,4)):
        C=[[Q(2),Q(l),0],[Q(l),Q(b+2),Q(1)],[0,Q(1),Q(c+2)]]
        E=[[Q(1),Q(b)],[Q(l),Q(1)],[Q(c),Q(1)]]
        rows=whitener(C,[[pt(x) for x in a] for a in E]); inv=inverse(C)
        H=[[sum(E[s][i]*inv[s][t]*E[t][j] for s in range(3) for t in range(3)) for j in range(2)] for i in range(2)]
        U=[[sum(w*v[i][0]*v[j][0] for v,w in rows) for j in range(2)] for i in range(2)]
        assert H==U
        exact=H[0][0]*H[1][1]-H[0][1]**2
        assert exact==sum(w*v*(a[0][0]*b[1][0]-a[1][0]*b[0][0])**2 for (a,w),(b,v) in combinations(rows,2))
        n+=1
    return n
