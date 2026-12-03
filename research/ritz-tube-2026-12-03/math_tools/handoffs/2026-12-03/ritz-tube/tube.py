"""Finite-state audit of the conditional identity, ordered cross and full joint Gram."""
from fractions import Fraction as Q
from math import prod
import json
from algebra import tr, dot, mv, mul, eye, sc, add, inv, gram, psd, fmt, bounds
N=8
I=range(N)
K=range(3)
def chi(r,x):return (-1)**((r&x).bit_count())
ev=[Q(1)*prod((Q(1,2),Q(1,3),Q(1,5))[j] for j in K if (r>>j)&1) for r in I]
def step(n):
    return [[sum(Q(chi(r,x)*chi(r,y),N)*ev[r]**n for r in I) for y in I] for x in I]
P=[step(j) for j in range(8)]
assert min(x for r in P[1] for x in r)>0
# Interpolation at zero makes the first seven mixed correlation entries (1,0,...,0).
g0=[Q()]+[prod(z/(z-ev[j]) for z in ev[1:] if z!=ev[j]) for j in range(1,N)]
g=[sum(g0[j]*chi(j,x) for j in I) for x in I]
v=[Q(sum(chi(j,x) for j in range(1,N))) for x in I]
def ip(x,y):return dot(x,y)/N
assert [ip(g,mv(p,v)) for p in P[:7]]==[1]+[0]*6
V=[mv(p,v) for p in P[1:4]]
A=[[ip(x,y) for y in V] for x in V]
loss=[[ip(x,y)-ip(mv(P[1],x),mv(P[1],y)) for y in V] for x in V]
def pull(f):
    # f(x,y) is the time-shifted preceding row. Solve a different conditional row at each z.
    r=[]
    for z in I:
        b=[sum(P[1][z][x]*P[1][x][y]*f[x][y] for x in I) for y in I]
        q=mv(step(-1),b)
        r.append([q[x]/P[1][z][x] for x in I])
    return r
def cut(f,i,z,y):
    return sum(P[1][z][x]*P[i][x][y]*f[z][x] for x in I)/P[i+1][z][y]
def replay(perturb):
    T=[1,2,3]
    f=[g[:] for _ in I]
    G=[];eps=[];errors=[]
    for i in T:
        r=pull(f)
        if perturb:
            r=[[c+perturb*chi(i+1,z)*chi(i+2,x) for x,c in enumerate(row)] for z,row in enumerate(r)]
        for z in I:
            for y in I:
                target=sum(P[1][z][x]*P[1][x][y]*f[x][y] for x in I)/P[2][z][y]
                assert abs(cut(r,1,z,y)-target)<=perturb
        f=r;G.append(r);eps.append(i*perturb)
        error=max(abs(cut(r,i,z,y)-g[y]) for z in I for y in I)
        errors.append(error);assert error<=eps[-1]
    # Given z=X_-1, y=X_3, average over x=X_0. All combinations below are exact.
    wt=[P[4][z][y]/N for z in I for y in I]
    condW=[[cut([w]*N,3,z,y) for z in I for y in I] for w in V]
    joint=[[dot([a*b for a,b in zip(u,w)],wt) for w in condW] for u in condW]
    vf=add(A,joint,-1);assert psd(add(loss,vf,-1))
    hc=[]
    for i,r in enumerate(G):
        t=T[i]
        d=[cut(r,3,z,y)-sum(P[1+t][z][x]*P[3-t][x][y]*g[x] for x in I)/P[4][z][y]
           for z in I for y in I]
        hc.append(d);assert max(map(abs,d))<=eps[i]
    # Direct cross with the true time-0 wave and a past row, then the opposite-end subtractor.
    def mean(r):return sum(P[1][z][x]*r(z,x) for z in I for x in I)/N
    def prog(i,y):return mean(lambda z,x:G[i][z][x]*y[x])
    R=[[prog(i,V[j])-ip(g,mv(P[T[i]+T[j]],v)) for j in K] for i in K]
    wrong=[[prog(i,V[j])-ip(g,mv(P[abs(T[i]-T[j])],v)) for j in K] for i in K]
    R0=add(R,[[dot([x*y for x,y in zip(d,w)],wt) for w in condW] for d in hc],-1)
    for i in K:
        for j in K:
            if j>=i:
                assert abs(R[i][j]-int(i==j))<=3*eps[i]
                if not perturb:assert wrong[i][j]==0
            assert (R0[i][j]-R[i][j])**2<=eps[i]**2*A[j][j]
        # The rowwise centered test checks the sharper conditional residual in (2).
        t=T[i]
        for j in range(i,3):
            c=prog(i,V[j])-sum(P[1][z][x]*P[t][x][y]*cut(G[i],t,z,y)*V[j][x]
                                for z in I for x in I for y in I)/N
            u=mv(P[T[j]-t],v)
            ideal=ip(g,u)-ip(g,mv(P[2*t],u))
            assert (c-ideal)**2<=eps[i]**2*(ip(u,u)-A[j][j])
    J=[[mean(lambda z,x:G[i][z][x]*G[j][z][x])-prog(i,mv(P[T[j]],g))
        -prog(j,mv(P[T[i]],g))+ip(g,mv(P[abs(T[i]-T[j])],g)) for j in K] for i in K]
    # Independent summation over actual chronological path pairs, including diagonal times.
    for i in K:
        for j in range(i,3):
            t,s=T[i],T[j]
            direct=sum(P[1][z][x]*P[t][x][y]*P[s-t][y][u]*
                     (G[i][z][x]-g[y])*(G[j][z][x]-g[u])
                     for z in I for x in I for y in I for u in I)/N
            assert direct==J[i][j]
    J0=add(J,[[dot([x*y for x,y in zip(u,w)],wt) for w in hc] for u in hc],-1)
    paid=gram(R0,inv(J0))
    assert psd(add(vf,paid,-1)) and psd(add(J,J0,-1))
    t=Q(1,10**27)
    Tmat=add(J,sc(sum(x*x for x in eps)/t,eye(3)))
    price=add(gram(R,inv(Tmat)),A,-t)
    assert psd(add(paid,price,-1)) and psd(price)
    return dict(perturbation=str(perturb),conditional_error=list(map(str,errors)),
        raw_cross=fmt(R),same_arm_wrong=fmt(wrong),path_gram=fmt(J),conditional_witness=fmt(paid),
        ratios_numerical={n:bounds(a,A) for n,a in [('test',paid),('admissible',price),('tube',vf),('two_step',loss)]})
if __name__=='__main__':
    assert __debug__
    print(json.dumps([replay(Q()),replay(Q(1,10**18))],indent=2,sort_keys=True))
