"""Adjacent sign waves in the four-dimensional massless lattice field. Full measurable cubes."""
from bounds import Q, report, pi
from pathlib import Path
from itertools import product
from math import comb
import json
import inspect
import numpy as np
from scipy.fft import next_fast_len, rfftn, irfftn
from scipy.sparse.linalg import cg, LinearOperator
from scipy.special import ive, roots_legendre
data=json.loads(Path(__file__).with_name('heat.json').read_text())
D=data['scale']
eps=4*data['error_units']
assert D==2**42 and eps==16
T=2**31


def scalar(x,t):
    return data['green'][','.join(map(str,(*sorted(map(abs,x)),t)))]


def diagnostic():
    z,w=roots_legendre(36)
    cuts=[0]+[2.**i for i in range(28)]
    x=np.array([a+(b-a)*(z+1)/2 for a,b in zip(cuts,cuts[1:])]).ravel()
    w=np.array([w*(b-a)/4 for a,b in zip(cuts,cuts[1:])]).ravel()
    b=ive(np.arange(33)[:,None],x)
    for key,a in data['green'].items():
        i,j,k,l=map(int,key.split(','))
        assert abs(a/D-(w*b[i]*b[j]*b[k]*b[l]).sum())<2e-10,key


def arcs(x,up):
    assert 0<x<Q(1,16)
    c=sum(Q(comb(2*j,j),4**j*(2*j+1))*x**(2*j+1) for j in range(9))
    if up:c+=x**19/(1-x*x)
    s=2**96
    return Q(int(c*s)+int(up),s)


def interval(h,e,g):
    return arcs((h-e)/(g+Q(eps,D)),False),arcs((h+e)/(g-Q(eps,D)),True)


def classifier(C,V,x):
    t=Q(x,10**6)
    (a,A),(b,B),(c,H)=[(l-(1-t)*u,h-(1-t)*v) for (l,h),(v,u) in zip(C,V)]
    if a>0 and c>0 and a*c>max(b*b,B*B):return 1
    if min(A,H)<0 or (b*B>0 and max(A,0)*max(H,0)<min(b*b,B*B)):return -1
    return 0


def bounds(C,V):
    def edge(want):
        a,b=0,10**6
        assert classifier(C,V,a)==-1 and classifier(C,V,b)==1
        while b>a+1:
            mid=(a+b)//2
            val=classifier(C,V,mid)
            if val>=want:b=mid
            else:a=mid
        return a if want==0 else b
    lo,hi=edge(0),edge(1)
    assert classifier(C,V,lo)==-1 and classifier(C,V,hi)==1
    return lo,hi


def residual(C,V):
    (c,d),(e,f),(g,h)=V
    (x,X),(y,Y),(z,Z)=C
    r,s=e/d,f/c
    a,b=g-f*f/c,h-e*e/d
    u,v=z-2*s*Y+r*r*x,Z-2*r*y+s*s*X
    assert a>0 and u>0
    return [max(0,int(10**6*(1-v/a))),min(10**6,int(10**6*(1-u/b))+1)]


def cube(radius):
    pts=np.array([p for p in product(range(-radius,radius+1),repeat=3) if p[0]>p[1]])
    n=len(pts)
    tab=np.array([scalar(v,0) for v in product(range(33),repeat=3)],dtype=np.int64).reshape([33]*3)
    X=np.array([[2*(scalar(x-[1,0,0],j)-scalar(x-[0,1,0],j)) for j in range(1,6)]
                for x in pts],dtype=np.int64)
    def c(h):return Q(2*(scalar((0,0,0),h)-scalar((0,1,1),h)),D)
    g=c(0)
    # This solve is used only to propose a dyadic vector. Verify the residual independently.
    size=next_fast_len(4*radius+1)
    w=np.arange(size)
    w=np.minimum(w,size-w)
    kernel=rfftn(tab[np.ix_(w,w,w)]/D)
    a=tuple((pts+radius).T)
    b=(a[1],a[0],a[2])
    def mul(v):
        y=np.zeros((size,)*3)
        y[a]=v
        y[b]=-v
        return 2*irfftn(rfftn(y)*kernel,s=y.shape)[a]
    op=LinearOperator((n,n),matvec=mul,dtype=np.float64)
    sol=[]
    for col in X.T:
        tol={'rtol':1e-11} if 'rtol' in inspect.signature(cg).parameters else {'tol':1e-11}
        v,rc=cg(op,col.astype(float)/D,atol=0,maxiter=200,**tol)
        assert not rc
        sol.append(v)
    pos=pts[:,2]>=0
    index={tuple(p):i for i,p in enumerate(pts)}
    mirror=[index[x,y,-z] for x,y,z in pts[pos]]
    B=np.rint((np.asarray(sol).T[pos]+np.asarray(sol).T[mirror])*(T/2)).astype(np.int64)
    pts=pts[pos]
    X=X[pos]
    mult=1+(pts[:,2:3]>0).astype(np.int64)
    F=B.astype(object)
    L=[int(x) for x in (mult*abs(F)).sum(axis=0)]
    R=T*X.astype(object)
    low=2**20
    # Sum the reflected columns exactly, then restore row multiplicity.
    xp,yp,zp=pts.T
    for off in range(0,len(pts),64):
        sl=slice(off,off+64)
        u,v,t=(a[:,None] for a in pts[sl].T)
        ix=np.abs(u-xp),np.abs(v-yp)
        iy=np.abs(u-yp),np.abs(v-xp)
        z1=np.abs(t-zp)
        M=2*((tab[ix+(z1,)]-tab[iy+(z1,)])+(tab[ix+(t+zp,)]-tab[iy+(t+zp,)])*(zp>0))
        for m,s in ((M//low,low),(M%low,1)):
            assert int(abs(m).max())*max(L)<2**63
            R[sl]-=s*(m@B).astype(object)
    upper=[Q(8*sum(int(b)*(abs(int(q))+eps*(T+l))**2 for q,b in zip(v,mult[:,0])),(D*T)**2)
           for l,v in zip(L,R.T)]
    assert max(upper)<Q(1,10**10)
    A=F.T@(mult*(T*X.astype(object)+R))
    def entry(i,j):
        h=Q(int(A[i,j]+A[j,i]),2*D*T*T)
        e=Q(eps*(T*(L[i]+L[j])+L[i]*L[j]),D*T*T)+upper[i]+upper[j]
        return interval(h,e,g)
    rows=[]
    for m in range(1,5):
        C=[entry(i,j) for i,j in ((m-1,m-1),(m-1,m),(m,m))]
        V=[interval(c(t),Q(eps,D),g) for t in (2*m,2*m+1,2*m+2)]
        det=V[0][0]*V[2][0]-V[1][1]**2
        assert det>0
        er=bounds(C,V)
        rr=residual(C,V)
        assert rr[0]<=er[1] and er[1]-er[0]<500
        rows.append(dict(time=m,worst_ppm=er,residual_ppm=rr,
                         D2n_lower_scaled_1e15=int(10**15*4*det/pi()[1]**2)))
    return dict(radius=radius,columns=n,rows=rows)


if __name__=='__main__':
    diagnostic()
    cubes=[cube(r) for r in (4,5,7,8,10,11,13,14)]
    for a,b in zip(cubes,cubes[1:]):
        assert all(y['worst_ppm'][1]<x['worst_ppm'][0] for x,y in zip(a['rows'],b['rows']))
    radii=[]
    for j in range(4):
        a,b=cubes[2*j:2*j+2]
        assert b['radius']==a['radius']+1
        for key in ('worst_ppm','residual_ppm'):
            assert a['rows'][j][key][0]>10000>b['rows'][j][key][1]
        radii.append(b['radius'])
    report(dict(cubes=cubes,green=len(data['green']),norm='squared',zero_mass=True,
                first_radii=radii))
