"""Direct cosine and signed-time polynomial reconstruction; both signs are kept."""
from pathlib import Path
from fractions import Fraction as Q
from scipy.special import stdtrit
from itertools import product
from math import ceil, floor, cos, pi
import json,numpy as np
here=Path(__file__).resolve().parent
src=here.parent/'tilted-spectrum'
def load(f):return json.loads((src/(f+'.json')).read_text())
def raw(L,name):
    y=np.load(src/(name+str(L)+'.npz'),allow_pickle=False)['x']
    assert y.shape==((24 if name=='circle' else 40),56,5,5,4)
    assert np.array_equal(y[:,:,0,0],y[:,:,1,0])
    assert abs(y[:,:,3,0]-y[:,:,4,0]).max()<2e-15
    if L==4:assert np.array_equal(y[...,3],y[...,1])
    return y
def block(y,L,k):
    # Sum over real orbits directly on every frame, before averaging in time.
    co=[1]+[round(2*cos(2*pi*k*j/L)) for j in range(1,L//2)]+[(-1)**k]
    x=sum(y[...,j]*v for j,v in enumerate(co))
    g,p,a,b=[x[:,:,i,:].mean(1) for i in (1,2,3,4)]
    return np.stack([p,(a+b)/2,g],-1)
def dot(C,i,j,shift=0):
    return sum(c*d*C[:,shift+l//2+h//2,(l%2)+(h%2)] for l,c in enumerate(i)
            for h,d in enumerate(j) if c and d)
def bounds(C,t,pad,S):
    m=C.mean()
    e=t*np.linalg.norm(C-m)/(len(C)*(len(C)-1))**.5
    return floor((m-e)*S)-pad,ceil((m+e)*S)+pad
def det(M):
    if len(M)==0:return 1
    return sum((-1)**i*x*det([row[:i]+row[i+1:] for row in M[1:]]) for i,x in enumerate(M[0]))
def robust(interval,n):
    for s in product([-1,1], repeat=n-1):
        t=(1,)+s
        for k in range(1,n+1):
            m=[[interval[i//2+j//2][i%2+j%2][int(t[i]*t[j]<0)]
                for j in range(k)] for i in range(k)]
            if det(m)<=0:return False
    return True
def matrix(C,A):
    v=([1.,0],[1.25,1.])
    return [[dot(C,v[i],v[j],m)-A*dot(C,v[i],v[j],m+1)+dot(C,v[i],v[j],m+2)
             for i,j in ((0,0),(0,1),(1,1))] for m in range(3)]
def run(L):
    test=load('trial')[str(L)]
    gfit=load('gain-fit')[str(L)]
    ge=load('gain-results')[str(L)]
    s,N,b=(Q('.43'),224,8) if L==4 else (Q('.27'),132,6)
    heat=2*L*s**((N-4)//b)
    assert heat==2*L*s**((N-2)//b)
    y,z=raw(L,'circle'),raw(L,'hold')
    counts=[0,0]
    rows=[]
    for k,T in enumerate(gfit):
        C=block(y,L,k)
        A=6-round(2*cos(2*pi*k/L))
        M=matrix(C,A)
        pad=10+ceil(51*10**13*heat)
        assert pad==test['pad']
        def ends(i,j,n):return bounds(M[i][j],-stdtrit(23,.02/n),pad,10**13)
        for m in [0,1]:
            ref=next(x for x in test['tables'] if x['mode']==k and x['shift']==m)
            a,u,v,d=ends(m,0,56)[0],*ends(m,1,56),ends(m,2,56)[0]
            assert [a,u,v,d]==ref['ends'] and min(a,d)>0
            assert (a*d-max(u*u,v*v))//(a+d)==ref['floor13']>0
            counts[0]+=4
        interval=[[ends(i,j,126) for j in range(3)] for i in range(3)]
        base=load('report')['extra'][str(L)][k]
        m=np.array([[M[i//2+j//2][i%2+j%2].mean() for i in range(4)] for j in range(4)])
        compact=np.linalg.eigvalsh(m[2:,2:]-m[2:,:2]@np.linalg.solve(m[:2,:2],m[:2,2:]))
        flags=[robust(interval,3),robust(interval,4)]
        assert [base['robust3'],base['robust4']]==flags
        assert [round(1e13*x) for x in compact]==base['schur_1e13']
        # Refit from the first batch only in this mode.
        V=[[1,0,0,0],[0,0,1,0],[1.25,1,0,0],[0,0,1.25,1]]
        B=np.array([[dot(C,v,w).mean() for v in V] for w in V])
        D=np.eye(4);D[1,0]=-B[0,1]/B[0,0]
        D[2:,:2]=-B[2:,:2]@np.linalg.inv(B[:2,:2])
        assert np.rint(10**5*D@V).astype(int).tolist()==T
        # Rebuild the 105 tails from time-shifted original p, g products.
        X=block(z,L,k);S=10**14
        Y=np.asarray(T)/1e5
        def get(i,j):
            u=Q(sum(map(abs,T[i]))*sum(map(abs,T[j])),10**10)
            p=100+ceil(heat*u*S)
            return bounds(dot(X,Y[i],Y[j]),-stdtrit(39,.02/105),p,S)
        xx=[get(i,j) for i,j in [(0,0),(1,1),(0,1),(0,2),(1,2),(0,3),(1,3),(2,2),(3,3),(2,3)]]
        E=[xx[0][0],xx[1][0]]+[max(map(abs,v)) for v in xx[2:7]]+[xx[7][1],xx[8][1],xx[9][0]]
        assert E==ge[k]['ends'],(L,k,[x-y for x,y in zip(E,ge[k]['ends'])])
        counts[1]+=15
        rows.append(dict(k=k,three=flags[0],four=flags[1],schur=base['schur_1e13'],
                    signed_old=xx[2:7]))
    return dict(L=L,first=counts[0],second=counts[1],modes=rows)
if __name__=='__main__':print(json.dumps([run(4),run(6)],indent=2))
