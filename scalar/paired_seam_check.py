"""Paired SU(2) seam rotations: deterministic finite checks, not a gap proof."""
import numpy as np
from itertools import product
from collections import deque
from fractions import Fraction as F
from math import tanh

I=np.array([1.,0,0,0]); A=np.array([0.,1,0,0]); B=np.array([0.,0,1,0])
def mul(x,y):
    return np.r_[x[0]*y[0]-x[1:]@y[1:],x[0]*y[1:]+y[0]*x[1:]+np.cross(x[1:],y[1:])]
def inv(x):return x*np.array([1.,-1,-1,-1])
def conj(a,x):return mul(mul(a,x),inv(a))
def err(a,x,sgn=1):return np.linalg.norm(conj(inv(a),x)-sgn*x)

def run(N, ntrial=12):
    rng=np.random.default_rng(20261206+sum(N));sites=list(product(*(range(n) for n in N)))
    def plus(x,mu):y=list(x);y[mu]=(y[mu]+1)%N[mu];return tuple(y)
    def minus(x,mu):y=list(x);y[mu]=(y[mu]-1)%N[mu];return tuple(y)
    edges=list(product(sites,range(4)))
    def cut(x,mu):return mu in (2,3) and x[mu]==N[mu]-1
    # Tree in open box in directions 2,3, excludes both cut families.
    tree=set();seen={sites[0]};Q=deque([sites[0]])
    while Q:
        x=Q.popleft()
        for mu in range(4):
            for s in (1,-1):
                y=plus(x,mu) if s==1 else minus(x,mu);e=(x,mu) if s==1 else (y,mu)
                if y not in seen and not cut(*e):seen.add(y);Q.append(y);tree.add(e)
    assert len(tree)==len(sites)-1
    def swap(U):return {(x,mu):mul(A if mu==2 else B,u) if cut(x,mu) else u.copy() for (x,mu),u in U.items()}
    faces=[(x,i,j) for x in sites for i in range(4) for j in range(i+1,4)]
    def pla(U,x,i,j):return mul(mul(mul(U[x,i],U[plus(x,i),j]),inv(U[plus(x,j),i])),inv(U[x,j]))
    def tw(x,i,j):return (i,j)==(2,3) and x[2]==N[2]-1 and x[3]==N[3]-1
    def seam_data(U,x,i,j):
        si=cut(x,i);sj=cut(x,j)
        if si and sj:
            a=U[x,i];d=U[x,j];g=mul(A,B)
            delta=min(err(B,a,s)+err(A,d,s) for s in (1,-1))
        elif si:g=A if i==2 else B;delta=err(g,U[x,j])
        elif sj:g=A if j==2 else B;delta=err(g,U[x,i])
        else:g=I;delta=0.
        return g,delta,si or sj
    count=0;mx=0.;mr=0.;md=0.;me=0.
    for it in range(ntrial):
        U={e:(I.copy() if e in tree else (lambda q:q/np.linalg.norm(q))(rng.normal(size=4))) for e in edges}
        # First two trials check both exact paired flat representatives.
        if it<2:U={e:I.copy() for e in edges};U=swap(U) if it else U
        V=swap(U);W=swap(V)
        for e in edges:
            assert np.linalg.norm(W[e]-(-U[e] if cut(*e) else U[e]))<1e-12
        m=it%2;k=rng.integers(0,2,size=3);H=Hp=E=0.;delta_log=0.;affected=0
        for x,i,j in faces:
            sign=(-1)**(m*tw(x,i,j)+(int(k[j-1]) if i==0 and x[i]==N[i]-1 and x[j]==N[j]-1 else 0))
            # for exact flat configurations choose no temporal twist
            if it<2:sign=(-1)**(m*tw(x,i,j))
            p=pla(U,x,i,j);q=pla(V,x,i,j);signp=sign*(-1 if tw(x,i,j) else 1)
            g,d,active=seam_data(U,x,i,j);_,d2,_=seam_data(V,x,i,j)
            residual=np.linalg.norm(signp*q-conj(g,sign*p))
            assert residual<=d+1e-12
            assert abs(d-d2)<1e-12
            mx=max(mx,max(0.,residual-d));mr=max(mr,abs(d-d2))
            if active:
                H+=np.linalg.norm(sign*p-I)**2;Hp+=np.linalg.norm(signp*q-I)**2;E+=d*d;affected+=1
            delta_log+=signp*q[0]-sign*p[0];count+=1
            md=max(md,abs((signp*q[0]-sign*p[0])+.5*(np.linalg.norm(signp*q-I)**2-np.linalg.norm(sign*p-I)**2)))
        assert abs(delta_log)<=.5*np.sqrt(E)*(np.sqrt(H)+np.sqrt(Hp))+1e-10
        assert abs(delta_log)<=np.sqrt(H*E)+E/2+1e-10
        me=max(me,abs(delta_log+.5*(Hp-H)))
        if it<2:assert max(H,Hp,E,abs(delta_log))<1e-12
    print(N,'faces checked',count,'affected',affected,'bound violation',mx,'cost symmetry error',mr,'per-face energy identity error',md,'summed energy identity error',me)
    # disjoint coordinate planes: each cut-supported link participates in <=1 plane.
    # actual 23 twist detecting planes indexed by x0,x1; each hits one twist face.
    for a,b in product(range(N[0]),range(N[1])):
        ps=[(x,2,3) for x in sites if x[0]==a and x[1]==b]
        assert sum(tw(*p) for p in ps)==1
    print('disjoint detecting planes',N[0]*N[1])

def exchange_exact():
    # 4-cycles with even-index weight repeated, odd-index repeated; map flips sign.
    import random
    rng=random.Random(20261206);N=4096
    for _ in range(N):
        p=[F(rng.randint(1,40),rng.randint(1,30)) for i in range(2)]
        w=[p[0],p[1],p[0],p[1]];Z=sum(w);w=[a/Z for a in w]
        s=[1,-1,1,-1];b=sum(a*t for a,t in zip(w,s));r=[w[(i+1)%4]/w[i] for i in range(4)]
        assert sum(s[i]*w[i]*min(1,r[i]) for i in range(4))==0
        assert b==sum(s[i]*w[i]*(1-r[i])/2 for i in range(4))
        tv=sum(w[i]*abs(1-r[i])/2 for i in range(4))
        assert tv==sum(w[i]*abs(1-r[i])/(1+r[i]) for i in range(4))
        assert tv==1-sum(w[i]*min(1,r[i]) for i in range(4))
        assert abs(b)<=tv
    print('exact orbit exchange checks',N)

if __name__=='__main__':
    for n in ((2,2,2,2),(2,3,4,3),(3,2,3,4)):run(n)
    exchange_exact()
    p=2.56733358029e-5;b=p/(1-p)
    print('target p',p,'target b',b,'sufficient log distortion',2*np.arctanh(b))

# Exact acceptance uses p_act<=2 beta, with maximum plaquette adjacency 20.
def strong_certificate(beta,N):
    nfaces=6*__import__('math').prod(N);area=N[2]*N[3];p=2*beta;r=80*p
    assert r<1
    return nfaces*p*r**(area-1)/(1-r)
if __name__=='__main__':
    for beta in (F(1,1000),F(1,500),F(1,400)):
        v=strong_certificate(beta,(8,4,4,4))
        print('strong-coupling area upper',beta,'b <=',float(v),'p <=',float(v/(1+v)),'gate',v<=F(256739,10**10))
    # The deletion distance for full B is exactly N0*N1: disjoint 23 planes,
    # with one removed face on each from the spatial twist stack.
    # Verify connected-subset degree and full-plane disjointness on real tori.
    for N in ((2,2,2,2),(2,3,4,3),(3,2,3,4)):
        xs=list(product(*(range(n) for n in N)))
        def plus(x,mu):
            y=list(x);y[mu]=(y[mu]+1)%N[mu];return tuple(y)
        pe={};inc={}
        for x in xs:
            for i in range(4):
                for j in range(i+1,4):
                    p=(x,i,j);ee={(x,i),(plus(x,i),j),(plus(x,j),i),(x,j)};assert len(ee)==4;pe[p]=ee
                    for e in ee:inc.setdefault(e,set()).add(p)
        degree=max(len(set.union(*(inc[e] for e in ee))-{p}) for p,ee in pe.items())
        assert degree<=20
        planes=[{p for p in pe if p[1:]==(2,3) and p[0][:2]==(a,b)} for a,b in product(range(N[0]),range(N[1]))]
        assert all(len(plane)==N[2]*N[3] for plane in planes)
        assert len(set.union(*planes))==sum(map(len,planes))
        stack={p for p in pe if p[1:]==(2,3) and p[0][2:]==(N[2]-1,N[3]-1)}
        assert all(len(plane&stack)==1 for plane in planes)
        print('incidence geometry',N,'max degree',degree,'exact full deletion distance',len(stack))
