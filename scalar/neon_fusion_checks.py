"""NEON-FUSION local controls. No Wilson-production or continuum certification."""
from fractions import Fraction as F
from itertools import product
from math import exp, log, sqrt, pi, log1p
import numpy as np
from scipy.special import ive, roots_hermitenorm, expit
from scipy.integrate import quad

def free_twisted(rho,N):
    total=0.; pressure=0.
    for c in range(3):
        for k in product(range(-N,N+1),repeat=3):
            d=sqrt(sum((k[j]+(0. if j==c else .5))**2 for j in range(3)))
            z=exp(-2*pi*rho*d)
            total+=2*(log1p(z)-log1p(-z)); pressure-=2*log1p(-z)
    return total,pressure

def run():
    for rho in [.5,1,2,3,4]:
        p,x=free_twisted(rho,10); p2,x2=free_twisted(rho,12)
        print(f'free twist rho={rho}: psi={p2:.12g}, X={x2:.12g}, refinement={abs(p-p2):.3g}, scaled min energy={sqrt(2)*pi:.9f}')
    p3=free_twisted(3,12)[0];p15=free_twisted(1.5,12)[0]
    print('fixed-time space double free psi ratio',p15/p3)
    budget=1/4097-p3
    print('H3 benchmark F max',budget/2,'each parity max',-.5*np.expm1(-budget/4),'pressure threshold',1/28684)
    count=0
    for a in range(1,11):
        x=F(a,10)
        for y,z,w in product([x*F(i,4) for i in range(5)],repeat=3):
            r=[F(1),x,y,z,w];u=sum(k*k for k in r)/sum(r)**2
            assert u<=(1+x*x)/(1+x)**2
            count+=1
    print('sharp purity rational controls:',count)
    for x in [F(k,1024) for k in range(65)]:
        assert (1+x*x)**8-1 <= 9*x*x
    A=F(9); q=F(1,2); d=F(1,2)*q/A
    for k in range(6):
        T=2**k; eta=q**(2*T)/(4*A); d=A*d*d+eta
        assert A*d<=q**(2*T)/2
    print('conditional ascent rational controls passed')
    P=np.zeros((4,4));A=np.zeros((4,4))
    for i,j in [(0,1),(1,2),(2,3),(3,0)]:
        P[i,j]=P[j,i]=.5;A[i,j]=A[j,i]=.5*(-1 if (i,j)==(3,0) else 1)
    A4=np.linalg.matrix_power(A,4)
    assert np.max(np.abs(A4).sum(1))<=1-2/16+1e-15
    print('negative square signed norm',np.linalg.norm(A,2),'4-step l1',np.abs(A4).sum(1)[0])
    for eps in [.1,.01,.001,.0001]:
        B=np.eye(4)+.5*A; B[0,0]+=eps
        ev=np.linalg.eigvalsh(B); shadow=np.linalg.eigvalsh(abs(B))[-1]
        assert ev[-1]>ev[-2]
        print('simple-ground signed PSD',eps,'shadow ratio',ev[-1]/shadow,'excited ratio',ev[-2]/ev[-1])
    rng=np.random.default_rng(20261206)
    mx=0
    for _ in range(240):
        q=rng.normal(size=(4,4));q/=np.linalg.norm(q,axis=1)[:,None]
        def rot(q):
            a,*v=q;v=np.array(v);cross=np.array([[0,-v[2],v[1]],[v[2],0,-v[0]],[-v[1],v[0],0]])
            return (a*a-np.dot(v,v))*np.eye(3)+2*np.outer(v,v)+2*a*cross
        R=[rot(qi) for qi in q];M=sum(R)/4
        S=sum((R[i]-R[j]).T@(R[i]-R[j]) for i in range(4) for j in range(i+1,4))/16
        mx=max(mx,np.linalg.norm(np.eye(3)-M.T@M-S))
        Q=(R[1]-R[0]).T@(R[1]-R[0])+(R[2]-R[0]).T@(R[2]-R[0])
        assert np.linalg.norm(M,2)**2<=1-np.linalg.eigvalsh(Q)[0]/16+1e-12
        u,v=q[1,1:],q[2,1:];s=u@u+v@v
        Q2=(np.eye(3)-R[1]).T@(np.eye(3)-R[1])+(np.eye(3)-R[2]).T@(np.eye(3)-R[2])
        low=4*np.dot(np.cross(u,v),np.cross(u,v))/s
        assert np.linalg.eigvalsh(Q2)[0]>=low-1e-12
    print('dephase checks: 240, max identity residual',mx)
    mx=0
    for _ in range(240):
        A=rng.normal(size=(3,3));B=rng.normal(size=(4,4));A=A.T@A;B=B.T@B
        A/=1+np.linalg.norm(A,2); B*=.1/(1+np.linalg.norm(B,2))
        T0=np.block([[A,np.zeros((3,4))],[np.zeros((4,3)),B]])
        Z=rng.normal(size=(7,7)); G=np.eye(7)+Z.T@Z/4
        vals,v=np.linalg.eigh(G); W=(v/np.sqrt(vals))@v.T
        T=W@T0@W; l=.2
        H=l*G-T0; HQ=H[3:,3:];Hoff=H[:3,3:]
        Schur=H[:3,:3]-Hoff@np.linalg.solve(HQ,Hoff.T)
        assert np.linalg.eigvalsh(HQ)[0]>=l-np.linalg.norm(B,2)-1e-12
        assert np.count_nonzero(np.linalg.eigvalsh(Schur)<-1e-10)==np.count_nonzero(np.linalg.eigvalsh(T)>l+1e-10)
        mx=max(mx,np.linalg.norm(W@H@W-(l*np.eye(7)-T)))
    print('weighted Schur checks: 240, max congruence error',mx)
    mx=0
    for s in [.25,1,2,4,8,16,32,64]:
        for d in range(1,11):
            c=2*d*ive(d,s)/s
            direct=quad(lambda theta:2/pi*np.exp(s*(np.cos(theta)-1))*np.sin(theta)*np.sin(d*theta),0,pi,epsabs=2e-13)[0]
            mx=max(mx,abs(c-direct))
        p=(2*ive(1,s)/s)**2/(ive(1,2*s)/s)
        print('one face trivial Fourier weight',s,p)
    print('character quadrature 80 comparisons; max scaled error',mx)
    for L in [10,100,1000,10000]:
        k=2*pi/L;v=k/2; r=exp(-k);d=1-r; V0=1-d/2; t=1
        V=V0/(1+4*t*v*V0); I=log(V0/V); eta=V-d/2
        print('gapless H4',L,'d',d,'I',I,'eta',eta,'ratio eta/exp(-I)',eta/exp(-I))
    nodes, weights=roots_hermitenorm(120);weights/=sqrt(2*pi)
    for p in [1e-1,1e-2,1e-3,1e-4]:
        t=1.; post0=expit(log(p/(1-p))+sqrt(t)*nodes-t/2)
        post1=expit(log(p/(1-p))+sqrt(t)*nodes+t/2)
        residual=((1-p)*np.dot(weights,post0*(1-post0))+p*np.dot(weights,post1*(1-post1)))/(p*(1-p))
        assert residual>=1-p*(exp(t)-1)-1e-10
        print('rare label',p,'unexplained relative variance',residual,'lower bound',1-p*(exp(t)-1))

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O; checks use asserts')
    run()
