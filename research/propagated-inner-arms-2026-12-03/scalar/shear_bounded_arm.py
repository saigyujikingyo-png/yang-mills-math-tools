"""Bounded reflected probes and one-arm discrimination. No fitted intervals."""
from fractions import Fraction as F
from pathlib import Path
import math, json
import numpy as np

BASE=Path(__file__).resolve().parents[1]/'math_tools/handoffs/2026-12-03/bounded-arm'

def trace_test():
    rows=[]
    for N,p,r,c in [(8,F('.583473007'),F('.420'),F('1.88')),(6,F('.675653956'),F('.256'),F('.82'))]:
        assert (1+r*r)/(1+r)**2 < p and r**7 < (c/4)**N
        S=F('.420') if N==8 else F('.163')
        assert r**8 <= S**N
        # P^8 thermal tail <= S. Width 32 plus a complementary 256 on the long circle.
        C=F(90)
        err=C*C*(S**32+S**36)
        assert err < F('1e-8')
        rows.append(dict(N=N,p=str(p),r=str(r),S=str(S),quarter=str(c),half=str(c/2),
                         single_product_thermal_cap=float(err)))
    return rows

def phi(x):return x*x/(1+(1-x)**2)

def binary():
    checked=0
    for den in range(2,17):
        for i in range(den+1):
            for j in range(den+1):
                a,b=F(i,den),F(j,den)
                def one(xs,ys):
                    return sum(2*x*y/(x+y) for x,y in zip(xs,ys) if x+y)
                q=one([a,1-a],[b,1-b])
                q2=one([a*a,a*(1-a),a*(1-a),(1-a)**2],[b*b,b*(1-b),b*(1-b),(1-b)**2])
                assert phi(q)<=q2<=q
                if min(i,j)==0 or max(i,j)==den:assert phi(q)==q2
                checked+=1
    # A noisy amplitude sign on an independent arm has zero response to a zero wave.
    # A shared fair sign gives a spurious unit response.
    signs=[-1,1]
    assert sum(x*y for x in signs for y in signs)==0 and sum(x*x for x in signs)==2
    # Binary product channels at eigenvalue 3/5, local and global sign reversal.
    def harmonic(n):
        pos=F(4,5)
        neg=1-pos
        return sum(math.comb(n,i)*2*(pos*neg)**n/(pos**i*neg**(n-i)+neg**i*pos**(n-i))
                   for i in range(n+1))
    tensor={}
    for n in (1,2,8,32,128):
        q=harmonic(n)
        assert q<=F(4,5)**n and q*q<=harmonic(2*n)
        tensor[str(n)]=float(q)
    assert harmonic(1)==F(16,25) and harmonic(2)==F(8,17)
    return dict(global_flip=tensor,local_flip='16/25',local_bridge='8/17',cases=checked,example_one='2/3',example_two=str(phi(F(2,3))),wrong_same_noise=1)

def check_chain(pi,K,f,g):
    n=len(pi)
    assert sum(pi)==1 and sum(x*p for p,x in zip(pi,f))==0 and max(map(abs,g))<=1
    for i in range(n):
        assert sum(K[i])==1 and min(K[i])>0
        for j in range(n):assert pi[i]*K[i][j]==pi[j]*K[j][i]
    def ip(a,b):return sum(x*y*p for x,y,p in zip(a,b,pi))
    def step(v):return [sum(x*y for x,y in zip(row,v)) for row in K]
    W=ip(f,f)
    D=ip(g,g)-ip(step(g),step(g))
    R=ip(f,g)-ip(step(f),step(g))
    S=sum(K[i][j]*K[j][i] for i in range(n) for j in range(n))-1
    V=F(0)
    for a in range(n):
        for b in range(n):
            w=[pi[i]*K[i][a]*K[i][b] for i in range(n)]
            V+=sum(x*x*p for x,p in zip(f,w))-sum(x*p for x,p in zip(f,w))**2/sum(w)
    assert R**4<=V*W*D*(D+S)
    # Pair obtained by two independent draws from the stationary law.
    L=W/2
    Q=F(0)
    for i in range(n):
        for j in range(n):
            q=sum(2*x*y/(x+y) for x,y in zip(K[i],K[j]))
            Q+=pi[i]*pi[j]*(f[i]-f[j])**2*q/4
    assert L*phi(Q/L)<=V
    return dict(bridge=str(V/W),pilot=str(R**4/(W**2*D*(D+S))) if D else '0',
                labelled_pair=str(L*phi(Q/L)/W),one_end=str(1-ip(step(f),step(f))/W))

def controls():
    rows=[]
    for n in (2,3,4):
        for u in range(1,7):
            p=[F(i+1, n*(n+1)//2) for i in range(n)]
            for v in range(1,6):
                r=F(u,7)
                K=[[(1-r)*p[j]+r*int(i==j) for j in range(n)] for i in range(n)]
                z=[F((i+v)**2%7+i) for i in range(n)]
                z[0]=F(-1)
                f=[x-sum(a*b for a,b in zip(p,z)) for x in z]
                g=[F(1 if (i+v)%2 else -1) for i in range(n)]
                rows.append(check_chain(p,K,f,g))
    # Rare latent label, independently refreshed within each group only up to a small leak.
    rare=[]
    for u in [F(1,10),F(1,100),F(1,10000)]:
        # A is much rarer than B, but more frequent than two false B reports from C.
        p=[u**3,u**2,1-u**2-u**3]
        k=F(1,2)
        bc=1-3*u/2
        cb=p[1]*bc/p[2]
        K=[[k,k,F(0)],[k*u,u,bc],[F(0),cb,1-cb]]
        K=[[(1-u**3)*x+u**3*y for x,y in zip(row,p)] for row in K]
        def det3(A):
            return sum(A[0][j]*(A[1][(j+1)%3]*A[2][(j+2)%3]-A[2][(j+1)%3]*A[1][(j+2)%3]) for j in range(3))
        assert K[0][0]*K[1][1]>K[1][0]*K[0][1] and det3(K)>0
        f=[1-p[0],-p[0],-p[0]]
        result=check_chain(p,K,f,[F(1),F(0),F(0)])
        rare.append({name:float(F(val)) for name,val in result.items()})
    assert rare[-1]['one_end']>.74 and rare[-1]['bridge']<.001
    return dict(count=len(rows),zero_pilot=sum(F(r['pilot'])==0 for r in rows),rare=rare)

def stat(a):
    z=a.mean(axis=1)
    assert z.shape==(48,)
    return [float(z.mean()),float(z.std(ddof=1)/math.sqrt(len(z))),float(z[::2].mean()),float(z[1::2].mean())]

def unit(a):
    r=np.sqrt((a*a).mean(axis=-1,keepdims=True))
    return np.divide(a,r,out=np.zeros_like(a),where=(r>0))

def report(mode):
    def pair(a,b):return (a*b).mean(axis=(2,3))
    first=np.load(BASE/'arms.npz',allow_pickle=False)
    second=np.load(BASE/'repeat.npz',allow_pickle=False)
    data=second if mode=='second' else first
    assert np.array_equal(first['reference'][...,0],second['reference'][...,0])
    out={}
    for i,L in enumerate((4,6)):
        arms=data['means'][i]
        assert arms.shape==(48,64,6,3,3)
        a,b,c=[arms[:,:,:,j] for j in range(3)]
        a1,W,T=data['reference'][i].transpose(2,0,1)
        if mode=='both':
            arms=(first['means'][i]+second['means'][i])/2
            a,b,c=[arms[:,:,:,j] for j in range(3)]
            W=pair(a,b)
            T=pair(a,c)
        assert np.max(abs(pair(a,b)-W))<1e-14 and np.max(abs(pair(a,c)-T))<1e-14
        z=F('1.88') if not i else F('.82')
        box=dict(W=stat(W),W_minus_A=stat(W-float(z)*a1),W_minus_half_A=stat(W-float(z/2)*a1),rows={})
        for name,fun in [('unit',unit),('doublet',lambda x:unit(x-x.mean(-1,keepdims=True))),
                         ('soft',lambda x:x/np.sqrt((x*x).mean(axis=-1,keepdims=True)+.25**2))]:
            ga,gb,gc=map(fun,(a,b,c))
            U=pair(ga,gb)
            L8=pair(ga,gc)
            R0=(pair(a,gb)+pair(ga,b))/2
            R8=(pair(a,gc)+pair(ga,c))/2
            row=dict(U=stat(U),L8=stat(L8),D=stat(U-L8),R0=stat(R0),R8=stat(R8),R=stat(R0-R8),
                     wrong_same_arm=stat(pair(ga,a)))
            # Retrospective only. No coefficient fitted on these data is confirmed.
            for t in (F(1,10),F(-1,10)):
                r=float(t)
                row['loss_approx_'+str(t)]=stat(2*r*(R0-R8)-r*r*(U-L8))
            box['rows'][name]=row
        out[str(L)]=box
    return out
if __name__=='__main__':
    print(json.dumps(dict(trace=trace_test(),binary=binary(),controls=controls(),streams={m:report(m) for m in ('first','second','both')}),
                     allow_nan=False,indent=2))
