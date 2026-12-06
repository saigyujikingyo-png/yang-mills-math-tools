"""ETD07 exact finite one-slab Ising/circuit and multi-slab Wilson certificate.
Run without -O. Proof and scope: ETD07-FIVE-TRIGGERS.md. No physical RG claim."""
from fractions import Fraction as F
from collections import defaultdict

def rooted_counts(N,Lmax):
    dirs=[(i,s) for i in range(3) for s in (-1,1)]
    root=(0,0,N[2]-1); start=(0,0,0); initial=(2,1)
    cur={(start,initial,1):1}; ans=[0]*(Lmax+1)
    for L in range(1,Lmax+1):
        ans[L]=sum(v for (x,last,p),v in cur.items() if x==root and p==1 and last!=(2,-1))
        if L==Lmax: break
        nxt=defaultdict(int)
        for (x,last,p),v in cur.items():
            for i,s in dirs:
                if (i,s)==(last[0],-last[1]): continue
                y=list(x); y[i]=(y[i]+s)%N[i]
                q=p^int(i==2 and ((s==1 and x[i]==N[i]-1) or (s==-1 and x[i]==0)))
                nxt[(tuple(y),(i,s),q)]+=v
        cur=nxt
    return ans

def union(v,counts,roots):
    L=len(counts)-1
    assert 5*v<1
    return roots*(sum(F(c)*v**i for i,c in enumerate(counts))+v*(5*v)**L/(1-5*v))

def exp_upper(x,n=48):
    t=s=F(1)
    for k in range(1,n+1): t*=x/k; s+=t
    ratio=x/(n+1); assert ratio<1
    return s+t*ratio/(1-ratio)

def run():
    N=(8,4,4); c3=rooted_counts(N,60); c0=rooted_counts((4,4,8),60)
    assert [c3[j] for j in (4,6,8,10,12)]==[1,24,618,15348,367461]
    for beta in map(F,['.16','.164','.165']):
        e=exp_upper(2*beta); v=(e-1)/(e+1)
        S3=union(v,c3,32); S0=union(v,c0,16)
        r=S3/(1-S3-S0); b=r**4
        assert (b<F(1,40000))==(beta<=F(164,1000))
        print('beta',str(beta),'v_upper',float(v),'S0',float(S0),'S3',float(S3),'r',float(r),'b',float(b),'pass',b<F(1,40000))

if __name__=='__main__':
    if not __debug__: raise RuntimeError('run without -O')
    run()
