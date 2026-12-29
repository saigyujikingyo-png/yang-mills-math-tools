"""2D transport. Quaternion check on periodic positive edges. No physical samples."""
from collections import Counter
from itertools import product
import numpy as np

def mul(p,q):
    s=np.concatenate([np.array([p[0]*q[0]-np.dot(p[1:],q[1:])]),
                      p[0]*q[1:]+q[0]*p[1:]+np.cross(p[1:],q[1:])])
    return s

def inv(q):
    return q*np.array([1.,-1.,-1.,-1.])

one=np.array([1.,0.,0.,0.])

def bits(n):
    rows=np.arange(n)
    return np.array([[(-1.)**((i&j).bit_count()+b) for j in rows]
                    for b in range(2) for i in rows])

def signs():
    for dim in range(2,10):
        n=2**dim
        z=bits(n)
        assert (z.T@z==2*n*np.eye(n)).all()
        assert np.sum(np.abs(z.sum(1))==n)==2
        assert np.prod(z[:,:4],axis=1).min()==1
        for copies in range(1,9):
            box=np.repeat(z,copies,axis=1)
            a=box@box.T
            assert np.max(abs(a))==n*copies
            assert np.sum(abs(a))==4*n*n*copies

def run():
    rng=np.random.default_rng(283941)
    audit=Counter()
    def unit(n,d=4):
        w=rng.standard_normal((n,d))
        return w/np.linalg.norm(w,axis=1)[:,None]
    for rep in range(16):
        size=4
        n=size**2
        ss=bits(n)
        b=rng.uniform(0.2,1.,n)
        if rep%4==0:
            b[1:6]=0.
        if rep%4==1:
            b=10.**(-4*rng.random(n))
        r=np.sqrt(1.-b*b)*rng.choice([-1,1],n)
        A=unit(n)
        V=unit(2*n)
        Y=unit(2*n)
        nn=unit(n,3)
        if rep%4==2:
            V=one[None,:]+.016*V
            V/=np.linalg.norm(V,axis=1)[:,None]
            A=one[None,:]+.018*A
            A/=np.linalg.norm(A,axis=1)[:,None]
            Y=one[None,:]+.015*Y
            Y/=np.linalg.norm(Y,axis=1)[:,None]
        def edge(i,d):
            return 2*i+d
        def nxt(i,d):
            x,y=divmod(i,size)
            return size*((x+(d==0))%size)+(y+(d==1))%size
        S=b@b
        U=0.
        M=0.
        for i,d in product(range(n),range(2)):
            e=edge(i,d)
            j=nxt(i,d)
            price=2-2*r[i]*r[j]
            val=mul(mul(A[i],Y[e]),inv(A[j]))@V[e]
            U+=price
            M+=price*(1-val)
        assert S>0 and U>=4*S-1.e-13
        for R in range(1,size+1):
            paths=[]
            W=0.
            for i,dx,dy in product(range(n),range(R),range(R)):
                j=i
                lower=one
                upper=one
                stopped=False
                for d in [0]*dx+[1]*dy:
                    e=edge(j,d)
                    upper=mul(upper,Y[e])
                    lower=mul(lower,V[e])
                    j=nxt(j,d)
                    if b[j]<b[i]/4:
                        stopped=True
                        break
                p=mul(mul(mul(A[i],upper),inv(A[j])),inv(lower))
                W+=b[i]**2*(1.-p[0])/R**2
                transport=mul(mul(lower,np.r_[0.,nn[j]]),inv(lower))
                paths.append((i,j,p,transport,stopped,upper,lower))
                audit["stopped" if stopped else "completed"]+=1
            assert W<=64*R**2*M+1.e-10
            sums=[]
            for index,row in enumerate(ss):
                Z=0.
                Zi=0.
                line=[0.,0.]
                stop=0.
                y=np.zeros((n,3))
                N=nn*row[:,None]
                g=np.column_stack([r,b[:,None]*N])
                if index<2:
                    moved=np.array([mul(g[i],A[i]) for i in range(n)])
                for i,j,p,t,st,up,lo in paths:
                    if index<2:
                        pp=mul(mul(mul(moved[i],up),inv(moved[j])),inv(lo))
                        Z-=b[i]*(N[i]@mul(inv(g[i]),p)[1:])/R**2
                        Zi-=b[i]*(N[i]@mul(inv(g[i]),pp)[1:])/R**2
                        audit["direct quaternion rows"]+=1
                    line[0]+=b[i]*r[i]*(N[i]@p[1:])/R**2
                    line[1]+=b[i]*r[j]*(N[i]@p[1:])/R**2
                    a=b[j]*row[j]*(p[0]*t[1:]+np.cross(p[1:],t[1:]))/R**2
                    if st:
                        stop+=b[i]*(N[i]@a)
                    else:
                        y[i]+=a
                    audit["axis rows"]+=1
                full=np.sum(b[:,None]*N*y)
                if index<2:
                    assert abs(Z-S+W+line[0])<5.e-11
                    assert abs(Zi+line[1]-full-stop)<5.e-11
                assert abs(stop)<=.25*S+1.e-10
                sums.append([line[0]**2,line[1]**2,np.sum(y*y),full**2])
            assert np.all(np.mean(sums,axis=0)<=np.array([2*W,2*W,3*S/R**2,3*S*S/R**2])+1.e-10)
            audit["boxes"]+=1
    return dict(audit)

if __name__=='__main__':
    signs()
    print("OR1–8:",run())
