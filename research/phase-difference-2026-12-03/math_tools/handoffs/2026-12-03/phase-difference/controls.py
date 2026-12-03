"""Exact one-frequency tests, independent finite-spectrum and endpoint controls."""
import json, numpy as np
from fractions import Fraction as Q
from kernel import price,row,upper,window,blocks
from itertools import combinations_with_replacement as cwr,product
def psd(m):
    a=[r[:] for r in m]
    while a:
        p=a[0][0]
        if p<0:return False
        if p==0:
            if any(a[0]):return False
            a=[x[1:] for x in a[1:]]
        else:a=[[a[i][j]-a[i][0]*a[0][j]/p for j in range(1,len(a))] for i in range(1,len(a))]
    return True
def exact():
    n=0;sup=0;invalid=0;sharp=0
    for j,L,x in product([0,Q(1,2),1,2,5,19,97],range(1,7),[Q(1),Q(101,100),Q(7,6),Q(2),Q(9)]):
        t=2*L+1;period=2*(t+1+j);theta=price(period,t,L)
        def C(v):return x**int(period-2*v)+x**int(2*v-period)
        def D(a):return C(t-a)-C(t+1-a)
        def S(a,b):return C(t+1-a-b)-C(t+1-abs(a-b))
        def matrix(th):return [[D(a+b)+th*S(a,b) for a in range(L+1)]for b in range(L+1)]
        assert psd(matrix(theta))
        assert psd([[S(a,b) for a in range(L+1)] for b in range(L+1)])
        if x>1:
            assert not psd(matrix(0));invalid+=1
        if j==0 and x>1:
            A=matrix(theta)
            assert all(A[0][0]*A[i][k]==A[0][i]*A[0][k] for i in range(L+1) for k in range(L+1))
        if x==1:
            # Limit D(a) proportional to 2j+1+2a and S(L,L) to 4L(j+L).
            g=2*j+1
            assert g*(g+4*L+theta*4*L*(j+L))==(g+2*L)**2;sharp+=1
        for c in [[Q((-1)**k,k+2) for k in range(L)],[Q(1,32)]*L,[Q(-3,2)]*L]:
            bound=row(period,t,c)
            assert min(bound)>=1 and max(bound)<=t and sum(bound.values())==1
            assert sum(w*C(s) for s,w in bound.items())>=C(t+1)
            sup+=1
        n+=1
    assert row(10,3,[Q(1,32)])=={1:Q(6,6145),2:Q(-389,6145),3:Q(6528,6145)}
    return dict(single=n,linear_rows=sup,no_correction_fails=invalid,sharp_limits=sharp)
def finite_tables():
    rng=np.random.default_rng(719147)
    def test(a):
        assert np.max(abs(a-a.conj().T))<1e-10 and np.linalg.eigvalsh(a).min()>-1e-10
    for i in range(120):
        n=i%3;l=n+2;t=2*l+2;period=2*(t+1)+i%13
        m=1+i%4
        x=rng.uniform(.02,1,size=1+i%7)
        a=rng.normal(size=(len(x),m))
        if i%3==0:x[0]=1
        def C(v):return a.T@((x**v+x**(period-v))[:,None]*a)
        def read(v):
            assert 1<=v<=t
            return C(v)
        H,d,_=blocks(read,period,t,l)
        test(H-np.kron(d,C(t+1)))
        U=rng.normal(size=((l-n)*m,(n+1)*m))+1j*rng.normal(size=((l-n)*m,(n+1)*m))
        actual=np.block([[C(t+1-i-j)-.75*C(t-i-j) for i in range(n+1)] for j in range(n+1)])
        test(upper(read,period,t,l,.75,n,U)-actual)
        # Tensor spectator in a genuine transfer trace, including degeneracy.
        lam=rng.uniform(.05,1,size=4);lam[0]=1
        e=np.diag([1.,x[0]]);g=np.array([[0.,1.],[1.,0.]])
        def heat(h,f):
            return np.trace(np.linalg.matrix_power(h,t)@f@np.linalg.matrix_power(h,int(period)-t)@f)/np.trace(np.linalg.matrix_power(h,int(period)))
        assert abs(heat(e,g)-heat(np.kron(e,np.diag(lam)),np.kron(g,np.eye(4))))<1e-12
    return dict(block_tests=120,spectator=120)
def win():
    count=0
    for n in range(1,13):
        b,v=window(n)
        assert sum(abs(q) for q in b)<=8**n and min(v)>=0 and max(v)<=4*n
        assert sum(v.values())==1 and sum(abs(q) for q in v.values())<=1+4*8**n+2*64**n
        for x,r in product([Q(1),Q(99,100),Q(9,10),Q(3,4),Q(1,3),Q(1,100)], [4,5,9,16]):
            tau=2*n;t=tau+8*n;period=t+n+tau+2*r*n
            def C(s):return x**s+x**(period-s)
            val=sum(z*C(t-k) for k,z in v.items())
            def wp(y):return sum(d*y**(n+i) for i,d in enumerate(b))
            delta=(1-x**n)*(x**t*(1-wp(1/x))**2-x**(period-t-n)*(1-wp(x))**2)
            assert val-C(t+n)==delta
            assert val-Q(16,27)**(2*n)*C(tau)<=C(t+n)<=val+Q(4*r**r,(r+1)**(r+1))**(2*n)*C(tau)
            count+=1
    return dict(window=count)
def phase():
    # Fourier constraints. Multiplicity counts on a probability grid, not a phase simulation.
    table=[[(-1)**((i&w).bit_count()) for i in range(8)] for w in range(8)]
    unlike=allok=grids=0
    for z in cwr(range(8),8):
        p=[z.count(i) for i in range(8)];h=[sum(s*t for s,t in zip(a,p)) for a in table]
        grids+=1
        if min(h[:7])<0:continue
        assert all(4*(p[0]+p[b])>=8 for b in (1,2,4,7));unlike+=1
        if any(abs(h[w])>h[w^k] for w in range(1,8) for k in (1,2,4) if w&k):continue
        allok+=1
        assert max(p)==p[0] and p[0]>=1
    assert grids==6435
    h=[3]+[1]*6+[-1]
    assert min(sum(x*y for x,y in zip(a,h)) for a in table)>=0
    assert all(abs(h[w])<=h[w^k] for w in range(1,8) for k in (1,2,4) if w&k)
    rng=np.random.default_rng(33)
    for i in range(180):
        n=2+i%9
        L=rng.normal(size=(n,8))+1j*rng.normal(size=(n,8))
        v=np.linalg.norm(L)**2
        q=np.vdot(L,L[:,np.arange(8)^((i%7)+1)])
        assert abs(q.imag)<1.e-12 and abs(q)<=v+1.e-12
        E=rng.uniform(0,1,size=n);J=rng.random(n);B=L[:,:n] if n<=8 else np.tile(L,2)[:,:n]
        P=32;w=2;R=4
        p=np.exp(-P*E);p/=p.sum()
        phi=np.sum(p*J*np.exp(w*E)*np.diag(B))
        total=np.sum((p*np.exp((2*w+R)*E))[:,None]*abs(B.T)**2*np.exp(-R*E)[None,:])
        assert abs(phi)**2<=(p@J)*total+1.e-12
        # Scalar interpolation between the two fixed Schatten exponents.
        b=1;theta=.37;P=128
        def norm(k):
            g=P/k-b
            return np.linalg.norm(np.linalg.svd(np.exp(-theta*g*E)[:,None]*B*np.exp(-(1-theta)*g*E)[None,:],compute_uv=False),ord=k)
        assert norm(4)<=norm(2)**(1/3)*norm(8)**(2/3)+1.e-10
    return dict(flux_tables=grids,weak=unlike,strong=allok,boundary=180,selector=180,interpolation=180)
if __name__=='__main__':
    print(json.dumps({**exact(),**finite_tables(),**win(),**phase()},indent=2))
