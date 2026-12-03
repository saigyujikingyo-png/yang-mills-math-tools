"""Exact noncommuting matrices, both signs, zero modes and a common physical arm."""
from math import comb
from fractions import Fraction as Q
from functools import lru_cache
import json
def mat(f):return tuple(tuple(f(i,j) for j in range(6)) for i in range(6))
def mul(A,B):return mat(lambda i,j:sum(A[i][k]*B[k][j] for k in range(6)))
def tr(A):return sum(A[i][i] for i in range(6))
def trans(A):return mat(lambda i,j:A[j][i])
def sub(A,B):return mat(lambda i,j:A[i][j]-B[i][j])
def powers(A,t):
    out=[mat(lambda i,j:int(i==j))]
    for _ in range(t):out.append(mul(out[-1],A))
    return out
def fixture(scale):
    N=160;L=N//2;n=4
    values=[scale*i for i in (6,4,4,3,2,0)]
    K=mat(lambda i,j:values[i] if i==j else 0)
    T=mat(lambda i,j:1+K[i][j])
    assert mul(K,T)!=mul(T,K)
    k=powers(K,N);t=powers(T,N)
    Z=tr(t[N]);assert Z>=values[0]**N
    # ||T-K||_N / ||T||_N <= 1/scale.
    def trace(D,H,I,z):return tr(mul(mul(mul(D[z],H),D[L-z]),trans(I)))
    tab={a:0 for a in ['shifts','trace_terms','cantelli','transfer','filters','reverse','diagonal_leaks']}
    for p in range(1,5):
        for mode in range(3):
            base=t[N//4-p]
            A=mat(lambda i,j:base[i][j]*((i+2*j+mode)%3-1)*(i!=0 or j!=1))
            H=mul(A,t[p]);J=mul(t[p],A);B=sub(H,J)
            assert B!=trans(B)
            # Replacing a physical translation by a multiplier only under a square norm.
            exact=trace(t,J,J,n)
            assert exact==trace(t,J,H,n+p)==trace(t,H,H,n+2*p)
            loss=trace(k,J,J,n)-2*trace(k,J,H,n+p)+trace(k,H,H,n+2*p)
            assert 0<=loss*scale<=4*L*Z
            tab['transfer']+=1
            rows=[]
            diagonal=Q(0);gap=Q(0)
            for i,u in enumerate(values[:-1]):
                for j,v in enumerate(values[:-1]):
                    x=Q(u,v)**p;m=u**n*v**(L-n)
                    a,b=H[i][j],B[i][j]
                    gap+=m*(b-(1-x)*a)**2
                    if u==v:diagonal+=m*b*b
                    rows.append((x,m*a*a,m*b*b))
            assert gap==loss and 0<diagonal<=loss
            tab['diagonal_leaks']+=1
            @lru_cache(None)
            def c(j,q=1):
                h=B if q else H
                a=trace(k,h,h,n+p*j)
                assert a==sum(b*x**j if q else v*x**j for x,v,b in rows)
                tab['trace_terms']+=1
                return a
            for q in (Q(1,3),Q(2,3),Q(9,10),Q(1)):
                for j in (1,2,3,4):
                    M=c(0);u=c(j);v=c(2*j);r=q**j
                    ok=sum(b for x,a,b in rows if x>=q)
                    assert ok*r<=u and max(0,u-r*M)**2<=ok*v
                    tab['shifts']+=1
                    diff=u-r*M;var=M*v-u*u
                    assert var>=0
                    if diff>0:assert ok*(var+diff**2)>=M*diff**2
                    if diff<0:assert ok*(var+diff**2)<=M*var
                    tab['cantelli']+=1
                    rev=sum(a*(1-x)**2 for x,a,_ in rows if x>1)
                    if j>=2:
                        fac=Q(4*(j-2)**(j-2),j**j)
                        assert rev<=fac*c(j,0)
                        tab['reverse']+=1
                    cut=sum(b for x,a,b in rows if x>=q)
                    ideal=sum(a*(1-x)**2 for x,a,b in rows if x>=q)
                    assert max(0,cut+ideal-loss)**2<=4*cut*ideal
            for d in range(1,10):
                if n+8*d*p>=L:break
                # Repeated commutator uses nonnegative powers, including a vanishing eigenvalue.
                R=H
                for _ in range(d):R=sub(mul(R,k[p]),mul(k[p],R))
                z=mul(mul(k[n//2+d*p],R),k[(L-n)//2-2*d*p])
                value=Q(9,2)**(2*d)*tr(mul(z,trans(z)))
                signed=Q(9,2)**(2*d)*sum((-1)**i*comb(2*d,i)*c(2*d+i,0) for i in range(2*d+1))
                bysign=[sum(a*(Q(9,2)*x*(1-x))**(2*d) for x,a,b in rows if (x>1)==flag) for flag in (0,1)]
                assert signed==value==sum(bysign)>=0
                assert bysign[1]<=Q(4,9)**d*c(8*d,0)
                inside=sum(a for x,a,b in rows if Q(1,3)<=x<=Q(2,3))
                assert inside<=bysign[0]
                tab['filters']+=1
    return tab
def controls():
    # i first. With H_10=1, all signal is forward, with H_01=1 all signal is reverse.
    r=Q(1,2)
    assert r<Q(2,3)<1/r
    # Omitting the reverse source makes the second inequality fail.
    assert (1/r-Q(2,3))**2>0
    # An arbitrary arm can have a contribution at x=1.
    assert 1>Q(2,3)
    s=Q(3,2)
    assert (Q(9,2)*s*(1-s))**2/s**8==Q(4,9)
    # S(q) must include equality. First moment upper if it is set to zero is not sharp.
    tests=0
    for j in range(1,101):
        x=Q(j,25)
        for h in (2,3,4,8,12,24,48,80):
            if x>=1:
                assert (1-x)**2<=x**h*Q(4*(h-2)**(h-2),h**h)
                tests+=1
            assert (Q(9,2)*x*(1-x)>1)==(Q(1,3)<x<Q(2,3))
    # If a whole geometric dyadic band lies below the threshold the second dyadic power finds it.
    seen=0;last=0
    for i in range(334,1000):
        x=Q(i,1000);s=0
        while x>=Q(2,3):x*=x;s+=1
        assert Q(1,3)<x<Q(2,3)
        seen+=1;last=max(s,last)
    # 1/1000 at x=1/2 is initially hidden by 999/1000 at x=1/4.
    def moment(d):return (Q(9,8)**(2*d)+999*Q(27,32)**(2*d))/1000
    d=next(d for d in range(1,100) if moment(d)>1)
    assert all(moment(i)<1 for i in range(1,d)) and d==30
    return dict(reverse_points=tests,dyadic_seen=seen,max_dyadic_index=last,
                sharp_reverse='4/9',hidden_weight='1/1000',first_failure=d)
if __name__=='__main__':
    print(json.dumps(dict(controls=controls(),fixtures=[fixture(s) for s in (1,10,10**4)]),indent=2))
