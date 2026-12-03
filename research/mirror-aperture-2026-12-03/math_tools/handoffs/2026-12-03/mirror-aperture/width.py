"""Compare the limiting windows with exact nonconfluent Grams. No files written."""
import argparse
import json
import mpmath as mp
from fractions import Fraction as R


def matrices(K, c):
    # Laguerre coefficients evaluated through the three-term recursion.
    def inner(i, j):
        return mp.gamma(i+j+mp.mpf('2.5'))
    def captured(i, j):
        n=i+j
        return (mp.gammainc(n+mp.mpf('2.5'),0,c*c)
                +(3*c*mp.gammainc(n+2,c*c,mp.inf)
                  -c**3*mp.gammainc(n+1,c*c,mp.inf))/2)
    L = mp.matrix(K)
    L[0,0]=1/mp.sqrt(mp.gamma(mp.mpf('2.5')))
    for j in range(1,K):
        for i in range(j+1):
            L[j,i]=((L[j-1,i-1] if i else 0)
                    -(2*j+mp.mpf('.5'))*L[j-1,i]
                    -(mp.sqrt((j-1)*(j+mp.mpf('.5')))*L[j-2,i] if j>=2 else 0)
                    )/mp.sqrt(j*(j+mp.mpf('1.5')))
    Q=mp.matrix([[inner(i,j) for j in range(K)] for i in range(K)])
    assert mp.norm(L*Q*L.T-mp.eye(K))<mp.mpf('1e-38')
    H=mp.matrix([[captured(i,j) for j in range(K)] for i in range(K)])
    A=L*H*L.T
    return (A+A.T)/2


def edge(K, s=1, kappa=1, t=2):
    c=mp.mpf(s)/(2*mp.sqrt(mp.mpf(t)*kappa))
    A=matrices(K,c)
    vals=mp.eigsy(A,eigvals_only=True)
    assert min(vals)>0 and max(vals)<1+mp.mpf('1e-35')
    if K==1:assert abs(vals[0]-mp.erf(c))<mp.mpf('1e-35')
    return vals


def spectrum(times,s=1,kappa=1,radial=False):
    # Independent Cartesian formula, without Gaussian quadrature.
    T=list(map(mp.mpf,times))
    R=mp.matrix(len(T))
    M=mp.matrix(len(T))
    for i,t in enumerate(T):
        for j,u in enumerate(T):
            R[i,j]=(2*mp.sqrt(t*u)/(t+u))**mp.mpf('2.5')
            a=(1/t+1/u)/2
            M[i,j]=R[i,j]*(mp.mpf('2.5')/a if radial
                             else mp.erf(s*mp.sqrt(a/kappa)/2))
    C=mp.inverse(mp.cholesky(R))
    A=C*M*C.T
    return mp.eigsy((A+A.T)/2,eigvals_only=True)


def tests():
    def out(x):return mp.nstr(x,13)
    results=[]
    count=0
    for k in (1,2,3,4,6,8,12,16,24,32):
        with mp.workdps(70+3*k):
            a=edge(k); b=edge(k,t=1)
            assert a[0]>=1/mp.sqrt(1+8*(4*k+5))
            record=dict(K=k,worst=out(a[0]),best=out(b[0]),scaled=out(mp.sqrt(k)*a[0]))
            if k<=8:
                t=[1+mp.mpf(i+1)/(k+1) for i in range(k)]
                y=spectrum(t)
                z=spectrum(t,radial=True)
                for i in range(k):
                    assert a[i]<y[i]<b[i]
                    t1=t.copy();t1[i]+=mp.mpf(1)/(5*(k+1))
                    w=spectrum(t1);v=spectrum(t1,radial=True)
                    for j in range(k):
                        assert w[j]<y[j] and v[j]>z[j]
                        count+=1
                near=spectrum([2-mp.mpf(k-1-j)/10000 for j in range(k)])
                assert max(abs(near[i]-a[i]) for i in range(k))<mp.mpf('.001')
                record.update(equally_spaced=out(y[0]),near_two=out(near[0]))
            results.append(record)
    # The independent Laguerre recurrence is checked coefficient by coefficient over Q.
    exact=0
    for k in range(1,43):
        def pol(n):
            x=[R(1)]
            for j in range(n):
                x.append(-x[-1]*(n-j)/((j+1)*(j+R(5,2))))
            return x+[R(0)]*(k+2-n)
        a,b,c=pol(k-1),pol(k),pol(k+1)
        for j in range(k+2):
            assert b[j-1]==(2*k+R(5,2))*b[j]-(k+R(5,2))*c[j]-k*a[j]
            exact+=1
    return dict(records=results,all_eigenvalue_derivative_pairs=count,
                exact_laguerre_coefficients=exact,
                sqrt_K_limit_for_s_kappa_one=out(3/(8*mp.sqrt(2))))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--k',type=int)
    p.add_argument('--s',default='1')
    p.add_argument('--kappa',default='1')
    a=p.parse_args()
    if a.k is None: result=tests()
    else:
        if not 1<=a.k<=120:raise ValueError('K must be in [1,120]')
        with mp.workdps(70+3*a.k):
            s,kappa=map(mp.mpf,(a.s,a.kappa))
            if min(s,kappa)<=0:raise ValueError('Use positive s, kappa')
            result={'K':a.k,'s':a.s,'kappa':a.kappa,
                    'all_at_two':mp.nstr(edge(a.k,s,kappa,2)[0],18),
                    'all_at_one':mp.nstr(edge(a.k,s,kappa,1)[0],18),
                    'finite_lower':mp.nstr(1/mp.sqrt(1+8*kappa*(4*a.k+5)/s**2),18),
                    'label':'Numerical diagnostics in the small-beta limiting kernel'}
    print(json.dumps(result,indent=2))
