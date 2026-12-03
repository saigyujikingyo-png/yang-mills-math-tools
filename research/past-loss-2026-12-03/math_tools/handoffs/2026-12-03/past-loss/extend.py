"""Check loss extension on the first grid, a singular Schur boundary and two Jacobi chains."""
from fractions import Fraction as Q
from math import cos,pi
import json
import numpy as np
from measure import here,show

def first():
    tests=json.loads((here/'measure.json').read_text())['S2']
    out=[]
    for s in tests:
        v=Q(s['var'][1])
        r=Q(s['S'][1])
        j=Q(s['rayleigh_residual'][1])
        c=v/((1-r)*(1-j))
        assert c<Q(1,1000)
        out.append(dict(side=s['side'],cross_squared_upper=show(c,True)))
    return out

def controls():
    total=0
    for w in (Q(1,8),Q(1,4)):
        d=Q(1,2)
        for n in range(2,41):
            c=2*w*w/d
            assert 4*w*w<=c<1
            d=(1-c)/2
            a=np.eye(n)*.5-float(w)*(np.eye(n,k=1)+np.eye(n,k=-1))
            z=np.linalg.eigvalsh(a)[0]
            assert abs(z-(.5-2*float(w)*cos(pi/(n+1))))<1e-14
            total+=1
    # A zero coupling to the threshold eigenvector permits equality in the Schur test.
    for z in (0.,1/1024,-1/1024):
        a=np.array([[.25,0,z],[0,.5,.125],[z,.125,.3125]])
        assert bool(np.linalg.eigvalsh(a)[0]>=.25-1e-13)==(z==0)
    return total
def nested():
    # Kinetic energies include a small but positive lower endpoint.
    count=0
    for M in (1.,3.,10.):
        E=np.linspace(.07,10.,18)
        grid=np.array([0.,1.,.5,.25,.75])*M+.25
        U,tri=np.linalg.qr(np.exp(-np.outer(E,grid)))
        assert min(abs(np.diag(tri)))>1e-10
        D=U.T@np.diag(-np.expm1(-.5*E))@U
        for n,N in ((1,2),(2,3),(3,5)):
            a,b,r=D[:n,:n],D[n:N,n:N],D[:n,n:N]
            la=np.linalg.cholesky(a)
            lb=np.linalg.cholesky(b)
            c=np.linalg.norm(np.linalg.solve(la,np.linalg.solve(lb,r.T).T),2)
            assert c<1
            pred=min((1-2*c*c)*np.linalg.eigvalsh(a)[0],np.linalg.eigvalsh(b)[0]/2)
            err=np.linalg.eigvalsh(D[:N,:N])[0]
            assert err>=pred-1e-12
            for s in (1/8,.88,.999,1.001):
                h=s*err
                if h>=np.linalg.eigvalsh(a)[0]:continue
                g=b-h*np.eye(N-n)-r.T@np.linalg.solve(a-h*np.eye(n),r)
                assert bool(np.linalg.eigvalsh(g)[0]>0)==(s<1)
                count+=1
    return count
print(json.dumps(dict(first_S2=first(),jacobi=controls(),kernel=3,physical_tables=nested()),indent=2))
