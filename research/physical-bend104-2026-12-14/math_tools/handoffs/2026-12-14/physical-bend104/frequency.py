"""Separated all-colour determinant check. No Monte Carlo or complex differentiation."""
import os
for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[variable] = "1"
import sys
from math import log, pi
import numpy as np


def separated(n):
    k = np.arange(n)
    l = 4*np.sin(pi*k/(2*n))**2
    N = np.sqrt(2/n)*np.cos(pi*(k+.5)[:,None]*k/n)
    N[:,0] /= np.sqrt(2)
    D = np.sqrt(2/n)*np.sin(pi*k[1:,None]*k[1:]/n)
    E = np.diff(np.vstack((np.zeros(n-1),D,np.zeros(n-1))),axis=0)
    C = np.vstack((D,np.zeros(n-1)))+np.vstack((np.zeros(n-1),D))
    B = (N.T@C)**2
    assert abs(N.T@E-(np.eye(n)*np.sqrt(l))[:,1:]).max()<2e-13
    def tables(Q):
        X=Q.T@(np.arange(len(Q))[:,None]*Q)
        W=Q[:-1].T@Q[1:]-Q[1:].T@Q[:-1]
        x=X*X
        np.fill_diagonal(x,0.)
        return x,W*W
    xd,wd=tables(D)
    xn,_=tables(N)
    assert abs(B[1:]*l[1:,None]-wd).max()<5e-13

    def orbital(x,Z):
        v=Z.diagonal()
        return 2*np.sum(x*(v[:,None]+v-2*Z))

    nu=l[1:]
    mu=l[:,None]+nu
    orb=spin=0.
    for j,p in enumerate(nu):
        H=1/(mu[1:]+p)
        orb+=2*orbital(xd,H@wd@H.T)
        for k in range(j+1):
            w=1 if k==j else 2
            G=1/(mu+(p+nu[k]))
            Z=G@wd@G.T
            orb+=2*w*orbital(xn,Z)
            T=G.T@B
            spin-=2*w*(np.trace(Z)+np.sum(T*T.T))
    contact= (n-1)**4/4+(n-1)**3/3
    return np.array([orb+spin-3*contact,orb,spin,-2*contact,-contact])/n**4


def check(full=False):
    from box import calc
    for n in range(2,7 if full else 5):
        exact=calc(n)
        y=separated(n)
        assert np.max(abs(exact-y)) < 1e-11,(n,exact,y)
    print('validated through n =',n)
    previous=None
    target=8*np.array([-11,1,-12,0,0])/(24*pi*pi)
    print('n, total, orbital, spin, charged contact, neutral contact, subtracted constant')
    for n in ([8,16,32,64,128] if full else [8,16,32]):
        y=separated(n)
        print(n,*['%.9f'%v for v in y], '%.9f'%(y[0]-log(n)*target[0]))
        if previous is not None:
            slope=(y-previous)/log(2)
            print('   slopes', *(round(v,8) for v in slope))
        previous=y
    print('   limits',*(round(v,8) for v in target))


if __name__=='__main__':
    check('--full' in sys.argv)
