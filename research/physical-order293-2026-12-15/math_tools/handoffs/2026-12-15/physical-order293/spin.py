"""Independent checks of TW1,3,4,10 and CB1-2 on central polynomial tilts."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product, combinations
from math import comb, prod
import numpy as np


# density proportional to (1 + Re U)^p relative to probability Haar.
def rising(x,k):
    return Q(prod(x+j for j in range(k)))


def moment(p,k):
    return 4**k * rising(p+Q(3,2),k) * rising(Q(3,2),k) / rising(p+3,2*k)


def character(i,cos_moments):
    return sum((-1)**l * comb(i-l,l) * 2**(i-2*l)*cos_moments[i-2*l]
               for l in range(i//2+1))/(i+1)


@lru_cache(None)
def comm(i,p,q):
    ell = [moment(p,k)*moment(q,k)*rising(1,k)/rising(Q(3,2),k) for k in range(i+1)]
    ys = [sum(comb(l,k)*(-2)**k*ell[k] for k in range(l+1)) for l in range(i+1)]
    return character(i,ys)


def r(l,p):
    if l>p:
        return Q(0)
    return Q(comb(p,l),comb(p+l+2,l))


def analytic():
    for p in range(17):
        raw = [rising(p+Q(3,2),k)/rising(p+3,k) for k in range(15)]
        ys = [sum(comb(l,k)*(-1)**(l-k)*2**k*raw[k] for k in range(l+1)) for l in range(15)]
        for i in range(15):
            assert character(i,ys) == r(i,p)
            for q in range(9):
                x = comm(i,p,q)
                assert 0 <= x <= 1 and comm(i,p,q+1)>=x
                if i == 1:
                    assert x == 1 - Q(4,3) * moment(p,1) * moment(q,1)
                if i >= 1:
                    assert comm(i,0,0) == Q(1,(i+1)**2)
    print("TW2/TW4 central beta tilts",17*15*9,"exact")


def angular(i):
    m = np.arange(-i,i+1,2)*.5
    p = np.diag(np.sqrt((i*.5-m[:-1])*(i*.5+m[:-1]+1)),k=-1)
    return ((p+p.T)/2,(p-p.T)/(2j),np.diag(m))


def average(i,j,p):
    # Average D_i(U) tensor conjugate(D_j(U)) from sum-of-squares Casimir
    t = np.eye(i+1)
    u = np.eye(j+1)
    c = sum(np.linalg.matrix_power(np.kron(a,u) - np.kron(t,b.conj()),2)
            for a,b in zip(angular(i),angular(j)))
    d,v = np.linalg.eigh(c)
    orders = np.rint(np.sqrt(4*d+1)-1).astype(int)
    assert list(orders)==[l for l in range(abs(i-j),i+j+1,2) for _ in range(l+1)]
    return (v*np.array([float(r(l,p)) for l in orders]))@v.conj().T


def matrices():
    n = 0
    for i,j in product(range(6),repeat=2):
        a,b = i+1,j+1
        shape = a,b,a,b
        for p,q in ((0,0),(1,2),(4,5),(9,2),(9,9),(60,60)):
            F = average(i,j,p).reshape(shape)
            G = average(i,j,q).reshape(shape)
            X = np.einsum("aebf,bdce->adcf",F,G,optimize=True).reshape(a*b,a*b)
            s = np.linalg.svd(X,compute_uv=False)
            hi = min(float(r(abs(i-j),max(p,q))),
                     np.sqrt(float(comm(i,p,q)*comm(j,p,q))))
            assert s[0]<hi+2.e-12
            if i==j and i>0:
                u = np.eye(a).flatten()
                ai = float(comm(i,p,q))
                assert abs(s[0]-ai)<1.e-12
                assert np.linalg.norm(X@u-ai*u)<1.e-12
                assert s[0]+s[1] <= 1 + float(r(2,max(p,q))) + 1.e-12
            n+=1
    print('TW1/TW10 tensor contractions',n)


def codes():
    count=0
    for k in range(1,5):
        for a in (Q(0),Q(1,3),comm(2,5,7),Q(13,14)):
            q = ((1+a)/2)**k
            h = Q(1,2**k)
            for m in range(1,min(4,2**k)+1):
                vals = []
                for code in combinations(range(2**k),m):
                    v = sum(a**((x^y).bit_count()) for x in code for y in code)/(m*m)
                    assert v>=max(Q(1,m),q)
                    vals.append(v)
                    if m==2:
                        assert v>=(1+a**k)/2
                    count+=1
                assert sum(vals)/len(vals)==Q(1,m)+Q(m-1,m)*(q-h)/(1-h)
    print('CB2 exact deterministic codes',count)


if __name__ == '__main__':
    analytic()
    matrices()
    codes()
