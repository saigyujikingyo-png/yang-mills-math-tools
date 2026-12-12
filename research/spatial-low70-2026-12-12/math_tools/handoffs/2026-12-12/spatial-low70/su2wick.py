"""SU(2) transverse Wick pressure coefficient. Only FFTs on a four-torus."""
from itertools import combinations
import numpy as np


def coeff(n, gauge=0.):
    dims = (n,)*4
    axis = tuple(range(4))
    d = np.ix_(*(1-np.exp(2j*np.pi*np.arange(n)/n) for _ in axis))
    sq = sum(abs(t)**2 for t in d)
    sq[(0,)*4] = np.inf
    c = 1/sq
    k = {(i,j):np.fft.ifftn(c*((i==j)-(1-gauge)*c*d[i]*d[j].conj())).real
         for i in axis for j in axis}
    # T maps a site function to its sum at the two endpoints.
    def ghost(i,j):
        return np.fft.ifftn((2-d[i])*d[j].conj()*c).real
    def flip(a):
        return np.roll(a[::-1,::-1,::-1,::-1],1,axis)
    diag = k[0,0][(0,)*4]
    det2 = 3*sum((k[0,j]*ghost(0,j)*flip(ghost(j,0))).sum() for j in axis)*4
    jac = -4*diag - 2*diag*(1-n**-4) + det2
    # Signed edges at a plaquette have an absolute origin and a shift.
    def face(i,j):
        return [(i,1,None),(j,1,i),(i,-1,j),(j,-1,None)]
    def cov(P,Q):
        i,s,a = P
        j,t,b = Q
        v = k[i,j]
        if a != b:
            if a is not None:
                v = np.roll(v,-1,axis=a)
            if b is not None:
                v = np.roll(v,1,axis=b)
        return v if s*t==1 else -v
    left = face(0,1)
    J = np.array([[cov(x,y)[(0,)*4] for y in left] for x in left])
    assert abs(J.sum()-.5*(1-n**-4))<1e-12
    c4 = 4*15*diag**2/24
    for i,j in combinations(axis,2):
        c4 += (9*diag**2+6*J[i,j]**2)/4 + 5*diag*J[i,j]
        for r in set(axis)-{i,j}:
            c4 += (9*diag*J[i,j]+6*J[i,r]*J[j,r])/2
    def pair(i,j,r,s):
        return 9*J[i,j]*J[r,s]+3*(J[i,r]*J[j,s]+J[i,s]*J[j,r])
    c4 += pair(0,1,2,3)-pair(0,2,1,3)+pair(0,3,1,2)
    def bridge(i,j):
        right = face(i,j)
        b = [[sum(cov(x,y) for x in left[r:r+2] for y in right[s:s+2])
              for s in range(3)] for r in range(3)]
        (a,b,c),(d,e,f),(g,h,j) = b
        return np.sum(a*(e*j-f*h)-b*(d*j-f*g)+c*(d*h-e*g))
    c3 = 18*(bridge(0,1)+4*bridge(0,2)+bridge(2,3))
    return np.array([jac,6*c4,c3,jac+6*c4+c3])



def scalar(n):
    d = np.ix_(*(4*np.sin(np.arange(n)*np.pi/n)**2 for _ in range(4)))
    sq = sum(d)
    N = n**4
    sq[(0,)*4] = np.inf
    G = np.fft.ifftn(1/sq).real
    a,b = np.roll(G,-1,0), np.roll(G,1,0)
    g,h = G[(0,)*4], a[(0,)*4]
    Q1 = 4*np.sum(G*(2*G-a-b)**2)
    Q2 = 4*np.sum((2*G-a-b)**3)
    return (-6*g+2*g/N + 6*(16*g*g-28*g*h) +
            36*(g*g-np.mean(G**2)) - 12*Q1 + 12*(h*h-np.mean(a*b)) - Q2)


def compare():
    p1,q1,q2 = .1549333902310602, .0423063684, .054623978180
    target = 3/16+12*p1-24*p1**2-12*q1-q2
    err = []
    for n in (4,6,8,12,16):
        tr = coeff(n)
        diag = coeff(n,1.)
        err.append(abs(diag[-1]-scalar(n)))
        if abs(tr[-1]-diag[-1]) > .4/n**4 or abs(tr[0]-diag[0]) < .12:
            raise ArithmeticError((n,tr,diag))
    if max(err)>1e-12 or abs(target-diag[-1])>.00007:
        raise ArithmeticError((target,err))
    return max(err), tr[-1], diag[-1], target


if __name__ == '__main__':
    print('scalar comparison', *compare())
    for n in (4,6,8,12,16,20):
        vals = coeff(n)
        print(n, *[f'{x:.11f}' for x in vals])
