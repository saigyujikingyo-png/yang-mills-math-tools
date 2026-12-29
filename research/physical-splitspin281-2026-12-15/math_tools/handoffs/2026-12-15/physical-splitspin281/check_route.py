"""Local finite probes for P5, R1--7. No Wilson samples."""
from collections import Counter
from itertools import product, combinations
from math import ceil, cos, sin, pi, sqrt
from fractions import Fraction
import numpy as np


def det_exact(matrix):
    if not matrix:
        return 1
    return sum((-1)**j * a * det_exact([r[:j]+r[j+1:] for r in matrix[1:]])
               for j,a in enumerate(matrix[0]))


def structural():
    counts = Counter()
    for s in range(1,5):
        for m in combinations([i for i in range(-9,10) if i],s):
            v = 1
            for x in m:
                v *= x
            for x,y in combinations(m,2):
                v *= y-x
            assert det_exact([[x**j for x in m] for j in range(1,s+1)]) == v != 0
            counts['P5'] += 1
        # For up to four slots, closure of all signed Lie generators.
        # A row can also be inactive on a subset.
        for rows in combinations(list(product([-1,0,1],repeat=s)),2):
            col = list(zip(*rows))
            full = len(set(col))==s and (0,0) not in col
            available = set(rows)
            while True:
                nxt = available | {tuple(x*y for x,y in zip(a,b))
                                   for a in available for b in available}
                if nxt == available:
                    break
                available = nxt
            # Resolve the columns over Q, using elementary elimination.
            base={}
            for row in available:
                row=list(map(Fraction,row))
                for i in range(s):
                    if not row[i]:
                        continue
                    if i not in base:
                        base[i]=[t/row[i] for t in row]
                        break
                    row=[a-row[i]*b for a,b in zip(row,base[i])]
            assert (len(base)==s)==full
            counts['signed']+=1
    # R5 is stronger than pairwise separation, even among active +/- columns.
    rows = [[1,1,-1,-1],[1,-1,1,-1],[1,-1,-1,1]]
    assert all(sum(row)==0 for row in rows) and len(set(zip(*rows))) == 4
    # translations of finite sparse sums. Every cyclic difference has
    # zero sum for a nonzero frequency modulo q, with multiplicity.
    for q in [5,7,11,17,19,23,29,31]:
        for m in range(1,q):
            counts['cyclic']+=1
            assert {m*i%q for i in range(q)} == set(range(q))
    return counts


def qmul(x,y):
    a,b,c,d=x
    return np.array([[a,-b,-c,-d],[b,a,-d,c],[c,d,a,-b],[d,-c,b,a]]) @ y


def inv(x):
    return x*np.array([1,-1,-1,-1])


def power(x,n):
    if n<0:
        return power(inv(x),-n)
    p=np.array([1.,0.,0.,0.])
    while n:
        if n%2:
            p=qmul(p,x)
        x=qmul(x,x)
        n//=2
    return p


def conj(g,q):
    return qmul(qmul(g,q),inv(g))


def exp(v):
    r=np.linalg.norm(v)
    return np.r_[cos(r),np.sinc(r/pi)*v]


def cross(v):
    x,y,z=v
    return np.array([[0,-z,y],[z,0,-x],[-y,x,0]])


def numerical():
    rng = np.random.default_rng(281)
    counts=Counter()
    for beta in [0,.1,1,2.299188,2.510363,7,17,255,1000]:
        r=(1+beta)**(-.5)
        b=ceil(4*pi/r)
        n=ceil(1+beta)
        for _ in range(13):
            f,g,h = np.linalg.qr(rng.normal(size=(3,3)))[0].T
            u=h*rng.uniform(.25,.5)
            a=rng.normal(size=3)/6
            A,H=exp(r*a),exp(r*u)
            Q=qmul(conj(A,H),inv(H))
            pre=power(Q,n)
            # H commutator rotation does not alter the conjugacy class.
            for m in [-17,-1,0,1,32]:
                t=power(H,m*b)
                v=conj(t,Q)
                assert abs(np.linalg.norm(v[1:])-np.linalg.norm(Q[1:]))<1e-9
                assert np.linalg.norm(power(v,n)-conj(t,pre))<1e-7
                counts['R1']+=1
            # derivative of W=Q^n in two independent transverse directions
            for eta in [f,g]:
                L = n*r*(eta-conj(H,np.r_[0.,eta])[1:])
                assert abs(np.linalg.norm(L)-2*n*r*sin(r*np.linalg.norm(u)))<1e-7
                eps=1e-5
                derivative = sum(sign*power(qmul(conj(exp(sign*r*eps*eta),H),inv(H)),n)
                                 for sign in [1,-1])/(2*eps)
                assert np.linalg.norm(derivative[1:]-L)<1e-6
                counts['R3d']+=1
            # Failure at frozen u for opposite powers in the limiting model.
            v=2*np.cross(a,u)
            half=np.r_[0.,h]
            assert np.linalg.norm(conj(half,exp(v))-exp(-v))<1e-12
            counts['singlet']+=1
        for m in [(-2,2),(-3,0,3),(-5,-1,0,4),(1,2,3,4),(-4,-3,-2,-1)]:
            # Exact trapezoidal rule for these frequencies; arbitrary
            # entangled input and three copies of the adjoint representation.
            v=rng.normal(size=[3]*len(m)+[3])+1j*rng.normal(size=[3]*len(m)+[3])
            v /= np.linalg.norm(v)
            D=[]
            for i in range(len(m)):
                def generator(x):
                    return np.moveaxis(np.tensordot(2*cross(x),v,axes=(1,i)),0,i).reshape(-1)
                D.append([generator(f),generator(g)])
            D=np.array(D)
            grid=19
            th=2*b*r*.25+2*pi*np.arange(grid)/grid
            angles=th[:,None]*np.array(m)
            rotations = np.stack((np.cos(angles),-np.sin(angles),
                                  np.sin(angles),np.cos(angles)),axis=-1).reshape(grid,len(m),2,2)
            amps = np.einsum('mijr,ijn->mrn',rotations,D)
            val = np.linalg.norm(amps)**2/grid
            assert abs(val-np.linalg.norm(D)**2)<1e-9 and val>=4*len(m)-1e-10
            counts['R3']+=1
    # independent class averaging, including both parities
    for d in range(2,27):
        for t in np.linspace(0,pi,101):
            z=np.mean(np.exp(1j*np.arange(1-d,d,2)*t))
            assert abs(z)<=1-sin(t)**2/6+1e-12
            counts['R6']+=1
    return counts


if __name__=="__main__":
    out=structural()+numerical()
    print("Local power and axis checks",dict(out),sum(out.values()))
