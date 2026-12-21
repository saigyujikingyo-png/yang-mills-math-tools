"""FV6, FV9, FV14. Finite algebra, not a gauge ensemble or an asymptotic fit."""
from itertools import permutations, product
import numpy as np

def house(q):
    return q/np.linalg.norm(q)

def mul(q,w):
    return np.r_[q[0]*w[0]-q[1:]@w[1:], q[0]*w[1:]+w[0]*q[1:]+np.cross(q[1:],w[1:])]

def adj(q):
    return q*np.array([1.,-1.,-1.,-1.])

def qprod(seq):
    p=np.array([1.,0.,0.,0.])
    for a in seq:
        p=mul(p,a)
    return p

def bianchi(rng):
    # Pull three adjacent swaps to a common base in two different orders.
    starts=list(product((0,1),repeat=3))
    links={(x,i):house(rng.normal(size=4)) for x in starts for i in range(3)}
    def path(indices):
        x=np.zeros(3,dtype=int)
        pieces=[]
        for i in indices:
            pieces.append(links[(tuple(x),i)])
            x[i]+=1
        return pieces
    def face(x,i,j):
        v=np.array(x)
        return qprod([links[(x,i)],links[(tuple(v+np.eye(3,dtype=int)[i]),j)],
                      adj(links[(tuple(v+np.eye(3,dtype=int)[j]),i)]),adj(links[(x,j)])])
    err=0.
    for perm in permutations(range(3)):
        direct=mul(qprod(path(perm)),adj(qprod(path(perm[::-1]))))
        for swaps in [(0,1,0),(1,0,1)]:
            order=list(perm)
            faces=[]
            for a in swaps:
                x=np.zeros(3,dtype=int)
                x[order[:a]]=1
                frame=qprod(path(order[:a]))
                faces.append(qprod([frame,face(tuple(x),*order[a:a+2]),adj(frame)]))
                order[a],order[a+1]=order[a+1],order[a]
            err=max(err,np.linalg.norm(direct-qprod(faces)))
    return err

def green(rng):
    # The two tensor ranks have different metric connections.
    n,m=8,12
    u,v=rng.normal(size=n),rng.normal(size=m)
    B=rng.normal(size=(m,n))
    J=rng.normal(size=(m,n))
    Ou=rng.normal(size=(n,n));Ou-=Ou.T.copy()
    Ov=rng.normal(size=(m,m));Ov-=Ov.T.copy()
    Du, Dv=rng.normal(size=n)+Ou@u, rng.normal(size=m)+Ov@v
    DB=J+Ov@B-B@Ou
    a=Dv@(B@Du+DB@u)-Du@(B.T@Dv+DB.T@v)
    b=Dv@(DB@u)-v@(DB@Du)
    return abs(a-b)

def uncertainty(rng):
    # Check along the axis of largest projected increment with arbitrary directions.
    b=house(rng.normal(size=4));i=np.argmax(abs(b))
    s=np.arange(-21,22)*b[i]+rng.normal()
    g=np.r_[0.,rng.random(len(s)-2),0.]
    lhs=b[i]*np.sum(g*g)
    rhs=-np.sum(s[1:]*(g[1:]**2-g[:-1]**2))
    assert abs(lhs)<= 3*np.linalg.norm((1+abs(s))*g)*np.linalg.norm(np.diff(g))
    return abs(lhs-rhs)

if __name__=='__main__':
    rng=np.random.default_rng(970305)
    for task,n in [(bianchi,64),(green,1024),(uncertainty,1024)]:
        err=max(task(rng) for _ in range(n))
        print(task.__name__, n,'max absolute error',err)
        assert err < 1.e-10
