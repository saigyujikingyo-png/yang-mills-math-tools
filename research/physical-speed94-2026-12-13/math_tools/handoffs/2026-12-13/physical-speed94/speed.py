"""SU(2) Hessian, gauge correction, incidence and finite cut-off path tests."""
from collections import Counter,defaultdict
from fractions import Fraction as F
from itertools import combinations,product
import json
import numpy as np


def hessian():
    # left tangents and 2x2 traces, compared with direct SU(2) link substitutions.
    rng=np.random.default_rng(6730113)
    gen=np.array([[[1j,0],[0,-1j]],[[0,1],[-1,0]],[[0,1j],[1j,0]]])
    I=np.eye(2,dtype=complex)
    def randU():
        a=rng.normal(size=4)
        a/=np.linalg.norm(a)
        return a[0]*I+np.einsum('i,ijk->jk',a[1:],gen)
    def Ustar(u):
        return u.conj().T
    def trace(u):
        return np.trace(u,axis1=-2,axis2=-1).real/2
    def adj(u):
        return -trace((u@gen@Ustar(u))[:,None]@gen[None]).T
    # face uses (0,1,2,3) with 2 and 3 running backwards.
    arrows=((0,1),(1,2),(3,2),(0,3))
    def gauge(u,e,v):
        return np.eye(3) if arrows[e][0]==v else -adj(u[e])
    def face(u):
        return u[0]@u[1]@Ustar(u[2])@Ustar(u[3])
    def derivative(u,e,f):
        h=[]
        for i,U in enumerate(u):
            a=gen[:,None]@U if i==e else gen[None]@U if i==f else U
            if i>=2:
                a=np.swapaxes(a.conj(),-1,-2)
            h.append(a)
        return -trace(h[0]@h[1]@h[2]@h[3])
    def rotate(u,k,v,angle):
        new=u.copy()
        new[k]=(I*np.cos(angle)+np.einsum('i,ijk->jk',v,gen)*np.sin(angle))@u[k]
        return new
    norm=lambda x: np.linalg.norm(x,2)
    error=0
    data=Counter()
    for rep in range(96):
        u=[randU() for _ in arrows]
        flat=rep<32
        if flat:
            u[3]=u[0]@u[1]@Ustar(u[2])
        if 32<=rep<48:
            u[3]=-u[0]@u[1]@Ustar(u[2])
        if 48<=rep<64:
            u[3]=(np.cos(1/800)*I+np.sin(1/800)*gen[1])@u[0]@u[1]@Ustar(u[2])
        chord=norm(I-face(u))
        assert abs(chord**2-2*(1-trace(face(u))))<1.e-12
        for e,f in combinations(range(4),2):
            h=derivative(u,e,f)
            v=rng.normal(size=3)
            w=rng.normal(size=3)
            v/=np.linalg.norm(v)
            w/=np.linalg.norm(w)
            # Exact symmetric difference by multilinearity, denominator sin not angle.
            theta=0.24
            mixed=sum(i*j*(1-trace(face(rotate(rotate(u,e,v,i*theta),f,w,j*theta))))
                      for i,j in product((-1,1),repeat=2))/(4*np.sin(theta)**2)
            error=max(error,abs(mixed-v@h@w))
            assert norm(h)<1+1.e-11
            common=set(arrows[e])&set(arrows[f])
            if common:
                x=next(iter(common))
                block=h+gauge(u,e,x)@gauge(u,f,x).T
                assert norm(block)<=chord+1.e-11
                if flat:
                    assert norm(block)<1.e-11
                data['turn']+=1
            else:
                data['parallel']+=1
        data['flat']+=int(flat)
    assert error<1.e-12
    return dict(data,finite_difference_abs_below='1e-12')


def torus(L):
    # All unoriented positive links. Two half-step position coordinates per site step.
    sites=list(product(range(L),repeat=4))
    inc=defaultdict(list)
    faces=[]
    parallel=defaultdict(set)
    turns=defaultdict(dict)
    def S(x,i):
        return tuple((a+(i==k))%L for k,a in enumerate(x))
    for x in sites:
        for i in range(4):
            e=(x,i)
            f=(S(x,i),i)
            parallel[e].add(f)
            parallel[f].add(e)
        for i,j in combinations(range(4),2):
            face=[(x,i),(S(x,i),j),(S(x,j),i),(x,j)]
            m=len(faces)
            faces.append(face)
            for e in face:
                inc[e].append(m)
            for e,f in combinations(face,2):
                if e[1]==f[1]:
                    parallel[e].add(f)
                    parallel[f].add(e)
                else:
                    assert f not in turns[e] and e not in turns[f]
                    turns[e][f]=turns[f][e]=m
    assert len(inc)==4*L**4 and len(faces)==6*L**4
    assert all(len(inc[e])==6 and len(parallel[e])==8 and len(turns[e])==12 for e in inc)
    return inc,parallel,turns,len(faces)


def paths():
    rng=np.random.default_rng(8432112)
    L=6
    inc,par,turn,n=torus(L)
    edges=list(inc)
    m=8
    ep=F(1,8)
    # Rational 1-Lipschitz tests with additional points on either side of a turn.
    loc={e:tuple(2*v+(i==e[1]) for i,v in enumerate(e[0])) for e in edges}
    total=0
    losses=0
    for trial in range(12):
        origin=loc[edges[rng.integers(0,len(edges))]]
        bad=set(rng.choice(n,size=m-1,replace=False))
        psi={e:F(max(min(abs(v-u),2*L-abs(v-u)) for v,u in zip(loc[e],origin)),2) for e in edges}
        phi=psi.copy()
        # Scale by 8, costs on the 1/8 grid.
        d={e:int(8*phi[e]) for e in edges}
        costs={e:[(f,int(8*abs(psi[e]-psi[f]))+1) for f in par[e]]+
                 [(f,0 if p in bad else int(8*abs(psi[e]-psi[f]))+1)
                  for f,p in turn[e].items()] for e in edges}
        J=int(12*m/ep)+4
        for i in range(J):
            prev=d
            d={e:min(d[e],min(d[f]+c for f,c in costs[e])) for e in edges}
            if d==prev:
                break
        assert i<J-1
        for e in edges:
            losses+=int(d[e]<8*phi[e])
            assert 0<=8*phi[e]-d[e]<=8*J
            for f,c in costs[e]:
                assert abs(d[e]-d[f])<=c
                total+=1
    assert losses>0
    return dict(ordered=total,shorter=losses,sites=L**4,edges=len(edges),faces=n)


def check():
    inc,_,_,_=torus(4)
    return dict(SU2=hessian(),small_torus_edges=len(inc),weight_paths=paths())


if __name__=='__main__':
    print(json.dumps(check(),sort_keys=True))
