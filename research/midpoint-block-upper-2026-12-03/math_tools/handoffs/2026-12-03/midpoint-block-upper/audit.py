"""Finite torus incidence, exact binary controls and independent block calculations."""
from itertools import combinations,product
from fractions import Fraction as Q
from math import isqrt,ceil
from pathlib import Path
import json,math
def torus(l):
    sites=list(product(range(l),repeat=3));V=len(sites)
    def shift(x,i,z=1):return tuple((a+z*(j==i))%l for j,a in enumerate(x))
    cells=[]
    adj={(x,i):set() for x in sites for i in range(3)}
    for x in sites:
        for i,j in combinations(range(3),2):
            c={(x,i),(x,j),(shift(x,i),j),(shift(x,j),i)}
            assert len(c)==4;cells.append(c)
            for e in c:
                assert not (adj[e]&(c-{e}))
                adj[e]|=c-{e}
    assert len(cells)==3*V and {len(v) for v in adj.values()}=={12}
    tree=set()
    for x in sites[1:]:
        i=next(i for i in range(3) if x[i])
        tree.add((shift(x,i,-1),i))
    assert len(tree)==V-1
    kept=set(adj)-tree
    assert len(kept)==2*V+1
    # Fixed tree links disappear, not counted as a change in the exterior.
    degree=max(len(adj[e]&kept) for e in kept)
    A=cells[0];boundary={e:sum(e in q and not q<=A for q in cells) for e in A}
    assert set(boundary.values())=={3} and all(len(adj[e]&A)==3 for e in A)
    return dict(face_count=len(cells),full_neighbors=12,chords=len(kept),chord_degree=degree,
                one_face_crossing=3,one_face_internal_neighbors=3)
def limit(beta,m,deg):
    # Solve 2 M beta^2 r^2/(1-deg beta r²/4)<=1/1000.
    t=2000*m*beta**2+deg*beta/4
    n=isqrt(int(t))+1
    assert (n-1)**2<t<=n*n
    return n
def geometric():
    records=[]
    for side,b in [(4,'2.299188'),(6,'2.510363'),(12,'2.299188')]:
        beta=Q(b);d=torus(side)
        d.update(side=side,beta=b,full_reciprocal=limit(beta,3*side**3,12),
                 tree_reciprocal=limit(beta,d['chords'],12))
        records.append(d)
    assert records[-1]['full_reciprocal']==7404 and records[-1]['tree_reciprocal']==6046
    beta=Q('2.299188')
    assert 18*beta**2*(Q(22,7)/970)**2< Q(1,1000)
    assert Q('.947308')*Q('.999')>Q('.94636')
    return records
def binary():
    cases=0
    for j in range(1,26):
        r=Q(j,26)
        # Joint law of two balanced binary labels. Affinity squared singular values.
        J=lambda x,y:(1+r*x*y)/4
        assert sum(J(x,y) for x,y in product([-1,1],repeat=2))==1
        S=Q(0);m=Q(0);m2=Q(0)
        for x,y,u,v in product([-1,1],repeat=4):
            a,b=J(x,y)*J(u,v),J(x,v)*J(u,y)
            cross=(x-u)*(y-v)
            avg=(a+b)/2
            S+=(a-b)**2/(4*avg)
            m+=a*cross;m2+=a*cross**2
        p=1-r*r/2
        assert m==2*r and m2==4+4*r*r and m*m<=S*m2 and S<=1-p*p
        # For arbitrary fixed scaling of a signal F, compare a two-point Dirichlet test to the true moment.
        for k in range(8):
            for lag in [1,2,4,7]:
                c=r**k
                for trial in [Q(0),Q(-1,3),c,Q(9,16),Q(1,64)]:
                    gain=(2*trial*c-trial**2)*(1-r**lag)
                    assert r**(2*k)-gain-r**(2*k+lag)==(c-trial)**2*(1-r**lag)
                    cases+=1
    # Increasing product chain. Random one-site labels lose the volume factor.
    examples=[]
    for V in (4,16,64,256):
        r=Q(V-1,V);c=r/V
        examples.append([V,str(r),str(1-c*c/2)])
    return dict(duals=cases,dilution=examples)
def four_link():
    # A genuine quaternionic face with three alternative edge placements.
    qs=[(1,0,0,0),(0,1,0,0),(0,0,-1,0),(0,0,0,1),
        (Q(3,5),Q(4,5),0,0),(Q(-3,5),0,0,Q(4,5))]
    def mul(x,y):
        a,b,c,d=x;e,f,g,h=y
        return (a*e-b*f-c*g-d*h,a*f+b*e+c*h-d*g,a*g-b*h+c*e+d*f,a*h+b*g-c*f+d*e)
    def norm2(x):return sum(t*t for t in x)
    def sub(x,y):return tuple(x-y for x,y in zip(x,y))
    def face(t):
        a,b,c,d=t
        return mul(mul(a,b),mul((c[0],-c[1],-c[2],-c[3]),(d[0],-d[1],-d[2],-d[3])))[0]
    n=0
    for i,j in combinations(range(4),2):
        for a,b,c,d in product(qs[2:],repeat=4):
            u=[qs[4],qs[2],qs[5],qs[1]]
            def at(x,y):
                v=u.copy();v[i]=x;v[j]=y
                return face(v)
            mixed=at(a,c)-at(b,c)-at(a,d)+at(b,d)
            assert mixed**2<=norm2(sub(a,b))*norm2(sub(c,d))
            n+=1
    return n
def quadrature():
    z=Q(1,10);b=6*Q('2.299188')
    # Last displayed terms plus a geometric majorant for later powers.
    sn=z+z**3/6/(1-z*z)
    cs=1+z*z/2/(1-z*z)
    assert cs<Q('1.006') and sn<Q('.101') and b*sn<Q(3,2) and b*(1+cs)<28
    # e^.1 >= 1.1 gives (1-exp(-.1))^-1 <= 11.
    assert sum(Q(1,math.factorial(i)) for i in range(6))>Q('2.7')
    e=Q(44)/Q('2.7')**22
    full=12*5184*e/(1-e)
    assert full<Q('.000886')
    q=8*Q('1.006')**2/Q('2.7')**48
    assert 4*q/(1-q)<Q(1,10**19)
    # The polar quadrature integrates the first N-1 Fourier modes with positive weights.
    for N in range(3,70):
        m=(N-1)//2
        assert 1-sum(Q(2,4*j*j-1) for j in range(1,m+1))==Q(1,2*m+1)
        assert 2*m+N-1<2*N
    return dict(full_nodes_per_axis=1000,full_log_error_upper=float(full),
        angular_interior_nodes=383,angular_log_error_upper=float(4*q/(1-q)))
if __name__=='__main__':print(json.dumps(dict(geometry=geometric(),controls=binary(),mixed=four_link(),integration=quadrature()),indent=2))
