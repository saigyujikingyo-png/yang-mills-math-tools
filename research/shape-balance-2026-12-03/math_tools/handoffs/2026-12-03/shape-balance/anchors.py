"""Exact 2 by 8 Ising enumeration, plus strictly positive equality and obstruction tests."""
from fractions import Fraction as Q
import itertools, math,json

def ratio(u):return float('%.11g'%u)
def mm(a,b):
    return [[sum(x*y for x,y in zip(i,j)) for j in zip(*b)] for i in a]
def power(a,n):
    if n==1:return a
    c=power(a,n//2)
    c=mm(c,c)
    return mm(c,a) if n%2 else c
def matrix(m,h,l):
    # Whole intra-slice factor on the incoming row. Similar to the symmetric transfer.
    spins=list(itertools.product((0,1),repeat=m))
    def hor(x):
        return math.prod(h if a==b else l for a,b in zip(x,x[1:]+x[:1]))
    a=[[hor(x)*math.prod(h if u==v else l for u,v in zip(x,y)) for y in spins] for x in spins]
    base=power(a,8)
    return [sum(row[i] for i,row in enumerate(power(base,k))) for k in (1,2)],[base[i][i] for i in range(len(a))],[row[i] for i,row in enumerate(mm(base,base))]
def case(h,l):
    # Fill rows by translation and spin inversion. The trace uses all 256 states.
    import numpy as np
    u=np.arange(256,dtype=int)
    pop=np.array([int(x).bit_count() for x in u])
    H=[h**(8-i)*l**i for i in range(9)]
    hor=np.array(H,dtype=object)[pop[u^(((u<<1)&255)+(u>>7))]]
    tr=np.array(H,dtype=object)[pop[u[:,None]^u[None,:]]]*hor[:,None]
    B=tr@tr
    # Work within translation + spin-flip invariant matrix entries.
    def rot(i):return ((i<<1)&255)+(i>>7)
    todo=set(range(256));orbits=[]
    while todo:
        i=min(todo);o={}
        for k in range(8):
            for flip in [0,255]:
                v=i
                for j in range(k):v=rot(v)
                o.setdefault(v^flip,(k,flip))
        todo-=set(o);orbits.append((i,o))
    actions={}
    for k in range(8):
        j=u
        for t in range((8-k)%8):j=((j<<1)&255)+(j>>7)
        for flip in [0,255]:actions[k,flip]=j^flip
    def mul(a,b):
        out=np.empty_like(a)
        for i,orbit in orbits:
            val=a[i]@b
            for j,move in orbit.items():out[j]=val[actions[move]]
        return out
    M=mul(B,B);C=mul(M,M);J=mul(C,C);L=mul(J,C)
    A,Z,U=[int(x.trace()) for x in (B,C,L)]
    (A2,V),X0,X1=matrix(2,h,l)
    assert A==A2
    assert sum(B[17,j]*B[j,181] for j in range(256))==M[17,181]
    assert sum(C[29,j]*J[j,105] for j in range(256))==L[29,105]
    W6=Q(V**4*U,Z**5)
    assert W6>=1
    # Count both full orthogonal slices with their unique common spin, then enforce both marginals.
    mass=[[0]*4 for _ in range(256)]
    for i in range(256):
        for j in range(256):
            mass[i][2*(i&1)+(j&1)]+=int(tr[i,j]*tr[j,i])
    assert [sum(row) for row in mass]==list(B.diagonal())
    assert [sum(row) for row in zip(*mass)]==X0
    uk=[Q(V,A**2),Q(Z,A**4),Q(U,A**12)]
    b2=[Q(y,x*A) for x,y in zip(X0,X1)]
    b4=[Q(int(y),int(x)*A**3) for x,y in zip(B.diagonal(),C.diagonal())]
    b12=[Q(int(y),int(x)*A**11) for x,y in zip(B.diagonal(),L.diagonal())]
    vals=[[],[]]
    for i,row in enumerate(mass):
        for j,m in enumerate(row):
            if m:
                p=Q(m,A)
                f=[b2[j],b4[i],b12[i]]
                v=[p*y/q for y,q in zip(f,uk)]
                assert all(0<y<=1 for y in f)
                vals[0].append((v[0],f[0],f[1],v[1],i,j))
                vals[1].append((v[2],f[2],f[1],v[1],i,j))
    ss=[]
    for group in vals[:2]:
        assert sum(x[0] for x in group)==sum(x[3] for x in group)==1
        q=sum(p*t/b for p,b,t,_,_,_ in group)
        j=math.fsum(float(p)*math.log(float(b/t)) for p,b,t,_,_,_ in group)
        gap=math.fsum(float(p)*math.log(float(p/z)) for p,_,_,z,_,_ in group)
        # Coarse critic on horizontal domain-wall count and the vertical pair.
        buckets={}
        for p,_,_,z,i,jj in group:
            key=(int(pop[i^rot(i)]),jj in (0,3))
            x,y=buckets.get(key,(Q(),Q()))
            buckets[key]=(x+p,y+z)
        gain=math.fsum(float(x)*math.log(float(x/y)) for x,y in buckets.values())
        assert gap+1e-12>=gain>=-1e-12 and abs(j+math.log(float(q))-gap)<1e-12
        ss.append((q,j,gap,gain))
    assert ss[0][0]**4*ss[1][0]*W6==1
    w=math.log(float(W6))/6
    gross,slack,credit=[(4*ss[0][k]+ss[1][k])/6 for k in (1,2,3)]
    assert abs(gross-slack-w)<1e-12 and gross-credit>=w-1e-12
    return dict(equal_weight=h,different_weight=l,configurations=65536,
                shape=ratio(w),pinned_upper=ratio(gross),
                after_two_labels=ratio(gross-credit),unseen_slack=ratio(slack-credit),
                time_H4=ratio(-math.log(float(uk[1]))/3),time_entropy2=ratio(-math.log(float(Q(int(M.trace()),A*A)))))
def spectator(d,eps):
    # One hidden label, strictly positive transfer B=(1-eps)I+eps*Pi, all axes equal.
    x=1-eps
    def z(k):return 1+(d-1)*x**k
    def b(k):return z(k)/z(1)**k
    W=b(2)**4*b(12)/b(4)**5
    assert W>=1
    # Four spatial pairs on 0..7, two temporal quartets with one changed partner per pair.
    # Three more quartets on 8..19 cut a temporal 12-cycle into 3. Cross-replica labels
    # from distinct cycles are independent. A separation-r match inside a k-cycle has law below.
    def miss(k,r):
        return 1-z(r)*z(k-r)/(d*z(k))
    a=eps/z(1)
    # Unmatched probability in Fminus minus that in Fplus.
    diff=4*(1-Q(1,d)-miss(2,1))+3*(miss(12,3)-miss(12,1))
    assert diff>=0
    return dict(labels=d,epsilon=float(eps),true_and_pinned=ratio(math.log1p(float(W-1))/6),
                full_edge_jensen=ratio(float(diff)*(-math.log(float(a)))/6))
def run():
    # Positive two-state matrices, reflection of the two alternating products at a fixed anchor.
    pins=0
    for n in range(1,5):
        K=[[Q(n+1),Q(1)],[Q(1),Q(2*n+1)]]
        B=mm(K,K)
        A=B[0][0]+B[1][1]
        for a,k in itertools.product(range(2),[2,3,4]):
            b=power(B,k)[a][a]/(B[a][a]*A**(k-1))
            rows=[]
            for rest in itertools.product(range(2),repeat=2*k-1):
                x=(a,)+rest
                L=math.prod(K[x[i]][x[i+1]] for i in range(0,2*k,2))
                R=math.prod(K[x[i]][x[(i+1)%(2*k)]] for i in range(1,2*k,2))
                w=B[a][a]*A**(k-1)
                rows.append((L**2/w,R**2/w,L*R/(b*w)))
            assert all(sum(x)==1 for x in zip(*rows))
            assert all(p*q==r*r*b*b for p,q,r in rows)
            for j in (0,1):
                assert abs(math.fsum(float(r)*math.log(float(r/x[j])) for x in rows for r in [x[2]])+math.log(float(b)))<1e-13
            pins+=1
    return dict(pinned_cases=pins,ising=[case(h,l) for h,l in [(1,1),(2,1),(3,2),(3,1)]],
                global_label=[spectator(8,Q(1,10**i)) for i in [2,4,8,16]])
if __name__=='__main__':print(json.dumps(run(),sort_keys=True,indent=2))
