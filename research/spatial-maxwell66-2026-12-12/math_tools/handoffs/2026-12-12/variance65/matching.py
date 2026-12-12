"""Three disjoint pairs of noncofacial, noncollinear singleton markers."""
from itertools import combinations, product
from collections import defaultdict
from math import comb
from fractions import Fraction as F
from functools import lru_cache
from walks import E,V,DIR,geometry,walsh,kernel,ceilq
from pairs import pair_caps


def collinear(e,f):
    return f%3==e%3 and all(V[e//3][d]==V[f//3][d] for d in DIR if d!=e%3)


@lru_cache(None)
def grid_checks(keep_loops=False):
    adj=geometry()
    points=set(range(192))
    broad={e:adj[e]|{f for f in points-{e} if collinear(e,f)} for e in points}
    # No complete cofacial K_(3,3) and no K_(2,5).
    for e in points:
        for n,r in ((2,4),(3,2)):
            assert all(len(set.intersection(*(adj[f] for f in group)))<=r for group in combinations(adj[e],n))
    cliques=[frozenset((i,)) for i in points]
    for _ in range(5):
        cliques=[C|{e} for C in cliques for e in set.intersection(*(broad[f] for f in C)) if e>max(C)]
    assert len(cliques)==64
    for C in cliques:
        assert all(len(C-broad[e])>=2 for e in points-C)
    # A maximal matching on ten edges has at least three pairs, or can be augmented.
    # For smaller even subgraphs enumerate all simple cycles of length 4, 6, 8.
    near=defaultdict(list)
    for k,(i,j,d) in enumerate(E):
        near[i].append((j,k))
        near[j].append((i,k))
    loops=defaultdict(set)
    def visit(root,i,seen,edges):
        for j,e in near[i]:
            if j==root and len(edges)>=3:
                loops[len(edges)+1].add(frozenset(edges+[e]))
            elif j>root and j not in seen and len(edges)<7:
                visit(root,j,seen|{j},edges+[e])
    for i in range(64):
        visit(i,i,{i},[])
    assert {j:len(loops[j]) for j in loops}=={4:240,6:2560,8:39840}
    def match(S,n):
        if n==0:
            return True
        if len(S)<2*n:
            return False
        e=min(S)
        return (any(match(S-{e,f},n-1) for f in S-broad[e]-{e}) or
                match(S-{e},n))
    assert all(match(S,3) for n in (6,8) for S in loops[n])
    assert all(match(a|b,3) for a,b in combinations(loops[4],2) if not a&b)
    return (adj,loops) if keep_loops else adj


@lru_cache(None)
def triples(t):
    # Weight of sum_e C(n_e,3) on the signed ensemble.
    values=[]
    for nu in range(8):
        z,d1,d2=kernel(t,nu)
        answer=F(0)
        for d in DIR:
            a=d1[d]/(2*z)
            answer+=F(3,2)*a*d2[d,d]-5*z*a**3
        values.append(64*answer)
    return values


def triple_bound(ts,rho,h,power):
    mx=ceilq(walsh(triples(ts),h)/rho**power)
    u=F(51,50)
    assert 50/u**50<19 and u*ts<F(1,5)
    n=192 if h in (0,7) else 64
    ex=ceilq(19*walsh(triples(ts*u),h)/(n*rho**power))
    return mx,ex


def sparse(ts,rho,h,B,H,t):
    mx,ex=triple_bound(ts,rho,h,5)
    if h.bit_count()==1:
        mx+=64*t**4+B
        ex+=4*t**4+H
    return mx,ex


def three(q,O,L,alpha):
    eta=(O**2-alpha)/16
    theta=3*eta
    gamma=(q**2-alpha-12*theta)/6
    assert min(eta,theta,gamma)>0
    for i,j in product(range(7),repeat=2):
        a,b=6-i,6-j
        for r in range(max(0,i-3),i//2+1):
            for s in range(max(0,j-3),j//2+1):
                u,v=3-i+r,3-j+s
                for k in range(a*b+1):
                    if k==a*b and (min(a,b)>=3 or min(a,b)>=2 and max(a,b)>=5):
                        continue
                    if k<u*v:
                        val=alpha
                    elif k<max(u*b,v*a):
                        val=L*O
                    elif k<a*b:
                        val=O**2
                    elif u or v:
                        val=q*L
                    elif a or b:
                        val=q*O
                    else:
                        val=q**2
                    assert val<=alpha+theta*(i+j)+gamma*(r+s)+eta*k
    return theta,gamma,eta


def extended(q,O,L,one,data,M,E0,B,H,verbose=False):
    t,rho,ts,h=data
    alpha,beta,gamma,delta=one
    theta,g,eta=three(q,O,L,alpha)
    adj=grid_checks()
    order=pair_caps(t,rho,h)
    C=max(w for (e,f),w in order.items() if f in adj[e])
    D=max(w for (e,f),w in order.items() if f not in adj[e])
    Dstar=max(w for (e,f),w in order.items() if f not in adj[e] and not collinear(e,f))
    X,Xe=sparse(ts,rho,h,B,H,t)
    X,Xe=min(M,X),min(E0,Xe)
    c1,c3=delta/4,eta*F(9,4)
    assert c1>=c3 and beta>=3*theta and gamma<=3*g
    base=(alpha+c3)*M*M+12*theta*M*E0+6*g*M*Dstar
    cost=2*(c1-c3)*M*X+4*(beta-3*theta)*(M*Xe+E0*X)+2*max(F(0),gamma*D-3*g*Dstar)*X
    if verbose:
        print('three-pairs',h,'D* X Xe base extra',*[float(v) for v in (Dstar,X,Xe,base,cost)])
    return base+cost,C,D,X


def face_mixed(P,M,E,C,X,q,O,L,xs):
    # Special estimate when the first graph is an elementary face.
    seq=[q*min(O,xs[4-j]) for j in range(5)]
    seq[2]=min(seq[2],O*xs[1])
    seq[3]=min(seq[3],q*L)
    assert O*xs[1]<=q*L
    a=seq[0]
    u=seq[1]-a
    v=max([F(0)]+[(seq[j]-a-u*j)/comb(j,2) for j in (2,3,4)])
    return 2*P*(a*M+4*u*E+6*v*C+M*q*(O-L)/96+X*q*O)
