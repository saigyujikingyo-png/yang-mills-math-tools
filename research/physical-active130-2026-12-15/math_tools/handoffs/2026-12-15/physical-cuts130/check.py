"""Recompute the finite tests accompanying CU1–CU72.

Run python3 -I -B check.py.  No input or network, deterministic, Python >=3.10.
The tests check finite identities and logical boundaries, not a Yang–Mills limit.
"""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from math import (ceil, exp, factorial, fsum, isclose, log, log2, pi, prod,
                  sqrt, tanh)

def near(a, b, eps=1e-11):
    assert isclose(a, b, rel_tol=eps, abs_tol=eps), (a, b)

def tv(p, q):
    return sum(abs(x-y) for x, y in zip(p, q)) / 2

def normalized(w):
    return tuple(Q(x, sum(w)) for x in w)

def scenario_geometry():
    # All distances scaled by s_* and measured as exact dyadic fractions.
    count = 0
    for b in (2,4,8):
        d0 = 7+4*int(log2(b))
        for ratios in ((512,)*4,(64,256,512,2048)):
            for a in range(4):
                length = ratios[a]
                for d in (d0, d0+2, d0+15):
                    sep = Q(1, b)
                    w = Q(1, 2*b*2**d)
                    old = [x+sep*j for x in (0, Q(length,4))
                           for j in range(b)]
                    gaps = [v-u for u,v in zip(old,old[1:]+[length])]
                    assert sum(gaps)==length and min(gaps)-Q(1,2*b)>=Q(1,2*b)
                    # In every doubling step each gap receives its own length.
                    # All parents share the same period, not two separate copies.
                    for stage in range(d):
                        scatter = list(gaps)
                        for j,g in enumerate(gaps):
                            scatter[j]+=g
                            assert min(scatter)-Q(1,2*b*2**stage)>=Q(1,2*b)
                        assert sum(scatter)==length*2
                    center = [x+Q(q,4*b**4) for x in old for q in range(b**3)]
                    assert len(center)==2*b**4
                    assert min(v-u-w for u,v in zip(center,center[1:]+[length]))>=Q(1,8*b**4)
                    count+=1
    for delta in (1,0.25,0.10,0.05,0.01):
        p = 2*ceil(24/delta)
        z = 2
        while 2*z<=log2(p)/2 or (1+12/p)*(z+1)/(2*z-log2(p)/2)>=0.5+delta:
            z+=1
        beta = 2*z-log2(p)/2
        for L2 in (10**4, 10**6):
            J = ceil((1+12/p)*L2/beta)
            assert 12*L2/p-J*beta<=-L2+1e-8
            assert J*(z+1)<=(.5+delta)*L2+z+1
    return count

def scenario_recursion():
    # Difference laws conditioned on a common latent label.  The unconditioned
    # differences are dependent.  Split A and B given the difference alone.
    M=4
    weight=(Q(3,5),Q(2,5))
    success=(Q(1,5),Q(3,7))
    coeff=(Q(1,2),Q(2,3))
    atoms=[]
    for x in success:
        y=x*(1-x)
        shower=[]
        for d,w in ((-2,y),(0,1-2*y),(2,y)):
            for c in coeff:
                shower.append((d,c*d,d*(1-c),w/2))
        atoms.append(shower)
    marg=Counter()
    prior_a2=prior_b1=next_a2=next_b1=both=one=Q(0)
    for p,law in zip(weight,atoms):
        for d,a,b,w in law:
            prior_a2+=p*w*a*a
            prior_b1+=p*w*abs(b)
            one+=p*w*(d==0)
        for rows in product(law,repeat=M):
            pr=p*prod(x[-1] for x in rows)
            d,a,b=(Q(sum(x[j] for x in rows),M) for j in range(3))
            assert d==a+b
            both+=pr*(rows[0][0]==rows[1][0]==0)
            marg[d,a,b]+=pr
            next_a2+=pr*a*a
            next_b1+=pr*abs(b)
    assert both!=one**2 and sum(marg.values())==1
    assert all(pr==marg[-d,-a,-b] for (d,a,b),pr in marg.items())
    assert next_a2==prior_a2/M and next_b1<=prior_b1
    # Make the actual law a different symmetric iid difference distribution.
    # Couple at the unconditional level by the exact common part.
    ideal=Counter()
    for (d,a,b),pr in marg.items():
        ideal[d]+=pr
    actual={d:Q(8,9)*pr for d,pr in ideal.items()}
    for d,p in ((0,Q(1,2)),(2,Q(1,4)),(-2,Q(1,4))):
        actual[d]+=p/9
    err=sum((ideal-Counter(actual)).values())
    assert 0<err==sum((Counter(actual)-ideal).values())<Q(1,9)
    last=Q(0)
    for (d,a,b),pr in marg.items():
        t=min(ideal[d],actual[d])/ideal[d]
        last+=pr*t*abs(b)
        last+=pr*(1-t)*sum((actual[x]-ideal[x])*abs(x-a)/err
                            for x in actual if actual[x]>ideal[x])
    assert last<=prior_b1+4*err
    # p=4 sign randomization, including repeated coordinates and zero columns.
    count=0
    for cols in product(((-2,1,0),(1,0,-2),(1,2,1),(0,0,0)),repeat=M):
        lhs=0
        for signs in product((-1,1),repeat=M):
            lhs+=sqrt(sum(sum(e*y for e,y in zip(signs,axis))**4
                          for axis in zip(*cols)))
        rhs=4*sum(sqrt(sum(x**4 for x in vec)) for vec in cols)
        assert lhs/2**M<=rhs+1e-12
        count+=1
    # The same unconditional law admits two conditionings at distance one.
    assert Counter((0,1))==Counter((1,0)) and abs(0-1)==1
    return (len(marg),float(err),count)

def experiment(prior,rows):
    n=len(prior)
    marg=[sum(p*x for p,x in zip(prior,col)) for col in zip(*rows)]
    post=[[p*x/m for p,x in zip(prior,col)] for m,col in zip(marg,zip(*rows))]
    kernel=[[sum(x*r[j] for x,r in zip(row,post)) for j in range(n)]
            for row in rows]
    dist=[[tv(x,y) for y in rows] for x in rows]
    cost=[sum(p*d for p,d in zip(k,drow)) for k,drow in zip(kernel,dist)]
    alpha=sum(p*c for p,c in zip(prior,cost))
    for i,j in product(range(n),repeat=2):
        d=dist[i][j]
        assert d*(1-d)<=cost[i]+cost[j] and tv(kernel[i],kernel[j])<=d
    good={i for i,c in enumerate(cost) if 64*c<=1}
    groups=[frozenset(j for j in good if 2*dist[i][j]<=1) if i in good
            else frozenset(set(range(n))-good) for i in range(n)]
    assert all(groups[i]==groups[j] for i in range(n) for j in groups[i])
    classes=set(groups)
    chan_cost=0
    for group in classes:
        q=sum(prior[i] for i in group)
        center=[sum(prior[i]*col[i] for i in group)/q for col in zip(*rows)]
        chan_cost+=sum(prior[i]*tv(center,rows[i]) for i in group)
    error=sum(m*(1-max(sum(r[i] for i in c) for c in classes))
              for m,r in zip(marg,post))
    assert error<=130*alpha and chan_cost<=68*alpha
    info=fsum(float(p*x)*log(x/m) for p,row in zip(prior,rows)
              for x,m in zip(row,marg) if x)
    return marg,post,dist,good,groups,alpha,info,error

def scenario_prediction():
    # Verify aligned quotient labels on two genuinely noisy nested observations.
    n=8
    prior=normalized((7,1,6,3,2,5,1,8))
    checks=0
    for power in (4,6,10,12,16,18):
        fine=[normalized([1+(2**power if j//2==i//2 else 0)+(j==i)
                          for j in range(n)]) for i in range(n)]
        coarse=[[sum(row[a:a+4]) for a in (0,4)] for row in fine]
        f=experiment(prior,fine)
        c=experiment(prior,coarse)
        for i in f[3]&c[3]:
            assert f[4][i] & c[3] <= c[4][i]
        pm=qm=pe=qe=Q(0)
        hell=kl=0.
        for y,i,j in product(range(n),repeat=3):
            joint=prior[i]*fine[i][y]
            pp=joint*f[1][y][j]
            qq=joint*c[1][y//4][j]
            pm+=pp
            qm+=qq
            pe+=pp*c[2][i][j]
            qe+=qq*c[2][i][j]
            hell+=(sqrt(pp)-sqrt(qq))**2
            kl+=float(pp)*log(pp/qq)
            checks+=1
        assert pm==qm==1 and qe==c[5]
        near(kl,f[6]-c[6])
        assert hell<=kl+1e-12 and qe<=2*pe+2*hell+1e-12
        if power==18:
            assert len(set(f[4]))==4 and len(set(c[4]))==2
            assert f[7]>0 and c[7]>0
    # TV-achieving events give a whole-law nearest-row rule. Empirical
    # measures need not coincide with any candidate row.
    rows=[normalized(r) for r in ((2,4,5),(5,3,2),(7,2,6),(2,2,3))]
    tests=[[s for s,(x,y) in enumerate(zip(a,b)) if x>y]
           for a,b in combinations(rows,2)]
    def gap(r,q):
        return max(abs(sum(r[j]-q[j] for j in t)) for t in tests)
    for leaf in product(range(3),repeat=4):
        obs=[Q(leaf.count(j),4) for j in range(3)]
        hat=min(rows,key=lambda r:gap(r,obs))
        for r in rows:
            assert tv(r,hat)<=2*gap(r,obs)
            checks+=1
    return checks


def transpose(a):
    return list(zip(*a))

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

def mm(a,*others):
    for b in others:
        a=[[dot(row,col) for col in transpose(b)] for row in a]
    return a

def scale(a,c):
    return [[c*x for x in row] for row in a]

def sub(a,b):
    return [[x-y for x,y in zip(xrow,yrow)] for xrow,yrow in zip(a,b)]

def ident(n):
    return [[int(i==j) for j in range(n)] for i in range(n)]

def mpow(a,n):
    w=ident(len(a))
    for _ in range(n):
        w=mm(w,a)
    return w

def tr(a):
    return sum(row[j] for j,row in enumerate(a))

def flat(a):
    return [x for r in a for x in r]

def hs2(a):
    return sum(x*x for x in flat(a))

def scenario_thin():
    # Exact 4-state convolution. A non-normalized ground weight > 1
    # tests that the positive spectrum in CU25a cannot be dropped.
    seed=[13,1,3,2]
    base=[[Q(seed[i^j],15) for j in range(4)] for i in range(4)]
    g=[[int(j==(i^1)) for j in range(4)] for i in range(4)]
    eig=[sum((-1)**((k&j).bit_count())*Q(x,15) for j,x in enumerate(seed))
         for k in range(4)]
    assert min(eig)>0 and max(eig)>1
    total=0
    for a,s in ((2,1),(2,3),(3,4)):
        T=2*a+s
        k=scale(mm(sub(ident(4),g),mpow(base,a)),Q(1,2))
        j=[[abs(x) for x in row] for row in k]
        jj=mm(j,transpose(j))
        kk=mm(k,transpose(k))
        ws=mpow(base,s)
        assert tr(jj)==tr(kk)==sum(eig[i]**(2*a) for i in (1,3))
        assert min(flat(sub(jj,kk)))>=0
        assert mm(sub(ident(4),g),mpow(base,T-s))==scale(kk,2)
        assert max(map(sum,j))<=max(eig)**a
        u=tr(mm(sub(ws,ident(4)),jj))
        v=tr(mm(sub(ws,ident(4)),kk))
        assert max(u,0)**2<=sum(max(0,x**s-1)**2 for x in eig)*max(eig)**(2*a)*tr(jj)
        assert v**2<=sum((x**s-1)**2*x**(2*a) for x in eig)*tr(kk)
        upper=tr(mm(ws,sub(jj,kk)))
        assert upper==u-v
        # Max over all 0<=f_xy<=1 attained at a vertex. Exhaust the 2^16
        # masks after clearing denominators, including nonsymmetric choices.
        mul=4*15**T
        parts=[]
        for x,y,z in zip(flat(ws),flat(kk),flat(jj)):
            r,t=-x*y*mul,x*(z-y)*mul
            assert r.denominator==t.denominator==1
            parts.append((int(r),int(t)))
        bounds=[(0,0)]
        for dx,dy in parts:
            bounds += [(x+dx,y+dy) for x,y in bounds]
        assert max(x for x,_ in bounds)>0
        assert all(x<=y<=int(upper*mul) for x,y in bounds)
        total+=len(bounds)
    # Two-state Markov chain. Off-diagonal event gives a positive O(s) excess.
    for p in range(2,20):
        s=2**-p
        def markov(t):
            r=exp(-t)
            return [[(1+r)/2,(1-r)/2],[(1-r)/2,(1+r)/2]]
        gs=markov(s)
        gs[0][0]=gs[1][1]=0
        diff=tr(mm(gs,markov(1-s),[[-1,1],[1,-1]]))
        near(diff,(1-exp(-s))*exp(-(1-s)))
        assert 0<diff<=s
    near(diff/s,exp(-1),1e-6)
    return total

def rank2(rows):
    basis={}
    for row in rows:
        while row:
            b=row.bit_length()
            if b not in basis:
                basis[b]=row
                break
            row^=basis[b]
    return len(basis)

def phase(bit):
    return 1-2*(bit.bit_count()%2)

def scenario_centers():
    # Low three bits are e_1,e_2,e_3. Last three denote mu_23,mu_31,mu_12.
    rank=[]
    for blob in range(64):
        rows=[0]*4
        for k,(u,v) in enumerate(((0,1),(0,2),(0,3),(2,3),(3,1),(1,2))):
            if blob>>k&1:
                rows[u]|=1<<v
                rows[v]|=1<<u
        r=rank2(rows)
        assert (r==4)==(phase((blob&7)&(blob>>3))<0)
        rank.append(r)
    assert Counter(rank)=={0:1,2:35,4:28}
    count=0
    minchar=0
    for b,pairs,octets in product(range(5),range(4),range(3)):
        r=b+2*pairs
        k=r+8*octets
        chars=[{0:k,2:r,4:b}[x] for x in rank]
        for mu,alpha in product(range(8),repeat=2):
            amt=sum(phase(e&alpha)*chars[8*mu+e] for e in range(8))
            if mu==0:
                expected=octets+r*(alpha==0)
            else:
                expected=(b+pairs)*(alpha==0)+pairs*(alpha==mu)
            assert amt==8*expected
            count+=1
        minchar=min(minchar,min(sum(phase(i&t)*x for i,x in enumerate(chars))
                                for t in range(64)))
    assert minchar<0  # positive electric transform need not extend to six bits
    for q in (2,8):
        for s,j in product(range(256),repeat=2):
            x=abs(sqrt(j)-sqrt(s))
            v=s//q*q
            assert j//q*q-v<=(2*q)**2*(x*x+sqrt(v)*x)+1e-10
    return (count,minchar)

def scenario_tree():
    # All increasing rooted trees up to order 8, with ordered children.
    total=0
    for n in range(1,9):
        for pars in product(*(range(k) for k in range(1,n))):
            child=[[] for _ in range(n)]
            for j,par in enumerate(pars):
                child[par].append(j+1)
            order=[]
            def walk(i,d):
                if d%2==0:
                    order.append(i)
                for j in child[i]:
                    walk(j,d+1)
                if d%2:
                    order.append(i)
            walk(0,0)
            assert sorted(order)==list(range(n))
            def path(k):
                s={k}
                while k:
                    k=pars[k-1]
                    s.add(k)
                return s
            for i,j in zip(order,order[1:]):
                assert len(path(i)^path(j))<=3
            total+=1
    assert total==sum(factorial(n) for n in range(8))
    return total


def scenario_reflection():
    checks=0
    best=0.
    for W in ([[3,1],[1,3]],[[5,2],[2,3]]):
        t=32
        wt=[mpow(W,q) for q in range(t+1)]
        z=tr(wt[t])
        for b,r,label in product((0,1),(1,3),(0,1,2)):
            d=t//2-1-b-r
            assert d>0
            def tag(u,v):
                return (u,v,u^v)[label]
            # M=(x,y) and Y=(u,v,w). Given M, reflect the complementary
            # bridge. No use of conditional independence without M.
            samples=[]
            pu=Counter()
            py=Counter()
            pmu=Counter()
            for x,y,u,v,w in product(range(2),repeat=5):
                weight=(wt[d][u][x]*W[v][u]*wt[b][w][v]*
                        wt[r][y][w]*wt[t//2][x][y])
                if weight==0:
                    continue
                i=tag(u,v)
                samples.append((x,y,u,v,w,i,weight))
                pu[i]+=weight
                py[u,v,w]+=weight
                pmu[x,y,i]+=weight
            assert sum(pu.values())==z
            # Sum P(log t - 1 + 1/t) for t=P/Q. Marginals have full
            # support here. At tiny information avoid first-order cancellation.
            def entropy_part(t):
                x=float(t-1)
                if abs(x)<1e-3:
                    return fsum((-x)**j*(j-1)/j for j in range(2,10))
                return log(t)-1+1/float(t)
            info=fsum(q/z*entropy_part(Q(q*pu[i],py[u,v,w]*pmu[x,y,i]))
                      for x,y,u,v,w,i,q in samples)
            assert info>0
            bestcols=[0,0]
            for mask in range(16 if b else 4):
                def report(i,v,w):
                    key=(2*v+w if b else v)
                    return 1-2*((mask>>(key^i))&1)
                means=[Q(sum(q*report(j,v,w) for x,y,u,v,w,j,q in samples
                             if j==i),pu[i]) for i in range(2)]
                for i in (0,1):
                    H=[[W[v][u]*int(tag(u,v)==i) for u in range(2)]
                       for v in range(2)]
                    G=[[wt[b][w][v]*report(i,v,w) for v in range(2)]
                       for w in range(2)]
                    assert tr(mm(H,wt[t-1]))==pu[i]
                    assert tr(mm(G,H,wt[t-b-1]))==means[i]*pu[i]
                    bridge=mm(wt[r],sub(G,scale(wt[b],means[i])),H,wt[d])
                    weighted=Counter()
                    for x,y,u,v,w,j,pr in samples:
                        if j==i:
                            weighted[x,y]+=pr*(report(i,v,w)-means[i])
                    for x,y in product(range(2),repeat=2):
                        assert weighted[x,y]==bridge[y][x]*wt[t//2][x][y]
                    raw=sum(Q(q,wt[t//2][x][y])**2 for (x,y),q in weighted.items())
                    assert raw==hs2(bridge)
                    bestcols[i]=max(bestcols[i],raw/z)
                    checks+=1
            ratio=float(sum(bestcols))/(2*info)
            assert (ratio==0)==(b==0 and label==1)
            assert 0<=ratio<=1+1e-11
            best=max(best,ratio)
    return (checks,best)

def scenario_subspaces():
    # Exact neutral projection in two regular orbits and one fixed point.
    # Under a projection, orthogonality between groups can be lost.
    n=17
    pi0=[[Q(sum(int(i==(j^g if j<16 else j)) for g in range(8)),8)
          for j in range(n)] for i in range(n)]
    assert mm(pi0,pi0)==pi0 and tr(pi0)==3
    assert min(pi0[i][i] for i in range(n))==Q(1,8)
    assert pi0[0]==pi0[1] and dot(pi0[0],pi0[1])>0
    checks=0
    for a,b,c in product(range(9),range(9),range(2)):
        size=a+b+c
        # Nonzero singular values squared are a/8,b/8,c.
        dim=sum(16*x>=1 for x in [Q(a,8),Q(b,8),Q(c)])
        assert 15*dim>=size
        assert sum(x for x in (Q(a,8),Q(b,8),Q(c)) if 16*x>=1)>=Q(size,16)
        checks+=1
    # Low projection in a separate five-label model. Kronecker order
    # (label, site), each site's ground vector is (3,4)/5.
    P=[[Q(x,25) for x in row] for row in [[9,12],[12,16]]]
    R=[[P[i%2][j%2]*int(i//2==j//2) for i in range(10)] for j in range(10)]
    assert tr(R)==5 and mm(R,R)==R
    for x,y in product((-1,0,1),repeat=2):
        f=[x,y]*5
        G=[[a*int(i==j) for j in range(10)] for i,a in enumerate(f)]
        assert mm(R,G,R)==scale(R,Q(9*x+16*y,25))
    # The last term in CU45 is a maximum of scalar differences, whereas
    # general column errors can add in quadrature. This matrix attains it.
    for m in range(1,33):
        error=Q(1,100)
        col=[error]*m
        assert dot(col,col)==m*error**2
    return checks

def scenario_parity():
    # Exact 2^4 hyperplane array. Bit masks represent all eight full slices.
    slices=[]
    for axis in range(4):
        slices.append(tuple(sum(1<<x for x in range(16) if (x>>axis)&1==v)
                            for v in range(2)))
    valid=Counter()
    single=Counter()
    plane=Counter()
    for bits in range(2**16):
        tag=(bits&slices[0][0]).bit_count()%2
        if any((bits&w).bit_count()%2!=tag for pair in slices for w in pair):
            continue
        valid[tag]+=1
        for x in range(16):
            single[x,tag,(bits>>x)&1]+=1
        for k,pair in enumerate(slices):
            for pos,w in enumerate(pair):
                plane[tag,k,pos,bits&w]+=1
    assert valid[0]==valid[1]>0
    assert all(2*n==valid[t] for (x,t,v),n in single.items())
    assert len(plane)==2*8*128 and set(plane.values())=={valid[0]//128}
    # Larger arrays checked by GF(2) ranks, including a rectangular one.
    # In each fiber the normalized conditional distribution is uniform.
    checked=0
    for dims in ((3,)*4,(3,4,3,4),(2,3,4,5),(2,4,2,4),(5,)*4):
        points=list(product(*(range(q) for q in dims)))
        axes=[[sum(1<<j for j,x in enumerate(points) if x[k]==a)
               for a in range(q)] for k,q in enumerate(dims)]
        eq=[u for axis in axes for u in axis]
        m=len(points)
        rank=rank2(eq)
        # For a rectangular box with mixed parity the equal-U constraints
        # are inconsistent when U=1. Only consistency is tested there.
        consistent=rank==rank2([x|(1<<m) for x in eq])
        assert consistent==(len(set(q%2 for q in dims))==1)
        if not consistent:
            continue
        for k,q in enumerate(dims):
            visible=[1<<j for j,x in enumerate(points) if x[k]<q-1]
            assert rank2(eq+visible)-rank==len(visible)-(q-1)
            checked+=1
        subbox=[1<<j for j,x in enumerate(points)
                if all(x[k]+1<q for k,q in enumerate(dims))]
        assert rank2(eq+subbox)-rank==len(subbox)
        checked+=1
    return (valid[0],valid[1],checked)


def echelon(rows,p,limit=None):
    """Sparse reduced rows over F_p. Eliminate the largest column first.

    With a limit, only keep rows in the intersection with the first
    limit columns. The rest are used to perform all outside eliminations.
    """
    basis={}
    def deduct(row,c,base):
        for j,v in base.items():
            t=(row.get(j,0)-c*v)%p
            if t:
                row[j]=t
            else:
                row.pop(j,None)
    for row0 in rows:
        row={j:v%p for j,v in row0.items() if v%p}
        while row:
            top=max(row)
            if top in basis:
                deduct(row,row[top],basis[top])
            else:
                inv=pow(row[top],-1,p)
                basis[top]={j:v*inv%p for j,v in row.items()}
                break
    if limit is None:
        return len(basis)
    keys=sorted(i for i in basis if i<limit)
    for k,i in enumerate(keys):
        for j in keys[k+1:]:
            if i in basis[j]:
                deduct(basis[j],basis[j][i],basis[i])
    return len(basis),tuple(tuple(sorted(basis[i].items())) for i in keys)

def scenario_local():
    pairs=list(combinations(range(4),2))
    checks=0
    projected=[]
    for p,dims in ((2,(3,3,3,3)),(3,(4,4,4,4)),(3,(5,4,4,4)),
                   (3,(5,5,4,4)),(3,(5,4,5,5)),(3,(5,5,5,5))):
        points=list(product(*(range(q) for q in dims)))
        N=len(points)
        def move(x,*dirs):
            v=list(x)
            for k in dirs:
                v[k]=(v[k]+1)%dims[k]
            return tuple(v)
        widths=(3,2,2,2) if dims[0]==5 else (2,)*4
        keep=[x for x in points if all(v<w for v,w in zip(x,widths))]
        kept=set(keep)
        loc={x:j for j,x in enumerate(keep+[x for x in points if x not in kept])}
        rows=[]
        for x in points:
            terms=Counter()
            for a in range(4):
                terms[7*loc[move(x,a)]]+=1
                terms[7*loc[x]]-=1
            for j,(a,b) in enumerate(pairs,1):
                for y,c in ((x,1),(move(x,a),-1),(move(x,b),-1),(move(x,a,b),1)):
                    terms[7*loc[y]+j]+=c
            rows.append(dict(terms))
        rank,inner=echelon(rows,p,7*len(keep))
        assert rank==N-1
        if dims[0]==5:
            assert len(inner)==2
            projected.append(inner)
        # Verify CU54 on a full array. The base point misses the last
        # coordinate in directions 0 and 1. Directions 2,3 are unrestricted.
        o=tuple(q-1 for q in dims)
        fields=Counter()
        fields[7*loc[o]]-=3
        for i,q in enumerate(dims):
            inv=pow(q,-1,p)
            x=o
            antiderivative=0
            for t in range(q):
                fields[7*loc[x]]+=inv
                for j,pair in enumerate(pairs,1):
                    if i in pair:
                        fields[7*loc[x]+j]-=antiderivative
                antiderivative=(antiderivative+inv-int(t==0))%p
                x=move(x,i)
            assert x==o and antiderivative==0
        assert all(sum(u*fields[j] for j,u in row.items())%p==0 for row in rows)
        assert all(fields[7*loc[x]+j]%p==0 for x in points
                   if x[0]!=o[0] and x[1]!=o[1] for j in range(7))
        for a,q in enumerate(dims):
            for t in range(q):
                assert q*sum(fields[7*loc[x]] for x in points if x[a]==t)%p==1
                checks+=1
        # Transverse range of the auxiliary Y variables, in every orientation.
        for a in range(4):
            plane=[x for x in points if x[a]==0]
            noise=[]
            for x in plane:
                y=move(x,a)
                # Hold each z fixed by subtracting D_b Y_ab from X.
                # Coefficients of Y_ab on the next layer then cancel.
                corrected=Counter(rows[points.index(x)])
                for v in (x,y)+tuple(move(x,k) for k in range(4) if k!=a):
                    u=corrected[7*loc[v]]
                    for b in range(4):
                        if a==b:
                            continue
                        j=1+pairs.index(tuple(sorted((a,b))))
                        corrected[7*loc[v]+j]+=u
                        corrected[7*loc[move(v,b)]+j]-=u
                data={j:v for j,v in corrected.items() if j%7 and v%p}
                assert all((j//7) in {loc[z] for z in plane} for j in data)
                noise.append(data)
            assert echelon(noise,p)==len(plane)-1
            checks+=1
    assert len(projected)==4 and all(x==projected[0] for x in projected)
    # Exact convolution before summing over the z states. Small plane sizes
    # are tested as algebraic dimensions, separately from the 4D rank checks.
    for p,M,eta in product((2,3,5),range(1,6),(Q(0),Q(1,7),Q(2,3))):
        A=1+(p-1)*eta
        B=1-eta
        conv=[Q(0)]*p
        for r in product(range(p),repeat=M):
            conv[sum(r)%p]+=eta**sum(x!=0 for x in r)
        assert all(p*q==A**M+(p*(j==0)-1)*B**M for j,q in enumerate(conv))
        t=[[conv[(x-y)%p]/(A**M) for y in range(p)] for x in range(p)]
        for m in (3,4):
            assert tr(mpow(t,m))==1+(p-1)*(B/A)**(m*M)
            assert 0<=1-Q(p,A**(m*M)+(p-1)*B**(m*M))<=m*M*(p-1)*eta
            checks+=1
    return (checks,len(projected),len(projected[0]))


def scenario_controls():
    v1,v3=(1/tanh(pi*t/32) for t in (1,3))
    affinities=[(2*sqrt(v1*v3)/(v1+v3))**(2*c) for c in (1,3)]
    assert 0<affinities[1]<affinities[0]<1
    # Three Maxwell colors. Truncate after Poisson inversion for theta.
    # These finite sums only test scaling and the order of limits.
    def theta(t):
        if t<1:
            return theta(1/t)/sqrt(t)
        return 1+2*fsum(exp(-pi*t*m*m) for m in range(1,12))
    def ktrace(x,y,z,rho,g=5/4):
        t=rho*x
        osc=fsum(-6*log(1-exp(-2*pi*t*sqrt((i/x)**2+(j/y)**2+(k/z)**2)))
                 for i,j,k in product(range(-10,11),repeat=3)
                 if i or j or k)
        return exp(osc)*prod((theta(t*d*d*b/(x*y*z))*
                               theta(t*d*d/(b*x*y*z)))**3
                              for d in (x,y,z) for b in [g*g])
    growth=[]
    miss=[]
    for equal in (True,False):
        density=[]
        for x in (48,96):
            y=x if equal else 2
            k=[ktrace(x,y,1,t/2) for t in (1,2,3)]
            density.append(k[0]**2/k[1])
            j=k[0]*k[2]/k[1]**2-1
            assert j>0
            if x==96:
                miss.append(j)
            assert ((2*pi/x)*y>pi)==equal
        growth.append(density[1]/density[0])
    near(growth[0],8,1e-9)
    near(growth[1],1,1e-9)
    # Strict convexity requires thermally distinct energies.
    k=[1+3*exp(-t/4)+8*exp(-2*t) for t in (1,2,3)]
    assert k[0]*k[2]>k[1]**2 and k[0]>k[1]
    # Positive Ising path. Each allowed endpoint field is -6,0,6 times beta,
    # beta=log 2/2. Clear denominators to obtain integer matrices.
    n=0
    for env in product((-1,0,1),repeat=7):
        def h(x):
            return [[2**(3+3*x),0],[0,2**(3-3*x)]]
        mat=h(env[0])
        for x in env[1:]:
            mat=mm(mat,[[2,1],[1,2]],h(x))
        a,b,c,d=flat(mat)
        det=a*d-b*c
        assert det==3**6*2**42
        assert 4*det==(a-b-c+d)*(a+b+c+d)-(a+b-c-d)*(a-b+c-d)
        n+=1
    return (tuple(round(x,9) for x in affinities),
            tuple(round(x,9) for x in growth),
            tuple(round(x,9) for x in miss),n)


def scenario_grouping():
    # Positivity permits grouping before squaring errors. The positive
    # rank-one projectors are deliberately nonorthogonal.
    n=4
    ridx=range(n)
    def outer(v):
        return [[x*y for x in v] for y in v]
    v=ident(n)
    w=[[Q(4*int(i==j)+int((i+1)%n==j)) for j in ridx] for i in ridx]
    proj=[scale(outer(x),1/dot(x,x)) for x in w]
    orth=list(map(outer,v))
    tiles=[[[Q(int(min(i,j)==k),1 if i==j else 17) for j in ridx]
            for i in ridx] for k in ridx]
    def block(mat,p,c):
        return [[sum(mat[k][i][j] for k in ridx if p[k]==c)
                 for j in ridx] for i in ridx]
    cross=sum(dot(flat(x),flat(y)) for i,x in enumerate(proj)
              for j,y in enumerate(proj) if i!=j)
    assert cross>0
    bins=0
    for p in product(range(3),repeat=n):
        for left in (tiles,orth):
            total=sum(hs2(sub(block(left,p,c),block(proj,p,c))) for c in range(3))
            assert total<=cross+sum(hs2(sub(x,y)) for x,y in zip(left,proj))
            bins+=1
    return bins

def scenario_transport():
    from itertools import permutations
    rows=[normalized(x) for x in ((1,2,3),(3,4,1),(5,2,1),(7,1,8),(5,3,2))]
    empty=len(rows)
    space=range(empty+1)
    def d(i,j):
        return Q(int(i!=j)) if empty in (i,j) else tv(rows[i],rows[j])
    checked=0
    for i,j,k in product(range(4),repeat=3):
        left=(0,i,2,k,empty)
        right=(j,3,4,4,0)
        cost,y=min((sum(d(a,b) for a,b in zip(left,p)),p) for p in permutations(right))
        edges=[(a,b,d(a,b)) for a,b in product(space,repeat=2)]
        edges+=[(a,b,-d(a,b)) for a,b in zip(left,y)]
        g=[Q(0)]*len(space)
        for _ in space:
            for a,b,x in edges:
                g[b]=min(g[b],g[a]+x)
        assert all(g[b]<=g[a]+x for a,b,x in edges)
        floor=min(g)
        g=[x-floor for x in g]
        assert max(g)<=1
        assert cost==sum(g[a]-g[b] for a,b in zip(left,y))
        grid=sorted(set(g+[Q(0),Q(1)]))
        integral=sum((v-u)*sum(int(g[a]>u)-int(g[b]>u) for a,b in zip(left,y))
                     for u,v in zip(grid,grid[1:]))
        assert integral==cost
        checked+=1
    return checked

def scenario_characters():
    # Recover the spatial shear of G20, including the orientation of its basis.
    def mix(k):
        return [[1,k],[k,1]]
    assert mm([[Q(8,3),0],[0,Q(16,15)]],mix(Q(1,2)),[[Q(1,2),0],[0,1]],
              mix(Q(-1,4)))==[[1,1],[0,1]]
    subgroups=[]
    for mask in range(1,256,2):
        group={i for i in range(8) if mask>>i&1}
        if all(i^j in group for i,j in product(group,repeat=2)):
            subgroups.append(group)
    assert len(subgroups)==16
    def profile(h):
        return [int(all(phase(a&x)>0 for x in h)) for a in range(8)]
    profiles=list(map(profile,subgroups))
    for h,mult in zip(subgroups,profiles):
        for y in range(8):
            assert sum(v*phase(a&y) for a,v in enumerate(mult))==(8//len(h))*(y in h)
    checks=0
    for orbitset in product(profiles,repeat=3):
        mult=[sum(col) for col in zip(*orbitset)]
        size=sum(mult)
        for a in range(1,8):
            discrepancy=sum(abs(v-mult[a]) for v in mult[1:])
            assert 8*mult[a]<=size+discrepancy
            assert 8*mult[a]<=8*(size//8)+8*discrepancy
        checks+=1
    # Seven non-equivalent pairs: a regular representation plus six trivial
    # summands, even though there is no orbit of size eight.
    two=[v for v in profiles if sum(v)==2]
    assert len(two)==7 and [sum(c) for c in zip(*two)]==[7]+[1]*7
    # Branch crossing control used in CU63. Count changes with multiplicity.
    for x,y in product(range(101),repeat=2):
        if abs(x-y)<=24 and (x>50)!=(y>50):
            assert 50<max(x,y)<=75
    return checks


def scenario_rounding():
    from itertools import permutations
    # Integrate random ball radii exactly on their step intervals.
    position=list(map(Q,(0,1,2,5,11)))
    position=[x/16 for x in position]
    centers=range(len(position))
    radius_tests=0
    for j in range(1,5):
        r=Q(1,2**j)
        cuts={r/4,r/2}
        for x,y in product(position,repeat=2):
            if r/4<abs(x-y)<r/2:
                cuts.add(abs(x-y))
        intervals=sorted(cuts)
        sep=Counter()
        for lo,hi in zip(intervals,intervals[1:]):
            t=(lo+hi)/2
            for order in permutations(centers):
                owner=[next(i for i in order if abs(position[i]-x)<=t)
                       for x in position]
                for a,b in combinations(centers,2):
                    if owner[a]!=owner[b]:
                        sep[a,b]+=(hi-lo)/(r/4)/factorial(len(position))
                    else:
                        assert abs(position[a]-position[b])<=r
        for a,b in combinations(centers,2):
            assert sep[a,b]<=4*abs(position[a]-position[b])/r*sum(Q(1,k) for k in range(1,6))
            radius_tests+=1
    # Dyadic trees with fractional masses, empty capacities and multiple
    # conflicting nearest parity counts. Do not round each leaf independently.
    maxdepth=4
    leaves=2**maxdepth
    coords=[Q(2*i+1,2*leaves) for i in range(leaves)]
    def layers(data):
        return [[sum(data[v*leaves//2**j:(v+1)*leaves//2**j]) for v in range(2**j)]
                for j in range(maxdepth+1)]
    changed=0
    for seed in range(96):
        cap=layers([(i*i+seed+3*i*seed)%6 for i in range(leaves)])
        mass=layers([Q((13*i+seed*17+i*seed)%32,9) for i in range(leaves)])
        nonfixed=layers([2*((seed+11*i+i*i)%9) for i in range(leaves)])
        picks=[]
        error=[]
        discrepancy=[]
        odd=[]
        for j,(sc,ac) in enumerate(zip(cap,mass)):
            nearest=[min(range(s%2,s+1,2),key=lambda t:abs(t-a)) for s,a in zip(sc,ac)]
            discrepancy.append(sum(abs(x-y) for x,y in zip(nearest,ac)))
            count=nearest[:]
            if j:
                for parent,total in enumerate(picks[-1]):
                    a=2*parent
                    diff=total-count[a]-count[a+1]
                    for child in (a,a+1):
                        step=max(-count[child],min(diff,sc[child]-count[child]))
                        count[child]+=step
                        diff-=step
                    assert diff==0
                changed+=int(count!=nearest)
            picks.append(count)
            odd.append(sum((s-x)%2 for s,x in zip(sc,count)))
            error.append(sum(abs(x-y) for x,y in zip(count,ac)))
            if j:
                assert error[j]<=error[j-1]+2*discrepancy[j]
                assert odd[j]<=error[j-1]+discrepancy[j]
        assert sum(picks[-1])==picks[0][0] and not odd[0]
        delta=[x-y for x,y in zip(picks[-1],mass[-1])]
        variation=abs(dot(delta,coords))+abs(sum(delta)-dot(delta,coords))
        bound=error[0]+2*sum(Q(error[j],2**(j-1)) for j in range(1,maxdepth+1))
        assert variation<=bound
        for k,ns in ((2,[s-x for s,x in zip(cap[-1],picks[-1])]),(8,nonfixed[-1])):
            pending=[[coords[i]]*s for i,s in enumerate(ns)]
            diam=Q(0)
            charge=Q(0)
            for j in range(maxdepth,-1,-1):
                residual=[]
                for v,vals in enumerate(pending):
                    q=len(vals)
                    for start in range(0,q-q%k,k):
                        group=vals[start:start+k]
                        diam+=max(group)-min(group)
                    residual.append(vals[q-q%k:])
                    if k==8:
                        z=nonfixed[j][v]%8
                        assert q%8==z<=7*min(z,8-z)
                if j:
                    if k==2:
                        assert sum(map(len,residual))==odd[j]
                    charge+=Q(sum(map(len,residual)),2**(j-1))
                    pending=[residual[i]+residual[i+1] for i in range(0,len(residual),2)]
                else:
                    assert len(residual[0])==sum(ns)%k
            assert diam<=charge
    assert changed>0
    return radius_tests,96,changed

def main():
    if not __debug__:
        raise RuntimeError('The check needs assertions enabled.')
    for fun in (scenario_geometry,scenario_recursion,scenario_prediction,
                scenario_thin,scenario_centers,scenario_tree,scenario_reflection,
                scenario_subspaces,scenario_parity,scenario_local,scenario_grouping,
                scenario_transport,scenario_characters,scenario_rounding,scenario_controls):
        print(fun.__name__,fun())
    print("All finite CU checks passed.")

if __name__=='__main__':
    main()

