"""Exact finite checks for the 4D Maxwell and compact Wilson shell examples."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from random import Random


ZERO = (0, 0, 0, 0)


def add(x, y):
    return tuple(a+b for a,b in zip(x,y))


def sub(x, y):
    return tuple(a-b for a,b in zip(x,y))


def step(x, i, k=1):
    return x[:i]+(x[i]+k,)+x[i+1:]


def dist(x, y=ZERO):
    z = sub(x,y)
    return max(sum(max(a,0) for a in z), sum(max(-a,0) for a in z))


def candidates(centres, chosen, s, initial):
    """Check the fixed order against the true boundary of the covered union."""
    first = [centres[0]] if initial == "empty" else []
    order = first + [x for group in chosen for x in sorted(group)] + centres[len(first):]
    assert len(set(order)) == len(order)
    pins = set()
    for j,z in enumerate(centres):
        if not j:
            possible = [x for x in order if x[3] == 0]
        else:
            possible = [x for x in order if x not in pins and
                        min(dist(x,y) for y in centres[:j]) == s]
        new = set(possible[:possible.index(z)])
        assert new == chosen[j]
        pins.update(new)
        assert z not in pins
        assert min([dist(z, y) for y in centres[:j]] + [s]) == s


def tube(s, D, M=5):
    centres = [(0,-2*j,-2*j,s*j) for j in range(M)]
    arms = [set()]+[{add(z, (k,u,v,-k))
                       for k in range(s+1)
                       for u,v in product((-1,0,1),repeat=2) if (u,v) != (0,0)}
                      for z in centres[1:]]
    candidates(centres,arms,s,"empty")
    z = centres[-1]
    pins = {sub(x,z) for layer in arms for x in layer}
    last = {sub(x,z) for x in arms[-1]}

    def cell(x):
        return tuple(a//D for a in x)

    # Boundary of a signed 3-chain. Faces are encoded by their positive
    # origins and increasing directions. Counter retains negative weights.
    cubes = Counter()
    for k in range(s):
        for t,u,v in product(range(D),range(-D,D),range(-D,D)):
            cubes[((k*D+t,u,v,-k*D),(0,1,2))] += 1
            cubes[(((k+1)*D,u,v,-k*D-t-1),(1,2,3))] -= 1
    assert len(cubes) == 8*s*D**3 and all(abs(w)==1 for w in cubes.values())
    bd = Counter()
    for (x,axes),w in cubes.items():
        for j,i in enumerate(axes):
            face = axes[:j]+axes[j+1:]
            bd[(step(x,i),face)] += (-1)**j*w
            bd[(x,face)] -= (-1)**j*w
    bd = {k:v for k,v in bd.items() if v}
    free = {(x,I):v for (x,I),v in bd.items() if cell(x) not in pins}
    inlet = {((0,u,v,0),(1,2)):-1 for u,v in product(range(D),repeat=2)}
    outlet = {((s*D,u,v,-s*D),(1,2)):1 for u,v in product(range(D),repeat=2)}
    assert free == inlet | outlet
    assert all(dist(cell(x)) == s for x,_ in outlet)
    assert all(cell(x) in last for x,I in bd if (x,I) not in free)
    assert all(abs(w)==1 for w in bd.values())

    # alpha_3 and its exact exterior derivative.
    alpha = {(a,b,0,t) for a,b,t in product(
        range((s+1)*D+1),range(1,2*D+1),range(-s*D,D+1))}
    v = Counter()
    for x in alpha:
        for i in (0,1,3):
            face = tuple(sorted((i,2)))
            sign = 1 if i<2 else -1
            v[(step(x,i,-1),face)] += sign
            v[(x,face)] -= sign
    nonzero = {k:c for k,c in v.items() if c}
    assert all(cell(x) not in pins for x,I in nonzero)
    assert sum(v[k] for k in inlet) == 1
    assert sum(w*v[k] for k,w in bd.items()) == 0
    energy = sum(j*j for j in v.values())
    assert energy <= 24*(s+2)**2*D**3
    assert energy*len(cubes) <= 192*s*(s+2)**2*D**6
    return len(cubes),len(bd),energy


def differential(f,x,I):
    return sum((-1)**k*(f(step(x,i),I[:k]+I[k+1:])-f(x,I[:k]+I[k+1:]))
               for k,i in enumerate(I))


def homotopy(f,x,J):
    value = 0
    for i in range(min(J,default=4)):
        lo,hi = min(0,x[i]), max(0,x[i])
        sign = 1 if x[i]>=0 else -1
        for r in range(lo,hi):
            value += sign*f((0,)*i+(r,)+x[i+1:],(i,)+J)
    return value


def local_extension():
    def u(x,I):
        a,b = I
        return x[a]**2 + x[b]*x[(a+1)%4] - x[(b+2)%4]**3 + 2*a-b

    def du(x,I):
        return differential(u,x,I)

    def phi(x,I):
        return homotopy(u,x,I)

    def remainder(x,I):
        return homotopy(du,x,I)

    for x in product((-2,0,1),repeat=4):
        for I in combinations(range(4),2):
            assert differential(phi,x,I)+remainder(x,I)==u(x,I)
        for I in combinations(range(4),3):
            assert differential(remainder,x,I)==du(x,I)
        assert differential(du,x,(0,1,2,3)) == 0
    for N in (7,8,25,32):
        # m=log 2, gamma=1/2 for the periodic resolvent.
        vals = [(Q(1,2)**j+Q(1,2)**(N-j))/(Q(3,2)*(1-Q(1,2)**N))
                for j in range(N)]
        for j in range(N):
            assert Q(5,2)*vals[j]-vals[j-1]-vals[(j+1)%N] == (j==0)
    print("homotopy, d-squared, four periodic resolvents checked")


def forest(origins):
    parents = {}

    def root(x):
        while x in parents:
            x = parents[x]
        return x

    for x in sorted(origins):
        for i in range(4):
            a,b = root(x),root(step(x,i))
            if a==b:
                return False
            parents[a] = b
    return True


def wilson_arms(s, M=6):
    centres = [(0,0,0,s*j) for j in range(M)]
    arms = [{(k,0,0,0) for k in range(1-s,s) if k}]
    for z in centres[1:]:
        arms.append({step(z,0,-k) for k in range(1,s)} |
                    {add(z,(k,0,0,-k)) for k in range(1,s)})
    candidates(centres,arms,s,"arms")
    pins = set()
    for j,z in enumerate(centres):
        pins.update(arms[j])
        assert forest(pins | {z})
        # Signs in the lists denote orientation. Directions are 1-based.
        if not j:
            path = [1]*s+[2,-1]*s+[-1]*s+[-2]*s+[1]*s
        else:
            path = [1,-4]*s+[-1]*s+[4,-1]*s+[1]*s
        assert len(path)==6*s
        x = z
        for index,signed in enumerate(path):
            y = step(x,abs(signed)-1,1 if signed>0 else -1)
            start = x if signed>0 else y
            if index:
                assert start in pins or dist(start,z)==s
            else:
                assert start==z
            x = y
        assert x==z
    return len(pins)


def triangular_faces(d,N):
    if d==1:
        return {((x,),0) for x in range(N-1)}, {((N-1,),0)}, []
    tree, free, faces = triangular_faces(d-1,N)
    lift = lambda y:(0,)+y
    big_tree = {(lift(y),j+1) for y,j in tree}
    big_free = {(lift(y),j+1) for y,j in free} | {((N-1,)+(0,)*(d-1),0)}
    big_faces = [(lift(y),i+1,j+1) for y,i,j in faces]
    for x in product(range(N),repeat=d):
        if x[0] < N-1:
            big_tree.add((x,0))
            big_faces.extend((x,0,j) for j in range(1,d))
    for y,j in sorted(tree,key=lambda e:sum(e[0])):
        big_faces.append(((N-1,)+y,0,j+1))
    return big_tree,big_free,big_faces


def haar():
    # S3 is noncommutative. Recover every missing positive edge uniquely
    # from the given tree, d remaining edges and ordered plaquette values.
    G = list(permutations(range(3)))
    rng = Random(709)

    def mul(x,y):
        return tuple(x[i] for i in y)

    def inv(x):
        return tuple(x.index(i) for i in range(3))

    def plaq(a,b,c,d):
        return mul(mul(a,b),mul(inv(c),inv(d)))

    for N in (3,4,5):
        for d in range(1,5):
            links = {(x,j):rng.choice(G) for x in product(range(N),repeat=d)
                     for j in range(d)}
            tree, free, faces = triangular_faces(d,N)
            assert len(tree)==N**d-1 and len(free)==d
            assert len(faces)==(d-1)*N**d+1-d
            known = {e:links[e] for e in tree|free}
            for x,i,j in faces:
                y = tuple((a+(k==i))%N for k,a in enumerate(x))
                z = tuple((a+(k==j))%N for k,a in enumerate(x))
                edges = ((x,i),(y,j),(z,i),(x,j))
                target = plaq(*(links[e] for e in edges))
                missing = [e for e in edges if e not in known]
                assert len(missing)==1
                opts = [g for g in G if plaq(*(known.get(e,g) for e in edges))==target]
                assert opts==[links[missing[0]]]
                known[missing[0]] = opts[0]
            assert known == links
    print("triangular Haar elimination verified on 12 tori in S3")


def pair_projection():
    states = list(product((-1,1),repeat=2))
    for t in (Q(1,5),Q(1,2),Q(99,100)):
        for a,w in product(states,repeat=2):
            k = lambda s:(1+s*t*a[0]*w[0])*(1+s*t*a[1]*w[1])
            assert (k(1)+k(-1))/2 == 1+t*t*a[0]*a[1]*w[0]*w[1]
        for mask in (1,2,3):
            def mode(x):
                p = 1
                for j in (0,1):
                    if mask & (1<<j):
                        p *= x[j]
                return p
            for w in states:
                unproj = sum((1+t*a[0]*w[0])*(1+t*a[1]*w[1])*mode(a)
                             for a in states)/4
                assert unproj == t**mask.bit_count()*mode(w)
        assert t**4 < t**2
    print("Z2 two-arm projected variance is t^4")


def rectangle(s, D, M=4):
    centres = [(-j,0,0,s*j) for j in range(M)]
    arms = [{step(z,0,-k) for k in range(1,s)} |
            {add(z,(1,-k,0,0)) for k in range(1,s)} for z in centres]
    candidates(centres,arms,s,"arms")
    pins = set()
    for z,arm in zip(centres,arms):
        pins.update(arm)
        if D==1:
            assert forest(pins | {z})
        # The arms touching the two endpoints stay in disjoint half-spaces.
        left = {x for x in arm if x[0] < z[0]}
        right = arm-left
        assert max(x[0]*D+D for x in left) == z[0]*D
        assert min(x[0]*D for x in right) == z[0]*D+D
        assert all(abs(x[3]-z[3])>=s for x in pins-arm)
        path = ([1]*D+[-2]*(s*D)+[-1]*((s+1)*D)
                +[2]*(s*D)+[1]*(s*D))
        root = tuple(r*D for r in z)
        x = root
        for index,signed in enumerate(path):
            y = step(x,abs(signed)-1,1 if signed>0 else -1)
            initial = x if signed>0 else y
            cell = tuple(t//D for t in initial)
            if index<D:
                assert cell==z
            else:
                assert cell in pins or dist(cell,z)>=s
            x = y
        assert x==root
    return s*(s+1)*D*D


def area_and_trace():
    # Z2 Wilson action on an N by N torus. Each rectangular character
    # has two contributions, from its interior and the complementary area.
    for N in (4,8,13):
        for x in (Q(1,2),Q(99,100)):
            def loop(r,t):
                return (x**(r*t)+x**(N*N-r*t))/(1+x**(N*N))
            for r,t in product(range(1,N),repeat=2):
                assert loop(r,t)**2 <= loop(r,t-1)*loop(r,t+1)
                assert loop(r,t) >= loop(1,1)**(r*t)>0
    # Exact oscillator determinant for cosh(omega)=5/4.
    for N in (4,7,13):
        a = [[Q(5,2) if i==j else -Q(int((i-j)%N in (1,N-1)))
              for j in range(N)] for i in range(N)]
        det = Q(1)
        for j in range(N):
            det *= a[j][j]
            for i in range(j+1,N):
                t = a[i][j]/a[j][j]
                for k in range(j,N):
                    a[i][k] -= t*a[j][k]
        assert det == 2**N*(1-Q(1,2)**N)**2
    print("rectangular positivity and oscillator determinants checked")


if __name__ == "__main__":
    local_extension()
    for s,D in ((6,1),(6,2),(7,3),(9,4)):
        print("Maxwell tube s D, cubes boundary energy",s,D,*tube(s,D))
    print("Wilson forest sizes", [wilson_arms(s) for s in range(3,19)])
    haar()
    pair_projection()
    print("rectangles", [rectangle(s,D) for s,D in ((3,1),(6,2),(11,5))])
    area_and_trace()
