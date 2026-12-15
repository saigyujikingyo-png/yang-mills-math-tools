"""Finite algebra and independent spin checks for RF1--RF28, standard library only."""

from itertools import product
from math import exp, fsum, gcd, isclose, prod, sqrt


def close(a, b, tol=2e-10):
    assert isclose(a, b, abs_tol=tol, rel_tol=tol), (a, b)


def four_points():
    start = (0, 1, 2, 3)
    moves = ((0, 1), (2, 3), (0, 2), (1, 3))
    dist, queue = {start: 0}, [start]
    for word in queue:
        for i, j in moves:
            dst = list(word)
            dst[i], dst[j] = dst[j], dst[i]
            dst = tuple(dst)
            if dst not in dist:
                dist[dst] = dist[word] + 1
                queue.append(dst)
    assert len(queue) == 24 and max(dist.values()) == 4
    return queue


def site(t, x):
    return (t % 4)*2 + (x % 2)


D0 = tuple(site(t, t) for t in range(4))
D1 = tuple(site(t, 1-t) for t in range(4))
ORDERS = tuple(product((0, 1), repeat=2))
WORDS = tuple(product((0, 1), repeat=4))
INDEX = {w: i for i, w in enumerate(WORDS)}


def check_geometry():
    """Use actual periods. Slot arguments a,b,c,d correspond to indices 0,1,2,3."""
    assert (D0, D1) == ((0, 3, 4, 7), (1, 2, 5, 6))
    for i in range(8):
        t, x = divmod(i, 2)
        assert (x-t) % 2 == (i in D1)
    # Period lattice in unscaled tau,v. A full tangential cycle has v=64.
    assert (-32 + 2*16, 32 + 2*16) == (0, 64)
    assert 4*16 == 64 and (2*16) % 64
    epochs = ((0, 2, 1, 3), (0, 1, 2, 3))
    blocks = []
    for p, q in ORDERS:
        first = epochs[p]
        second = epochs[q][2:] + epochs[q][:2]
        eight = first + second
        d0, d1 = [tuple(eight[i] for i in d) for d in (D0, D1)]
        assert sorted(d0) == sorted(d1) == [0,1,2,3]
        # Preserve both reflection flags. Within each changed pair they agree.
        flags = tuple((i//2 >= 2, i in D1) for i in range(8))
        assert flags[D0[2]] == flags[D0[3]] == (True, False)
        assert flags[D1[0]] == flags[D1[1]] == (False, True)
        blocks.append((d0, d1))
    assert blocks[0][0] == blocks[2][0] and blocks[1][0] == blocks[3][0]
    assert blocks[0][1] == blocks[1][1] and blocks[2][1] == blocks[3][1]
    assert blocks[0][0] == (0,3,1,2) and blocks[1][0] == (0,3,2,1)
    assert blocks[0][1] == (2,1,3,0) and blocks[2][1] == (1,2,3,0)
    for d in (D0, D1):
        # Uniformly translate the x layer at odd row times by -1.
        aligned = tuple(site(i//2-(i//2 % 2), i%2) for i in d)
        assert sorted(aligned) == [0,1,4,5]
    perms = four_points()
    pairs = set()
    for a, b in product(perms,repeat=2):
        left, right = tuple(D0[i] for i in a), tuple(D1[i] for i in b)
        pairs.add((left,right))
    assert len(pairs) == 24**2
    return blocks


def take(x, where):
    return tuple(x[i] for i in where)


def bond(a, b, r):
    """Bond k=M M^T where M has diagonal r and off-diagonal 1."""
    return r*r+1 if a==b else 2*r


def half(a, b, r):
    return r if a==b else 1


def field_direct(rt, rx, ry):
    """Brute-force every visible configuration on a 4 x 2 x 2 periodic lattice."""
    states = list(product((0,1), repeat=8))
    intra = []
    for u in states:
        intra.append(prod(bond(u[i], u[site(i//2+1, i%2)], rt)
                          *bond(u[i], u[i ^ 1], rx) for i in range(8)))
    total = 0
    raw = [[0]*16 for _ in WORDS]
    after = [[0]*16 for _ in WORDS]
    diag = [(INDEX[take(u,D0)], INDEX[take(u,D1)]) for u in states]
    cross = [(ry*ry+1)**(2*(8-i))*(2*ry)**(2*i) for i in range(9)]
    for i, j in product(range(256), repeat=2):
        w = intra[i]*intra[j]*cross[(i^j).bit_count()]
        total += w
        a, b = diag[i]
        raw[a][b] += w
        after[a][diag[j][1]] += w
    assert sum(map(sum,raw)) == sum(map(sum,after)) == total
    return states, intra, total, raw, after


def time_moments(rt, rx, ry):
    """Condition on two hidden t-midwalls and independently sum each half."""
    # A visible t face has order (x0,y0), (x1,y0), (x0,y1), (x1,y1).
    intra = [prod(bond(u[i],u[i^1],rx)*bond(u[i],u[i^2],ry)
                  for i in range(4)) for u in WORDS]
    touch = [[prod(half(x,y,rt) for x,y in zip(u,v)) for v in WORDS] for u in WORDS]
    step = [[prod(bond(x,y,rt) for x,y in zip(u,v)) for v in WORDS] for u in WORDS]
    total = 0
    moments = [[0]*4 for _ in WORDS]
    marginal_square = [0]*4
    for left,right in product(range(16), repeat=2):
        P = [0]*16
        for i,j in product(range(16), repeat=2):
            w = intra[i]*intra[j]*touch[left][i]*step[i][j]*touch[right][j]
            P[INDEX[WORDS[i][:2]+WORDS[j][:2]]] += w
        total += sum(P)**2
        diff = [0]*4
        for s, (a,b,c,d) in enumerate(WORDS):
            p, q = P[INDEX[a,c,b,d]], P[INDEX[a,b,c,d]]
            for i,v in enumerate((p*p,p*q,q*p,q*q)):
                moments[s][i] += v
            diff[2*a+c] += p-q
        for j, v in enumerate(diff):
            marginal_square[j] += v*v
    return total, moments, marginal_square


def y_moments(states, intra, ry):
    """Condition on two y-midwalls. Merge each pair of wall bits by its sum."""
    total = 0
    joint = [[0]*16 for _ in WORDS]
    diag = [(INDEX[take(u,D0)], INDEX[take(u,D1)]) for u in states]
    grid = [[INDEX[take(u, (0,4,site(s,1),site(s+2,1)))]
             for s in range(4)] for u in states]
    # X[s,word] and Y[s,word] hold squared norms and shifted cross moments.
    X = [[0]*16 for _ in range(4)]
    Y = [[[0]*16 for _ in range(4)] for _ in range(4)]
    diffs = [[[0]*16 for _ in range(4)] for _ in range(4)]
    for walls in product(range(3), repeat=8):
        multiplicity = 1 << walls.count(1)
        one = [1]
        for v in walls:
            a, b = ry**(2-v), ry**v
            one = [w*f for w in one for f in (a,b)]
        p, q = [0]*16, [0]*16
        g = [[0]*16 for _ in range(4)]
        for j,weight in enumerate(one):
            z = weight*intra[j]
            i0,i1 = diag[j]
            p[i0] += z
            q[i1] += z
            for s in range(4):
                g[s][grid[j][s]] += z
        assert sum(p) == sum(q)
        total += multiplicity*sum(p)**2
        for i in range(16):
            for j in range(16):
                joint[i][j] += multiplicity*p[i]*q[j]
            for s in range(4):
                X[s][i] += multiplicity*g[s][i]**2
                for r in range(4):
                    lo,hi = g[(s-r)%4][i], g[(s+r)%4][i]
                    Y[s][r][i] += multiplicity*lo*hi
                    diffs[s][r][i] += multiplicity*(lo-hi)**2
    for s,r,i in product(range(4),range(4),range(16)):
        assert X[(s-r)%4][i]+X[(s+r)%4][i]-2*Y[s][r][i] == diffs[s][r][i]
        vals = sorted(arr[i] for arr in X)
        target = vals[2]
        plus, minus = max(0,X[s][i]-target), max(0,target-X[s][i])
        di = lambda a,h: max(0, 2*X[a%4][i]-X[(a-h)%4][i]-X[(a+h)%4][i])
        assert sqrt(plus) <= sqrt(2)*sum(sqrt(di(s,h)) for h in range(4))/4 + 1e-7
        assert sqrt(minus) <= sum(sqrt(di(s+h,h)) + sqrt(max(0, X[(s+2*h)%4][i]-target))
                                  for h in range(4)) + 1e-7
    return total,joint


def check_field(rt,rx,ry,blocks):
    states,intra,Z,raw,after = field_direct(rt,rx,ry)
    z1,moments,marginal = time_moments(rt,rx,ry)
    z2,joint = y_moments(states,intra,ry)
    assert Z == z1 == z2 and after == joint
    lhs = rhs = 0.0
    for i,a in enumerate(WORDS):
        cells = [(INDEX[take(a,u)],INDEX[take(a,v)]) for u,v in blocks]
        before = [raw[j][k] for j,k in cells]
        shifted = [after[j][k] for j,k in cells]
        assert before == moments[i]
        A,B,C,D = before
        assert B==C and A-B-C+D >= 0
        cost = sqrt((A-B-C+D)/Z)
        lhs += cost
        after_diff = sum(x*s for x,s in zip(shifted,(1,-1,-1,1)))
        rhs += sqrt(abs(after_diff)/Z) + sum(sqrt(abs(x-y)/Z) for x,y in zip(before,shifted))
    assert fsum(sqrt(v/Z) for v in marginal) <= lhs+1e-10
    assert lhs <= rhs + 1e-10
    return lhs


def check_twisted_thin():
    """RF2--RF4 with a fourth-order spatial twist. No opening of the seam."""
    group = list(product(range(4),range(3)))
    n = len(group)
    J = [(i+3)%n for i in range(n)]  # advance the first component
    T = [3*(i//3)+(i+1)%3 for i in range(n)]
    for i in range(n):
        assert J[J[J[J[i]]]] == i and J[J[i]] != i and J[T[i]]==T[J[i]]
    total = 0
    for u,v in product((0.25,0.7,0.9),(0.1,0.3,0.8)):
        W = [[(u*(a==b)+(1-u)/4)*(v*(c==d)+(1-v)/3)
              for b,d in group] for a,c in group]
        Z = sum(W[i][j]*W[j][J[i]] for i,j in product(range(n),repeat=2))
        close(Z,(1-u*u)*(1+2*v*v))
        # W is a single seam. Each row norm uses the two factors W^(1/2).
        heat_diag = (1+3*u)*(1+2*v)/n
        nonzero = (1+3*u)*(2*v)/n
        # Two seams. The Hilbert--Schmidt norm on each end is the geometric
        # mean of the full and the nontrivial momentum diagonal.
        charge = 4*(n*sqrt(heat_diag*nonzero))**2/Z
        for shift in range(n):
            change = []
            for i in range(n):
                j = (i+shift)%n
                change.append((W[i][j]*W[j][J[i]] - W[i][T[j]]*W[T[j]][J[i]])/Z)
            assert sum(sqrt(abs(x)) for x in change)**2 <= charge + 1e-12
            total += n
    return total


def dot(a,b):
    return fsum(x*y for x,y in zip(a,b))


def mv(a,x):
    return [dot(r,x) for r in a]


def check_overlap(n,top,c,g,s):
    """RF20--RF28 in a positive continuous-time transfer with a rare orbit."""
    # n-2 fixed states and two exchanged states. Nonuniform leading vector.
    v = [1/sqrt(2*(n-2))]*(n-2) + [0.5,0.5]
    close(dot(v,v),1)
    flip = list(range(n-2))+[n-1,n-2]
    P = [[v[i]*v[j] for j in range(n)] for i in range(n)]
    N = [[((i==j)-(i==flip[j]))/2 for j in range(n)] for i in range(n)]

    def transfer(t):
        lam, mu = exp(top*t), exp(-c*t)
        return [[mu*(i==j) + (lam-mu)*P[i][j] for j in range(n)] for i in range(n)]

    def vectors(t):
        H = transfer(t)
        nonzero = [exp(-c*t)*N[i][i] for i in range(n)]
        return ([sqrt((H[i][i]-nonzero[i])/n) for i in range(n)],
                [sqrt(x) for x in nonzero])

    def tr(t):
        return exp(top*t)+(n-1)*exp(-c*t)

    f,h = vectors(g)
    k = transfer(s)
    e0, eta = dot(f,h), dot(f,mv(k,h))
    kf,kh = mv(k,f),mv(k,h)
    energy_f = dot(f,f)-exp(-top*s)*dot(f,kf)
    energy_h = dot(h,h)-exp(-top*s)*dot(h,kh)
    assert energy_f >= -1e-12 and energy_h >= -1e-12
    assert energy_f <= s*(top+c)*(n-2)*exp(-c*g)/n + 1e-12
    assert energy_h <= s*(top+c)*exp(-c*g) + 1e-12
    assert abs(e0-exp(-top*s)*eta)**2 <= energy_f*energy_h + 1e-12

    # Direct endpoint integration in RF21 when the report is the two ends.
    outer = sum(sqrt(transfer_g_i)*dot(row,h)
                for transfer_g_i,row in zip([r[i] for i,r in enumerate(transfer(g))],k))
    assert outer <= sqrt(n)*eta + dot(h,kh) + 1e-12

    # RF25--RF26 from actual endpoint pair law, including the identity twist.
    W = transfer(g/2)
    Z = tr(g)
    J = [[x*x/Z for x in row] for row in W]
    pi = [fsum(row) for row in J]
    close(sum(pi),1)
    R = [(1-sum(sqrt(J[i][j]*J[i][flip[j]]) for j in range(n))/pi[i])/2
         for i in range(n)]
    R = [max(0,x) if x > 1e-14 else 0.0 for x in R]
    for i in range(n):
        close(R[i], h[i]**2/(pi[i]*Z))
    a = n*fsum(sqrt(J[i][j]*pi[i]*pi[j]*(1-R[i])*R[j])
               for i,j in product(range(n),repeat=2))
    close(dot(f,mv(W,h)), (Z/n)**1.5*a)

    # RF28, including the finite-rank error without asymptotic notation.
    fshift, _ = vectors(g+2*s)
    assert all(x >= y-1e-12 for x,y in zip(kf,fshift))
    rms = sqrt(sum((x-y)**2 for x,y in zip(fshift,f)))
    bound2 = ((exp(top*g/2)*(exp(top*s)-1))**2 +
              (n-2)*(exp(-c*g/2)*(exp(-c*s)-1))**2)/n
    assert rms*rms <= bound2+1e-12
    for r in (0,0.1,1.0):
        y = mv(transfer(r),h)
        assert dot(f,mv(transfer(r+s),h))+1e-12 >= dot(f,y)-rms*sqrt(dot(y,y))


def check_tube_orientation():
    """All asymmetric binary marks on both faces, with distinct orientation flags."""
    tests = 0
    for marks in product((0,1), repeat=8):
        def theta(a, y, t):
            # An explicit nonsymmetric local score. In the paired slot the
            # function moves with the letter; orientation is fixed by the row.
            return 1 + (2+3*y+5*t)*a + 7*y*t
        for a,b,c,d in WORDS:
            weights = []
            for i,j in ORDERS:
                word0 = (a,d,c,b) if j else (a,d,b,c)
                word1 = (b,c,d,a) if i else (c,b,d,a)
                left = prod(theta(x ^ marks[k],0,int(k>=2)) for k,x in enumerate(word0))
                right = prod(theta(x ^ marks[k+4],1,int(k>=2)) for k,x in enumerate(word1))
                weights.append((left,right))
            A,B,C,D = weights
            assert A[0]==C[0] and B[0]==D[0] and A[1]==B[1] and C[1]==D[1]
            assert sum(x*y*sg for (x,y),sg in zip(weights,(1,-1,-1,1))) == (
                (A[0]-B[0])*(A[1]-C[1]))
            tests += 1
    return tests


def check_reverse_coordinates():
    """RF31 plus RF37. Work in grid units of A/4 for the latter."""
    assert tuple((2*t) % 128 for t in (0,40,24)) == (0,80,48)
    assert tuple((2*t+8) % 128 for t in (40,0,16)) == (88,8,40)
    assert tuple((v-88) % 128 for v in (88,8,40)) == (0,48,80)
    tested = 0
    for k in range(1,65):
        W,T = 4*k, 4*(8*k+1)
        C = -(12*k+2)
        s = T+2*C
        assert gcd(W,T)==4 and s==8*k
        assert C//2 < 0 < s < (C+T)//2
        assert (C+T)//2 < 16*k < (C+2*T)//2
        # The normal pure step from D0 to D1 is (-1,1).
        align = [C+1+r*T for r in range(k) if (C+1+r*T+1) % W == 0]
        assert len(align)==1
        for j in range(k):
            d = 2*(2*j+1)
            first = [(t%T,d%W) for t in (C,C-s)]
            second = [(t%T,d%W) for t in (-C,s-C)]
            assert first == second[::-1] and first[0]!=first[1]
            for t,x in first:
                assert (x-t)%4 == 0
                assert sum((t+r*T-x)%W==0 for r in range(k))==1
            assert (d-s)%4 == (-C)%4 == d%4 == 2
            tested += 1
    return tested


def integer_product(a,b):
    columns = list(zip(*b))
    return [[sum(x*y for x,y in zip(row,col)) for col in columns] for row in a]


def open_chain(step, restrictions):
    n = len(step)
    out = [[int(i==j) for j in range(n)] for i in range(n)]
    for allowed in restrictions:
        if allowed is not None:
            out = [[z*flag for z,flag in zip(row,allowed)] for row in out]
        out = integer_product(out,step)
    return out


def closed_chain(step, restrictions):
    tab = open_chain(step,restrictions)
    return sum(tab[i][i] for i in range(len(step)))


def check_reverse_spins(weight):
    """Actual t=16,x=4 periodic Ising model. Integer versions of RF30--RF34.

    Each neighboring equal pair contributes 'weight', different pairs 1.
    The physical origin is a factor four coarser than the main 64 x 16 box.
    The untwisted slant torus has (tau,v) periods (4,0),(0,32).
    """
    def interaction(a,b):
        return weight if a==b else 1

    diag = [weight**(sum(s[i]==s[(i+1)%4] for i in range(4))//2) for s in WORDS]
    W = [[diag[i]*diag[j]*prod(interaction(x,y) for x,y in zip(a,b))
          for j,b in enumerate(WORDS)] for i,a in enumerate(WORDS)]
    Z = closed_chain(W,[None]*16)
    # For tau the two locations 0,2 of an even v level are linked to both
    # locations 1,3 of the next odd v level and conversely.
    slant = [[prod(interaction(a,b) for a in u for b in v)
              for v in ORDERS] for u in ORDERS]
    clean = closed_chain(slant,[None]*32)
    assert clean > 0 and Z > 0

    def mask(states, fixed):
        return [int(all(w[i]==a for i,a in fixed)) for w in states]

    differences = 0
    for a,c in ORDERS:
        first = []
        for t in (0,4):
            r = [None]*8
            # Open interval between the two walls at -3 and 5.
            r[3] = mask(WORDS,[(0,a),(2,c)] if t==0 else [(0,a)])
            if t:
                r[3+t] = mask(WORDS,[(2,c)])
            first.append(open_chain(W,r))
        B,H = [],[]
        for i,j in ORDERS:
            req = [[] for _ in range(16)]
            req[0].append((0,a))
            req[10].append((0,a))
            req[4*i].append((2,c))
            req[10-4*j].append((2,c))
            value = closed_chain(W,[mask(WORDS,u) if u else None for u in req])
            direct = sum(x*y for r,s in zip(first[i],first[j]) for x,y in zip(r,s))
            assert value == direct
            B.append(value)
            # Same normal-coordinate origin on the untwisted diagonal.
            req = [[] for _ in range(32)]
            req[0] = [(0,a),(1,a)]
            req[(20,12)[i]].append((0,c))
            req[(20,12)[j]].append((1,c))
            H.append(closed_chain(slant,[mask(ORDERS,u) if u else None for u in req]))
        assert H[1] == H[2] and H[0]*H[3] >= H[1]**2
        assert B[1] == B[2] and B[0]*B[3] >= B[1]**2
        pos = B[0]-B[1]-B[2]+B[3]
        neg = H[0]-H[1]-H[2]+H[3]
        assert pos>=0 and neg>=0
        errors = [B[2*i+j]-H[2*j+1-i] for i,j in ORDERS]
        assert pos+neg == errors[0]-errors[1]-errors[2]+errors[3]
        assert pos+neg <= sum(abs(z) for z in errors)
        differences += pos + neg
    if weight>1:
        assert differences>0
    return differences/Z


def check_rotations():
    """Exact fourth-root Fourier signs and the orientation maps in RF39--RF41."""
    omega = 1j
    T = lambda t,x: (-t,x)
    S = lambda t,x: (x,t)

    def Q(k, pair):
        for _ in range(k%4):
            pair = S(*T(*pair))
        return pair

    tests = 0
    for p in product(range(-2,3),repeat=2):
        for k in range(4):
            assert S(*T(*Q(k,p))) == Q(k+1,p)
            assert S(*Q(k,p)) == T(*Q(k-1,p))
    # Use nonconstant real matrices. The shifted Hilbert product is checked
    # as a Gaussian integer identity, with the normalization omitted.
    grid = list(product(range(4),repeat=2))
    for trial in range(7):
        Y = {(i,j): ((13*i+trial*j+i*j)%11, (i*i*j+trial-i)%13) for i,j in grid}
        D = {(i,j): (trial*i+i*i-j**3)%19 for i,j in grid}
        for r,s in grid:
            first, second = 0j,0j
            for i,j,k,l in product(range(4), repeat=4):
                phase = omega**((r*(i-k)+s*(l-j))%4)
                first += phase*D[i,l]*D[k,j]
                second += phase*dot(Y[i,j],Y[(k+1)%4,(l-1)%4])
            dhat = sum(omega**((r*i+s*j)%4)*D[i,j] for i,j in grid)
            yhat = [sum(omega**((r*i-s*j)%4)*Y[i,j][a] for i,j in grid)
                    for a in range(2)]
            assert first == dhat*dhat.conjugate()
            assert second == omega**((r+s)%4)*sum(v*v.conjugate() for v in yhat)
            assert ((omega**((r+s)%4)).real < 0) == (1+omega**((-r-s)%4)==0)
            tests += 1
    return tests


def run():
    blocks = check_geometry()
    print("RF2-RF4 matched twisted cells:",check_twisted_thin())
    print("RF9-RF12 ordered pairs of corner permutations:",len(four_points())**2)
    for rt,rx,ry in ((2,3,2),(3,2,4),(2,2,5)):
        rms = check_field(rt,rx,ry,blocks)
        print(f"RF6-RF14, RF23-RF24 spin model {(rt,rx,ry)}, 65536 fields, profile={rms:.9f}")
    print("RF23-RF24 asymmetric marked slots:",check_tube_orientation())
    trials = 0
    for args in product((4,8,16),(0,0.4,1.2),(0.3,2.0),(0.5,1.0,2.0),(0,0.01,0.4,1)):
        check_overlap(*args)
        trials += 1
    print("RF20-RF28 positive transfer tests:",trials)
    print('RF31, RF37 even-denominator placements:', check_reverse_coordinates())
    for w in (1,2,3,5):
        print(f'RF30-RF34 exact ordinary and slant Ising weight={w}: joint cost={check_reverse_spins(w):.12g}')
    print("RF39-RF41 rotation and phase tests:", check_rotations())


if __name__ == "__main__":
    run()
