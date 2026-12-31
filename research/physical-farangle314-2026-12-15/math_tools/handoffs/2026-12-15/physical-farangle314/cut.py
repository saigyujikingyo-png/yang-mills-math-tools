"""Independent finite checks of C1-C5. Exact integer and rational arithmetic."""
from fractions import Fraction as Q
from itertools import product
from math import prod, exp, sin, pi, sqrt, lcm, log, ceil


def node(x, p):
    """Periodic class via adjugate coordinates of a two-column period matrix."""
    a, b, c, d = p
    det = a*d - b*c
    return ((d*x[0] - c*x[1]) % det, (a*x[1] - b*x[0]) % det)


def four_tiles(a, b, c, d):
    u, v = a-c, b-d
    p = (a+c, v, u, b+d)
    def f(q, r, s):
        return node((q*a+r, q*b+s), p)
    points = [f(q, i, j) for q in (0,1)
              for lo, hi, bot in ((-c,0,-v),(0,a,0))
              for i in range(lo,hi) for j in range(bot,d)]
    assert len(points) == len(set(points)) == 2*(a*d+b*c)
    for q in (0,1):
        for x in range(a):
            if x < u:
                assert f(q,x,d) == f(1-q,x+c,0)
            else:
                assert f(q,x,d) == f(1-q,x-a,-v)
            assert f(q,x,-1) == f(1-q,x-c,d-1)
        for y in range(d):
            assert f(q,a,y) == f(q,-c,y-v)
        for y in range(-v,0):
            assert f(q,0,y) == f(1-q,-c,y+d)
    return p


def local_tensor(seed):
    """Generate a site tensor with both reflection symmetries and a nontrivial J."""
    table = {}
    for left,right,low,high in product(range(2), repeat=4):
        flip = (seed % 2)
        def value(l,r,b,t):
            index = 8*l+4*r+2*b+t
            return (seed*index**2+11*index+seed**2+23) % 31 - 10
        table[left,right,low,high] = (
            value(left,right,low,high)
            + value(right,left,low^flip,high^flip)
            + value(left^flip,right^flip,high,low)
            + value(right^flip,left^flip,high^flip,low^flip))
    return table


def periodic_tensor(p, site, coords):
    def add(s, leg):
        return node(s,p),leg
    factors = []
    for x,y in coords:
        labels = (add((x-1,y),0),add((x,y),0),add((x,y-1),1),add((x,y),1))
        assert len(set(labels)) == 4
        factors.append((labels,site))
    return factors


def eliminate(factors, internal, boundary=()):
    """Exact binary tensor contraction by eliminating a narrow variable first."""
    factors = list(factors)
    internal = set(internal)
    while internal:
        def score(name):
            return len(set().union(*(set(k) for k,_ in factors if name in k)))
        name = min(internal, key=lambda k: (score(k),k))
        internal.remove(name)
        affected = [(k,w) for k,w in factors if name in k]
        factors = [(k,w) for k,w in factors if name not in k]
        out = tuple(sorted(set().union(*(set(k) for k,_ in affected))-{name}))
        order = out+(name,)
        masks = [tuple(order.index(z) for z in keys) for keys,_ in affected]
        data = {}
        for bits in product((0,1), repeat=len(out)+1):
            data[bits[:-1]] = data.get(bits[:-1],0) + prod(
                item[tuple(bits[j] for j in mask)]
                for mask,(_,item) in zip(masks,affected))
        factors.append((out,data))
    assert all(set(k).issubset(set(boundary)) for k,_ in factors)
    return {bits: prod(w[tuple(bits[boundary.index(z)] for z in k)]
                       for k,w in factors)
            for bits in product((0,1),repeat=len(boundary))}


def periodic_value(p,site,coords):
    factors = periodic_tensor(p,site,coords)
    internal = set().union(*(set(k) for k,_ in factors))
    assert len(internal) == 2*len(coords)
    return eliminate(factors,internal)[()]


def block(width,height,site):
    # Packed boundary coordinates (left,right,bottom,top), each ordered low to high.
    factors = [(((x-1,y,0),(x,y,0),(x,y-1,1),(x,y,1)),site)
               for x in range(width) for y in range(height)]
    boundary = (tuple((x,y,0) for x in (-1,width-1) for y in range(height))
              + tuple((x,y,1) for y in (-1,height-1) for x in range(width)))
    internal = set().union(*(set(k) for k,_ in factors))-set(boundary)
    return eliminate(factors,internal,boundary)


def words(n):
    return list(product((0,1),repeat=n))


def norm4(block, width,height):
    # Squared HS norm of A A^t, hence the fourth power of Schatten-4 norm.
    transpose = width < height
    row = words(2*min(width,height))
    col = words(2*max(width,height))
    def merge(i,j):
        return j+i if transpose else i+j
    return sum(sum(block[merge(i,k)]*block[merge(j,k)] for k in col)**2
               for i in row for j in row)


def pair_matrix(a,b,c,d,site):
    u,v = a-c,b-d
    A,B = block(a,d,site),block(c,b,site)
    def glued(i,j,source,target):
        total = 0
        for k in words(2*d):
            # i is top left and bottom right of A.
            # j is right bottom and left top of B.
            a_idx = k+source[:c]+i[u:]+i[:u]+source[c:]
            b_idx = k[d:]+j[v:]+j[:v]+k[:d]+target[c:]+target[:c]
            total += A[a_idx]*B[b_idx]
        return total
    val = {(i,j,s,t):glued(i,j,s,t)
           for i,j,s,t in product(words(2*u),words(2*v),words(2*c),words(2*c))}
    result = sum(z*val[i[u:]+i[:u],j[v:]+j[:v],t,s] for (i,j,s,t),z in val.items())
    intermediate = sum(z*z for z in val.values())
    na,nb = norm4(A,a,d),norm4(B,c,b)
    assert abs(result) <= intermediate
    assert result**2 <= na*nb
    return result,na,nb,intermediate


def rectangle(w,h,site):
    return periodic_value((w,0,0,h),site,list(product(range(w),range(h))))


def tensor_check():
    count = defects = 0
    for a,b,c,d in ((2,2,1,1),(3,2,1,1),(2,3,1,1),(3,2,2,1),(2,3,1,2)):
        p = four_tiles(a,b,c,d)
        coords = [(q*a+i,q*b+j) for q in (0,1)
                  for lo,hi,bot in ((-c,0,d-b),(0,a,0))
                  for i in range(lo,hi) for j in range(bot,d)]
        for seed in (2,3,7):
            site = local_tensor(seed)
            val = periodic_value(p,site,coords)
            A = rectangle(2*a,2*d,site)
            B = rectangle(2*c,2*b,site)
            choice = pair_matrix(a,b,c,d,site)
            assert choice[:3] == (val,A,B)
            if choice[3]**2 > A*B:
                defects += 1
            assert val*val <= A*B
            count += 1
    assert defects > 0
    return count, defects


def geometry():
    count = 0
    for j,d,r in product(range(12,65,2),range(1,20),(-1,0,1)):
        delta=Q(d,160)
        q,w=j+delta,r*delta
        # Use s as unit. Short displacement h and second-column shift t.
        h=w/q
        t=w-delta
        R=(q*q-w*w)/q
        Y=(q-w)+j*h
        assert -(q-w)+j == t and Y == R+t*h
        assert Y-t*h == R
        if r == -1:
            assert t*h>0 and 1>abs(t) and Y>abs(h)
            assert ((1+t)*(Y-h)+(1-t)*(Y+h))/2 == R
        if r == 1:
            assert t==0 and h/R==delta/(q*q-delta*delta)
        count+=1
    return count


def scalar_comparison():
    """C6, exact modular phases and sampled area comparisons with floating sine."""
    average_count = phase_count = 0
    eta = 1e-6
    def sinc(u):
        return sin(pi*u)/(pi*u) if u else 1.
    for j in (32,48,64):
        K = 2**(4*j)*lcm(*range(1,2*j+1))
        H = ceil(exp(j))
        lam = (2*log(K)-log(eta*j**6))/j-1
        assert 2 < lam < 10
        extent = j//8
        for sign in (-1,1):
            for scale in (Q(1,8),Q(1,50),Q(1,200),
                          Q(j*j,8*K),Q(j*j,40*K),Q(4*j*j,3*K)):
                delta = sign*scale
                q = j+delta
                prob = 2*exp(-lam*float(q))/(H+exp(float(q))+2*exp(-lam*float(q)))
                assert .1*eta < prob*K*K/j**6 < 10*eta
                D = {}
                for r in range(-extent,extent+1):
                    w = r + delta
                    phase = K*w/(q*q-w*w)
                    reduced = K*delta/((j+r)*(j+r+2*delta))
                    assert (phase-reduced).denominator == 1
                    D[r] = 2*sin(pi*float(reduced%1))**2
                    phase_count += 1
                def energy(w):
                    return sum(x*sinc(float(w-r-delta))**2 for r,x in D.items())
                E0 = energy(0)
                for w in [Q(x,16) for x in range(-2*extent*4,2*extent*4+1)]+[
                         x*delta for x in (-4,-2,-1,Q(-1,2),0,Q(1,2),1,2,4)]:
                    z = w-delta
                    hv = w/q
                    rv = q*(1-hv*hv)
                    gamma = 2*float(hv)/(float(rv)+sqrt(float(rv*rv+4*hv*hv)))
                    E = energy(w)
                    correction = (E0*float(z/(-delta))*sinc(float(z))**4
                                  *sinc(float(z)-gamma)**2/sinc(float(delta))**6)
                    for r in range(-extent,extent+1):
                        tv = z-r
                        if abs(tv)>=1 or tv*hv<=0:
                            continue
                        gap = (tv*(rv+tv*hv)-hv)/(1-hv*hv)
                        assert prob*(correction-E)<=.01*float(gap)**2
                        average_count+=1
    return phase_count,average_count


if __name__ == '__main__':
    tiled = sum(bool(four_tiles(a,b,c,d))
                for a,b in product(range(2,15),repeat=2)
                for c in range(1,a) for d in range(1,b))
    print('tilings, C4 changes',tiled,geometry())
    print('direct binary networks, losses from one order',tensor_check())
    print('C6 phases, scalar inequalities',scalar_comparison())
