"""Independent rational polytope check for the two branches of U1 and log variants."""
from fractions import Fraction as F
from itertools import combinations, product

L, C, U = F(1,18), F(11,62), F(9,34)
HALF = F(1,2)
AM = F(3,25)


def scales(lam, n, square, log):
    th = (2-5*lam)/23 if square else (1-lam)/17
    top = F(1,17) if square else L+(lam-L)/48
    w = (n-th)/8 if not log else F(0)
    z = HALF-4*n+3*w
    a = AM if square else 3*th-(lam-L+n-th)/4
    h1, h2 = (n+2*z)/3+w, n+2*z-2*lam+w
    return th, top, w, z, a, h1, h2


def vertices(square, log):
    """Intersect exact lines in (second-period exponent, shortest exponent).
    Include cuts not used by the active maximum, so enumeration can overcount.
    """
    def residuals(l, n):
        t, top, _, z, a, ha, hb = scales(l,n,square,log)
        bounds = [l-(C if square else L), (U if square else C)-l, n-t, top-n]
        cuts = [a-l]
        if square:
            cuts += [ha-hb,ha-l,hb-l]
        else:
            # p_r=p here, B and J can be bounded with r and r^3.
            cuts += [l-z]
        return bounds+cuts
    rhs = residuals(F(0),F(0))
    lines = [(x-c, y-c, c) for x,y,c in zip(residuals(F(1),F(0)),
                                              residuals(F(0),F(1)),rhs)]
    out = set()
    for (a,b,c), (d,e,f) in combinations(lines,2):
        det = a*e-b*d
        if det:
            x,y = (b*f-e*c)/det, (c*d-a*f)/det
            if min(residuals(x,y)[:4]) >= 0:
                out.add((x,y))
    return sorted(out)


def bounds(l, n, square, log, diagonal=False):
    th,top,w,z,a,ha,hb = scales(l,n,square,log)
    if diagonal:
        assert not square and log and l == n
        a = F(1,4)-3*n/2
    h = max(ha,hb) if square else z+w
    p = min(h,l)
    gap = h-(n+p)/2
    k = -HALF+gap+w/20
    d = -HALF+gap+6*w/20
    # v in [n p_r^2 r, n r^3]. v J = H r^4 is an identity.
    vlo,vhi = n+2*p+h,n+3*h
    B = F(0) if square else h
    J = 4*h-vlo
    # Projection costs from scalar factors in the integration by parts.
    q = a-n
    mult = q+2*max(F(0),a-l)
    t = -2*a+mult/2
    div0 = -n if square else 2*a-3*n
    div1 = -2*n if square else a-3*n
    avg = 0 if square else q
    delta = a-z
    eps = -HALF
    out = {
        'order': [n-a, a-h, a-z, h-F(1,3), n-F(1,7)],
        'gauge': [h+k, h+d, 2*h+B-1, h+B/2-HALF],
        'interior': [k-d],
        'upper': [J-1, 2*d+B+4*h-1],
        'lower': [vhi-1, J-1, 2*h-1],
        'actual-angle': [z+d, z+k],
        'E7': [eps+2*a-t, eps+a-t, eps-t],
        'E9': [div1,eps+div0,eps+div0+a],
        'E14': [-2*n, -3*n] + ([] if square else [a-3*n]),
        'E17-angle': [eps*(-1)-z-4*n],
        'E18': [delta,eps+a],
        'E19': [avg+b for b in (-2*n, eps+2*a, eps+3*n/2, eps+q+n)],
        'E20': [t, eps+2*a, 2*eps+4*a, eps+div0, eps+div1],
        'E21': [a+t,eps+3*a,2*eps+5*a,eps+a,avg+delta,eps+q+a,eps+q+2*a],
        'E23': [eps+3*a,div1,eps],
        'E24': [t+a,t+eps+3*a,t-a,t-a+div0,q-a,mult-z-4*a-eps],
        'smooth pair': [2*t-a-eps],
        'E25': [a-5*n, a+eps],
    }
    if square:
        out['heat'] = [4*n-1, 2*n-2, vhi-2-2*n, h-n-2*p, a-l]
        out['pressure'] = [2*n+2*z-vlo]
    else:
        out['heat'] = [4*h-1-z,4*h-2*z-2,l-h]
        out['pressure'] = [z-h]
        assert n<=l and l<=h
    return out, w


def verify(square, log):
    corners = vertices(square,log)
    assert {l for l,_ in corners} >= ({C,U} if square else {L,C})
    active = {}
    terms = 0
    for l,n in corners:
        data,w = bounds(l,n,square,log)
        terms = sum(map(len,data.values()))
        for tag,values in data.items():
            for v in values:
                assert isinstance(v,F)
                margin = w if tag.startswith('E') or tag=='smooth pair' else w/20
                assert v <= -margin,(l,n,tag,v,w)
                if v == 0:
                    active.setdefault(tag,set()).add((l,n))
    if log:
        # Only these terms receive a separate logarithmic calculation.
        allowed = {'interior','gauge','actual-angle','pressure','E17-angle'}
        other = {tag:points for tag,points in active.items() if tag not in allowed}
        if square:
            assert not other, other
        else:
            assert all(points == {(L,L)} for points in other.values()),other
        print('  beta-neutral throughout or at other vertices:',
              sorted(set(active)&allowed))
        if other:
            print('  additional at (1/18,1/18):',sorted(other))
    return len(corners),terms


def logpowers():
    # First branch uses H^7. The second has three simultaneous budgets.
    assert (1-L)/17==L
    assert (1-C)/17==(2-5*C)/23==F(3,62)
    assert (2-5*U)/23==F(1,34)
    for l in (C,U):
        th = (2-5*l)/23
        ratios = (1-34*th, 2-23*th-5*l, 3-29*th-9*l)
        assert max(ratios)==0
        rho = max(F(g,b) for g,b,c in zip((10,5,7),(34,23,29),ratios) if c==0)
        assert rho == (F(7,29) if l==C else F(5,17))
    assert 29*F(3,62)+9*C==3 and 34*F(3,62)>1
    assert F(5,23)<F(7,29) and F(5,23)<F(5,17)
    # Log variant at L. Multiplicities are evaluated with actual n, Q=R/n.
    critical = {'gauge': {0,1}, 'interior': {0}, 'actual-angle': {0,1},
                'pressure': {0}, 'E17-angle': {0}, 'smooth pair': {0},
                'E7': {0}, 'E9': {0}, 'E14': {2}, 'E19': {0},
                'E21': {0,1,4}, 'E23': {0,1}, 'E24': {0}}
    for n in (L,F(1,17)):
        data, _ = bounds(n,n,False,True,diagonal=True)
        for tag, entries in data.items():
            for idx,value in enumerate(entries):
                assert value < 0 or (value==0 and idx in critical.get(tag,set())), (tag,idx,value)
    # Monomial exponents are in beta, n, U. Replace beta=n^18 H^-7 V^-18.
    def put(b,n,u):
        return (18*b+n, -7*b, u-18*b)
    assert put(F(1,8),F(-9,4),F(5,16)) == (0,-F(7,8),-F(31,16))
    assert put(F(1,8),F(-9,4),F(1,16)) == (0,-F(7,8),-F(35,16))
    assert put(F(1,4),F(-9,2),F(1,8)) == (0,-F(7,4),-F(35,8))
    assert put(F(1,4),F(-9,2),F(3,8)) == (0,-F(7,4),-F(33,8))
    # R-dependent critical ratios. Exponents of U from R, s, d, r/r0.
    ar,sz,dd,rr = F(1,8),F(1,2),F(1,2),F(2)
    assert -2*ar==2*ar-sz==-F(1,4)
    assert 2*sz-rr==-1
    assert 2*sz+2*dd+2*rr==6 and 2*dd+4*rr==9
    assert 2*dd+4*(sz+1)==7
    # Explicit failure at the pure-power geometry, even before log losses.
    assert 8*(HALF-4*F(1,34)) == 3+2*F(1,34)
    print('logarithmic exponents and pure-power endpoint checked')


def logarithmic_identities():
    """Verify every log-budget monomial along the five independent axes.

    Each assertion is linear in exponents. The five coordinate vectors
    therefore test all powers, including arbitrary subpolynomial U.
    """
    for j in range(5):
        beta,n,p,H,u = [F(int(i==j)) for i in range(5)]
        eps = -beta/2
        s = -eps-4*n+u/2
        e = eps+H/2+u/4
        assert beta+2*e == H+u/2
        assert -s-4*n-eps == -u/2
        A = beta+H-7*n
        for large_p in (True,False):
            r0 = A/3 if large_p else A-2*p
            pr0 = r0 if large_p else p
            r = r0+2*u
            d = eps+3*H/2+u/2+r-(n+pr0)/2
            assert (A+u)-(r+2*pr0) == -u
            assert 2*(s+d)-6*u == ((beta+10*H-34*n)/3 if large_p
                                    else 2*beta+5*H-23*n-5*p)
            assert 2*(r+d)-9*u == (4*H-8*n if large_p
                                    else 3*beta+7*H-29*n-9*p)
        r = s+H+u
        d = eps+3*H/2+u/2+r-(n+p)/2
        assert 2*(r+d) == beta+7*H+7*u-17*n-p
        assert H+e+r-(n+p)/2-d == -u/4
        a = beta/4-3*n/2+u/8
        t = -2*a+3*(a-n)/2
        assert 2*t-a-eps == (a-n)+a-s == -u/4
        assert eps+2*a-t == beta/8-9*n/4+5*u/16
        assert a+t == beta/8-9*n/4+u/16
        assert a-3*n == beta/4-9*n/2+u/8
        assert eps+3*a == beta/4-9*n/2+3*u/8
    assert 23*F(5,17)-5*F(6,17)==5
    print('monomial identities checked on five independent exponent axes')


if __name__=='__main__':
    for sq,log in product((False,True),repeat=2):
        print('square' if sq else 'winding', 'log' if log else 'U1')
        print('  (vertices, costs per vertex)',verify(sq,log))
    logpowers()
    logarithmic_identities()
