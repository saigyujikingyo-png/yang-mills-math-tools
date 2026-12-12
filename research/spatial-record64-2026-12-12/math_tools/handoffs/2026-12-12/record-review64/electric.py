"""Independent signs, cycle counts, vertex enumeration and covariance budget."""
from itertools import combinations, product
from math import comb, isqrt
from fractions import Fraction as F
from fixed import S, up, Box as I


BETA_TILT = F(229,200)
KAPPA = F(853,1000)
D = 10**19
R = 10**13
vertices = list(product(range(4),repeat=3))


def edge_step(x,d):
    return tuple((t+(a==d))%4 for a,t in enumerate(x))


def link(x,d):
    return frozenset((x,edge_step(x,d)))


edges = [(vertices.index(x),vertices.index(edge_step(x,d)),d,x[d]==3)
         for x in vertices for d in range(3)]


def geometry():
    graph = {x:set() for x in vertices}
    edges_p = {}
    for x in graph:
        for d in range(3):
            y = edge_step(x,d)
            graph[x].add(y)
            graph[y].add(x)
            edges_p[link(x,d)] = d
    assert len(edges_p)==192
    faces = []
    for x in graph:
        for a,b in combinations(range(3),2):
            f = frozenset((link(x,a),link(x,b),link(edge_step(x,a),b),link(edge_step(x,b),a)))
            assert len(f)==4
            faces.append(f)
    assert len(set(faces))==192
    together = {e:set().union(*(f for f in faces if e in f))-{e} for e in edges_p}
    for e in together:
        assert all(sum(edges_p[t]==d for t in together[e])==4 for d in range(3))
        opp = {t for t in together[e] if edges_p[t]==edges_p[e]}
        assert all(not (opp & together[t]) for t in opp)
    assert all(any(t not in together[e] for e in a-b for t in b-a) for a,b in combinations(faces,2))
    # Enumerate cycles by walking from the lexicographically smallest vertex.
    cycles = set()
    for x in graph:
        for y in graph[x]:
            for z in graph[y]-{x}:
                for a in (graph[z]&graph[x])-{y}:
                    if x<min(y,z,a) and y<a:
                        cycles.add(frozenset(frozenset((u,v)) for u,v in ((x,y),(y,z),(z,a),(a,x))))
    assert len(cycles)==240 and set(faces)<=cycles
    for f in faces:
        roots = set().union(*f)
        assert all(len(graph[x]-roots)==4 for x in roots)
        assert all(len(graph[x]&roots)<=1 for x in graph.keys()-roots)
        paths = {(x,y,z,t) for x in roots for y in graph[x]-roots
                 for z in graph[y]-roots for t in graph[z]&roots if t>x}
        assert len(paths)==16
    print("geometry: 192 plaquettes, 48 winding cycles of length 4, 16 bridges per face")


def ceilq(r,den=R):
    return F(up(r.numerator*den,r.denominator),den)


def floorq(r,den=R):
    return -ceilq(-r,den)


def angular(z):
    # C(z), C'(z) from one term array, including rigorous positive tails.
    assert z.a >=0 and z.b <= 40*S
    c = g = t = I(1)
    for j in range(1,24):
        t = (z*t)/(4*j*(j+1))
        c += t
        g += (2*t)/(j+2)
    # Ratios for both series beyond j=23 are <=40/(4*24*25)<1/2.
    return I.raw(c.a,c.b+t.b), I.raw(g.a,g.b+t.b)/8


def sign_integral(b,tilt,mask,grid=D,shift=F(13,10)):
    # Couplings stay on 10^-19. Keep a logarithmic envelope until
    # exponentiating once, never rounding an integral product to a grid.
    al = (tilt*b,b,b)
    mat = [[0]*64 for _ in range(64)]
    err = I(0)
    for i,j,d,seam in edges:
        q = -al[d] if seam and mask&(1<<d) else al[d]
        mat[i][j] = mat[j][i] = round(grid*q)
        err += I(abs(q-F(mat[i][j],grid)))
    cost = -64*sum(angular(I(q*q))[0].log() for q in al)
    active = set(range(64))
    while active:
        v,i = min((sum(mat[x][j]**2 for j in active),x) for x in active)
        active.remove(i)
        if not v:
            continue
        w = F(v,grid*grid)
        y = shift*w
        c,g = angular(I(y))
        s = 2*g/c
        cost += c.log()+(I(w-y)*s/2)
        # Closest representable new coupling to the center of the slope box.
        # Pay both the slope uncertainty and the nearest-neighbor error exactly.
        js = [x for x in active if mat[x][i]]
        ss = sum(abs(mat[x][i]) for x in js)
        err += I(F((s.b-s.a)*(ss*ss-v),4*S*grid*grid)+F(comb(len(js),2),2*grid))
        den2 = 4*S*grid
        for x,z in combinations(js,2):
            num = (s.a+s.b)*mat[x][i]*mat[z][i]
            incr = (2*num+2*S*grid)//den2
            mat[x][z] += incr
            mat[z][x] = mat[x][z]
    assert err.high() < F(1,10**10)
    return ceilq(((cost+err).exp()-1).high())


def sign_lower(b,tilt):
    a = [b,b,b*tilt]*2
    m = sum(t*t for t in a)
    m2 = m*m+sum(t*t*u*u for t,u in combinations(a,2))
    assert 2*m2 == 3*m*m-sum(t**4 for t in a)
    star = I(m/8-m2/384)-sum(angular(I(q*q))[0].log() for q in a)
    return floorq(((32*star).exp()-1).low())


def caps(b,tilt,**kw):
    lo = sign_lower(b,tilt)
    hi = [sign_integral(b,tilt,x,**kw) for x in range(8)]
    def key(k):
        return (k.bit_count(),k%2 if tilt!=1 else 0)
    hi = [min(x for x,v in zip(hi,range(8)) if key(k)==key(v)) for k in range(8)]
    assert all(t>=lo for t in hi)
    return lo,hi


def poly(v):
    return 15+v*(20+v*(15+v*(6+v)))


def general():
    b1000 = [100,235,371,490,593,681,757,824,883,936,984,1029]
    for d,x in enumerate(b1000,1):
        e = I(F(x,1000)).exp().high()
        eta = e-1
        v = min((eta/d)**2,((e-1/e)/2)**2)
        assert (1+v*v*poly(v)*poly(v*poly(eta))/(d*d))**16 < (1+F(".17185"))**3
    print("compact groups: all 12 published sufficient thresholds checked")


def exceptional(b):
    c,g = angular(I(b*b))
    v = ceilq((angular(I(4*b*b))[0]-4*b*b*g+I(b*b/4)-c*c).high())
    eta = b*b/(2*(1-b/3))
    bound = I(1+v*v*poly(v)*poly(v*poly(eta))/4)**F(16,3)-1
    return ceilq(bound.high(),10**7)


def mean2(a):
    return a*(48+a)**2/(192+12*a)**2


def local(b):
    # A supersolution by integer bisection, then (34).
    lo,hi = 0,3*R
    while hi>lo+1:
        j = (lo+hi)//2
        if F(j,R)>b*b*(4+12*mean2(F(j,R))):
            hi = j
        else:
            lo = j
    a = F(hi,R)
    assert b*b*(4+12*mean2(a)) < a and b*b*12 < 16 and (4*b)**2 < 10
    o = ceilq(mean2(a))
    q = ceilq(F(1,4)+3*a/(4*(24+F(13,9)*a)))
    op = ceilq(b*b*(3*q+6*o+a/(48+a))/16)
    for x,y in product((o,op),repeat=2):
        for hit1,hit2,common in product((0,1),repeat=3):
            if hit1+hit2==2:
                legal = q*q
            elif hit1+hit2==1:
                legal = q*(x if not hit1 else y)
            elif common:
                legal = q*min(x,y)
            else:
                legal = x*y
            envelope = x*y+(q*q-o*o)*(hit1+hit2)/2+o*(q-o)*common
            if hit1 and hit2 and (x==op or y==op):
                envelope += o*o-op*op
            assert envelope>=legal
    return o,q,op


def forest(b):
    c,g = angular(I(b*b))
    a = 1-1/c.high()
    assert 5*a<1
    bad = 240*a**4+F(64*6*5**4,12)*a**6/(1-25*a*a)
    bad += 16*a**3+16*25*a**4/(1-5*a)
    lower = (1-bad)/(8*g.high())**4
    return floorq(lower),floorq(768*(2*b*g.low()/c.high())**4)


def det(a):
    if len(a)==1:
        return a[0][0]
    return sum((-1)**i*v*det([t[:i]+t[i+1:] for t in a[1:]]) for i,v in enumerate(a[0]) if v)


def character(h,m):
    return 1-2*((h&m).bit_count()%2)


def hull(lo,hi,w):
    # Four variables are the signed integrals, not the Fourier components.
    # Project each chamber wall intersection through the inverse Walsh map.
    mat = [[sum(character(m,(1<<j)-1) for m in range(8) if m.bit_count()==i)
            for i in range(4)] for j in range(4)]
    signs = [0,1,3,7]
    wall = []
    for j in range(4):
        e = [int(i==j) for i in range(4)]
        wall.extend([(e,hi[signs[j]]),([-t for t in e],-lo),
                     ([-t for t in mat[j]],-8*(w,w/12,0,0)[j])])
    output = set()
    for rows in combinations(wall,4):
        a,v = map(list,zip(*rows))
        d = det(a)
        if not d:
            continue
        # Integer cofactors by expansion along the replaced column.
        y = [sum((-1)**(i+j)*v[i]*det([row[:j]+row[j+1:] for t,row in enumerate(a) if t!=i])
                 for i in range(4))/d for j in range(4)]
        if all(sum(t*r for t,r in zip(y,row))<=z for row,z in wall):
            output.add(tuple(sum(t*r for t,r in zip(y,row))/8 for row in mat))
    return sorted(output)


def evaluate(b0,b,tilt=BETA_TILT,kap=KAPPA,**kw):
    xi = b0*b0/8
    keep,w = forest(b)
    assert keep>kap
    o,q,op = local(b)
    oa = o*o+o*(q-o)/16-(q*q-o*o)*xi
    ob = 2*o*(o-op)-(o*o-op*op)/24
    oc = (o-op)**2-o*(q-o)/16-(q*q-o*o)/48-(o*o-op*op)/24+(q*q-op*op)/192
    peak = int(1/(tilt-1))+1
    assert (peak-1)*tilt<=peak and peak+1<=peak*tilt and (1+tilt)*(8+b*b)<24
    G = (q*q-o**2)*peak/(64*tilt**peak)
    c = angular(I(b*b))[0]
    aa = ceilq((1+xi)*(1+(tilt-1)*(1-1/c.high()))**64)
    cc = ceilq(xi*(angular(I((b*tilt)**2))[0].high()/c.low())**64/8)
    assert 2*oa>ob>2*oc>0 and 2*(oa-ob*kap+oc*kap**2)+G*aa>0
    pts = hull(*caps(b,F(1),**kw),w)
    assert pts
    lo,upc = caps(b,tilt,**kw)
    # Tilted signed integrals have six independent boxes after symmetries.
    keys = [(m.bit_count(),m%2) for m in range(8)]
    uniq = sorted(set(keys))
    lookup = [uniq.index(t) for t in keys]
    assert len(uniq)==6
    best = None
    for sel in product((0,1),repeat=6):
        vals = [upc[m] if sel[lookup[m]] else lo for m in range(8)]
        T = [sum(character(m,h)*v for m,v in enumerate(vals))/8 for h in range(8)]
        coeff=[]
        for j in range(4):
            arr = [T[h] for h in range(8) if h.bit_count()==j]
            # As the direction moves through the three axes, each value has its correct multiplicity.
            bydir = [(sum((1<<k) for k in range(j))) for _ in range(3)]
            for k in range(3):
                h = bydir[k]
                if (h%2) != ((h>>k)&1):
                    bydir[k] ^= 1+(1<<k)
            coeff.append(G*(aa*max(arr)+cc*sum(T[h] for h in bydir)))
        for W in pts:
            val = sum(comb(3,j)*W[j]*(oa*W[j]+coeff[j]) for j in range(4))
            val += kap*w*(oc*kap*w-ob*W[0])
            best = val if best is None else max(best,val)
    h0 = exceptional(b)
    h1 = F(isqrt(best.numerator*R*R//best.denominator)+1,R)
    purity = (1+(h0+h1)**2)**-2
    return keep,len(pts),h0,h1,purity


def verify():
    geometry()
    general()
    for left,right,pk in [(".630",".655",".94892"),(".655",".659",".94384")]:
        keep,nn,h0,h1,p = evaluate(F(left),F(right))
        print("beta",right,"forest >=",float(keep),"vertices",nn,
              "HS0, HS1 <=",float(h0),float(h1),"p >=",float(p))
        assert keep>F(".8583") and nn==22
        assert h0+h1<F(".17185") and p>F(pk)


if __name__=="__main__":
    verify()
