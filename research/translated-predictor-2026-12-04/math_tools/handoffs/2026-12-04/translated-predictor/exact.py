"""Finite rational projection tests and a noncommutative surface gluing fixture."""
from fractions import Fraction as F
from itertools import permutations, product


def project(states, weights, values, indices):
    grouped = {}
    for state, weight, value in zip(states, weights, values, strict=True):
        key = tuple(state[i] for i in indices)
        mass, num = grouped.get(key, (0, 0))
        grouped[key] = mass + weight, num + weight * value
    return [F(grouped[key][1], grouped[key][0]) for state in states
            for key in [tuple(state[i] for i in indices)]]


def combine(*terms):
    return [sum(c * value for (c, _), value in zip(terms, xs, strict=True))
            for xs in zip(*(x for _, x in terms), strict=True)]


def small_predictors():
    states = list(product((-1, 1), repeat=4))
    checks = 0
    for coupling in (F(0), F(1, 4), F(2, 3)):
        w = [F(1) + coupling * sum(x[i] * x[(i+1) % 4] for i in range(4)) / 4 for x in states]
        def dot(left, right):
            return sum(wi * x * y for wi, x, y in zip(w, left, right, strict=True)) / sum(w)
        def proj(values, keep):
            return project(states, w, values, keep)
        def sweep(values, keep, fraction):
            return combine((1-fraction, proj(values, keep)), (fraction, values))
        ua, ub = ([x[i] for x in states] for i in (0, 1))
        for t, (alpha, gamma) in product((-2, 0, 1), product((F(0), F(1, 3)), (F(1, 5), F(1)))):
            m = [sum(x) + t * sum(x[i]*x[(i+1)%4] for i in range(4)) for x in states]
            m = [v - dot(m, [1]*len(m)) for v in m]
            f = proj(m, (0, 1, 2))
            a, b = (proj(f, (i,)) for i in (0, 1))
            assert a == proj(m, (0,)) and b == proj(m, (1,))
            n = dot(f, f)
            loss = n-dot(a, a)
            diff = combine((F(1,2), a), (F(-1,2), b))
            avg = combine((F(1,2), a), (F(1,2), b))
            assert dot(a, a) == dot(b, b) and n * dot(diff, diff) <= loss*(n-loss)
            x, y = sweep(m, (0,), alpha), sweep(m, (1,), gamma)
            trialA, trialB = [F(v, 256) for v in ua], [F(v, 256) for v in ub]
            rx = combine((1, x), (-1, trialA))
            ry = combine((1, y), (-1, trialB))
            X = combine((F(1,2), x), (F(-1,2), y))
            S = (dot(rx,rx)+dot(ry,ry))/2
            direct = dot(X,X)/2-S
            hd = combine((F(1,2), trialA), (-F(1,2), trialB))
            remainder = combine((F(1,2), rx), (F(1,2), ry))
            balance = combine((1,X), (-2,hd))
            assert direct <= dot(diff,diff)
            assert direct == dot(hd,hd)-dot(remainder,remainder)-dot(balance,balance)/2
            theta = F(1,16)
            ca = combine((1,sweep(ub,(0,),alpha)), (-theta,ua))
            cb = combine((1,sweep(ua,(1,),gamma)), (-theta,ub))
            z = combine((1,ua),(-1,ub),(F(1,2),ca),(-F(1,2),cb))
            h = combine((F(1,2), ca),(F(1,2), cb))
            resp = (1-theta)*(dot(f,ua)+dot(f,ub))/2
            assert resp == dot(diff,z) + dot(avg,h)
            checks += 1
    return checks


def missed_interaction():
    # Independent reversible sign chains. Eigenvalues of X and the Y,Z spins
    # are 1/2 and 1/3. Both components of the same M have zero mean and odd parity.
    states = list(product((-1, 1), repeat=12))
    w = [1]*len(states)
    lam, mu = F(1,2), F(1,3)
    one = [sum(x[3*i] for i in range(4)) for x in states]
    two = [sum(x[3*i+1]*x[3*((i+1)%4)+2] for i in range(4)) for x in states]
    first = combine((lam,one),(mu**2,two))
    second = combine((lam**2,one),(mu**4,two))
    m = combine((1,second),(-lam,first))
    f = project(states,w,m,range(9))
    a, b = (project(states,w,f,range(3*i,3*i+3)) for i in (0,1))
    assert not any(a) and not any(b)
    n = sum(x*x for x in f)/len(f)
    assert n == 2*(mu**4-lam*mu**2)**2 > 0
    return {"N":str(n), "translation_difference":0, "true_gain_over_N":1}


def torus():
    # A non-abelian Haar example with three inequivalent irreducibles.
    group = list(permutations(range(3)))
    identity = (0,1,2)
    def mul(x,y):
        return tuple(x[j] for j in y)
    def inv(x):
        return tuple(x.index(j) for j in identity)
    def chars(x):
        parity = sum(x[i]>x[j] for i in range(3) for j in range(i+1,3))
        return (1,(-1)**parity,sum(i==v for i,v in enumerate(x))-1)
    weight = {x:F(2) + F(chars(x)[1],4) + F(chars(x)[2],2) for x in group}
    c = [sum(weight[x]*chars(x)[i] for x in group)/(6*d) for i,d in enumerate((1,1,2))]
    f = weight
    comm = [mul(mul(mul(u,v),inv(u)),inv(v)) for u in group for v in group]
    for n in range(1,9):
        assert sum(f[x] for x in comm)/36 == sum(z**n for z in c)
        f = {x:sum(f[mul(x,inv(h))]*weight[h] for h in group)/6 for x in group}
    return 8


def layout():
    count = 0
    for side in (4,6):
        def walk(x,y,steps):
            coords=[x,y]
            out=[]
            for signed in steps:
                axis=abs(signed)-1
                if signed<0: coords[axis]=(coords[axis]-1)%side
                out.append((*coords,axis))
                if signed>0: coords[axis]=(coords[axis]+1)%side
            assert coords==[x,y]
            return out
        for x,y in product(range(side), repeat=2):
            plaq=(1,2,-1,-2)
            p=walk(x,y,plaq)
            terms=(walk(x,y,(1,1,2,-1,-1,-2)),walk(x,y,(1,2,2,-1,-2,-2)),
                   p+walk((x+2)%side,y,plaq),p+walk(x,(y+2)%side,plaq))
            for word,(axis,parity) in product(terms,product(range(2),repeat=2)):
                chosen=[e for e in word if e[2]==axis and e[1-axis]%2==parity]
                assert len(chosen)==len(set(chosen))
                assert sum(e[2]==axis and e[1-axis]%2==parity for e in p)==1
                count+=1
    return count


def run():
    return dict(finite_predictors=small_predictors(),missed=missed_interaction(),
                nonabelian_gluings=torus(),planar_layouts=layout())


if __name__=="__main__":
    import json
    print(json.dumps(run()))
