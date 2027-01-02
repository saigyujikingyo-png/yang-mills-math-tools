"""CR: outward rational bounds for four conditional corner products."""
from fractions import Fraction as Q


def exp_bounds(x):
    assert 0 <= x <= 35
    t = s = Q(1)
    for i in range(1,151):
        t *= x/i
        s += t
    r = x/151
    return s, s+t*r/(1-r)


def ratio_lower(x):
    # log derivative of the S^3 exponential integral
    t = s = Q(1)
    ds = Q(0)
    for i in range(1,41):
        t *= x*x/(4*i*(i+1))
        s += t
        ds += 2*i*t/x
    r = x*x/(4*41*42)
    return ds/(s+t*r/(1-r))


def angle():
    b = Q("2.299188")
    K = Q("7.685")
    r = (K-b)*4/(10*b)
    assert r>0 and r*r+3*r/(10*b)>1
    # tail past pi <= tail past 3 < 10^-14, total denominator > 1/100
    assert exp_bounds(Q(9,2)*K)[0]*3*K > 10**14
    assert (1-1/exp_bounds(2/K)[0])/2*Q(2,5) > Q(1,100)
    ratio = (1/exp_bounds(1/(2*K))[0]+1/exp_bounds(5/(2*K))[0])/2
    assert (ratio+Q(1,10**12))/(1-Q(1,10**12)) < Q(".8297")
    assert Q(".8297")**4 < Q(".474")
    assert ratio_lower(Q("2.28")) > Q(".476")
    assert 6*512*Q(".01")*(Q(".476")-Q(".474")) == Q(".06144")


def geometry(r,a,b):
    lengths = (8*r,8*r,8*r,4*r)
    def move(x,i,m):
        return x[:i]+((x[i]+m)%lengths[i],)+x[i+1:]
    x = tuple(u-r if i in (a,b) else 0 for i,u in enumerate(lengths))
    faces = {}
    h = 0
    for d,sign in ((a,1),(b,1),(a,-1),(b,-1)):
        for _ in range(r):
            y = move(x,d,sign)
            start = min(x,y) if abs(x[d]-y[d]) == 1 else max(x,y)
            assert move(start,d,1) in (x,y)
            for i in range(4):
                if i == d:
                    continue
                for z in (start,move(start,i,-1)):
                    faces.setdefault((z,min(d,i),max(d,i)),[]).append(h)
            x = y
            h += 1
    assert all(len(v)<=2 for v in faces.values())
    pairs = {tuple(sorted(v)) for v in faces.values() if len(v)==2}
    assert pairs == {tuple(sorted(((i*r-1)%(4*r),i*r))) for i in range(4)}
    assert len(faces)==24*r-4


if __name__ == "__main__":
    angle()
    for r in range(2,20):
        for a,b in ((0,1),(0,2),(1,2)):
            geometry(r,a,b)
    print("CR: 54 periodic corner checks. K<7.685, fine<.474, coarse>.476, raw KL>.06144.")
