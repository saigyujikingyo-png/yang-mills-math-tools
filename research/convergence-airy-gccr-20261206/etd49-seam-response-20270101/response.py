"""ETD49 UI and PC: exact rational intervals for given input bounds. Stdlib only."""
from fractions import Fraction as Q


def require(condition, why):
    if not condition:
        raise ValueError(why)


def num(x):
    require(type(x) in (int,Q,str), "use integer, rational or exact string")
    return Q(x)


def pair(value):
    if isinstance(value,(list,tuple)):
        require(len(value)==2,"interval must have two endpoints")
        a,b=map(num,value)
        require(a<=b,"empty interval")
        return a,b
    a=num(value)
    return a,a


def tail(grid, cutoff, derivative=None):
    """UI1: grid[i][j] bounds log Z(i/n,j/n) with a common n.
    derivative globally bounds BOTH absolute first partials of C.
    Without it only the lower bound is a bound on the continuous tail.
    """
    cutoff = num(cutoff)
    require(cutoff>=0,"cutoff")
    require(type(grid) in (list,tuple) and len(grid)>=2,"grid")
    n = len(grid)-1
    require(all(type(row) in (tuple,list) and len(row)==n+1 for row in grid),"shape")
    f = [[pair(x) for x in row] for row in grid]
    low = high = Q(0)
    for i in range(n):
        for j in range(n):
            a,b,c,d = f[i][j],f[i+1][j+1],f[i][j+1],f[i+1][j]
            inf = a[0]+b[0]-c[1]-d[1]
            sup = a[1]+b[1]-c[0]-d[0]
            low += max(Q(0),max(inf,-sup)-cutoff/n**2)
            high += max(Q(0),max(sup,-inf)-cutoff/n**2)
    cont = None
    if derivative is not None:
        L = num(derivative)
        require(L>=0,"derivative bound")
        cont = high+2*L/n
    return dict(grid_lower=low,grid_upper=high,continuous_lower=low,continuous_upper=cont)


def gram(radius, anchors, diagonal):
    """Upper radii q_i, lower normalized Gram entries h_ij, upper diagonal integral B.
    Returns None when the supplied inputs do not provide a positive g.
    """
    require(type(radius) in (list,tuple) and radius,"empty subdivision")
    q = list(map(num,radius))
    d = num(diagonal)
    n = len(q)
    require(min(q)>=0 and d>=0,"negative bound")
    require(type(anchors) in (tuple,list) and len(anchors)==n and
            all(type(row) in (tuple,list) and len(row)==n for row in anchors),"Gram shape")
    h = [list(map(num,row)) for row in anchors]
    require(all(0<=x<=1 for row in h for x in row),"Gram range")
    g = min((1 if i==j else max(h[i][j],h[j][i]))-q[i]-q[j]
            for i in range(n) for j in range(n))
    return None if g<=0 else dict(affinity_lower=g, L2_upper=d/g**2)


def chord(p_lower):
    """PC2: lower bound on probability of different labels under JOINT equilibrium."""
    p = num(p_lower)
    require(0<p<=Q(1,2),"positive lower bound at most 1/2 required")
    return dict(affinity_lower=p/(1-p), sup_upper=(1-2*p)/p**2)


def tests():
    # Polynomial example, exact integral. C=4(2s-1)(2t-1) changes sign.
    # F(s,t)=4(s^2-s)(t^2-t); the total signed integral vanishes.
    for n in (1,2,4,8,16):
        h = [Q(i,n)**2-Q(i,n) for i in range(n+1)]
        a = [[4*x*y for y in h] for x in h]
        b = [[a[i][j]+17*h[i]-n*h[j] for j in range(n+1)] for i in range(n+1)]
        r = tail(a,0,8)
        require(r==tail(b,0,8),"gauge shift")
        require(r["grid_lower"] == (n>1),"integral after resolving sign")
        require(r["continuous_upper"] >= 1,"remainder")
        v = tail([[(x-Q(1,200),x+Q(1,200)) for x in row] for row in a],0,8)
        require(v["grid_lower"]<=r["grid_lower"]<=v["grid_upper"],"interval")
    # Smooth indicator of a corner spike on a grid, with constant total mass.
    for n in (2,4,8,16,32):
        a = [[int(i>=1 and j>=1) for j in range(n+1)] for i in range(n+1)]
        require(tail(a,n)["continuous_lower"]==1-Q(1,n),"moving spike")
    require(gram(["0.1","0.1"],[[1,"0.7"],["0.6",1]],"0.5")
            == {"affinity_lower":Q(1,2),"L2_upper":2},"anchor")
    require(gram(["0.5"],[[1]],1) is None,"unknown")
    for i in range(1,33):
        h = Q(i,32)
        r = (1-h)/(1+h)
        cert = chord(h/(1+h))
        require(cert["affinity_lower"]==h and cert["sup_upper"]==1/h**2-1,"PC2")
        for s in (0,Q(1,2),1):
            for t in (0,Q(1,2),1):
                z = 1+(h-1)*(s+t-2*s*t)
                c = (2*(1-h)*z-(h-1)**2*(1-2*s)*(1-2*t))/z**2
                require(0<=c==4*r/(1+r*(1-2*s)*(1-2*t))**2<=cert["sup_upper"],"PC1")
    for bad in (["12","34"],[[1],[2]],[[0,0],[0,(2,1)]],[[0,0],[0,False]]):
        try:
            tail(bad,1)
        except ValueError:
            continue
        raise ArithmeticError("accepted bad grid")
    print("UI PASS | cancellation, shifts, interval bounds, shrinking support, anchors")
    print("PC PASS | 288 exact label-response identities")


if __name__ == "__main__":
    tests()
