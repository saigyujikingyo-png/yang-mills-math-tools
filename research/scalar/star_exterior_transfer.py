"""Check the spatial star, one-link moments, Maxwell projection and removed scalar variance."""
from fractions import Fraction
from itertools import product
from math import comb

import numpy as np
from scipy.integrate import quad
from scipy.special import i0e, i1e, ive, roots_hermitenorm


def check_geometry():
    cross = {(0,0),(1,0),(-1,0),(0,1),(0,-1)}
    vertices = {(x,y,z) for x in (0,1) for y,z in cross}
    edges, boundary, degrees = set(), set(), []
    for v in vertices:
        outside = 0
        for axis, sign in product(range(3),(-1,1)):
            w = tuple(x + (sign if i == axis else 0) for i,x in enumerate(v))
            link = tuple(sorted((v,w)))
            if w in vertices:
                edges.add(link)
            else:
                boundary.add(link)
                outside += 1
        degrees.append(outside)
    assert (len(vertices), len(edges), len(boundary)) == (10,13,34)
    assert sorted(degrees) == [1,1]+[4]*8
    print("vertices, core spatial edges, exterior incident edges",len(vertices),len(edges),len(boundary))


def relative_star():
    """Exact Dirichlet curvature projection for all 4D links incident to the ten vertices."""
    import sympy as sy
    from sympy.polys.matrices import DomainMatrix

    def move(x,i,sign):
        return tuple(a + sign*(j==i) for j,a in enumerate(x))
    cross = ((0,0),(1,0),(-1,0),(0,1),(0,-1))
    vertices = {(x,y,z,0) for x in (0,1) for y,z in cross}
    base = (0,0,0,0)
    incident = {(w,i) for v in vertices for i in range(4) for w in (v,move(v,i,-1))}
    tree = {(move(v,3,-1),3) for v in vertices}
    free = sorted(incident-tree)
    index = {e:n for n,e in enumerate(free)}
    faces = sorted({(y,min(i,j),max(i,j)) for x,i in incident for j in range(4) if i!=j
                    for y in (x,move(x,j,-1))})
    rows = {f:k for k,f in enumerate(faces)}
    D = sy.zeros(len(faces),len(free))
    all_index = {edge:k for k,edge in enumerate(sorted(incident))}
    full = np.zeros((len(faces),len(incident)))
    for k,(x,i,j) in enumerate(faces):
        signed = (((x,i),1),((move(x,i,1),j),1),((move(x,j,1),i),-1),((x,j),-1))
        for edge,s in signed:
            if edge in all_index:
                full[k,all_index[edge]]=s
            if edge in index:
                D[k,index[edge]]=s
    B = sy.Matrix.vstack(*(sign*D[rows[(site,0,j)],:] for j in (1,2,3)
                           for site,sign in ((base,1),(move(base,j,-1),-1))))
    assert (len(incident),len(tree),len(free))==(67,10,57)
    metric = DomainMatrix.from_Matrix(D.T*D).to_field().to_dense()
    rhs = DomainMatrix.from_Matrix(B.T).to_field().to_dense()
    exact = B*metric.lu_solve(rhs).to_Matrix()
    assert exact*sy.ones(6,1)==sy.ones(6,1)
    # Independent check with all 67 edges before fixing any of the ten vertex gauges.
    orth, singular, _ = np.linalg.svd(full,full_matrices=False)
    keep = singular > 1.e-9
    assert keep.sum()==57
    signed_rows = [(rows[(site,0,j)],s) for j in (1,2,3)
                   for site,s in ((base,1),(move(base,j,-1),-1))]
    restricted = np.row_stack([s*orth[i,keep] for i,s in signed_rows])
    np.testing.assert_allclose(np.array(exact,dtype=float),restricted@restricted.T,atol=2.e-14)
    a,b,c = exact[0,0],exact[0,1],exact[0,2]
    for i in range(4):
        for j in range(4):
            assert exact[i,j] == (a if i==j else b if i//2==j//2 else c)
    print("4D completed star",len(faces),"incident faces; spatial diagonal, opposite, transverse",a,b,c)
    return tuple(Fraction(int(v.p),int(v.q)) for v in (a,b,c))


def check_heat_bath():
    # For the S^3 von Mises--Fisher distribution, project onto a direction
    # with an axial and a transverse component and compare to angular integrals.
    for k in (.2,2.299188,6.,24.,72.):
        axis = ive(2,k)/ive(1,k)
        jac = lambda u: np.sqrt(1-u*u)*np.exp(k*(u-1))
        def average(fun):
            return quad(lambda u:jac(u)*fun(u),-1,1,epsabs=1e-13)[0]/quad(
                jac,-1,1,epsabs=1e-13)[0]
        var = average(lambda u:(u-axis)**2)
        transverse = average(lambda u:(1-u*u)/3)
        np.testing.assert_allclose((var,transverse),(1-axis**2-3*axis/k,axis/k),atol=2e-12)
    print("one-link conditional covariance verified by S^3 integration")


def tau_integral():
    # Laplace transform L(t)=E[exp(-t(2-2cos k))]. Integration by parts
    # avoids subtracting nearly equal large modified Bessel functions in L''.
    def integrand(t):
        f = i0e(2*t)
        derivative = 2*(i1e(2*t)-f)
        return derivative**2*f**2
    value, error = quad(integrand,0,np.inf,epsabs=2.e-13,epsrel=2.e-13)
    assert error<3.e-13
    return 1-1.5*value


def tau_interval(K=90):
    """Positive geometric remainder bounded by an exact 4D random-walk return probability."""
    cutoff = 2*K
    z = [comb(k,k//2) if k%2==0 else 0 for k in range(cutoff+3)]
    def add_moments(left,right):
        return [sum(comb(n,k)*left[k]*right[n-k] for k in range(0,n+1,2))
                if n%2==0 else 0 for n in range(cutoff+1)]
    two = add_moments(z,z)
    three = add_moments(z,two)
    four = add_moments(z,three)
    weighted = add_moments(z[2:],three)
    m = [Fraction(v,8**n) for n,v in enumerate(four)]
    u = [Fraction(v,4*8**n) for n,v in enumerate(weighted)]
    lower = sum(m[n]-2*m[n+1]+u[n] for n in range(cutoff))/4
    return lower, lower + m[cutoff]


def quadratic_range(f,lo,hi):
    linear = (f(Fraction(1))-f(Fraction(-1)))/2
    quadratic = (f(Fraction(1))+f(Fraction(-1)))/2-f(Fraction(0))
    points=[lo,hi]
    if quadratic:
        vertex = -linear/(2*quadratic)
        if lo < vertex < hi:
            points.append(vertex)
    values = list(map(f,points))
    return min(values),max(values)


def finite_projector(n):
    ks = 2*np.pi*np.arange(n)/n
    momenta = np.meshgrid(ks,ks,ks,indexing="ij",sparse=True)
    z = [np.exp(1j*k)-1 for k in momenta]
    lengths = [abs(d)**2 for d in z]
    P = np.zeros((6,6))
    tau_raw = 0.
    for kx in ks:
        sx = abs(np.exp(1j*kx)-1)**2
        denominator = sx + sum(lengths)
        inverse = np.divide(1.,denominator,out=np.zeros_like(denominator),where=denominator!=0)
        tau_raw += np.sum(lengths[0]**2*inverse)/(2*n**4)
        rows = [(v,1 if forward else -np.exp(-1j*momenta[v]))
                for v in range(3) for forward in (True,False)]
        for i,(v,phase) in enumerate(rows):
            for j,(w,opposite) in enumerate(rows):
                element = z[v]*z[w].conj() + (sx if v==w else 0)
                P[i,j] += np.sum((phase*np.conj(opposite)*element).real*inverse)/n**4
    np.testing.assert_allclose(P @ np.ones(6), np.ones(6), atol=1e-13)
    h = np.array([1,1,-1,-1,0,0])/2
    np.testing.assert_allclose(P @ h, tau_raw*h, atol=2e-14)
    np.testing.assert_allclose(np.diag(P), (1-n**-4)/2, atol=2e-14)
    return P,tau_raw


def gaussian_conditional(P,h):
    """Independent one-colour integration of Var(E|rest) and E Var(E|rest)."""
    Q = P-np.ones((6,6))/6
    eigen, vec = np.linalg.eigh(Q)
    assert eigen.min() > -1.e-12
    keep = eigen > 1.e-12
    root = vec[:,keep]*np.sqrt(eigen[keep])
    nodes,weights = roots_hermitenorm(3)
    weights = weights/np.sqrt(2*np.pi)
    cond, second, mean = 0.,0.,0.
    for indices in product(range(3),repeat=root.shape[1]):
        idx = np.array(indices)
        weight = weights[idx].prod()
        m = root @ nodes[idx]
        values = ((m[:,None]+nodes[None,:]/np.sqrt(6))**2).T @ h / 2
        first = weights @ values
        second_m = weights @ (values**2)
        cond += weight*(second_m-first**2)
        second += weight*second_m
        mean += weight*first
    return 3*(second-mean**2), 3*cond


def independent_gaussian_star(P,N):
    """Integrate two four-component Gaussian fields and the conditional energy via degree-four rules."""
    def nodes_for(covariance):
        eigen, vec = np.linalg.eigh(covariance)
        assert eigen.min() > 0
        root = vec*np.sqrt(eigen)
        grid, weights = roots_hermitenorm(3)
        idx = np.array(list(product(range(3),repeat=len(eigen))))
        points = grid[idx]@root.T
        probabilities = (weights[idx]/np.sqrt(2*np.pi)).prod(axis=1)
        return points, probabilities
    outer, we = nodes_for(P-N)
    inner, wi = nodes_for(N)
    obs = ((outer[:,None,:]+inner[None,:,:])**2).sum(axis=2)/2
    m = obs@wi
    fullvar = 3*(we@(obs**2)@wi - (we@m)**2)
    left = 3*(we@(m**2) - (we@m)**2)
    return fullvar,left


def check_variances(star):
    tau = tau_integral()
    assert Fraction(19,64) < tau < Fraction(1,2)
    for n in (8,16,24):
        P,t = finite_projector(n)
        h = np.array([1.,1.,1.,1.,0.,0.])
        total,removed = gaussian_conditional(P,h)
        projected = 3*((h @ P @ h)/6 - h.sum()**2/72)
        target = 1.5*h @ (P**2) @ h
        np.testing.assert_allclose((total,removed),(target,projected),atol=1.1e-13)
        if n==24:
            assert abs(t-tau)<1.e-7
        print("period",n,"tau",f"{t:.10f}","direct Gaussian total and removed",total,removed)
    P = np.full((6,6),(1-tau)/6)
    np.fill_diagonal(P,.5)
    for i in (0,2,4):
        P[i,i+1] = P[i+1,i] = (4*tau-1)/6
    for h, expected in [(np.eye(6)[0],(3/8,5/24)),
                        (np.array([1.,1.,1.,1.,0.,0.]),
                         (2-2*tau+3*tau**2,2*(1+tau)/3))]:
        direct = gaussian_conditional(P,h)
        np.testing.assert_allclose(direct,expected,atol=1.1e-13)
        print("infinite lattice: total, removed and removed fraction",*direct,direct[1]/direct[0])
    low = Fraction(19,64)
    fraction = Fraction(2,3)*(1+low)/(2-2*low+3*low**2)
    assert fraction == Fraction(10624,20529) > Fraction(1,2)
    print("tau by independent heat integral",f"{tau:.11f}","rigorous fraction >=",fraction)
    print("removed per normalized zero-momentum mode",(1+tau)/6)
    a,b,c = star
    def remainder(t):
        return Fraction(3,2)*(4*(Fraction(1,2)-a)**2 + 4*((4*t-1)/6-b)**2
                              + 8*((1-t)/6-c)**2)
    total = 2-2*tau+3*tau**2
    leftover = remainder(tau)
    N = np.full((4,4),float(c))
    np.fill_diagonal(N,float(a))
    N[0,1] = N[1,0] = N[2,3] = N[3,2] = float(b)
    np.testing.assert_allclose(independent_gaussian_star(P[:4,:4],N),(total,leftover),atol=2.e-13)
    corner_max = max(remainder(Fraction(19,64)),remainder(Fraction(1,2)))
    # The quadratic is convex. The minimum of 2-2t+3t^2 is 5/3.
    uniform = corner_max / Fraction(5,3)
    print("completed star: exterior variance, exterior fraction",leftover,leftover/total)
    print("completed star: rational upper bound on exterior fraction",uniform,float(uniform))
    lo,hi = tau_interval()
    assert float(lo) < tau < float(hi)
    lower,upper = quadratic_range(remainder,lo,hi)
    total_min,total_max=quadratic_range(lambda t: 2-2*t+3*t*t,lo,hi)
    frac_lo, frac_hi = lower/total_max,upper/total_min
    print("rigorous tau interval",float(lo),float(hi))
    print("certified completed-star exterior fraction",float(frac_lo),float(frac_hi))
    assert Fraction(348,100000) < frac_lo < frac_hi < Fraction(351,100000)


if __name__=="__main__":
    check_geometry()
    check_heat_bath()
    check_variances(relative_star())
