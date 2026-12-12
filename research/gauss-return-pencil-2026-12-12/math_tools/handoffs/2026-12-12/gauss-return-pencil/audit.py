"""Exact independent noncommuting, kernel, and normalized-threshold checks."""
from fractions import Fraction as F
import sympy as sp
from cube import bessel_i, display, exp_bounds


def returns_check():
    raw = sp.Matrix([
        [15,2,3,1,0,0,0],[2,13,1,2,0,0,0],[3,1,7,1,1,0,0],
        [1,2,1,6,2,1,0],[0,0,1,2,6,1,1],[0,0,0,1,1,5,1],[0,0,0,0,1,1,4],
    ])/24
    ident = sp.eye(7)
    p = ident[:,:2]
    q = ident[:,2:]
    def positive(mat):
        return all(mat[:i,:i].det()>0 for i in range(1,mat.rows+1))
    d,b = q.T*raw*q,q.T*raw*p
    assert positive(raw) and positive(ident-raw) and positive(sp.eye(5)/2-d)
    wrong, first = {}, {}
    for m in (1,2):
        z = p.row_join(raw*p)
        if m==2:
            z = z.row_join(raw**2*p)
        pi = z*(z.T*z).inv()*z.T
        s = pi*raw*pi
        diff = [p.T*(raw**n-s**n)*p for n in range(2*m+4)]
        assert all(mat.is_zero_matrix for mat in diff[:2*m+2])
        assert not diff[2*m+2].is_zero_matrix
        first[str(m)] = 2*m+2
        def series(op,u):
            high, bridge = q.T*op*q,q.T*op*p
            kernel = u*(p.T*op*p)+u**2*bridge.T*(sp.eye(5)-u*high).inv()*bridge
            low = p.T*(ident-u*op).inv()*p
            assert (sp.eye(2)-kernel)*low == sp.eye(2)
            return low,kernel
        for v in (sp.Rational(-1,3),sp.Rational(1,2)):
            c,u = series(raw,v)
            cs,us = series(s,v)
            assert c-cs==c*(u-us)*cs
            misplaced = (c-cs)-c*cs*(u-us)
            assert not misplaced.is_zero_matrix
            wrong[f"{m},{v}"] = str(misplaced[0,1])
        # Rank-deficient pencil uses an extra, deliberately dependent column.
        zz = z.row_join(z[:,0]+2*z[:,1])
        h,cost = zz.T*zz,zz.T*raw*zz
        null = h.nullspace()
        assert len(null)==1 and all((cost*v).is_zero_matrix for v in null)
        # Check the inertia using exact congruence on the first rank(z) columns.
        theta = sp.Rational(3,5)
        pencil = z.T*(raw-theta*ident)*z
        minors = [sp.Integer(1)]+[pencil[:j,:j].det() for j in range(1,pencil.rows+1)]
        assert all(minors)
        assert sum(int(bool(x*y>0)) for x,y in zip(minors,minors[1:]))==1
    psi = sp.Matrix([sp.Rational(4,5),sp.Rational(3,5)])
    isolated = (sp.eye(2)+psi*psi.T)/2
    assert isolated.eigenvals()=={sp.Integer(1):1,sp.Rational(1,2):1}
    assert F(16,25)**34 < F(289,10**9) < F(16,25)**33
    return {"product_counterexample_first_failure":34,"first_unmatched_low_moment":first,
            "wrong_factor_order_error_01":wrong,"pencil_on_support_positive_count":1}


def numerical_threshold():
    t = sp.symbols("t")
    for m in range(1,8):
        k = 2*m+1
        x = sp.symbols("x")
        odd = sp.Poly(sp.chebyshevt(k,x),x)
        r = sum(coeff*t**((power[0]-1)//2) for power,coeff in odd.terms())
        assert r.subs(t,0)==(-1)**m*k
        assert sp.expand(x*r.subs(t,x*x)-odd.as_expr())==0
    cheb = int(sp.simplify(sp.chebyshevt(13,sp.sqrt(2))/sp.sqrt(2)))
    assert cheb == 33461
    err = F(1,2*cheb**2)
    n = 10**6
    assert 2**32 > err.denominator and n>32
    assert n*err < F(447,10**6)
    loss = F(289,1000)
    combined = 1/(1+loss+loss**2/2+loss**3/6)+n*err
    assert combined < F(3,4)
    return err,{"chebyshev_over_sqrt_2":cheb,"per_step_root_error":str(err),
                "million_step_spectral_error":display((n*err,n*err)),
                "accepted_upper_via_cubic_exponential":display((combined,combined))}


def one_site(err):
    result = {}
    for beta in (F("2.299188"),F("2.510363")):
        x = 6*beta
        elo,ehi = exp_bounds(x,128)
        b = (ehi-1)/(ehi+1)
        b_lo = (elo-1)/(elo+1)
        ritz_hi = b/(1-err)
        assert ritz_hi < 1-F(289,10**9)
        # Use a reciprocal Taylor sum for exp(-n*(1-b)), always upwards.
        loss = 10**6*(1-b)
        term = total = F(1)
        for j in range(1,17):
            term *= loss/j
            total += term
        upper = 1/total
        assert upper < (F(131,1000) if beta < F(5,2) else F(57,100))
        i1,i3 = bessel_i(1,beta),bessel_i(3,beta)
        magnetic_return = 3*(i3[0]/i1[1])*beta**2/(4*ehi)
        assert magnetic_return > F(1,10**7)
        result[str(beta)] = {"vacuum_only_second_return_floor":display((magnetic_return,magnetic_return))[0],
                             "true_ratio_upper":display((b_lo,b))[1],
                             "raw_Ritz_ratio_upper":display((ritz_hi,ritz_hi))[1],
                             "true_million_step_ratio_upper":display((upper,upper))[1]}
    return result
