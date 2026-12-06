#!/usr/bin/env python3
"""Exact finite algebra checks for AS1--AS3; no Wilson Monte Carlo.

The analytic conditional Wilson estimates are proved in the notes. These
checks test geometry, source normalization, entropy identities and sharp
constants in their finite probability interfaces. All assertions use exact
integers/Fraction; floats are used only to format optional diagnostic rows.
"""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product, combinations
from math import factorial, prod
import json

checks = defaultdict(int)

def require(test, family):
    if not test:
        raise AssertionError(family)
    checks[family] += 1

def log_vector(x):
    """Formal log of a positive rational, as prime-exponent vector."""
    x = F(x)
    out = defaultdict(F)
    for n, sign in ((x.numerator, 1), (x.denominator, -1)):
        d = 2
        while d * d <= n:
            while n % d == 0:
                out[d] += sign
                n //= d
            d += 1
        if n > 1:
            out[n] += sign
    return {p: a for p, a in out.items() if a}

def add_scaled(out, vec, scale):
    for p, a in vec.items():
        out[p] += scale * a

def entropy_vector(rho, nu):
    out = defaultdict(F)
    for x, rx in rho.items():
        if rx:
            add_scaled(out, log_vector(rx / nu[x]), rx)
    return {p: a for p, a in out.items() if a}

def normalized(weights):
    z = sum(weights.values(), F(0))
    return {x: F(w, z) for x, w in weights.items()}

def as1():
    for seed in range(1, 81):
        # Three distinct physical atoms, four orbit copies each.  Gauge
        # copy weights are arbitrary and nonconstant; ratio invariant.
        zp, zm, rootprod = {}, {}, {}
        for j in range(3):
            s, t = F(seed + j + 2, j + 2), F(2*j + 1, seed + 1)
            for g in range(4):
                c = F(1 + (seed + 3*j + 7*g) % 19, g + 1)
                x = (j, g)
                zp[x], zm[x], rootprod[x] = c*s*s, c*t*t, c*s*t
        z = sum(zp.values()) + sum(zm.values())
        fine = 2*sum(rootprod.values())/z
        coarse_numerator = F(0)
        for j in range(3):
            a = sum(zp[j, g] for g in range(4))
            b = sum(zm[j, g] for g in range(4))
            r = sum(rootprod[j, g] for g in range(4))
            require(r*r == a*b, 'AS1_orbit_Cauchy_equality')
            coarse_numerator += 2*r
        require(fine == coarse_numerator/z, 'AS1_gauge_affinity_unchanged')
        # Forgetting physical atoms is a true Jensen improvement.
        whole_squared = 4*sum(zp.values())*sum(zm.values())/(z*z)
        require(fine*fine <= whole_squared, 'AS1_physical_coarsening')
    rows = []
    for n in (2, 3, 4, 10, 100, 1000):
        p = F(n**4-1, n**4+1)
        phi = F(2*n*n, n**4+1)
        require(p*p+phi*phi == 1, 'AS1_exact_affinity_root')
        actual = (1+n*n*phi)/(1+n*n)
        surrogate = (1+phi)/2
        require(actual <= F(3, 1+n*n), 'AS1_common_factor_bound')
        require(surrogate >= F(1, 2), 'AS1_surrogate_limit_floor')
        rows.append({'N': n, 'actual': str(actual), 'surrogate': str(surrogate)})
    return rows

def as2():
    m = 4
    states = [(y, bits) for y in range(2) for bits in product((0, 1), repeat=m)]
    # Strongly dependent private bits. Uniform positivity, not independence,
    # is used below. The quadratic sum term induces a common interaction.
    weights = {(y,b): 1 + (3+y)*(sum(b)+1)**2 + 2*b[0]*b[-1]
               for y,b in states}
    nu = normalized(weights)
    pmin = F(1)
    for y,b in states:
        for i in range(m):
            b0, b1 = list(b), list(b)
            b0[i], b1[i] = 0, 1
            x0, x1 = (y,tuple(b0)), (y,tuple(b1))
            pmin = min(pmin, F(weights[x1], weights[x0]+weights[x1]))
    rows = []
    for h0,h1 in ((1,1),(1,10**4),(10**5,1),(0,7)):
        hw = {(y,b): weights[y,b]*(h1 if y else h0) for y,b in states}
        nh = normalized(hw)
        for y,b in states:
            if not (h1 if y else h0):
                continue
            for i in range(m):
                b0,b1 = list(b),list(b)
                b0[i],b1[i] = 0,1
                x0,x1=(y,tuple(b0)),(y,tuple(b1))
                a = nh[x1]/(nh[x0]+nh[x1])
                bval = nu[x1]/(nu[x0]+nu[x1])
                require(a == bval, 'AS2_source_conditional_cancellation')
                require(a >= pmin, 'AS2_conditional_floor')
        good = [x for x in states if not any(x[1])]
        mass = sum(nh[x] for x in good)
        require(mass <= (1-pmin)**m, 'AS2_sequential_void_bound')
        rho = {x: (nh[x]/mass if x in good else F(0)) for x in states}
        require(sum(rho.values()) == 1, 'AS2_conditioned_normalization')
        require(entropy_vector(rho,nh) == log_vector(1/mass), 'AS2_exact_KL_conditioning_identity')
        # A reference with fixed nonzero bad mass and unchanged within-set
        # conditionals attains the binary data-processing entropy.
        delta = F(1,7)
        ref = {x: nh[x]*((1-delta)/mass if x in good else delta/(1-mass))
               for x in states}
        binary = defaultdict(F)
        add_scaled(binary,log_vector((1-delta)/mass),1-delta)
        add_scaled(binary,log_vector(delta/(1-mass)),delta)
        binary={p:a for p,a in binary.items() if a}
        require(entropy_vector(ref,nh) == binary, 'AS2_binary_entropy_chain_rule')
        rows.append({'source_weights':[h0,h1],'void_mass':str(mass),'conditional_floor':str(pmin)})
    # The inherited exponent lies strictly below four under pi>3.
    require(F(4)-F(22,9) > 0, 'AS2_refinement_exponent_positive')
    return rows

def block_counts(n):
    e = sum((n[mu]-1)*prod(n[r] for r in range(4) if r!=mu) for mu in range(4))
    p = sum((n[mu]-1)*(n[nu]-1)*prod(n[r] for r in range(4) if r not in (mu,nu))
            for mu,nu in combinations(range(4),2))
    pb = 2*sum((n[mu]+n[nu]-2)*prod(n[r] for r in range(4) if r not in (mu,nu))
               for mu,nu in combinations(range(4),2))
    return e,p,pb

def addunit(x,mu):
    y=list(x); y[mu]+=1
    return tuple(y)

def as3_geometry():
    rows=[]
    for n in ((2,2,2,2),(2,3,3,4),(3,3,3,3),(3,4,5,6),(4,4,4,4)):
        vertices=set(product(*(range(v) for v in n)))
        free={(x,mu) for x in vertices for mu in range(4) if addunit(x,mu) in vertices}
        p=pb=0
        for x in product(*(range(-1,v) for v in n)):
            for mu,nu in combinations(range(4),2):
                edges=((x,mu),(addunit(x,mu),nu),(addunit(x,nu),mu),(x,nu))
                count=sum(e in free for e in edges)
                if count==4:
                    p+=1
                elif count:
                    require(count == 1, 'AS3_boundary_face_one_private_edge')
                    pb+=1
        formula=block_counts(n)
        require((len(free),p,pb)==formula, 'AS3_exact_rectangular_counts')
        require(6*len(free)==4*p+pb, 'AS3_all_incident_faces_counted')
        rows.append({'sides':n,'E':len(free),'P':p,'P_boundary':pb})
    # Explicit algebra behind log(6*pi)<3: pi<22/7 and e^3 exceeds
    # its sixth-order positive Taylor polynomial.
    require(sum(F(3**j,factorial(j)) for j in range(7)) > F(132,7), 'AS3_log_cap_constant_certificate')
    return rows

def as3_retention():
    for den in (2,3,7,10,100):
        delta=F(1,den)
        for a,b in product(range(9),repeat=2):
            qp=1-delta+delta*F(a,8)
            qm=1-delta+delta*F(b,8)
            require(1-delta <= qp/qm <= 1/(1-delta), 'AS3_no_factor_two_log_interval')
            # Full scalar c_+,c_- may differ by arbitrarily large factors.
            zp=F(1+a,2+b)*10**a
            zm=F(1+b,2+a)*10**b
            require((zp*qp)/(zm*qm)/(zp/zm)==qp/qm, 'AS3_actual_scalar_retention')
    # Normalized full-sector affinity decomposition, not the CA2 skeleton
    # normalizer. Pythagorean parametrization keeps all square roots exact.
    for r,s in product(range(2,16),repeat=2):
        cp,sp=F(r*r-1,r*r+1),F(2*r,r*r+1)
        cm,sm=F(s*s-1,s*s+1),F(2*s,s*s+1)
        qp,qm=cp*cp,cm*cm
        delta=max(1-qp,1-qm)
        hg,hb=F(24,25),F(1)
        h=cp*cm*hg+sp*sm*hb
        require(h >= (1-delta)*hg, 'AS3_normalized_affinity_lower_transfer')
        require(abs(h-hg)<=delta, 'AS3_normalized_affinity_error')

def as3_scale():
    rows=[]
    # Pure arithmetic scale diagnostics, not measured Wilson data or an
    # asserted physical running trajectory. Exact comparisons use log2<1.
    for k in (4,8,12):
        beta=2**k
        n=2**(4*beta)
        e,p,pb=block_counts((n,n,n,n))
        twists=6*n*n
        q_upper=2*F(pb+twists,p)+F(8,beta)+F(e,p)*F(3+F(3*k,2),beta)
        delta_upper=2*(q_upper+F(1,p))  # epsilon=1/2 and t=beta
        if k==8:
            require(delta_upper < F(1,4), 'AS3_density_threshold_finite_example')
        if k==12:
            require(delta_upper < F(1,64), 'AS3_density_threshold_small_example')
        rows.append({'beta':beta,'side':'2^'+str(4*beta),'epsilon':'1/2',
                     'density_threshold_upper_decimal_diagnostic':float(delta_upper)})
    return rows

def main():
    report={'AS1_countercontrol':as1(),'AS2_source_tilts':as2(),
            'AS3_geometry':as3_geometry(),'AS3_scale':as3_scale()}
    as3_retention()
    report['assertions_by_family']=dict(sorted(checks.items()))
    report['assertion_total']=sum(checks.values())
    report['scope']='Exact finite algebra/geometry interfaces only; analytic original-Wilson proofs in AS1--AS3; no MC, no Lean, no external-model audit.'
    print(json.dumps(report,indent=2))

if __name__=='__main__':
    main()
