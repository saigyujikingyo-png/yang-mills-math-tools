"""Exact magnetic-weighted full trace certificates for the shared-edge theta graph.

No floating eigenvalues or truncated-matrix positivity are accepted as evidence.
Finite electric channels, magnetic integrals, and infinite electric trace tails
are enclosed by exact rational arithmetic. Only the Python standard library.
"""
from fractions import Fraction as F
from math import factorial, comb
from functools import lru_cache
import json

def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def bessel_interval(order, argument, terms=64):
    """Exact rational enclosure from the positive modified-Bessel series."""
    x=F(argument)
    require(order>=0 and x>=0 and terms>=1,'Bessel inputs')
    if not x:
        value=F(int(order==0)); return value,value
    term=(x/2)**order/factorial(order); total=term
    for k in range(1,terms):
        term*=x*x/(4*k*(k+order)); total+=term
    first=term*x*x/(4*terms*(terms+order))
    ratio=x*x/(4*(terms+1)*(terms+order+1))
    require(ratio<1,'increase positive-series length')
    return total,total+first/(1-ratio)


def ceil_decimal(value,places=15):
    require(value>=0,'nonnegative outward bound')
    scale=10**places
    n=(value.numerator*scale+value.denominator-1)//value.denominator
    return f'{n//scale}.{n%scale:0{places}d}'


def admissible_c(a,b):
    return range(abs(a-b),a+b+1,2)


@lru_cache(maxsize=None)
def six_j_squared(a,b,c,d,e,f):
    """Exact factorial Racah formula; all arguments are twice the spins.

    DLMF 34.4.2. Squaring removes every triangle square root. This is an
    independent calculation of the finite recoupling data used below.
    """
    triangles=((a,b,c),(a,e,f),(d,b,f),(d,e,c))
    delta_squared=F(1)
    for x,y,z in triangles:
        if min(x,y,z)<0 or (x+y+z)%2 or x+y<z or x+z<y or y+z<x:
            return F(0)
        delta_squared*=F(factorial((x+y-z)//2)*factorial((x-y+z)//2)
                         *factorial((-x+y+z)//2),factorial((x+y+z)//2+1))
    lower=[sum(t)//2 for t in triangles]
    upper=[(a+b+d+e)//2,(b+c+e+f)//2,(c+a+f+d)//2]
    total=F(0)
    for z in range(max(lower),min(upper)+1):
        denominator=1
        for t in lower:
            denominator*=factorial(z-t)
        for t in upper:
            denominator*=factorial(t-z)
        total+=F((-1)**z*factorial(z+1),denominator)
    return delta_squared*total*total


def poly_mul(p,q):
    out=[0]*(len(p)+len(q)-1)
    for i,a in enumerate(p):
        for j,b in enumerate(q):
            out[i+j]+=a*b
    return out


@lru_cache(maxsize=None)
def radial_square_polynomial(n,l):
    """Integer coefficients in v=x^2 of (1-x^2)^l C_(n-l)^(l+1)(x)^2."""
    require(0<=l<=n,'radial labels')
    p=n-l; alpha=l+1
    gegen=[0]*(p+1)
    for k in range(p//2+1):
        power=p-2*k
        coefficient=(-1)**k*factorial(alpha+p-k-1)*2**power
        denominator=factorial(alpha-1)*factorial(k)*factorial(power)
        require(coefficient%denominator==0,'integral Gegenbauer coefficient')
        gegen[power]=coefficient//denominator
    square=poly_mul(gegen,gegen)
    require(all(square[k]==0 for k in range(1,len(square),2)),'even square')
    square_v=square[::2]
    binomial=[(-1)**k*comb(l,k) for k in range(l+1)]
    result=tuple(poly_mul(square_v,binomial))
    require(len(result)==n+1,'radial squared degree')
    H=F(factorial(n+l+1),2**(2*l)*factorial(n-l)*(n+1)*factorial(l)**2)
    return result,H


@lru_cache(maxsize=None)
def catalan(k):
    return comb(2*k,k)//(k+1)


@lru_cache(maxsize=None)
def radial_moments(n,l,terms):
    p,H=radial_square_polynomial(n,l)
    values=[]
    for k in range(terms):
        numerator=sum(c*catalan(k+j)*4**(n-j) for j,c in enumerate(p))
        value=F(numerator*H.denominator,4**(k+n)*H.numerator)
        require(0<=value<=1,'normalized squared radial moment range')
        values.append(value)
    require(values[0]==1,'exact Gegenbauer Haar normalization')
    return tuple(values)


def cosh_terms_and_tail(lam,terms):
    lam=F(lam)
    coefficients=[F(1)]
    for k in range(1,terms):
        coefficients.append(coefficients[-1]*lam*lam/((2*k-1)*(2*k)))
    first=coefficients[-1]*lam*lam/((2*terms-1)*(2*terms))
    ratio=lam*lam/((2*terms+1)*(2*terms+2))
    require(ratio<1,'increase magnetic moment series length')
    return coefficients,first/(1-ratio)


def radial_tilt_upper(n,l,coefficients,tail,Z_lower):
    moments=radial_moments(n,l,len(coefficients))
    partial=sum(c*m for c,m in zip(coefficients,moments))
    return (partial+tail)/Z_lower


@lru_cache(maxsize=None)
def recoupling_squared(n,m):
    """Exact U_(q,l)^2 from the shared Casimir Jacobi recurrence.

    q=2c ranges over admissible shared labels; l=0,...,min(n,m).
    Row and column normalization are checked as exact rational identities.
    """
    L=min(n,m)
    diag=[F(n*(n+2)+m*(m+2),4)-F(l*(l+1),2) for l in range(L+1)]
    off2=[F((l+1)**2*((n+1)**2-(l+1)**2)*((m+1)**2-(l+1)**2),
            4*(2*l+1)*(2*l+3)) for l in range(L)]
    rows=[]
    for q in admissible_c(n,m):
        E=F(q*(q+2),4)
        P_prev=F(0); P=F(1); prod=F(1)
        initial=F(q+1,(n+1)*(m+1))
        weights=[]
        for l in range(L+1):
            weights.append(initial*P*P/prod)
            expected=(q+1)*(2*l+1)*six_j_squared(n,m,q,m,n,2*l)
            require(weights[-1]==expected,'independent exact factorial 6j square')
            if l<L:
                P_next=(E-diag[l])*P-(off2[l-1]*P_prev if l else 0)
                P_prev,P=P,P_next
                prod*=off2[l]
            else:
                terminal=(E-diag[l])*P-(off2[l-1]*P_prev if l else 0)
                require(terminal==0,'exact shared-Casimir eigenvalue termination')
        require(sum(weights)==1,'recoupling row norm')
        rows.append((q,tuple(weights)))
    for l in range(L+1):
        require(sum(weights[l] for _,weights in rows)==1,'recoupling column norm')
    return tuple(rows)


def trace_tail(beta,N,r_upper):
    A_N=sum((n+1)**2*r_upper[n]**3 for n in range(N+1))
    first=(N+2)**2*((beta/2)**(N+1)/factorial(N+2))**3
    q=beta**3/(8*(N+2)**2*(N+3))
    require(q<1,'increase trace-tail cutoff')
    A_tail=first/(1-q)
    return 2*A_N*A_tail+A_tail*A_tail


def certify(beta,lam,N,threshold,bessel_terms=64,magnetic_terms=64):
    beta=F(beta);lam=F(lam);threshold=F(threshold)
    require(beta>0 and lam>0 and N>=0 and 0<threshold<1,'parameters')
    ib=[bessel_interval(n,beta,bessel_terms) for n in range(2*N+2)]
    il=[bessel_interval(n,lam,bessel_terms) for n in range(N+2)]
    rb_lo=[F(1)]+[ib[n+1][0]/ib[1][1] for n in range(1,2*N+1)]
    rb_hi=[F(1)]+[min(F(1),ib[n+1][1]/ib[1][0]) for n in range(1,2*N+1)]
    rm_lo=[F(1)]+[il[n+1][0]/il[1][1] for n in range(1,N+1)]
    Z_lo=2*il[1][0]/lam
    coefficients,mag_tail=cosh_terms_and_tail(lam,magnetic_terms)
    A={(n,l):radial_tilt_upper(n,l,coefficients,mag_tail,Z_lo)
       for n in range(N+1) for l in range(n+1)}
    partial_trace=F(0);trial=F(0);triples=0;angular_terms=0
    for n in range(N+1):
        for m in range(n,N+1):
            symmetry=1 if n==m else 2
            rows=recoupling_squared(n,m)
            diagonal=[sum(weights[l]*rb_hi[q] for q,weights in rows)
                      for l in range(min(n,m)+1)]
            partial_trace+=symmetry*rb_hi[n]**3*rb_hi[m]**3*sum(
                diagonal[l]*A[n,l]*A[m,l] for l in range(min(n,m)+1))
            trial+=symmetry*(n+1)*(m+1)*rb_lo[n]**3*rb_lo[m]**3*rm_lo[n]**2*rm_lo[m]**2*sum(
                (q+1)*rb_lo[q] for q,_ in rows)
            triples+=symmetry*len(rows)
            angular_terms+=symmetry*(min(n,m)+1)
    tail=trace_tail(beta,N,rb_hi)
    S_upper=partial_trace+tail
    require(trial>=1,'constant-mode trial contribution')
    rho=S_upper/trial-1
    require(rho>=0,'trace versus lower Rayleigh')
    require(rho<threshold,'requested full-source ratio not certified')
    b=1
    while threshold**b+2*threshold**(2*b)>=F(1,8):b+=1
    tv=threshold**b+2*threshold**(2*b)
    return {
      'beta':str(beta),'magnetic_lambda':str(lam),'outer_cutoff':N,
      'max_shared_label':2*N,'complete_spin_triples_in_finite_sum':triples,
      'angular_terms':angular_terms,'bessel_positive_series_terms':bessel_terms,
      'magnetic_cosh_terms':magnetic_terms,
      'all_retained_recouplings_checked_by_exact_Racah_factorial_formula':True,
      'full_rho_upper_decimal_outward':ceil_decimal(rho),
      'certified_exact_rho_threshold':str(threshold),
      'electric_trace_tail_over_E_M_squared_decimal_outward':ceil_decimal(tail,30),
      'magnetic_series_tail_per_normalized_diagonal_decimal_outward':ceil_decimal(mag_tail/Z_lo,50),
      'sufficient_each_buffer_steps':b,'all_source_window_TV_upper_exact':str(tv),
      'dimensionless_gap_lower':f'log({1/threshold})',
      'exact_acceptance':True,
      'scope':'complete gauge-invariant seven-edge two-square Hilbert space; actual magnetic transfer and Perron normalization',
      'method':'magnetic-weighted full trace, rational recoupling squares, exact radial moments, Rayleigh trial M, infinite electric trace tail',
      'not_claimed':'four-dimensional or volume-uniform gap, continuum limit, Lean formal proof',
    }


def negative_controls():
    """A failed certificate gate is not a counterexample to a sharper bound."""
    controls=[
        ('overstrong requested threshold',(4,4,10,F(1,8)),
         'requested full-source ratio not certified'),
        ('unpaid infinite trace tail',(16,16,2,F(1,4)),
         'increase trace-tail cutoff'),
    ]
    records=[]
    for name,args,expected in controls:
        try:
            certify(*args)
        except ArithmeticError as error:
            require(str(error)==expected,'unexpected negative-control failure')
            records.append({'control':name,'rejected':True,'reason':str(error)})
        else:
            raise ArithmeticError('negative control unexpectedly accepted')
    return records


def main():
    cases=[(1,1,8,F(1,16)),(2,2,8,F(1,16)),(4,4,10,F(1,4)),
           (8,8,16,F(1,4)),(16,16,22,F(1,4))]
    results=[certify(*case) for case in cases]
    rejected=negative_controls()
    print(json.dumps({'status':'exact rational full-source magnetic certificates',
      'normalization':'Mbar=exp(lambda*(h1+h2-2)/2); h_i=ReTr(H_i)/2',
      'exact_factorial_Racah_comparisons':six_j_squared.cache_info().currsize,
      'negative_controls':rejected,'certificates':results},indent=2))


if __name__=='__main__': main()
