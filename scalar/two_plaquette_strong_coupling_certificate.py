"""Full-source shared-edge two-square spectral certificates, using exact rationals.

The certificate does not build or diagonalize a finite Clebsch--Gordan matrix.
It bounds the full infinite trace and uses a Rayleigh lower bound for the vacuum.
All admissible theta spin triples and their infinite tail are paid. The magnetic
multiplier is the actual two-square one, and the result holds for every finite
nonnegative magnetic coupling. No four-dimensional or continuum claim.
"""
from fractions import Fraction as F
from math import factorial
import json


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def bessel_interval(order, argument, terms=64):
    """Positive-series exact rational enclosure of I_order(argument)."""
    x=F(argument)
    require(order>=0 and x>=0 and terms>=1, 'Bessel inputs')
    if not x:
        value=F(int(order==0)); return value,value
    term=(x/2)**order/factorial(order)
    total=term
    for k in range(1,terms):
        term*=x*x/(4*k*(k+order))
        total+=term
    first=term*x*x/(4*terms*(terms+order))
    q=x*x/(4*(terms+1)*(terms+order+1))
    require(q<1, 'increase positive-series length')
    return total,total+first/(1-q)


def ceil_decimal(value,places=15):
    """Outward rounding using integer arithmetic only."""
    require(value>=0,'nonnegative decimal bound')
    scale=10**places
    n=(value.numerator*scale+value.denominator-1)//value.denominator
    return f'{n//scale}.{n%scale:0{places}d}'


def admissible_c(a,b):
    return range(abs(a-b),a+b+1,2)


def certify(beta,outer_cutoff,threshold,terms=64,magnetic=None):
    beta=F(beta); threshold=F(threshold); N=outer_cutoff
    require(beta>0 and N>=0 and 0<threshold<1,'model and threshold')
    ii=[bessel_interval(n,beta,terms) for n in range(2*N+2)]
    r=[F(1)]+[min(F(1),ii[n+1][1]/ii[1][0]) for n in range(1,2*N+1)]
    # Complete shared-edge channels for every pair of retained outer labels.
    # c extends to 2N; this is not a truncation to independent plaquette traces.
    partial=F(0); triples=0
    for a in range(N+1):
        for b in range(N+1):
            ab=(a+1)*(b+1)*r[a]**3*r[b]**3
            for c in admissible_c(a,b):
                partial+=ab*(c+1)*r[c]
                triples+=1
    A_N=sum((n+1)**2*r[n]**3 for n in range(N+1))
    # For every n>=N+1: r_n<=a_n=(beta/2)^n/(n+1)!.
    # Successive d_n^2 a_n^3 ratios are beta^3/[8(n+1)^2(n+2)],
    # decreasing in n. The bound does not assume monotonicity of Bessel ratios.
    first=(N+2)**2*((beta/2)**(N+1)/factorial(N+2))**3
    q=beta**3/(8*(N+2)**2*(N+3))
    require(q<1,'increase outer cutoff for geometric trace tail')
    A_tail=first/(1-q)
    # CG dimension identity: sum_{c admissible}(c+1)=(a+1)(b+1).
    # With r_c<=1, omitted triples are bounded by 2 A_N A_tail+A_tail^2.
    tail=2*A_N*A_tail+A_tail*A_tail
    D_upper=partial+tail
    trial_multiplier=F(1)
    if magnetic is not None:
        magnetic=F(magnetic)
        require(magnetic>=0,'nonnegative magnetic coupling')
        il=[bessel_interval(n,magnetic,terms) for n in range(N+2)]
        if magnetic:
            rm=[F(1)]+[il[n+1][0]/il[1][1] for n in range(1,N+1)]
        else:
            rm=[F(1)]+[F(0)]*N
        rb=[F(1)]+[ii[n+1][0]/ii[1][1] for n in range(1,2*N+1)]
        trial_multiplier=F(0)
        for a in range(N+1):
            for b in range(N+1):
                ab=(a+1)*(b+1)*rb[a]**3*rb[b]**3*rm[a]**2*rm[b]**2
                for c in admissible_c(a,b):
                    trial_multiplier+=ab*(c+1)*rb[c]
        require(trial_multiplier>=1,'constant term in exact Rayleigh expansion')
    rho_upper=D_upper/trial_multiplier-1
    require(rho_upper>=0,'trace includes normalized constant mode')
    require(rho_upper<threshold,'threshold not certified')
    buffer=1
    while threshold**buffer+2*threshold**(2*buffer)>=F(1,8):
        buffer+=1
    tv=threshold**buffer+2*threshold**(2*buffer)
    return {
      'electric_beta':str(beta),
      'magnetic_lambda':'every finite lambda >= 0' if magnetic is None else str(magnetic),
      'outer_cutoff_a_b':N,
      'shared_label_c_max_in_finite_sum':2*N,
      'admissible_triples_in_finite_sum':triples,
      'bessel_terms':terms,
      'full_rho_upper_decimal_outward':ceil_decimal(rho_upper),
      'certified_exact_rho_threshold':str(threshold),
      'omitted_full_trace_bound_over_E_M_squared_decimal_outward':ceil_decimal(tail,35),
      'full_spectrum_dimensionless_gap_lower':f'log({1/threshold})',
      'sufficient_each_buffer_steps':buffer,
      'all_source_window_TV_upper_exact':str(tv),
      'all_source_window_TV_upper_decimal_outward':ceil_decimal(tv),
      'exact_acceptance':True,
      'scope':'full gauge-invariant theta-graph Hilbert space for seven-edge two-square graph, actual MKM transfer and Perron normalization',
      'method':'normalized spin-network sup norm + infinite trace + trial M Rayleigh lower bound + exact positive Bessel series',
      'rayleigh_lower_uses_magnetic_character_expansion':magnetic is not None,
      'not_claimed':'four-dimensional volume-uniform estimate, weak-coupling continuum limit, Lean formalization',
    }


def exact_dimension_identity_check(max_label=16):
    for a in range(max_label+1):
        for b in range(max_label+1):
            require(sum(c+1 for c in admissible_c(a,b))==(a+1)*(b+1),
                    'Clebsch--Gordan dimension arithmetic')


def main():
    exact_dimension_identity_check()
    cases=[(F(1,2),8,F(1,64)),(F(1),8,F(1,16)),
           (F(3,2),8,F(1,8)),(F(2),8,F(1,3)),(F(5,2),10,F(11,16))]
    results=[certify(*case) for case in cases]
    results.extend(certify(b,N,q,magnetic=b) for b,N,q in [(F(1),8,F(1,32)),(F(2),8,F(4,15)),(F(5,2),10,F(1,2))])
    print(json.dumps({'status':'exact rational full-source certificates',
      'normalization':'Mbar=exp(lambda*(h1+h2-2)/2); h_i=ReTr(H_i)/2',
      'certificates':results},indent=2))


if __name__=='__main__':
    main()
