"""Wilson transfer bounds for a 4^3 spatial torus at fixed temporal coupling."""
import argparse
from fractions import Fraction as F
from itertools import product
import json

from columns.certificate import bessel, exp_upper, lower, upper
from .ir_two_link_window import RAW, upper_on


TEMPORAL_BETA = F("2.299188")
MAGNETIC_LIMIT = F(1, 200000)
VOLUME = 64
SOURCE_NORM = F(8, 3)


def four_cycles():
    """Unoriented simple length-four cycles of the periodic spatial graph."""
    cycles = set()
    for site in product(range(4), repeat=3):
        def visit(path):
            last = path[-1]
            for axis in range(3):
                for direction in (-1,1):
                    nxt = list(last)
                    nxt[axis] = (nxt[axis]+direction) % 4
                    nxt = tuple(nxt)
                    if len(path) == 4:
                        if nxt == site:
                            edges = (tuple(sorted(pair)) for pair in zip(path, path[1:]+[site]))
                            cycles.add(tuple(sorted(edges)))
                    elif nxt not in path:
                        visit(path+[nxt])
        visit([site])
    assert len(cycles) == 3*VOLUME+3*VOLUME//4
    return len(cycles)


def kinetic_trace():
    """Bound the nonvacuum gauge-invariant trace Tr K^10 by occupied supports."""
    i1_lo,i1_hi = bessel(1,TEMPORAL_BETA)
    limit = 6
    weight = F(0)
    coefficients = {}
    for label in range(1,limit+1):
        lo,hi = bessel(label+1,TEMPORAL_BETA)
        coefficients[label] = lower(lo/i1_hi),upper(hi/i1_lo)
        term = (label+1)**2*coefficients[label][1]**10
        weight += term
    # Ratio of successive terms in the tail decreases with the label.
    tail_ratio = F((limit+2)**2,(limit+1)**2)*(TEMPORAL_BETA/(2*(limit+2)))**10
    weight = upper(weight+term*tail_ratio/(1-tail_ratio))
    cycles4 = four_cycles()
    u = weight
    assert 5*u<1
    long_cycles = F(VOLUME,10)*(5*u)**6/(1-5*u)
    trace = upper(exp_upper(3*VOLUME*u)*(cycles4*u**4+long_cycles))
    rlo,rhi = coefficients[1]
    return rlo,rhi,coefficients[2][1],u,trace


def signed_polynomial():
    num = [F(0)]*11
    for k,c in enumerate(RAW,2):
        num[k-1] += F(c,12)
        num[11-k] += F(c,12)
    return num


def bounds(magnetic_beta):
    if not 0 <= magnetic_beta <= MAGNETIC_LIMIT:
        raise ValueError("This certificate covers 0 <= spatial beta <= 1/200000")
    rlo,rhi,r2,u,z0 = kinetic_trace()
    xlo,xhi = lower(rlo**4),upper(rhi**4)
    rest = upper(max(rhi**5,rhi**3*r2))
    gap = lower(xlo-rest)
    size = 3*VOLUME*magnetic_beta
    e = exp_upper(size)
    eps = e-1
    # g0=(1+x)/sqrt(24V) in norm. 39.192 exceeds sqrt(1536).
    assert F(39192,1000)**2 >= 24*VOLUME
    haar_norm = lower((1+xlo)/F(39192,1000))
    vacuum_deviation = upper(2*eps/(1-xhi-eps))
    vector_error = upper(SOURCE_NORM*(eps+vacuum_deviation))
    source_low = lower(haar_norm-vector_error)
    projection_error = upper(2*eps/(gap-2*eps))
    sine = upper(vector_error/haar_norm+projection_error)
    top_weight = lower(1-sine*sine)
    # Min-max comparison of K^(1/2) D^2 K^(1/2) with K.
    ceiling = upper(xhi*e**2)
    top_floor = lower((xlo-eps)/e)
    trace = upper(exp_upper(20*size)*z0)
    excited = upper((SOURCE_NORM*e)**2*trace)
    thermal_cap = upper(ceiling**4+ceiling**6+excited/source_low**2)
    assert top_weight>0 and source_low>0 and 0<top_floor<ceiling<F(1,3)
    # For x<=ceiling, b(x) >= slope*x by dropping positive terms.
    slope = lower((3-30*(ceiling+ceiling**7)-88*(ceiling**3+ceiling**5))/12)
    assert slope>0
    # Uniform paired L/W1 >= -1/64 on the full positive thermal spectrum.
    num = signed_polynomial()
    negative = {j:-c for j,c in enumerate(num)}
    negative[0] -= F(1,64)
    negative[10] -= F(1,64)
    assert upper_on(negative,F(0),F(1),7)<=0
    # L per unnormalised thermal trace. Multiplication by Z>0 leaves its sign.
    signed_lower = lower(slope*top_floor*top_weight*source_low**2-excited/64)
    assert signed_lower>0 and thermal_cap<F(1,96)
    return {key:str(value) for key,value in {
        "beta_t":TEMPORAL_BETA, "beta_s_upper":magnetic_beta,
        "r_lower":rlo,"r_upper":rhi,"next_coefficient_upper":r2,
        "single_edge_trace_tail":u,"kinetic_excited_trace_10":z0,
        "pure_E_unperturbed_gap_lower":gap,"vacuum_vector_error":vacuum_deviation,
        "insertion_vector_error":vector_error,"source_norm_lower":source_low,
        "leading_cluster_projection_error":projection_error,"vacuum_top_weight_lower":top_weight,
        "largest_excited_transfer_upper":ceiling,"leading_shear_transfer_lower":top_floor,
        "thermal_excited_trace_10":trace,"excited_W1_numerator_upper":excited,
        "W5_over_W1_upper":thermal_cap,"signed_L_trace_numerator_lower":signed_lower,
        "inverse_overlap_lower_all_vacuum_times":top_weight}.items()}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--beta-s",type=F,default=MAGNETIC_LIMIT)
    print(json.dumps(bounds(parser.parse_args().beta_s),indent=2))
