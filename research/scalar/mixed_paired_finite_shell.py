"""Outward rational budgets for local hot/cold Wilson observables in two finite boxes."""
from fractions import Fraction as Q
from math import factorial


def budget(side,beta,hot,cold,one_step,source_norm=8,width=6,source_degree=2):
    tolerance=Q(1,10**6)
    # The certified minorization is specifically 2/kappa > one_step.
    k=int((cold-width-1)*one_step)
    assert k>0 and sum((Q(1,factorial(j)) for j in range(6)),Q(0))>Q(27,10)
    cooling_upper=(4*source_norm/one_step)*Q(10,27)**k
    assert cooling_upper<tolerance
    mu=2*beta
    faces=6*side**3*(hot+cold)
    degree=int(mu)
    while True:
        j=degree+1
        # Drop the factor exp(-mu) from above and dominate the remaining series geometrically.
        face_tail=mu**j/factorial(j)/(1-mu/(j+1))
        quadrature_upper=2*source_norm*faces*face_tail
        if quadrature_upper<tolerance:
            break
        degree+=1
    M=6*degree+source_degree
    A=2*((M+2)//2)
    R=(M//2+2)//2
    print(f"L={side} cooling exponent {k}, cooling bound {float(cooling_upper):.5e}, "
          f"face cutoff {degree}, quadrature bound {float(quadrature_upper):.5e}, "
          f"nodes/link {A*A*R}, binary length of cold circumference {cold.bit_length()}")


if __name__=="__main__":
    budget(3,Q("2.299188"),12,2*10**35,Q(735,10**36))
    budget(6,Q("2.510363"),24,5*10**259,Q(144,10**259))
