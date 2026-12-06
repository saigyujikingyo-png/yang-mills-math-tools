"""Exact finite-law checks for the source-weighted connection budget.

This is not a Wilson simulation or a verification of its switching hypothesis.
"""
from fractions import Fraction as Q
import json


def moment_checks(values, probabilities):
    mean = sum(x*p for x,p in zip(values,probabilities))
    centered = [x-mean for x in values]
    variance = sum(x*x*p for x,p in zip(centered,probabilities))
    fourth = sum(x**4*p for x,p in zip(centered,probabilities))
    difference_fourth = sum((x-y)**4*p*q for x,p in zip(centered,probabilities)
                            for y,q in zip(centered,probabilities))
    assert difference_fourth == 2*fourth + 6*variance**2
    return variance, fourth, difference_fourth


rows=[]
for den in [2,3,5,17,100,10000]:
    epsilon=Q(1,den)
    variance,fourth,d4=moment_checks([Q(0),Q(1)],[1-epsilon,epsilon])
    probability=2*epsilon*(1-epsilon)
    alpha=probability/(2*variance)
    kappa=fourth/variance**2
    K_squared=(kappa+3)/2
    assert alpha==1
    assert K_squared*probability==1
    rows.append({'epsilon':str(epsilon),'connection_probability':str(probability),
                 'source_weighted_fraction':str(alpha),'K_squared':str(K_squared),
                 'squared_holder_bound':str(K_squared*probability)})

for den in range(3,20):
    moment_checks([Q(-2),Q(1),Q(3)], [Q(1,den),Q(1,den),1-Q(2,den)])

print(json.dumps({'scope':'finite-law algebra only; no Wilson switching or mass-gap claim',
                  'fourth_moment_identity':'exact',
                  'rare_event_saturation':rows},indent=2))
