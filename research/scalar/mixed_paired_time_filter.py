"""Exact finite transfer checks for positive and signed time weights."""

import json
from itertools import product

import sympy as s
from scipy.special import ive


def norm2(a):
    return s.trace(a.T*a)


def pairs(transfer, insertion, h):
    z = s.trace(transfer**(2*h))
    mu = s.trace(insertion*transfer**(2*h-1))/z
    c = insertion-mu*transfer
    mats = [transfer**j*c*transfer**(h-1-j) for j in range(h)]
    return [(mats[j]+mats[h-1-j])/2 for j in range((h-1)//2,-1,-1)],z


def gram(mats,z):
    return s.Matrix([[s.trace(a.T*b)/z for b in mats] for a in mats])


def two_spins():
    q = s.Rational(1,2)
    one = s.Matrix([[1+q,1-q],[1-q,1+q]])/2
    t = s.kronecker_product(one,one)
    cfg = list(product((-1,1),repeat=2))
    swap = s.zeros(4)
    for i,st in enumerate(cfg):
        swap[cfg.index(st[::-1]),i] = 1
    obs = s.diag(*(a+s.Rational(1,3)*a*b for a,b in cfg))
    site = (obs*t+t*obs)/2
    c = (site+swap*site*swap.T)/2
    mats,z = pairs(t,c,5)
    g = gram(mats,z)
    weights = s.Matrix([s.Rational(101,9),-12,s.Rational(16,9)])
    assert sum(weights)==1
    var = (weights.T*g*weights)[0]
    diagonal_floor = 2*q**10/(9*z)
    assert var == diagonal_floor
    assert g*weights == s.ones(3,1)*var
    assert gram(pairs(t,site,5)[0],z)[0,0] > g[0,0]
    three,z6 = pairs(t,c,3)
    gc = gram(three,z6)
    d = three[1]-three[0]
    double_comm = t*(t*c-c*t)-(t*c-c*t)*t
    assert double_comm == 2*d
    cross = s.trace(three[0]*d)/z6
    dvar = norm2(d)/z6
    a = -cross/dvar
    assert a<0
    j = [s.trace(c*t**i*c*t**(4-i))/z6 for i in range(3)]
    assert s.trace(c*t**5) == 0
    assert j[2]==gc[0,0] and j[1]-j[2]==cross and (j[0]-4*j[1]+3*j[2])/2==dvar
    filtvar = norm2(three[0]+a*d)/z6
    return {
        "transfer_eigenvalues": ["1","1/2","1/2","1/4"],
        "H5_three_pairs_gram": [[str(g[i,j]) for j in range(3)] for i in range(3)],
        "H5_signed_weights_centre_to_edge": [str(k) for k in weights],
        "H5_centre_variance": float(g[0,0]), "H5_signed_variance": float(var),
        "H5_exact_equal_energy_floor": str(diagonal_floor),
        "H3_positive_central_variance": float(gc[0,0]), "H3_optimal_edge_weight":str(a),
        "H3_signed_variance":float(filtvar), "H3_covariance_centre_difference":float(cross),
    }


def null_space():
    v = s.Matrix([1,-1,0]); n = s.Matrix([1,1,-2])
    t = s.ones(3)/3+v*v.T/12
    obs = s.diag(1,0,-1)
    c = (obs*t+t*obs)/2
    mats,z = pairs(t,c,3)
    assert t*n==s.zeros(3,1) and mats[0]*n==s.zeros(3,1)
    edge = norm2(mats[1]*n)/(norm2(n)*z)
    assert edge>0 and min(t)>0
    return {"transfer_eigenvalues": ["1","1/6","0"], "central_null_column_weight":0,
            "symmetric_edge_null_column_weight":str(edge)}


def centre_signs(size):
    def sign(x,axis):
        return (-1)**(0 if axis==0 else x[0] if axis==1 else x[0]+x[1])
    def step(x,axis):
        y=list(x)
        y[axis]=(y[axis]+1)%size
        return tuple(y)
    count=0
    for x in product(range(size),repeat=3):
        for mu in range(3):
            for nu in range(mu+1,3):
                assert sign(x,mu)*sign(step(x,mu),nu)*sign(step(x,nu),mu)*sign(x,nu)==-1
                count+=1
    return count


if __name__=="__main__":
    print(json.dumps({"two_spins":two_spins(),"null_check":null_space(),
                      "wilson_all_minus_magnetic_count":{n:centre_signs(n) for n in (4,12,24)},
                      "wilson_half_fractional_commutator_bound":{
                          str(b):float((1-ive(2,6*b)/ive(1,6*b))/2) for b in (2.299188,2.510363)}},indent=2))
