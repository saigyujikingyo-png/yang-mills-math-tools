"""Small genuine lattice checks. No continuum or four-dimensional thermodynamic conclusion."""
from itertools import product,combinations
from math import exp
import numpy as np


def quat():
    # Signed units represented by (sign, two low bits).
    mult=np.zeros((8,8),int)
    for a,b in product(range(8),repeat=2):
        x,y=a%4,b%4
        neg=(x==y and x!=0) or (x,y) in [(2,1),(3,2),(1,3)]
        mult[a,b]=(a^b)^(4*int(neg))
    inv=np.argmin(mult,axis=1)
    return mult,inv,np.array([1.,0.,0.,0.,-1.,0.,0.,0.])


def one_vertex(group,beta):
    """Pure Wilson on one spatial vertex with three loops and one temporal link.
    Keep all sectors. Average simultaneous conjugation by that temporal link.
    """
    m,inv,u=group
    n=len(m)
    configs=np.array(list(product(range(n),repeat=3)))
    orbits={}
    for state in map(tuple,configs):
        canonical=min(tuple(m[m[t,list(state)],inv[t]]) for t in range(n))
        orbits[canonical]=orbits.get(canonical,0)+1
    v=np.asarray(list(orbits))
    p=np.array(list(orbits.values()))/len(configs)
    cost=np.zeros(len(v))
    for i,j in combinations(range(3),2):
        a,b=v[:,i],v[:,j]
        cost+=1-u[m[m[a,b],inv[m[b,a]]]]
    weights=np.sqrt(p)*np.exp(-.5*beta*cost)
    T=np.zeros((len(v),len(v)))
    for t in range(n):
        w=m[m[t,v],inv[t]]
        electric=(1-u[m[v[:,None,:],inv[w][None,:,:]]]).sum(-1)
        T+=np.exp(-beta*electric)/n
    T*=np.outer(weights,weights)
    direct=0.
    for edges in product(range(n),repeat=4):
        curl=sum(1-u[m[m[a,b],inv[m[b,a]]]] for a,b in combinations(edges,2))
        direct+=exp(-beta*curl)/n**4
    assert abs(np.trace(T)-direct)<1e-11
    assert np.allclose(T,T.T,atol=1e-14)
    return T


def parity(beta):
    return one_vertex((np.array([[0,1],[1,0]]),np.arange(2),np.array([1.,-1.])),beta)


def quaternion(beta):
    T=one_vertex(quat(),beta)
    assert len(T)==176
    return T
