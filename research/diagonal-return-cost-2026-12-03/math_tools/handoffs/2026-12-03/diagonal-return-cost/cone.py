"""Full Gram checks. Exact real-atom controls and independent free lattice quadratures."""
from fractions import Fraction as Q
from itertools import product
from math import sqrt
import json, argparse

def read_row(C,p):
    # C must contain ordinary two-point entries, including both signs via reflection.
    t=list(p)
    def bil(f):
        return sum(p[i]*p[j]*f(i,j) for i,j in product(t,repeat=2))
    def G(i,j):
        return (C(0,abs(i-j))-C(0,i+j+2))/2
    W=bil(lambda i,j:2*(C(i+j,0)-C(i+j,2)))
    J=bil(lambda i,j:C(i,j)-C(i,j+2))
    g=bil(G)
    diag=[G(i,i) for i in t]
    return W,J,g,diag

def exact():
    count=0
    for data in [[(Q(1,2),1)],[(Q(0),1),(Q(1),1),(Q(3,4),3)],
                 [(Q(1,7),2),(Q(2,3),4),(Q(9,10),3)]]:
        # This is a moment algebra check only. No full diagonal RP claim.
        def C(i,j):return sum(w*s**(i+j) for s,w in data)
        for a in product(range(-2,3),repeat=3):
            p=dict(zip((1,2,3),a))
            W,J,G,_=read_row(C,p)
            assert W==2*J and G>=0 and J*J<=W*G
            count+=1
    # An arbitrary normal disk measure without the cone fails.
    x,y=Q(4,5),Q(3,5)
    re=1-x*x+y*y
    im=2*x*y
    ratio=(Q(3,4)*re+im)/(Q(5,4)*re)
    assert ratio==Q(5,3) and ratio*ratio>2
    return dict(real_moment_cases=count,disk_only_ratio=str(ratio))

def lattice():
    import numpy as np
    mesh=1<<14
    theta=2*np.pi*np.arange(mesh)/mesh
    co=np.cos(theta)
    cases=0
    for A in (2.00025,2.04,2.5,4.0):
        # ordinary time then x, and rotated time then tangent
        gap=np.sqrt((A-co)**2-1)
        s=1/(A-co+gap)
        gap_d=np.sqrt(A*A-4*co*co)
        z=np.exp(1j*theta)*2*co/(A+gap_d)
        assert np.max(abs(1-z*z)-sqrt(2)*(1-abs(z)**2))<1e-12
        def C(i,j):return np.mean(s**i*np.cos(j*theta)/gap)
        idx=np.array([0,1,2,3,5,9,16],dtype=int)
        def mat(fun):return np.array([[fun(i,j) for j in idx] for i in idx])
        W=mat(lambda i,j:2*(C(i+j,0)-C(i+j,2)))
        J=mat(lambda i,j:C(i,j)-C(i,j+2))
        G=mat(lambda i,j:(C(0,abs(i-j))-C(0,i+j+2))/2)
        assert np.linalg.eigvalsh(np.block([[W,J],[J.T,G]]))[0]>-2e-12
        assert np.linalg.eigvalsh(sqrt(2)*(J+J.T)-W)[0]>-2e-12
        for i,j in product(idx,repeat=2):
            assert abs(C(i,j)-np.mean(z**i*np.conj(z)**j/gap_d))<1e-12
            cases+=1
    return dict(free_covariance_pairs=cases,mesh=mesh,full_gram_size=2*len(idx),
                tolerance='2e-12',diagnostic_only=True)

def run():
    parser=argparse.ArgumentParser()
    parser.add_argument('--moments',help='JSON with strings for p={index:coefficient}, C={"i,j":value}')
    a=parser.parse_args()
    if not a.moments:return dict(**exact(),**lattice())
    with open(a.moments) as f:table=json.load(f)
    p={int(i):Q(str(v)) for i,v in table['p'].items()}
    assert p and min(p)>=0 and any(p.values())
    def C(i,j):return Q(str(table['C'][f'{i},{j}']))
    W,J,G,diag=read_row(C,p)
    return dict(W=str(W),J=str(J),G=str(G),diagonal=list(map(str,diag)),
                linear_pass=bool(J>=0 and 8*J*J>=W*W and W>=0),
                cauchy_pass=bool(G>=0 and W>=0 and J*J<=W*G),
                combined_squared_fraction=str(J*J/(W*G)) if W>0 and G>0 else None,
                status='algebra only, no sampling or limiting allowance')
if __name__=='__main__':print(json.dumps(run(),indent=2))
