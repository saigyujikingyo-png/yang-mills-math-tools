"""Dyadic costs of the full-block restart. No arithmetic of dimension R is needed."""
from fractions import Fraction as Q
from itertools import product
from math import log2
import json
import numpy as np


def envelope(J,m):
    assert J>=2 and m>=8*J+6
    L=2**m
    logR=2**(7*J+1)*m*L
    assert logR==256*128**(J-1)*m*L
    assert 2*108*16*J**2*(2*J+3)**3*(2*J+1)<=2**(16*J)
    assert 45**3*(2*J+1)**9<=2**(m+2+15)
    assert 505-(m-9)*L < -m*L//2
    assert 11*(m+3) < 2*L*(m+2)
    for r in range(1,J+1):
        d=4*L*128**(r-1)
        q=m+2+7*(r-1)
        s=3*(2*r+1)**3
        M=15*s
        assert 24<=q<=2*m and 2**q==d and M*2048<=d
        assert 3*M<=2*2**(q//3+7)
        assert 2*(Q(2*q,3)-6)>=Q(5*q,6)
        assert 24*(Q(2*q,3)-2)>=14*q
        assert (18*d+3*s)*(q+4)+d*q+8*M <= 24*d*q
        assert 4*M-d*q//3+1<=-m*L//2
        assert 4*M-2*d*q+1<=-m*L//2
        assert 13*d*q <= 64*d*(q+7)
        assert 13*d*q<=104*m*L*128**(J-1)
        assert 105*d<=128*d
    assert 9*J+1+104*m*L*128**(J-1)-logR//2<-m*L//2
    assert 2*(m+1)<4*m
    return logR


def blocks():
    # In a stationary enlarged chain, draw both real arms conditional on
    # their common coarsening. Each arm runs on the hidden state, not a coarse chain.
    rng=np.random.default_rng(191903)
    counts=0
    disagree=0
    for n,J in product([6,9,12],[2,3,5]):
        for _ in range(10):
            z=rng.uniform(.02,1.1,size=(n,n))
            G=z@z.T
            p=G.sum(1);p/=p.sum()
            K=G/G.sum(1)[:,None]
            B=np.eye(n//3)[np.arange(n)//3]
            q=B.T@p
            given=(B.T*p[None,:])/q[:,None]
            v=B@rng.choice([-1.,1.],size=n//3)
            Z=np.stack([np.linalg.matrix_power(K,i)@v for i in range(1,J+1)],axis=1)
            H=B@given
            residual=Z-H@Z
            truth=Z.T@(p[:,None]*Z)
            joint=given.T@(q[:,None]*given)
            assert np.max(abs(joint.sum(0)-p))<2e-14
            seen=Z.T@joint@Z
            assert np.max(abs(truth-seen-residual.T@(p[:,None]*residual)))<1e-13
            assert np.max(abs(B.T@joint@B-np.diag(q)))<1e-13
            disagree+=int(abs(seen[-1,-1]-(p*v)@(np.linalg.matrix_power(H@K@H,2*J)@v))>1e-11)
            # Comparison directly in hidden-state path coordinates.
            for i,j in product(range(1,J+1),repeat=2):
                pair=np.linalg.matrix_power(K,i).T@joint@np.linalg.matrix_power(K,j)
                assert abs(v@pair@v-seen[i-1,j-1])<2e-13
                assert abs((p*v)@(np.linalg.matrix_power(K,i+j)@v)-truth[i-1,j-1])<2e-13
                counts+=1
    assert disagree>=45
    return counts,disagree


def main():
    assert Q(7,5)**9<2**8
    assert Q(3,2)**2*Q(9,7)**3*Q(7,5)<16
    assert Q(3,2)**3<=2**3
    logR=envelope(2,22)
    assert logR==22*2**37==3023656976384
    assert 2**24+2-22*2**20<-10 and 2**24+10-logR<-10
    nc=0
    for J in range(2,52):
        for h in (0,1,15,64):
            envelope(J,8*J+6+h)
            nc+=1
    n,k=blocks()
    return dict(parameter_checks=nc,log2_W=logR+1,log2_R=logR,
                square_rate_denominator=2**18,per_link_degree_log2=8*logR,
                abs_diagonal_log2_cap=3-22*2**21,relative_norm_upper='1/100',
                hidden_pairs=n,restart_disagreements_in_90=k)


if __name__=='__main__':
    print(json.dumps(main(),indent=2))
