"""Exact check of the projected time-derivative remainder on the k=2 cohort."""
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.stats import f as fisher

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / 'math_tools/handoffs/2026-12-03/common-k2/fresh.npz'
EXPECTED = '44918d1f9ba976db35d2c7f3a6c9827a3421c02f9f2d241692061153da5eee18'


def det(a):
    return (a[0][0]*(a[1][1]*a[2][2]-a[1][2]*a[2][1])
            -a[0][1]*(a[1][0]*a[2][2]-a[1][2]*a[2][0])
            +a[0][2]*(a[1][0]*a[2][1]-a[1][1]*a[2][0]))


def report():
    assert sha256(SOURCE.read_bytes()).hexdigest()==EXPECTED
    with np.load(SOURCE,allow_pickle=False) as archive:
        raw=archive['frames']
    assert raw.shape==(128,96,2,12)
    chains=[]
    grams=[]
    for path in raw[:,:,1]:
        x=[sum(map(F.from_float,column))/len(path) for column in path.T]
        ax=x[0]-x[2]-(x[4]+x[5]-x[7]-x[8])/64
        ar=x[1]-x[3]-(x[5]+x[6]-x[8]-x[9])/64
        row=(x[0]+x[1]-x[2]-x[3])/32-(x[4]+2*x[5]+x[6]-x[7]-2*x[8]-x[9])/4096-x[11]/16
        chains.append((row,ax,ar))
        grams.append(x[4:7])
    n=len(chains)
    means=[sum(column)/n for column in zip(*chains)]
    cov=[[sum((x[i]-means[i])*(x[j]-means[j]) for x in chains)/(n*(n-1))
          for j in range(3)] for i in range(3)]
    witness=[F(-1,10**6),F(0),F(0)]
    delta=[a-b for a,b in zip(means,witness)]
    # Matrix determinant lemma for the squared Mahalanobis distance.
    lifted=[[cov[i][j]+delta[i]*delta[j] for j in range(3)] for i in range(3)]
    assert cov[0][0]>0 and cov[0][0]*cov[1][1]>cov[1][0]**2 and det(cov)>0
    distance=det(lifted)/det(cov)-1
    cutoff=float(3*(n-1)/(n-3)*fisher.isf(.035,3,n-3))
    assert distance < 9 < cutoff
    gmm,gmr,grr=[sum(t)/n for t in zip(*grams)]
    a,b=means[1:]
    gram_det=gmm*grr-gmr**2
    assert gmm>0 and gram_det>0
    projected=(grr*a*a-2*gmr*a*b+gmm*b*b)/(2*gram_det)
    return {"sha256":EXPECTED,"chains":n,"chain_mean_vector":list(map(float,means)),
            "mean_gram_PM_PR":[float(gmm),float(gmr),float(grr)],
            "descriptive_half_projected_square":float(projected),
            "working_ellipsoid_squared_radius":cutoff,
            "compatible_target_and_two_pairings":list(map(str,witness)),
            "squared_distance_exact":str(distance),"squared_distance":float(distance),
            "thermal_bias_choice_for_witness":"zero in the allowed systematic intervals"}


if __name__=='__main__':
    print(json.dumps(report(),indent=2))
