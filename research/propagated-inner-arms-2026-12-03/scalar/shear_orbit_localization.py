"""Exact geometry and budgets, plus an exploratory replay of two-angle orbits."""
import argparse
from fractions import Fraction as F
import hashlib
import json
from pathlib import Path
import sys
import numpy as np
from scipy.special import softmax

ROOT = Path(__file__).resolve().parents[1]
H = ROOT/"math_tools/handoffs/2026-12-03"
INPUT = H/"electric-orbit"
OUT = H/"orbit-localization"
sys.path.insert(0,str(INPUT))
import tangent
from coupled import face

WIDTHS = (2,4,8,16,32,64,128)
REFERENCE = json.loads((INPUT/"isotropic.json").read_text())


def geometry():
    checks=0
    for L in (4,5,6,7,8):
        i,j = tangent.EDGES
        aux = (((0,L-1,0),1),((0,0,L-1),1),((0,1,0),3),((L-1,0,0),3))
        selected = {i,j,*aux}
        from itertools import product,combinations
        touched={e:set() for e in selected}
        for pt in product(range(L),repeat=3):
            for a,b in combinations((1,2,3),2):
                box=face(pt,a,b,L)
                for e in selected.intersection(box):
                    touched[e].add(box)
        assert len(touched[i]|touched[j])==7
        for e,other in combinations(aux,2):
            assert not touched[e]&touched[other]
        for n,e in enumerate(aux):
            assert len(touched[e]&touched[(i,j)[n//2]])==1
            assert not touched[e]&touched[(j,i)[n//2]]
        for m in range(2,129):
            times=[t for t in range(1-m,m) if t%2]
            assert len(times)==2*(m//2)
            assert 2*len(times)>=2*m-2
            assert min(b-a for a,b in zip(times,times[1:]))==2
            checks+=1
    return checks


def bounds(beta):
    # Isotropic example with m=4d. Upper constants are deliberately conservative.
    b=F(beta)
    r=6*b
    s=1/(4+r)
    c=3*s/(3+2*r)
    alpha=s*c*b*b/(5*(1+c*b*b))
    # M=4d odd times, n=8d-1. 1+5bn <= (1+40b)d.
    constant=15*(1+40*b)/(16*alpha**2)
    for k in range(100):
        d=2**k
        if 4*d*alpha>=r*r and 8*b*b*constant/d < F(1,4):
            break
    assert 8*b*b*constant/d < F(1,4) and 4*d*alpha>=r*r
    return dict(beta=beta, response_per_aux=str(4*c*s**3),
                slope_lower=str(alpha), suffices_from_power=k,
                upper_normalized_4d_at_power=round(float(8*b*b*constant/d),12))


def extract(folder):
    collected=[]
    for item in REFERENCE["replay"]:
        q=np.load(folder/("pilot-%d-%d.npy"%(item["side"],item["tag"])),allow_pickle=False)
        assert hashlib.sha256(q.tobytes()).hexdigest()==item["sha256"]
        collected.append([[tangent.spectra(q,t,m) for t in range(0,288,12)] for m in WIDTHS])
    return np.array(collected)


def quad(pair,beta,n):
    x=tangent.basis(np.arange(n)*2*np.pi/n)
    M,u=[tangent.derivatives(poly,x,x) for poly in pair]
    _,a,b,h,k,l=M
    def terms(vv):
        _,v,w,p,r,s=vv
        # Differentiate the determinant, pairing the equal products before summing.
        dx=(k*v-a*r)+(b*p-h*w)
        dy=(l*v-a*s)+(b*r-k*w)
        return a*w-b*v,a*dy-b*dx
    assert all(not np.any(q) for q in terms(M))
    Tu,S=terms(u)
    _,old=tangent.score(M,u)
    assert np.max(abs(S-old)) <= 1e-13*(1+np.max(abs(old)))
    W=softmax(beta*(M[0]-M[0].max()))
    E=lambda f:float((W*f).sum())
    var=E((u[0]-E(u[0]))**2)
    J,C=E(Tu**2),E(S**2)
    scale=1+np.sqrt(C)
    assert abs(E(S))<1e-9*scale and abs(E(u[0]*S)-J)<1e-9*scale,(n,E(S),J,E(u[0]*S))
    assert abs(E((M[0]-E(M[0]))*S))<1e-9*scale
    return np.array([var,J*J/C if C else 0.,J,C])


def analyze(a):
    assert a.shape==(4,7,24,2,3,3)
    res={}
    for index,side in enumerate((4,6)):
        out=[]
        for j,m in enumerate(WIDTHS):
            by_tag=[]
            grid=(96,128) if m<=8 else ((160,224) if m<=32 else (288,384))
            for tag in (0,1):
                vals=[]
                for pair in a[2*index+tag,j]:
                    u,v=[quad(pair,2.299188,k) for k in grid]
                    assert np.allclose(u,v,rtol=4e-8,atol=3e-10), (side,m,tag,u,v)
                    vals.append(v)
                row=np.mean(vals,axis=0)
                if m in (4,8):
                    old=REFERENCE["coupled"][f"{side}_{tag}"][str(m)]
                    assert abs(row[0]-old["orbit_variance"])<1e-10
                    assert abs(row[1]-old["iso_score"])<1e-10
                by_tag.append(row)
            var,score,response,cost=np.mean(by_tag,axis=0)
            assert 0<response**2/cost<=score+1e-10 and score<=var+1e-10
            out.append(dict(m=m,grid=list(grid),variance=round(var,10),
                            m_variance=round(m*var,9), response_per_m=round(response/m,9),
                            cost_per_m3=round(cost/m**3,9),score_share=round(score/var,8),
                            pooled_share=round(response**2/cost/var,8)))
        res[str(side)]=out
    return res


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--frames",type=Path)
    parser.add_argument("--create",action="store_true")
    args=parser.parse_args()
    dst=OUT/"angles.npy"
    if args.create:
        assert args.frames
        data=extract(args.frames)
        with dst.open("xb") as fd:
            np.save(fd,data,allow_pickle=False)
    a=np.load(dst,allow_pickle=False)
    if args.frames and not args.create:
        assert np.array_equal(a,extract(args.frames))
    print(json.dumps(dict(geometry=geometry(), bounds=[bounds(b) for b in ("2.299188","2.510363")],
                          pilot=analyze(a)),indent=2))


if __name__=="__main__":
    main()
