"""Frozen single-target transfer-row measurement and exact control replays."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as F
from hashlib import sha256
from io import BytesIO
from itertools import product
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from scipy.stats import t as student

ROOT = Path(__file__).resolve().parents[1]
STAGE = ROOT / "math_tools/handoffs/2026-12-03/propagated-inner-arms"
DESIGN = STAGE / "design.json"
FRAMES = STAGE / "fresh.npz"
CPP = Path(__file__).with_suffix(".cpp")
ORIGINAL = CPP.with_name("shear_spatial_tail.cpp")
WEIGHTS = (F(26151,131072), -F(123747,1048576))
ETA = F(1,16)
SELECT = [38,39,42,43,10,11,14,20,21,24,48,49]


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def spec():
    d = json.loads(DESIGN.read_text())
    assert tuple(map(F, d["weights_M_R"])) == WEIGHTS and F(d["eta"]) == ETA
    return d


def coefficients():
    m, r = WEIGHTS
    return (2*m,2*r,-2*m,-2*r,-m*m,-2*m*r,-r*r,m*m,2*m*r,r*r,F(0),-ETA)


def exact_arms(p):
    """Stationary reversible two-state chain. All three cut spins are integrated."""
    g = (1-p*p)/2
    theory = [g*p**2,-g*p**2,g*p**3,-g*p**3,p,-p,p,p*p,-p*p,p*p,g*g*p**2,g*g*p**3]
    def row(mean):
        def leg(t, kind):
            if kind == 2:
                return (mean[t]-mean[t+2])/2
            return mean[t] if kind == 0 else -mean[t]
        def pair(lag, left, right):
            i = lag//2
            def split(a,b):
                x = -leg(-a-2,2) if left==2 else leg(-a,left)
                return x*leg(b,right)
            return (split(i,lag-i)+split(lag-i,i))/2
        b = [(pair(lag,i,2)+pair(lag,2,i))/2 for lag in (2,3) for i in (0,1)]
        costs = [(pair(lag,i,j)+pair(lag,j,i))/2 for lag in (1,2) for i,j in ((0,0),(0,1),(1,1))]
        return b+costs+[pair(2,2,2),pair(3,2,2)]
    cond = [F(0)]*12
    for a,b,c in product((-1,1), repeat=3):
        probability = (1+a*b*p**4)*(1+b*c*p**4)/8
        means = {}
        for start,left,right in ((-4,a,b),(0,b,c)):
            for j in range(5):
                means[start+j]=(left*p**j+right*p**(4-j))/(1+left*right*p**4)
        for i,y in enumerate(row(means)):
            cond[i] += probability*y
    bare = [F(0)]*12
    for spins in product((F(-1),F(1)), repeat=9):
        probability = F(1,2)
        for a,b in zip(spins,spins[1:]):
            probability *= (1+a*b*p)/2
        for i,y in enumerate(row(dict(zip(range(-4,5),spins)))):
            bare[i] += probability*y
    assert bare == cond == theory
    return str(sum(c*x for c,x in zip(coefficients(), cond)))


def controls():
    # Pure-electric Wilson vacuum has Haar spatial links. The two simple loops
    # are orthogonal; under one time step each traversed link contributes u.
    electric = {}
    for u,sign in ((F(1,2),-1),(F(4,5),1)):
        p,s = u**4,u**6
        g = (1-p*p)/2
        obs = [g*p*p/2,0,g*p**3/2,0,p/2,0,s/2,p*p/2,0,s*s/2,g*g*p*p/2,g*g*p**3/2]
        score = sum(c*x for c,x in zip(coefficients(),obs))
        assert sign*score>0 and min(obs[-2:])>0
        electric[str(u)] = {"primary_exact":str(score),"primary":float(score),
                            "W2":str(obs[-2]),"W3":str(obs[-1])}
    return {"pure_electric":electric,"two_cut_spins":{str(p):exact_arms(p) for p in (F(1,3),F(3,4))},
            "checked": "12 raw/conditional/analytic entries for each two-state transfer, nonzero MR cost"}


def build(src,exe):
    subprocess.run(["g++","-std=c++17","-O3","-march=native",str(src),"-o",str(exe)],check=True)


def fixture(exe,temp):
    old = temp/"old"
    build(ORIGINAL,old)
    field = subprocess.check_output([old,"--fixture"])
    oldrow = np.fromstring(field[32*64*4*4*8:].decode(), sep=",")[2:]
    newrow = np.fromstring(subprocess.check_output([exe,"--fixture"]).decode(),sep=",")[2:]
    errors = abs(newrow[:12]-oldrow[SELECT])
    assert newrow.shape==(24,) and np.isfinite(newrow).all() and errors.max()<2e-13
    return {"primitive_max_error":float(errors.max()),"unconditioned_signed_row_error":
            float(abs((newrow[:12]-oldrow[SELECT])@np.asarray(coefficients(),float)))}


def generate(workers):
    d = spec()
    if FRAMES.exists():
        raise FileExistsError("Fresh archive already exists. Use report or replay.")
    with TemporaryDirectory() as folder:
        temp = Path(folder)
        exe = temp/"sample"
        build(CPP,exe)
        preflight = {"design_sha256":digest(DESIGN),"sampler_sha256":digest(CPP),
                     "exact":controls(),"same_field":fixture(exe,temp)}
        (STAGE/"preflight.json").write_text(json.dumps(preflight,indent=2)+"\n")
        def chain(i):
            args = (i,d["frames"],d["warmup"],d["stride"],d["inner_observations"],d["outer_seed"],d["inner_stream_base"])
            raw = subprocess.check_output([exe,*map(str,args)])
            tab = np.loadtxt(BytesIO(raw),delimiter=",",ndmin=2)
            assert tab.shape==(d["frames"],26) and np.isfinite(tab).all()
            assert (tab[:,0]==i).all() and np.array_equal(tab[:,1],np.arange(d["frames"]))
            return tab[:,2:].reshape(d["frames"],2,12)
        with ThreadPoolExecutor(max_workers=workers) as pool:
            frames = np.stack(list(pool.map(chain,range(d["chains"]))))
    np.savez_compressed(FRAMES,frames=frames,design_sha256=digest(DESIGN),sampler_sha256=digest(CPP))
    return {"archive":digest(FRAMES),"shape":frames.shape}


def report():
    d = spec()
    with np.load(FRAMES,allow_pickle=False) as f:
        assert f["design_sha256"].item()==digest(DESIGN) and f["sampler_sha256"].item()==digest(CPP)
        raw = f["frames"]
    assert raw.shape==(d["chains"],d["frames"],2,12) and np.isfinite(raw).all()
    x = raw.mean(axis=1)
    c = np.asarray(coefficients(),float)
    q = x@c
    crit = float(student.isf(.035/2,len(x)-1))
    padding = float(np.abs(c)@([1024]*4+[256]*6+[4096]*2))*(.43**27+.43**28)
    numeric = (1+abs(c).sum())*1e-11
    def stats(values):
        return {"mean":float(np.mean(values)),"chain_se":float(np.std(values,ddof=1)/np.sqrt(len(values))),
                "cold":float(values[::2].mean()),"hot":float(values[1::2].mean())}
    rows = {}
    for method,name in enumerate(d["estimators"]):
        v = x[:,method,:]
        qs = q[:,method]
        rows[name] = {"primary":stats(qs),"N1":stats(qs+float(ETA)*v[:,11]),
                      "W2":stats(v[:,10]),"W3":stats(v[:,11]),
                      "signed_cross_cost_in_N1":stats(v[:,5]*c[5]+v[:,8]*c[8])}
    mu=q[:,1].mean()
    radius=crit*q[:,1].std(ddof=1)/np.sqrt(len(q))+padding+numeric
    gains={key:rows[d["estimators"][0]][key]["chain_se"]/rows[d["estimators"][1]][key]["chain_se"]
           for key in ("primary","N1","W2","W3")}
    return {"design_sha256":digest(DESIGN),"fresh_sha256":digest(FRAMES),"fresh_shape":list(raw.shape),
            "weights":list(map(str,WEIGHTS)),"exact_row":list(map(str,coefficients())),
            "rows":rows,"signed_cut_minus_bare":stats(q[:,1]-q[:,0]),"bare_se_over_inner_se":gains,
            "critical":crit,"thermal_padding":padding,"numeric_allowance":numeric,
            "single_primary_working_interval":[float(mu-radius),float(mu+radius)],
            "nominal_working_coverage":.95}


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode",choices=("controls","fixture","generate","report"))
    parser.add_argument("--workers",type=int,default=10)
    args = parser.parse_args()
    if args.mode=="generate":
        result=generate(args.workers)
    elif args.mode=="controls":
        result=controls()
    elif args.mode=="fixture":
        with TemporaryDirectory() as folder:
            temp=Path(folder)
            build(CPP,temp/"sample")
            result=fixture(temp/"sample",temp)
    else:
        result=report()
    print(json.dumps(result,indent=2))
