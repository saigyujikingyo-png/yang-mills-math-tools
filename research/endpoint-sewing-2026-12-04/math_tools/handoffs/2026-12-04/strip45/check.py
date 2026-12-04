"""Recompute the original same-cut costs, two-endpoint bounds and prefix shares."""
import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from math import sqrt
from pathlib import Path

import numpy as np
from scipy.stats import f as fisher, t


HERE = Path(__file__).resolve().parent
DESIGN_HASH = "d7114178fc87acdc5d7ab77f30d14273a86f0bdba91b2c52f6054c00ddc11b92"
LEGACY_HASH = "852bd7a9b3b79485edb58280f2e8ea07403101aaf35d4a5d98e2f1c1a746a852"
ENGINE_HASH = "fa1712db4bab9ae8d60cfb81e9eb2117a58abe9b0cf9c1a337d7d139a3929339"
FRAME_HASH = "d1e6ee18a98f299f4271ec0b93c2d50f23d2485244d01c47338c45aa533dd185"
WIDTH3_HASH = "cc723bdabb27329b3229104200e2e88c20ec3ee07c0b80f4d91e48a41334ddd2"
WIDTH3_DESIGN = "1c4e2354d5285ef8d7797bbfe7d67df60a093bc18fc988385420895f142c2dee"
F = Fraction
N = 288
C = np.array([1/256, -11/64, 1.])
PAD = 1e-8


def heat(n):
    return float(F(".420")**(n//8)*F(".898")**(n%8))


def arc_error(bound, width):
    return bound*(heat(N-width)+heat(N))


def summarize(means, alpha, two_sided=False, pad=PAD, thermal=0):
    count = len(means)
    val = float(np.mean(means))
    se = float(np.std(means, ddof=1)/np.sqrt(count))
    df = count-1
    mult = float(t.ppf(1-alpha/(2 if two_sided else 1), df))
    width = mult*se + pad + thermal
    result = dict(mean=val, se=se, cold=float(means[::2].mean()), hot=float(means[1::2].mean()),
                  df=df, alpha=alpha, pad=pad, thermal=thermal, upper=val+width)
    if two_sided:
        result["lower"] = val-width
    return result


def legacy(paired=False):
    with np.load(HERE / "legacy.npz", allow_pickle=False) as record:
        rows = record["chain_means"]
    assert sha256(rows.tobytes()).hexdigest() == LEGACY_HASH
    if paired:
        rows = (rows[::2]+rows[1::2])/2
    def response(offset):
        err = sum(abs(coef)*arc_error(12*16, idx+offset) for idx, coef in enumerate(C, 1))
        return summarize(rows[:, 0 if not offset else 2], .001, True,
                         1e-9*1.5*np.abs(C).sum(), err)
    denom = summarize(rows[:,1], .001, True, 1e-9*np.abs(C).sum()**2)["upper"] * (1+heat(N))
    g0 = summarize(rows[:,3], .001, True, 2.25e-9, arc_error(144,0))["upper"]
    r, r2 = response(0)["lower"], response(2)["upper"]
    if not paired:
        assert r > 0.000037199 and denom < 0.000005516
        assert r2 < 0.000024756 and g0 < .146765
        r, denom, r2, g0 = .000037199, .000005516, .000024756, .146765
    return dict(response_lower=r, A_upper=denom, shift2_upper=r2, zero_mode_cost_upper=g0)


def legacy_raw(frames):
    root = HERE.parent / "measure44"
    old = root / "frames.npz"
    assert sha256(old.read_bytes()).hexdigest() == "ca50341e718e4d47bd16d4b063f93e0b39976cbc7029b1497c05c26d90d9de2c"
    with np.load(old, allow_pickle=False) as z:
        src = z["frames"]
    direct = np.stack([src[:,:,:3]@C,src[:,:,56],src[:,:,2:5]@C,src[:,:,57]],axis=-1).mean(axis=1)
    with np.load(HERE/"legacy.npz",allow_pickle=False) as z:
        np.testing.assert_array_equal(direct,z["chain_means"])
    with np.load(root/"confirm-frames.npz", allow_pickle=False) as z:
        cf=z["frames"]
        confirmation=np.stack([cf[:,:,:3]@C,cf[:,:,56]],axis=-1).mean(axis=1)
    with np.load(HERE/"historical-confirm.npz",allow_pickle=False) as z:
        np.testing.assert_array_equal(confirmation,z["chain_means"])
    ids = {tuple(q) for q in frames[:,:,:2].reshape(-1,2)}
    for name in ("frames.npz", "confirm-frames.npz"):
        with np.load(root/name, allow_pickle=False) as z:
            prior = z["frames"][:,:,62:64].reshape(-1,2)
            assert ids.isdisjoint(map(tuple,prior))


def exact_controls():
    # All four central spins play interchangeable cuts. The zero-mode cost
    # fails by a factor four if one actually conditions on a single cut.
    signs = list(product((-1,1),repeat=4))
    w = F(1,len(signs))
    mean = lambda y: sum(y,F())/4
    cost = sum(w*mean(y)**2 for y in signs)
    response = sum(w*y[0]*mean(y) for y in signs)
    share = sum(w*F(y[0],4)**2 for y in signs)/cost
    assert cost==response==F(1,4) and share==F(1,4)
    assert response**2/cost**2==1 and response**2/cost==share
    # Average the adjacent cuts of a four-cycle; the pi mode is killed and
    # the two quarter-turn modes have squared Fourier multiplier 1/2.
    for y in product(range(-2,3),repeat=4):
        v=sum(F(a*a,4) for a in y)
        two=sum(F((a+y[(i+1)%4])**2,16) for i,a in enumerate(y))
        assert (v+mean(y)**2)/2-two == F((y[0]-y[1]+y[2]-y[3])**2,32)
    # A stationary binary law with true endpoint mean m. Two replicas from
    # the same central spin have Gram G+eta^2(1-G), even when G=0.
    for r in (F(0), F(1,4), F(3,4)):
        truth=upper=centered=F()
        lam=F(2,3)
        eta=sum(lam**j for j in range(2,5))/3
        for x,y,z in product((-1,1),repeat=3):
            prob=F(1,2)*(1+r*x*y)/2*(1+r*y*z)/2
            m=r*(x+z)/(1+r*r*x*z)
            h=m+eta*(y-m)
            truth+=prob*m*m
            upper+=prob*h*h
            centered+=prob*(y-m)*m
        assert truth==2*r*r/(1+r*r) and centered==0
        assert upper==truth+eta**2*(1-truth) and upper>truth
    # A bounded non-factorized arc detects the operator-norm TV comparison;
    # the conditional bridge is identical on a thermal circle and in vacuum.
    r=F(2,3)
    for s in (1,2,3):
        period=10
        transition=lambda x,y,j: (1+x*y*r**j)/2
        val=thermal=F()
        for x,y,z in product((-1,1),repeat=3):
            obs=F((x-2*y+z)**2,16)
            prob=F(1,2)*transition(x,y,s)*transition(y,z,s)
            val+=obs*prob
            thermal+=obs*prob*2*transition(z,x,period-2*s)/(1+r**period)
        assert abs(thermal-val) <= r**(period-2*s)+r**period


def shares(protected, H, cost, shift=0):
    r = protected["response_lower"]-shift
    a = protected["A_upper"]
    margin = max(0.,r-sqrt(a*max(0.,H)))
    p = margin**2/(a*cost)
    eps=8.28e-64
    return dict(net_response_lower=margin, band_before_old_fraction=p,
                two_planes_after_old_fraction=eps*p/2, three_planes_after_old_fraction=2*eps*p/3)


def report(frames, paired=False):
    old=legacy(paired)
    if paired:
        frames=(frames[::2]+frames[1::2])/2
    whole=frames.mean(axis=1)
    cost=summarize(whole[:,2],.002,thermal=arc_error(144,0))
    out=dict(legacy=old,half_widths={},cut_cost=cost,
             zero_mode_cost_mean=float(whole[:,3].mean()),
             nonzero_momentum_cost_mean=float(whole[:,4].mean()),
             zero_predictor_threshold=old["response_lower"]**2/old["A_upper"])
    for i,s in enumerate((1,2,4)):
        j=6+16*i
        upper=summarize(whole[:,j],.004,thermal=arc_error(144,2*s))
        cut=cost["upper"]
        widths=out["half_widths"]
        table=widths[str(s)]=dict(fork=upper,
            mean_early_late=[float(whole[:,j+k].mean()) for k in (2,3)],
            single_read_mean=float(whole[:,j+9].mean()),
            same_leg_square_means=[float(whole[:,j+k].mean()) for k in (4,5)],
            same_cut_fork_mean=float(whole[:,j+15].mean()),
            endpoint_center_signed_mean=float(whole[:,j+6].mean()),
            endpoint_sum_square_mean=float(whole[:,j+7].mean()),
            raw=shares(old,upper["upper"],cut))
        adjacent_cost=(cut+old["zero_mode_cost_upper"])/2
        table["two_adjacent_cuts_three_planes"]=dict(cost_upper=adjacent_cost,
            after_old_fraction=shares(old,upper["upper"],adjacent_cost)["three_planes_after_old_fraction"])
        if s==1:
            m=summarize(whole[:,j+6],.002,True,thermal=arc_error(288,2))
            b=summarize(whole[:,j+7],.002,thermal=arc_error(576,2))
            table["linear_endpoint_projection"]={"two_sided_moment":m,"endpoint_cost":b,
                "zero_mode_prediction_square_lower":max(0.,m["lower"],-m["upper"])**2/b["upper"]}
        if s==2:
            k=1/64
            u=summarize(whole[:,j+1],.002,thermal=arc_error((12+24*k)**2,4))
            shift=2*k*old["shift2_upper"]
            table["template"]=dict(residual_fork=u,endpoint_signed_upper=shift,
                 per_cut=shares(old,u["upper"],cut,shift),
                 adjacent_cuts_three_planes=shares(old,u["upper"],adjacent_cost,shift)["three_planes_after_old_fraction"])
    return out



def ratio_shares(lower, upper, cut, adjacent):
    net=max(0.,sqrt(max(0.,lower))-sqrt(max(0.,upper)))
    one=net**2/cut
    return dict(normalized_net_response=net,single_cut_before_old=one,
        added_one_plane=8.28e-64*one/2,
        added_two_planes_adjacent_cuts=2*8.28e-64*net**2/(3*adjacent))


def normalized_response(table, paired):
    # True R^2/A >= 2q R-q^2 A. The thermal square D_N satisfies A<=(1+S_N)D_N.
    # Account for each primitive's pad before the joint contrast.
    with np.load(HERE/"legacy.npz",allow_pickle=False) as a:
        first=a["chain_means"][:,:2]
    with np.load(HERE/"historical-confirm.npz",allow_pickle=False) as a:
        confirm=a["chain_means"]
    assert sha256(confirm.tobytes()).hexdigest()=="f5160ed42561403659346a2ff2725fcc9fed8db1bd534c94422b45517c03172a"
    if paired:
        first=(first[::2]+first[1::2])/2
        confirm=(confirm[::2]+confirm[1::2])/2
    n=len(first)
    errr=1e-9*1.5*abs(C).sum()+sum(abs(v)*arc_error(192,j) for j,v in enumerate(C,1))
    errd=1e-9*abs(C).sum()**2
    def z(q):
        return np.array([2*q,-q*q*(1+heat(N))])
    def pad(q):
        return 2*q*errr+q*q*(1+heat(N))*errd
    def ellipsoid(values, row, alpha):
        p=len(row)
        radius=sqrt(p*(n-1)/(n-p)*fisher.isf(alpha,p,n-p))
        signed=values@row
        se=signed.std(ddof=1)/sqrt(n)
        return dict(mean=float(signed.mean()),se=float(se),radius=radius,alpha=alpha,
                    lower=float(signed.mean()-radius*se))
    bounds=table["half_widths"]
    cut=table["cut_cost"]["upper"]
    adj=(cut+table["legacy"]["zero_mode_cost_upper"])/2
    only=ellipsoid(first,z(8),.002)
    only["lower"]-=pad(8)
    only["half_widths"]={s:ratio_shares(only["lower"],v["fork"]["upper"],cut,adj) for s,v in bounds.items()}
    # The two independent populations can have different variances. Conditional on their
    # variance estimators the numerator is normal; Jensen in the standardized chi-squares
    # gives conservative t_{n-1} tails for each scalar weighted contrast.
    family={}
    for q in (1,2,4,8,16,32,64,128,256):
        v1=first@z(q)
        v2=confirm@z(q)
        for k in range(5):
            w=k/4
            val=w*v1.mean()+(1-w)*v2.mean()
            se=sqrt(w*w*v1.var(ddof=1)/n+(1-w)**2*v2.var(ddof=1)/n)
            low=val-t.isf(.0005,n-1)*se-pad(q)
            family[f"{q},{k}/4"]={"mean":float(val),"se":se,"lower":float(low)}
    frozen=family["32,1/4"]["lower"]
    combined=dict(contrasts=family,nominal_family_failure=.0225,q=32,first_weight=.25,
        ratio_lower=frozen,half_widths={s:ratio_shares(frozen,b["fork"]["upper"],cut,adj) for s,b in bounds.items()})
    # Independently protect all four response/denominator coordinates if a reader
    # prefers the bivariate-normal array assembled under the original chain indices.
    # Index re-pairing is reported separately; the grid above is invariant to it.
    combo=lambda q: np.r_[z(q)/4,3*z(q)/4]
    four=ellipsoid(np.column_stack([first,confirm]),combo(23),.01)
    four["lower"]-=pad(23)
    shift=bounds["2"]["template"]["endpoint_signed_upper"]
    four["template_ratio_lower"]=four["lower"]-46*shift
    upper=bounds["2"]["template"]["residual_fork"]["upper"]
    four["two_template"]=ratio_shares(four["template_ratio_lower"],upper,cut,adj)
    rotations=[]
    for roll in range(0,n,2):
        reordered=np.column_stack([first,np.roll(confirm,roll,axis=0)])
        value=ellipsoid(reordered,combo(23),.01)["lower"]-pad(23)-46*shift
        rotations.append(float(value))
    four["cyclic_even_repairing_passes"]=[sum(v>upper for v in rotations),len(rotations)]
    return dict(primary_ellipse=only,independent_grid=combined,paired_four_ellipse=four)

def validate(frames, width3=False):
    assert frames.shape==(32,32 if width3 else 40,54) and np.isfinite(frames).all()
    ids=frames[:,:,:2]
    assert np.all(ids==ids.astype("uint64")) and len(np.unique(ids.reshape(-1,2),axis=0))==frames.shape[0]*frames.shape[1]
    np.testing.assert_allclose(frames[:,:,2],frames[:,:,3]+frames[:,:,4],rtol=0,atol=8e-15)
    assert np.all(frames[:,:,2]>=frames[:,:,3]) and not np.any(frames[:,:,5])
    for i,k in enumerate((0,) if width3 else (1/8,1/64,0)):
        x=frames[:,:,6+16*i:22+16*i]
        np.testing.assert_allclose(x[:,:,1],x[:,:,0]-2*k*x[:,:,8]+k*k*x[:,:,7],rtol=0,atol=2e-16)
        assert np.all((x[:,:,4]+x[:,:,5])/2+1e-15>=x[:,:,0])
        assert np.all(x[:,:,7]*x[:,:,10]+1e-15>=x[:,:,6]**2)
    if width3:
        assert not np.any(frames[:,:,22:])
        assert sha256((HERE/"width3-design.json").read_bytes()).hexdigest()==WIDTH3_DESIGN
    assert sha256((HERE/"design.json").read_bytes()).hexdigest()==DESIGN_HASH
    assert sha256((HERE/"wilson-inputs.zip").read_bytes()).hexdigest()==ENGINE_HASH


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--legacy-raw",action="store_true",help="verify all four legacy rows and disjointness from both archived cohorts")
    p.add_argument("--write-report",action="store_true")
    a=p.parse_args()
    exact_controls()
    with np.load(HERE/"frames.npz",allow_pickle=False) as z:
        frames=z["frames"]
    validate(frames)
    assert sha256(frames.tobytes()).hexdigest()==FRAME_HASH
    if a.legacy_raw:
        legacy_raw(frames)
    with np.load(HERE/"width3-frames.npz", allow_pickle=False) as z:
        other=z["frames"]
    validate(other, True)
    assert sha256(other.tobytes()).hexdigest()==WIDTH3_HASH
    own_ids=set(map(tuple,frames[:,:,:2].reshape(-1,2)))
    assert own_ids.isdisjoint(map(tuple,other[:,:,:2].reshape(-1,2)))
    if a.legacy_raw:
        legacy_raw(other)
    result={}
    for key,paired in (("nominal_model",False),("adjacent_cold_hot_sensitivity",True)):
        table=report(frames,paired)
        group=(other[::2]+other[1::2])/2 if paired else other
        whole=group.mean(axis=1)
        row=summarize(whole[:,6],.004,thermal=arc_error(144,6))
        old=table["legacy"]
        cost=table["cut_cost"]["upper"]
        adj=(cost+old["zero_mode_cost_upper"])/2
        table["half_widths"]["3"]=dict(fork=row,
            mean_early_late=[float(whole[:,k].mean()) for k in (8,9)],
            single_read_mean=float(whole[:,15].mean()),
            same_leg_square_means=[float(whole[:,k].mean()) for k in (10,11)],
            same_cut_fork_mean=float(whole[:,21].mean()),
            endpoint_center_signed_mean=float(whole[:,12].mean()),
            endpoint_sum_square_mean=float(whole[:,13].mean()),
            raw=shares(old,row["upper"],cost),
            two_adjacent_cuts_three_planes=dict(cost_upper=adj,
               after_old_fraction=shares(old,row["upper"],adj)["three_planes_after_old_fraction"]))
        for box in table["half_widths"].values():
            box["source_norm_upper_needed_for_raw_rule"]=old["response_lower"]**2/box["fork"]["upper"]
        table["normalized_response"]=normalized_response(table,paired)
        result[key]=table
    def rounded(x):
        if isinstance(x,dict): return {k:rounded(v) for k,v in x.items()}
        if isinstance(x,list): return [rounded(v) for v in x]
        return float(f"{x:.10g}") if isinstance(x,(float,np.floating)) else x
    result=rounded(result)
    path=HERE/"report.json"
    if a.write_report:
        path.write_text(json.dumps(result,ensure_ascii=False,indent=2)+"\n")
    else:
        saved=json.loads(path.read_text())
        def same(x,y):
            if isinstance(x,dict):
                assert x.keys()==y.keys()
                for key in x: same(x[key],y[key])
            elif isinstance(x,list):
                assert len(x)==len(y)
                for u,v in zip(x,y): same(u,v)
            else:
                assert np.isclose(x,y,rtol=4e-9,atol=1e-80),(x,y)
        same(result,saved)
    for s, row in sorted(result["nominal_model"]["half_widths"].items()):
        print("Separate legacy endpoints, half-width",s,"fork upper",row["fork"]["upper"],
              "one added plane",row["raw"]["two_planes_after_old_fraction"],
              "two added planes",row["two_adjacent_cuts_three_planes"]["after_old_fraction"])
    print("Independent unpaired two-cohort grid",result["nominal_model"]["normalized_response"]["independent_grid"]["half_widths"]["2"])
    print("Distinct new father fields",len(own_ids)+other.shape[0]*other.shape[1],"binary64 SHA256",FRAME_HASH,WIDTH3_HASH)


if __name__=="__main__":
    main()
