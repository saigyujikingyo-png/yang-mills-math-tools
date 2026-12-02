"""Physical-time Wilson loss, late centered moments and frozen-field checks."""

import argparse
from decimal import Decimal, localcontext
from fractions import Fraction as F
from collections import defaultdict
from hashlib import sha256
import json
from math import ceil, comb, floor
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
SCALAR = ROOT / "scalar"


def centered(moment, n):
    cn = moment(n)
    norm = moment(2*n) - cn**2
    energy = moment(2*n+1) - 2*cn*moment(n+1) + cn**2*moment(1)
    assert 0 < norm and 0 <= energy <= norm
    return norm, energy / norm


def beta_moment(j):
    return F(1, comb(j+6, 6))


def interpolation_weights(nodes):
    # Integrate each degree-three Lagrange cardinal against 6(1-x)^5 dx.
    result = []
    for x in nodes:
        poly = [F(1)]
        for y in nodes:
            if x == y:
                continue
            product = [F(0)] * (len(poly) + 1)
            for i, c in enumerate(poly):
                product[i] -= y*c/(x-y)
                product[i+1] += c/(x-y)
            poly = product
        result.append(sum(c*beta_moment(i) for i, c in enumerate(poly)))
    return result


def matched_models():
    nodes = [F(j,100) for j in (1,2,4,5)]
    tiny = F(1,10**120)
    corrections = interpolation_weights(nodes)
    weights = [F(1,4)-tiny*d for d in corrections]
    assert min(weights) > 0 and sum(weights) == 1-tiny
    def discrete(j):
        return sum(x**j/4 for x in nodes)
    def gapless(j):
        return sum(w*x**j for x,w in zip(nodes,weights)) + tiny*beta_moment(j)
    assert all(discrete(j) == gapless(j) for j in range(4))
    return discrete, gapless


def raw_row(n, k, eta):
    """Lower sign pays eta for one chosen centered power, using one score per n."""
    if n < 1 or k < 1 or not 0 < eta < 1:
        raise ValueError("depth and half-steps must be positive, with margin in (0,1)")
    s0,sn,s2n = "s[0]",f"s[{n}]",f"s[{2*n}]"
    terms = defaultdict(F)
    def add(coeff,*labels):
        terms[tuple(sorted(labels))] += coeff
    for j in range(k+1):
        weight = 1 if j in (0,k) else 2
        near,far = f"J[{j}]",f"J[{j+2*k*n}]"
        add(weight,s0,s0,far,far)
        add(-2*weight,s0,sn,near,far)
        add(weight,sn,sn,near,near)
    add(-eta,"B",s0,s0,s2n)
    add(eta,"B",s0,sn,sn)
    return [{"coefficient":str(c),"factors":list(key)} for key,c in sorted(terms.items()) if c]


def controls():
    tiny = F(1,10**12)
    def late(j):
        return (1-tiny)*(F(1,5)**j + F(2,5)**j)/2 + tiny*beta_moment(j)
    def report(moment, steps, depths):
        rows = []
        for n in depths:
            norm, ratio = centered(lambda j: moment(steps*j), n)
            with localcontext() as context:
                context.prec = 13
                norm_display = format(Decimal(norm.numerator)/Decimal(norm.denominator),".12E")
            rows.append({"n":n, "norm2_scientific":norm_display, "return_ratio":float(ratio),
                         "passes_four_fifths":ratio <= F(4,5)})
        return rows
    assert centered(late,20)[1] < F(303,1000) and centered(late,32)[1] > F(915,1000)
    discrete, gapless = matched_models()
    assert centered(lambda j: gapless(4*j),12)[1] < F(253,10**6)
    assert centered(lambda j: gapless(4*j),16)[1] > F(835,1000)
    # Equality benchmark for the two-neighbor estimate on a Gaussian Markov mode.
    cases = 0
    for den in range(2,15):
        for num in range(1,den):
            p = F(num,den)
            variance = (1-p*p)/(1+p*p)
            for k in (1,2,5,9):
                subtotal = sum(variance*p**(2*j) for j in range(k))
                assert subtotal*(1+p*p) == 1-p**(2*k)
                cases += 1
    # Quadratic form in the v,z plane. The tested power Rayleigh value may
    # be below the edge at every finite n, but converges to it at fixed data.
    for n in (1,2,3,5,10):
        for lower,upper in ((F(1,7),F(3,4)), (F(1,10),F(9,10))):
            for p in (F(1,5),F(1,2),F(2,3)):
                moment = lambda j: p*lower**j + (1-p)*upper**j
                _,r = centered(moment,n)
                delta = 1/(p/(1-lower)+(1-p)/(1-upper))
                assert upper <= 1-delta*(1-r)
                assert moment(2*n+1)/moment(2*n) <= 1-delta*(1-r)
    for n,k in ((1,1),(1,2),(3,5)):
        eta = F(2,7)
        s0,sn,s2n,B = F(3,5),F(2,7),F(1,3),F(4,5)
        values = {"s[0]":s0,f"s[{n}]":sn,f"s[{2*n}]":s2n,"B":B}
        J = lambda i: F((-1)**i,i+3)
        for j in range(k+1):
            for i in (j,j+2*k*n):
                values[f"J[{i}]"] = J(i)
        compiled = F(0)
        for term in raw_row(n,k,eta):
            val = F(term["coefficient"])
            for symbol in term["factors"]:
                val *= values[symbol]
            compiled += val
        direct = sum((1 if j in (0,k) else 2)*(s0*J(j+2*k*n)-sn*J(j))**2 for j in range(k+1))
        assert compiled == direct-eta*B*(s0**2*s2n-s0*sn**2)
    return {"gaussian_equalities":cases, "delayed_gapless":report(late,1,(1,8,16,20,24,32,64,128)),
            "matched_first_three":[str(discrete(i)) for i in (1,2,3)],
            "matched_four_step_gapped":report(discrete,4,(1,4,8,12,16,32)),
            "matched_four_step_gapless":report(gapless,4,(1,4,8,12,16,32,64,128)),
            "matched_gapless_fifth_inverse_energy_bound":"(log 20)^(-5) + 6e-120 in a=1 units"}


def paired_box():
    import numpy as np
    from scipy.stats import t as student
    from math import exp
    small = ROOT/"math_tools/frontier_2026"
    large = ROOT/"math_tools/handoffs/2026-12-02/joint515-volume"
    small_seam = small/"midpoint-purity-seam.json"
    large_seam = SCALAR/"mixed_paired_expansion_data/sewn.json"
    files = [(4,8,small/"fifth-chains.npz",small_seam,"log_estimate",F(2,25)),
             (6,6,large/"large-shear.npz",large_seam,"log_ratio",(1+F(27,100)**4)*F(27,100)**4)]
    result = []
    discrete, gapless = matched_models()
    def purity(y,steps):
        z = y**steps
        return (1+2*z*z)/(1+2*z)**2
    def cap(q,steps):
        lo,hi = 0,10**9
        while hi-lo > 1:
            mid = (hi+lo)//2
            if purity(F(mid,10**9),steps) >= q:
                lo = mid
            else:
                hi = mid
        return F(hi,10**9)
    for side,steps,path,seam,key,alpha in files:
        metadata = json.loads(seam.read_text())
        endpoints = {}
        for risk in (.015,.05):
            ml = metadata[key] - student.isf(risk,15)*metadata["se_working"]
            pl = F(floor(exp(ml)*10**9),10**9)
            endpoints[risk] = cap(pl,steps)
        if side == 6:
            odds = F(27,100)
            assert (1+odds**2)/(1+odds)**2 < F(floor(exp(metadata[key]-student.isf(.015,15)*metadata["se_working"])*10**9),10**9)
        else:
            u8 = F(583473,10**6)
            assert exp(metadata[key]-student.isf(.015,15)*metadata["se_working"]) >= float(u8)
            u24 = 1-(1-u8)**3/(3*u8-1)**2
            assert 1-2*alpha*u24 > 0 and (1-2*alpha*u24)**2 < 2*u24-1
        intervals = {}
        with np.load(path,allow_pickle=False) as ar:
            for circle in (24,48):
                m = ar[f"circle{circle}"].mean(axis=1)
                assert m.shape == (16,22)
                series = [m[:,6]-2*m[:,7]+m[:,8],*m[:,17:20].T]
                for j,values in enumerate(series):
                    spread = student.isf(.035/16,15)*values.std(ddof=1)/4
                    intervals[circle,j] = (F(floor((values.mean()-spread)*10**12),10**12),
                                           F(ceil((values.mean()+spread)*10**12),10**12))
        raw = [(max(F(0),intervals[48,j][0]-alpha*intervals[24,j][1]),intervals[48,j][1]) for j in range(4)]
        assert raw[0][0] > 0
        moments = [(lo/raw[0][1],hi/raw[0][0]) for lo,hi in raw[1:]]
        assert all(lo <= discrete(i) == gapless(i) <= hi for i,(lo,hi) in enumerate(moments,1))
        lo,hi = moments[0]
        return_norm = [float(max(F(0),moments[1][0]-hi**2)),float(moments[1][1]-lo**2)]
        result.append({"side":side, "thermal_steps":steps, "raw_sha256":sha256(path.read_bytes()).hexdigest(),
                       "seam_summary_sha256":sha256(seam.read_bytes()).hexdigest(),
                       "same_source_normalized_moments":[[float(l),float(h)] for l,h in moments],
                       "micro_first_centered_norm2":return_norm, "edge_98_5":float(endpoints[.015]),
                       "edge_single_95":float(endpoints[.05]),
                       "same_box_four_step_margin_98_5":float(1-endpoints[.015]**4)})
    worst = max(F(str(row["edge_single_95"])) for row in result)
    return {"per_box":result, "two_box_single_target_edge":float(worst),
            "two_box_single_target_four_step_margin":float(1-worst**4),
            "scope":"whole-box doublet purity; moments and two-box single-target cap use distinct working budgets"}


def raw_heatbath():
    import numpy as np
    from scipy.special import ive
    sys.path.insert(0,str(ROOT))
    from scalar.radial_shell_pilot import AXIS, SHAPE, multiply
    inverse = np.array([1.,-1.,-1.,-1.])
    hashes = json.loads((HERE/"honeycomb-box.json").read_text())["sha256"]
    vol = 12**3
    beta = 2.299188
    parity = (np.indices(SHAPE[:4])[AXIS[1]] + np.indices(SHAPE[:4])[AXIS[2]]) % 2
    chain_means = []
    max_error = 0.
    for chain in range(8):
        records = []
        for draw in (16,48):
            name = f"chain{chain}_draw{draw}.f32"
            raw = (SCALAR/"mixed_paired_cover_probe_data"/name).read_bytes()
            assert sha256(raw).hexdigest() == hashes[name]
            u = np.frombuffer(raw,dtype="<f4").reshape(SHAPE).astype(float)
            u /= np.linalg.norm(u,axis=-1,keepdims=True)
            z = u[...,3,:]
            staples = []
            faces = []
            for j in range(3):
                side = u[...,j,:]
                next_z = np.roll(z,-1,axis=AXIS[j])
                top = np.roll(side,-1,axis=AXIS[3])
                plus = multiply(multiply(side,next_z),top*inverse)
                back = np.roll(multiply(multiply(side*inverse,z),top),1,axis=AXIS[j])
                if j == 0:
                    time_difference = plus-back
                staples.append(plus+back)
                faces.append(np.sum(multiply(side,next_z)*multiply(z,top),axis=-1))
            force = beta*sum(staples)
            g = staples[1]-staples[2]
            radius = np.linalg.norm(force,axis=-1)
            assert radius.min() > 1e-4
            A = ive(2,radius)/ive(1,radius)
            perp = A/radius
            parallel = 1-3*perp-A*A
            assert np.all(perp >= 1/(4+radius))
            assert np.all(parallel >= 3/((4+radius)*(3+2*radius)))
            along = np.sum(g*force,axis=-1)/radius
            variance = perp*np.sum(g*g,axis=-1)+(parallel-perp)*along**2
            magnetic = (faces[1]-faces[2]).mean(axis=(1,2,3))
            temporal = u[...,0,:]
            electric = []
            for j in (1,2):
                side = u[...,j,:]
                electric.append(np.sum(multiply(temporal,np.roll(side,-1,axis=0))*
                                       multiply(side,np.roll(temporal,-1,axis=AXIS[j])),axis=-1).mean(axis=(1,2,3)))
            bond = electric[0]-electric[1]+(magnetic+np.roll(magnetic,-1))/2
            source = bond-np.roll(bond,-1)
            outer_form = electric[0]-electric[1]-np.roll(electric[0]-electric[1],-1)+(magnetic-np.roll(magnetic,-2))/2
            assert np.max(abs(outer_form-source)) < 1e-14
            # S_e from Haar integration by parts, and the difference of the
            # forward and reflected timelike plaquette gradients on the seam.
            local_m = np.sum(z*g,axis=-1)
            score = 3*local_m-np.sum(g*force,axis=-1)+local_m*np.sum(z*force,axis=-1)
            signed = beta*(np.sum(g*time_difference,axis=-1)-local_m*np.sum(z*time_difference,axis=-1))
            signed_integrated = beta*((1-perp)*np.sum(g*time_difference,axis=-1) -
                                      (1-4*perp)*along*np.sum(time_difference*force,axis=-1)/radius)
            future = np.roll(source,-1)
            reflected = np.roll(bond,2)-np.roll(bond,3)
            vrows = []
            crosses, integrated_crosses, costs = [], [], []
            for color in (0,1):
                mask = parity == color
                reconstructed = (mask*local_m).mean(axis=(1,2,3))
                max_error = max(max_error,float(np.max(abs(reconstructed-magnetic))))
                vrows.append(float((mask*variance).mean()))
                crosses.append(float(vol*np.mean((mask*signed).mean(axis=(1,2,3))*(future-reflected)/2)))
                integrated_crosses.append(float(vol*np.mean((mask*signed_integrated).mean(axis=(1,2,3))*(future-reflected)/2)))
                costs.append(float(np.mean(mask*score**2)))
            records.append([*vrows,float(vol*np.mean(magnetic**2)),
                            float(vol*np.mean(magnetic*np.roll(magnetic,2))),
                            float(np.mean(crosses)),float(np.mean(costs)),float(np.mean(integrated_crosses))])
        chain_means.append(np.mean(records,axis=0))
    a = np.asarray(chain_means)
    assert max_error < 1e-13
    result = {}
    for label,x in zip(("color0","color1","magnetic_equal_time","magnetic_thermal_lag2",
                        "two_seam_source_response","two_seam_score_cost","two_seam_integrated_response","color_average",
                        "raw_bond_difference_two_layers_contact"),
                       (*a.T,a[:,:2].mean(axis=1),a[:,:2].mean(axis=1)/2)):
        result[label] = {"mean":float(x.mean()),"chain_se":float(x.std(ddof=1)/np.sqrt(len(x)))}
    from scipy.stats import t as student
    # Two directed endpoints for the unknown sign, one upper endpoint for cost.
    critical = student.isf(.05/3,7)
    cross, cost = result["two_seam_source_response"],result["two_seam_score_cost"]
    low,high = (cross["mean"]+s*critical*cross["chain_se"] for s in (-1,1))
    cost_upper = cost["mean"]+critical*cost["chain_se"]
    physical_score = {"working_response_interval":[float(low),float(high)],
                      "working_cost_upper":float(cost_upper),
                      "working_variance_lower":float(max(0.,low,-high)**2/cost_upper),
                      "plug_in_variance_lower_estimate":cross["mean"]**2/cost["mean"]}
    cross = result["two_seam_integrated_response"]
    low,high = (cross["mean"]+s*critical*cross["chain_se"] for s in (-1,1))
    physical_score["integrated_response_working_interval"] = [float(low),float(high)]
    physical_score["integrated_separate_working_lower"] = float(max(0.,low,-high)**2/cost_upper)
    def floor_for(b):
        B = 6*b
        return 18/((4+B)**2*(3+2*B))
    bounds = {str(b):{"exact":str(floor_for(b)),"approx":float(floor_for(b))}
              for b in (F(574797,250000),F(2510363,10**6))}
    return {"beta":beta,"side":12,"period":6,"volume_scaled":result,"chain_means":a.tolist(),
            "two_seam_projection":physical_score,"max_staple_reconstruction_error":max_error,"input_sha256":hashes,
            "deterministic_volume_scaled_floors":bounds}


def electric():
    import numpy as np
    from scipy.special import ive, roots_chebyu
    from math import expm1, log
    x,weights = roots_chebyu(320)  # Haar coordinate on the three-sphere.
    rows = []
    for k in (2,8,32,128,512):
        beta = 2*k  # h = kappa = 1, a=1/(2k), purely electric coupling
        A = ive(2,beta)/ive(1,beta)
        weights_tilt = weights*np.exp(beta*(x-1))
        direct_A = (weights_tilt@x)/weights_tilt.sum()
        transverse = (weights_tilt@(1-x*x))/(3*weights_tilt.sum())
        assert abs(A-direct_A) < 3e-12 and abs(A-beta*transverse) < 4e-11
        paid = {}
        for perimeter in (4,6):
            # The vacuum variance of a simple loop half-trace is 1/4.
            J = 3*A**perimeter/4
            J_integrated = 3*beta*transverse*direct_A**(perimeter-1)/4
            assert abs(J-J_integrated) < 4e-11
            one_step = 3/(3+2*beta*A)
            logp = perimeter*log(A)
            deficit = -expm1(2*k*logp)
            fraction = one_step*(1+A**(2*perimeter))/(-expm1(2*logp))
            assert 0 < fraction <= 1
            paid[perimeter] = {"exact_loss_approx":float(deficit),"score_loss_lower_approx":float(deficit*fraction),
                               "one_separated_step_response":float(J)}
        rows.append({"half_steps":k,"beta_t":beta,"perimeters":paid})
    return {"model":"original Wilson beta_s=0, fixed spatial graph loops, h=kappa=1",
            "time_continuum_paid":{d:-expm1(-1.5*d)/d for d in (4,6)},"rows":rows}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode",choices=("control","boxes","links","row","electric"))
    parser.add_argument("--depth",type=int,default=1)
    parser.add_argument("--half-steps",type=int,default=2)
    parser.add_argument("--margin",type=F,default=F(1,5))
    args = parser.parse_args()
    if args.mode == "row":
        result = {"depth":args.depth,"half_steps":args.half_steps,"margin":str(args.margin),
                  "required_sign":"nonnegative","s_unit":"one physical h","J_unit":"one cutoff step a",
                  "terms":raw_row(args.depth,args.half_steps,args.margin)}
    else:
        result = {"control":controls,"boxes":paired_box,"links":raw_heatbath,"electric":electric}[args.mode]()
    print(json.dumps(result,indent=2))
