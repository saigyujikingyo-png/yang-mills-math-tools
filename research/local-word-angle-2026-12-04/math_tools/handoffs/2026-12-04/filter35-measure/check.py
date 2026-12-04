"""Recompute the finite-circle conditional-wave bounds from the bundled observations."""
from dataclasses import dataclass
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from math import isqrt, log, log10, sqrt
import argparse
import json

import numpy as np
from scipy.stats import f as fisher, t as student

from archive import HERE, RAW


B = F(17, 16)
BETA = F(2299188, 1000000)
PAD = F(1, 10**9)


def chain_means(array):
    """Average binary64 inputs as rational numbers, independently for each chain."""
    return np.array([
        [sum(map(F.from_float, col), F(0)) / len(chain) for col in chain.reshape(len(chain), -1).T]
        for chain in array
    ], dtype=object)


@dataclass(frozen=True)
class Row:
    mean: F
    se: F
    pad: F
    cold_hot_z: float

    def ends(self, k=4):
        return (self.mean-k*self.se-self.pad, self.mean+k*self.se+self.pad)

    def record(self):
        return dict(mean=float(self.mean), se_upper=float(self.se), numerical_pad=float(self.pad),
                    four_se=list(map(float, self.ends())), hot_minus_cold_in_se=self.cold_hot_z)


def row(values, coeff_norm):
    n = len(values)
    mu = sum(values, F(0))/n
    variance = sum((v-mu)**2 for v in values) / (n*(n-1))
    scale = 10**18
    m = isqrt(variance.numerator * scale**2 // variance.denominator)
    if m*m*variance.denominator < variance.numerator*scale**2:
        m += 1
    se = F(m, scale)
    hot, cold = (np.array(list(map(float, values[s::2]))) for s in (1, 0))
    diff_se = sqrt(hot.var(ddof=1)/len(hot) + cold.var(ddof=1)/len(cold))
    z = float((hot.mean()-cold.mean())/diff_se) if diff_se else 0.0
    return Row(mu, se, coeff_norm*PAD, z)


def square_interval(band):
    lo, hi = band
    return (0 if lo <= 0 <= hi else min(lo**2, hi**2), max(lo**2, hi**2))


def response_lower(sq, cost_upper):
    assert cost_upper > 0
    return sq[0] / cost_upper


def signed_gate(c2, d, h):
    return [float(c2[0] - d[1]*h[1]), float(c2[1] - d[0]*max(0, h[0]))]


def all_sources(v, w, common, side):
    # Time-coordinate operation affects the determinant only. Trace prices below
    # use the original two source coefficients, without a change of Euclidean norm.
    q = F(1,20)
    mag1 = v[:,1,0]
    mag2 = v[:,2,0]
    b1 = v[:,1,1]-B*mag1
    b2 = v[:,2,1]-B*mag2
    rows = [
        row(mag1,1), row(mag2-q*mag1,1+q),
        row(b1,1+B), row(b2-q*b1,(1+q)*(1+B))
    ]
    a,b,c,d = [z.ends(6) for z in rows]
    def abmax(pair):
        return max(abs(x) for x in pair)
    det_lower = min(x*y for x in a for y in d)-max(x*y for x in b for y in c)
    assert det_lower > 0
    second_m = row(mag2,1).ends(6)
    second_b = row(b2,1+B).ends(6)
    first_price = abmax(a)**2+abmax(second_m)**2
    second_price = abmax(c)**2+abmax(second_b)**2
    cross_price = abmax(a)*abmax(c)+abmax(second_m)*abmax(second_b)
    # G on static (M, R'-17M/16); preserve its full signed cross entry.
    g11 = row(w[:,6],1).ends(6)
    g12 = row(w[:,7]-B*w[:,6],1+B).ends(6)
    g22 = common["W_global"].ends(6)
    price = g22[1]*first_price+g11[1]*second_price+2*abmax(g12)*cross_price
    global_lower = det_lower**2/price
    # The two words are in the very same small J. Bound their unknown mutual
    # Gram by its trace. The row price uses their exact spatial normalizations.
    vol = side**3
    wp = common["W_plane"].ends(4)[1]
    wr = common["W_rectangle"].ends(4)[1]
    area_price = first_price/side + second_price/vol
    joint_lower = det_lower**2/(side*vol*area_price*(wp+wr))
    trace_upper = row(v[:,2,0]+v[:,4,0], 2).ends(4)[1]
    assert global_lower > 0 and joint_lower > 0 and trace_upper > 0
    return dict(det_lower=float(det_lower), static_D_per_coeff_sq_lower=float(global_lower),
                small_joint_norm_per_coeff_sq_lower=float(joint_lower), trace_D_upper=float(trace_upper),
                small_relative_prefactor=float(joint_lower/(4*trace_upper)),
                transformed_response_six_se=[list(map(float,vv)) for vv in (a,b,c,d)])


def geometry(side, old_type):
    # Period four in time would merge the two adjacent exterior slices, so use eight.
    # Only the plaquettes meeting a wall enter; their neighbourhoods are disjoint.
    dims = (8, side, side, side)
    def shift(x, axis, n=1):
        y = list(x)
        y[axis] = (y[axis]+n) % dims[axis]
        return tuple(y)
    sites = list(product(*(range(n) for n in dims)))
    def is_old(x, axis):
        if axis == 0 or x[0] not in (0, 4):
            return False
        if old_type == "layer":
            return x[3] == side-1
        return x[3] > side//2 and shift(x, axis)[3] > side//2
    old = {(x, a) for x in sites for a in range(1, 4) if is_old(x, a)}
    jump = 1 if old_type == "layer" else side//2
    copy = {(shift(x, 3, jump), a) for x, a in old}
    assert old.isdisjoint(copy)
    def plaq(x, a, b):
        return {(x, a), (x, b), (shift(x, a), b), (shift(x, b), a)}
    tally = [0, 0]
    for x in sites:
        for a in range(4):
            for b in range(a+1, 4):
                face = plaq(x, a, b)
                if old & face and face - old:
                    tally[int(a != 0)] += 1
    if old_type == "layer":
        joint = {(x, a) for x in sites for a in range(1, 4)
                 if x[0] in (0, 4) and x[3] in (side-1, 0, 1)}
        assert old | copy <= joint
        for transverse_axis, offset in ((1, 0), (2, side//2)):
            start = (0, offset, offset, side-1)
            assert plaq(start, transverse_axis, 3) | plaq(shift(start, 3), transverse_axis, 3) <= joint
        assert all(plaq((0, x, y, 0), a, 3) <= joint
                   for x, y in product(range(side), repeat=2) for a in (1, 2))
        # Strip starts z=side-1, ..., side-1+b-1 with maximum normal width 2.
        strip_in_joint = all((0, 0, 0, (side-1+s+w) % side) in {x for x, a in joint}
                             for s in range(side//2-1) for w in range(3))
        assert strip_in_joint == (side == 4)
    return dict(old_links=len(old), crossing_temporal=tally[0], crossing_spatial=tally[1],
                total=sum(tally), log10_common_minorant=-2*float(BETA)*sum(tally)/log(10))


def measure(arrays):
    n = 48
    assert arrays["moments"].shape == (2, n, n, 5, 3)
    assert arrays["strip"].shape == (2, n, n, 9)
    assert arrays["plane"].shape == (2,12,16,5)
    anchor_error = float(np.max(abs(arrays["strip"][..., 6:]-arrays["anchors"])))
    assert anchor_error < 2e-15
    out = {}
    for idx, side in enumerate((4, 6)):
        geom = {g: geometry(side, g) for g in ("layer", "open_half")}
        assert geom["layer"]["total"] == 20*side**2
        assert geom["open_half"]["total"] == (16 if side == 4 else 28)*side**2
        train = chain_means(arrays["magnetic_train"][idx]).mean(axis=0)
        alpha_blind = round(train[1]/train[0], 6)
        svd = np.linalg.svd(arrays["svd_train"][idx].mean(0).T)[2][-1]
        alpha_svd = F(round(-4096*svd[0]/svd[1]), 4096)
        assert (alpha_blind, alpha_svd) == ((F(53988,10**6),F(244,4096)) if side == 4
                                           else (F(47070,10**6),F(232,4096)))
        v = chain_means(arrays["moments"][idx]).reshape(n,5,3)
        w = chain_means(arrays["strip"][idx])
        rect = chain_means(arrays["rect_gram"][idx, :, None, :])
        plane = chain_means(arrays["plane"][idx])
        gj = np.array([B**2, -2*B, F(1)], dtype=object)
        qnorm = (1+B)**2
        common = {
            "W_band": row(w[:, :3] @ gj, qnorm),
            "H_mirror": row(w[:, 3:6] @ gj, qnorm),
            "W_global": row(w[:, 6:9] @ gj, qnorm),
            "W_reflected_one_step": row(v[:, 2] @ gj, qnorm),
            "W_rectangle": row(rect @ gj, qnorm),
            **{key:row(plane[:,i], F(1)) for i, key in
               enumerate(("W_plane","H1_plane","H2_plane","H4_plane","Htube_plane"))}
        }
        trials = {}
        for tag, a in (("old_mirror_blind", alpha_blind), ("rect_svd", alpha_svd)):
            c_m = v[:,2,0] - a*v[:,1,0]
            c_b = v[:,2,1] - a*v[:,1,1] - B*c_m
            n1 = v[:,3,1] - B*v[:,3,0] - a*(v[:,2,1] - B*v[:,2,0])
            sr = dict(C_M=row(c_m, 1+a), C_band=row(c_b, (1+B)*(1+a)),
                      C_reflected_one_step=row(n1, (1+B)*(1+a)),
                      D_direct=row(v[:,4,0]-2*a*v[:,3,0]+a*a*v[:,2,0], (1+a)**2))
            def evaluate(k):
                ep = {name:r.ends(k) for name,r in {**common, **sr}.items()}
                wc,hc,wg = [ep[name] for name in ("W_band","H_mirror","W_global")]
                c2 = square_interval(ep["C_band"])
                m2 = square_interval(ep["C_M"])
                nr = square_interval(ep["C_reflected_one_step"])
                paid = {
                    "band":response_lower(c2, wc[1]),
                    "band_plus_spatial_mirror":response_lower(c2, (wc[1]+hc[1])/2),
                    "full_spatial_average":response_lower(c2, wg[1]),
                    "one_step_reflected_probe":response_lower(nr, ep["W_reflected_one_step"][1]),
                }
                dl = max(*paid.values(), ep["D_direct"][0], 0)
                du = ep["D_direct"][1]
                assert 0 < dl < du and hc[0] > 0 and hc[1] < wc[0]
                gate = signed_gate(c2,(dl,du),hc)
                result = dict(D_lower_by_probe={p:float(val) for p,val in paid.items()},
                     D_interval=list(map(float, (dl,du))), mirror_gate=gate,
                     mirror_gate_D_threshold=[float(c2[0]/hc[1]),float(c2[1]/hc[0])],
                     mirror_ratio_upper=float(c2[1]/(dl*hc[0])))
                if k != 4:
                    # Use only rows in the four fixed Hotelling blocks.
                    uniform_d = max(paid.values())
                    return dict(D_lower=float(uniform_d), mirror_gate_upper=float(c2[1]-uniform_d*hc[0]),
                                mirror_ratio_upper=float(c2[1]/(uniform_d*hc[0])))
                cp = tuple(q/side for q in m2)
                local = {"rectangle":c2[0]/(side**3*ep["W_rectangle"][1]),
                         "plane":cp[0]/ep["W_plane"][1]}
                if side == 4:
                    local["band"] = paid["band"]
                jp = max(local.values())
                result.update(
                    small_joint_norm_lower_by_probe={name:float(x) for name,x in local.items()},
                    small_increment_prefactor=float(jp/4),
                    small_relative_prefactor=float(jp/(4*du)),
                    small_increment_log10_lower=geom["layer"]["log10_common_minorant"]+log10(float(jp/4)),
                    large_increment_prefactor=float(dl/4),
                    plane_gate={key:signed_gate(cp,(dl,du),ep[key]) for key in
                                ("H1_plane","H2_plane","H4_plane","Htube_plane")})
                return result
            trial = dict(alpha=str(a), rows={key:r.record() for key,r in sr.items()},
                         four_se=evaluate(4), uniform_mirror=evaluate(6))
            if side == 4:
                assert trial["uniform_mirror"]["mirror_gate_upper"] < 0
            else:
                assert trial["four_se"]["mirror_gate"][0] < 0 < trial["four_se"]["mirror_gate"][1]
            assert trial["four_se"]["plane_gate"]["H1_plane"][1] < 0
            trials[tag] = trial
        # Numerical full rank is required by the stated Hotelling calibration.
        x = arrays["moments"][idx].mean(1)
        strip_rows = arrays["strip"][idx].mean(1)
        blocks = [x[:,1:4,:2].reshape(n,6),x[:,:3].reshape(n,9),
                  strip_rows[:,:6],strip_rows[:,6:]]
        assert all(np.linalg.matrix_rank(a-a.mean(0)) == a.shape[1] for a in blocks)
        out[str(side)] = dict(geometry=geom, common_rows={k:r.record() for k,r in common.items()},
                              trials=trials, all_sources=all_sources(v,w,common,side))
    # Per box: four validation common rows and eight validation source rows;
    # one rectangle cost and five fixed plane costs. No independence between rows.
    failure = 2*sum(count*2*student.sf(4,dof) for count,dof in ((12,47),(1,31),(5,11)))
    uni = 2*sum(fisher.sf(36*(48-d)/(d*47),d,48-d) for d in (6,9,6,3))
    # The mixed all-source result additionally needs two fixed costs W_plane,
    # W_rectangle and tr(D), one of each per box. Do not treat events as independent.
    mix = uni+4*sum(student.sf(4,dof) for dof in (11,31,47))
    return dict(boxes=out, original_frame_anchor_error=anchor_error, fixed_source_four_SE_nominal_union=failure,
                uniform_six_SE_mirror_nominal_union=uni, all_source_small_nominal_union=mix)


def controls():
    # Four equiprobable sign-variables are reweighted to P(X=Y)=(1+r)/2.
    # For the invariant m=X+Y and the complete J, the two-projection bound is sharp.
    r = F(3,4)
    data = [(x,y,(1+r*x*y)/4) for x,y in product((-1,1), repeat=2)]
    d = sum(p*(x+y)**2 for x,y,p in data)
    old = sum(p*((1+r)*x)**2 for x,y,p in data)
    assert (d-old)/d == (1-r)/2 == F(1,8)
    # If a source is not translation invariant, it may already be fully revealed.
    assert sum(p*(x-x)**2 for x,y,p in data) == 0
    return dict(symmetric_complete_gain="1/8", asymmetric_complete_gain="0")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--print", action="store_true", help="print instead of comparing report.json")
    args = parser.parse_args()
    with np.load(RAW, allow_pickle=False) as data:
        result = measure(dict(data))
    result.update(exact_controls=controls(), observations_sha256=sha256(RAW.read_bytes()).hexdigest())
    if args.print:
        print(json.dumps(result, indent=2, allow_nan=False))
    else:
        saved = json.loads((HERE/"report.json").read_text())
        def compare(a,b):
            if isinstance(a, dict):
                assert set(a) == set(b)
                for key in a:
                    compare(a[key],b[key])
            elif isinstance(a,list):
                assert len(a) == len(b)
                for x,y in zip(a,b,strict=True):
                    compare(x,y)
            elif isinstance(a,(int,float)):
                assert abs(a-b) <= 1e-16 + 1e-12*abs(a), (a,b)
            else:
                assert a == b
        compare(result,saved)
        print("Whole-chain moments, both training directions, spatial geometries, bounds and exact controls agree.")
