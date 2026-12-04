"""Certified transfers for the same three four-box Wilson source columns."""
from fractions import Fraction as F
from importlib.util import module_from_spec, spec_from_file_location
from math import isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
UP = HERE.parent / "innovation41"


def upward_sqrt(x):
    # Outward error below 1e-100, also sufficient for the thick-bridge tail.
    scale = 10**100
    return F(isqrt(x.numerator*scale**2//x.denominator)+1, scale)


def tail(n):
    assert n >= 8
    return F(42,100)**(n//8) * F(898,1000)**(n%8)


def price():
    spec = spec_from_file_location("original_rank", UP/"rank.py")
    rank = module_from_spec(spec)
    spec.loader.exec_module(rank)
    out = rank.estimate()
    # Rounded values are verified against the exact chain estimate below using
    # a wider guard than rounding the original floating-point report can affect.
    # All three comparisons are made again with rational arithmetic from frames.
    from itertools import product
    import json
    raw = rank.read_chains()[0]
    rows = json.loads((UP/"report.json").read_text(),parse_float=F)["boxes"]["4"]["rows"]
    def quad(v, prefix, names):
        result = F()
        for i in range(3):
            for j in range(i,3):
                coeff = v[i]*v[j]*(1 if i==j else 2)
                edge = rows[prefix+"_"+names[i]+names[j]]
                result += coeff*edge["hi" if coeff>=0 else "lo"]+abs(coeff)*F(1,10**16)
        return result
    left, right = rank.LEFT, rank.RIGHT
    w, d = F("1.159645"),F("238745.908")
    assert max(quad(v,"W","MBQ") for v in left) < w
    assert sum(upward_sqrt(quad(v,"D","123")) for v in zip(*right))**2 < d
    signs = list(product((-1,1),repeat=3))
    opts = [tuple(sum(x*y for x,y in zip(row,h)) for row in right) for h in signs]
    q = F(".961883")
    for i,l in enumerate(left):
        for h,v in zip(signs,opts):
            sample = [sum(l[a]*m[a][j]*v[j] for a in range(3) for j in range(3)) for m in raw]
            mean = sum(sample)/32
            se2 = sum((y-mean)**2 for y in sample)/(32*31)
            assert abs(mean-h[i])+upward_sqrt(64*se2)+rank.PAD*sum(map(abs,l))*sum(map(abs,v)) < q
    assert out["six_witness"]["distance_squared_float"] < 27.552
    return left,right,q,w,d


def calculate():
    left,right,q,w,d = price()
    # Positive heat Gram domination and the signed vacuum row are different estimates.
    Z = 1 + tail(288)
    bound_g = (8,32,8)
    source_cap = 16  # 2 sqrt(4^3)
    G = max(sum(abs(v)*cap for v,cap in zip(row,bound_g)) for row in left)
    cap_cols = [source_cap * sum(map(abs,col)) for col in zip(*right)]
    B = sum(cap_cols)
    heat_err = G*source_cap*sum(sum(map(abs,r))*(tail(288-j)+tail(288)) for j,r in enumerate(right,1))/Z
    vacmargin = 1-q-heat_err
    # Same single-plane density used in PAST. Certify its lower value afresh.
    beta=F(2299188,10**6)
    def mgf(x):
        term=total=F(1)
        for j in range(1,101):
            term *= x*x/(4*j*(j+1))
            total += term
        ratio=x*x/(4*101*102)
        return total,total+term*ratio/(1-ratio)
    area = F("8.288744e-64")
    assert mgf(4*beta)[0]**14/mgf(4*beta*32/15)[1]**15 > area
    assert vacmargin > 0
    capture = vacmargin**2/(w*d*Z**2)
    net = 2*area*capture/3
    # All quantities below refer to the actual two-end stationary vacuum bridge.
    def law_error(s):
        return upward_sqrt(tail(2*s))+upward_sqrt(tail(4*s))/2
    def mean_bridge(s):
        err = 2*G*B*law_error(s)
        return max(F(0),vacmargin-err)**2/(w*d*Z**2)
    def measured_bridge(s):
        S = tail(4*s)
        a = F(".898")**(2*s)*Z*w + G**2*S
        # Cubic shear of the zero spatial momentum mother stays in the doublet.
        b = F(".804")**(2*s)*Z*d + B**2*S
        err = 4*upward_sqrt(a*b)
        return max(F(0),vacmargin-err)**2/(w*d*Z**2)
    # Actual wave on the 288-circle, with its far cut still observed.
    prefix_err = 2*source_cap*sum(sum(map(abs,r))*upward_sqrt(tail(288-2*j))
                                   for j,r in enumerate(right,1))
    def circle_bridge(s):
        short = tail(4*s)
        rem = tail(2*(288-2*s))
        tilt = rem/4+upward_sqrt(short*rem)
        av = 4*(F(".898")**(2*s)*Z*w+G**2*short)
        fv = 4*(F(".804")**(2*s)*Z*d+B**2*short)
        err = upward_sqrt(2*av+G**2*tilt)*(upward_sqrt(2*fv+B**2*tilt)+prefix_err)
        return max(F(0),1-q-err)**2/(w*d)
    # Adaptive old pair removal. r is the posterior TV threshold, not a confidence risk.
    good_s=384
    u=F(1,10**16)
    miss=law_error(good_s)/u
    err=(2*u+4*u*u)*G*B
    wi=Z*w+2*u*G**2
    # Minkowski over the three square-root costs.
    root_di=upward_sqrt(Z*d)+upward_sqrt(2*u)*B
    coeff_l1=upward_sqrt(wi)*root_di/(vacmargin-err)
    schur_margin=vacmargin-coeff_l1*err
    adaptive=(1-miss)*schur_margin**2/(wi*Z*d)
    assert 0<miss<1 and schur_margin>0
    assert heat_err < F('9.13417e-6') and vacmargin > F('.03810786')
    assert capture > F('5.24527e-9') and net > F('2.89844e-72')
    assert measured_bridge(64)>F('3.08094e-9') and measured_bridge(72)>F('5.06430e-9')
    assert circle_bridge(64)>F('1.07915e-9') and circle_bridge(72)>F('4.53312e-9')
    assert adaptive>F('5.09556e-9') and miss<F('.008241')
    return dict(heat_error=float(heat_err),vacuum_row_margin=float(vacmargin),
        one_wall_capture=float(capture),one_wall_net=float(net),G=float(G),B=float(B),
        first_positive_mean_width=next(s for s in range(8,384) if mean_bridge(s)>0),
        first_positive_measured_width=next(s for s in range(8,224) if measured_bridge(s)>0),
        measured_64=float(measured_bridge(64)),measured_72=float(measured_bridge(72)),
        circle_64=float(circle_bridge(64)),circle_72=float(circle_bridge(72)),
        circle_positive_widths=[s for s in range(8,141) if circle_bridge(s)>0],
        thermal_source_absolute_price=float(prefix_err),
        bridge_192=float(mean_bridge(192)),bridge_224=float(mean_bridge(224)),
        bridge_256=float(mean_bridge(256)),adaptive_s=good_s,endpoint_bad=float(miss),
        conditional_row_error=float(err),conditional_coeff_l1_upper=float(coeff_l1),
        conditional_w=float(wi),adaptive_margin=float(schur_margin),
        adaptive_old_null_share=float(adaptive),risk_upper=.031610)
if __name__=="__main__":
    import json
    print(json.dumps(calculate(),indent=2))
