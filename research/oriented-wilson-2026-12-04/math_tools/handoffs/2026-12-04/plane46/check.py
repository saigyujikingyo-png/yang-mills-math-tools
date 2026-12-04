"""Check both fixed-prefix experiments and finite reversible countermodels."""
import argparse
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json
import math
from pathlib import Path

import numpy as np
from scipy.stats import t

HERE = Path(__file__).resolve().parent
PINS = {'design.json': '7e5915db8d0b6e74ae96e4f23aa5254dbcbfbe322529bd10fa2c2ff9e651cfd9',
        'frames.npz': 'a4de0323235bdd4e9b80418dd53f0e738aaaf10185a2c7291df86c812381dcff',
        'legacy.npz': '1dd083dec381661538a1afc639bc266b6fdaae1b18114e05b18082f9c2c1f301',
        'wilson-inputs.zip': 'fa1712db4bab9ae8d60cfb81e9eb2117a58abe9b0cf9c1a337d7d139a3929339'}
WAVE = np.array([1., -44., 256.]) / 256
NAMES = ('g_square', 'fork', 'g_old', 'old_square', 'g_endpoint', 'endpoint_square',
         'g_square_minus_fork', 'star_g', 'star_square', 'star_endpoint',
         'first_g', 'first_square', 'first_endpoint')


def square_floor(interval):
    return max(0., interval[0], -interval[1])**2


def multiply_divide(a, b, c):
    assert c[0] > 0
    values = [x*y/z for x, y, z in product(a, b, c)]
    return min(values), max(values)


def summarize(side, data, gm, source):
    gm = gm / side
    obs = [data[:, :, j] for j in range(2, 9)]
    obs += [gm[:, :, :3] @ WAVE, source[:, :, 1], 2*(gm[:, :, 1:] @ WAVE),
            gm[:, :, 0], source[:, :, 0], 2*gm[:, :, 1]]
    period, radius, step = (8, .420, .898) if side == 4 else (6, .256, .797)
    def tail(lag):
        return radius**(lag//period)*step**(lag%period)
    def arc(lag, sup):
        return sup*(tail(288-lag)+tail(288))
    # The integrated conditional squared branch mean lies in [0,16].
    # Every expected inner-arc observable below has the indicated sup norm.
    pads = [2e-8+arc(2, size) for size in (16, 16, 8, 4, 32, 64, 16)]
    Msup = 2*math.sqrt(side**3)
    def mg(lag):
        return 3e-9/side+arc(lag, 4*Msup)
    def mm(lag):
        return 2e-9+arc(lag, Msup*Msup)
    # The old local word is the difference of Pface and twice Mplane.
    # The input cube is already assembled; conservatively charge all three raw units.
    pads.extend([sum(abs(c)*mg(j) for j, c in enumerate(WAVE, 1)),
                 sum(abs(c*d)*mm(i+j) for i, c in enumerate(WAVE, 1)
                     for j, d in enumerate(WAVE, 1)),
                 2*sum(abs(c)*mg(j+1) for j, c in enumerate(WAVE, 1)),
                 mg(1), mm(2), 2*mg(2)])
    critical = float(t.ppf(1-.035/(2*len(NAMES)), 7))
    rows = {}
    for name, sample, pad in zip(NAMES, obs, pads):
        samples = sample.mean(axis=1)
        mean = float(samples.mean())
        se = float(samples.std(ddof=1)/math.sqrt(8))
        rows[name] = {'mean':mean, 'se':se, 'pad':pad,
                      'interval':[mean-critical*se-pad, mean+critical*se+pad]}
    bounds = {k:v['interval'] for k, v in rows.items()}
    hlo_e = square_floor(bounds['g_endpoint'])/bounds['endpoint_square'][1]
    hlo_b = square_floor(bounds['g_old'])/bounds['old_square'][1]
    hfloor = max(hlo_e, hlo_b)
    hupper = bounds['fork'][1]
    c = bounds['g_square']
    remcost = [max(c[0]-hupper, bounds['g_square_minus_fork'][0]), c[1]-hfloor]
    assert 0 < hfloor < hupper < c[0] and remcost[0] > 0
    output = {'critical':critical, 'rows':rows, 'conditioned_prediction':[hfloor,hupper],
              'old_scalar_prediction_lower':hlo_b, 'endpoint_scalar_prediction_lower':hlo_e,
              'conditional_variance':remcost, 'fraction_of_word_unpredicted_lower':1-hupper/c[0],
              'diagnostic':{name:float(data[:,:,j].mean()) for name,j in
                            [('early',9),('late',10),('leg_self_square',11),('raw_g_old',12),('raw_g_endpoint',13)]}}
    for name in ('star', 'first'):
        ag = bounds[name+'_g']
        au = bounds[name+'_square'][1]
        me = bounds[name+'_endpoint']
        cap = math.sqrt(au*hupper)
        basic = [ag[0]-cap, ag[1]+cap]
        paid = multiply_divide(me, bounds['g_endpoint'], bounds['endpoint_square'])
        rem = math.sqrt((au-square_floor(me)/bounds['endpoint_square'][1])*(hupper-hlo_e))
        near_cross = [max(-cap, paid[0]-rem), min(cap, paid[1]+rem)]
        near = [ag[0]-near_cross[1], ag[1]-near_cross[0]]
        # Far conditions are a Markov garbling of the nearby two endpoints with old plane kept.
        # For 0<=T<=I, |<a,(T-I/2)b>| <= ||a|| ||b||/2.
        far_cross = [(near_cross[0]-cap)/2, (near_cross[1]+cap)/2]
        far = [ag[0]-far_cross[1], ag[1]-far_cross[0]]
        output[name] = {'source_square_upper':au, 'plain_all_widths_signed':basic,
                        'endpoint_template_pairing':paid, 'remaining_pairing_cap':rem,
                        'near_joint_prediction':near_cross, 'near_signed':near,
                        'near_relative_band_increment_lower':square_floor(near)/(au*remcost[1]),
                        'all_widths_signed':far, 'all_widths_relative_band_increment_lower':square_floor(far)/(au*c[1]),
                        'plain_all_widths_relative_band_increment_lower':square_floor(basic)/(au*c[1]),
                        'fixed_norm_budget_ceiling_for_plain_test':max(map(abs,ag))**2/hfloor}
    return output


def mirror_check():
    # Uniform four-state chain K=(I+Pi)/2. Its transfer on a centered sign is 1/2.
    states = list(product((-1,1), repeat=2))
    target = (1,-1)
    f = lambda s: Q(s[0]*s[1])
    g = lambda s: Q(s[0]-s[1],2)
    def condition(target, fn):
        w = [Q(1,8)+Q(x==target,2) for x in states]
        return sum(p*p*fn(x) for x,p in zip(states,w))/sum(p*p for p in w)
    def cov(target):
        return (condition(target, lambda s:f(s)*g(s))
                -condition(target,f)*condition(target,g))
    assert condition(target,g) == Q(6,7) and cov(target) == -Q(6,49)
    assert cov(tuple(reversed(target))) == Q(6,49)
    assert Q(1,2)/256-Q(11,64)*Q(1,2)**2+Q(1,2)**3 == Q(43,512)


def old_direction_geometry():
    # Along an exclusive horizontal edge the old 2x1 rectangle is a unit linear functional.
    four_faces = lambda i,j: {(i,j,0),(i+1,j,1),(i,j+1,0),(i,j,1)}
    long_a = four_faces(0,0) ^ four_faces(1,0)
    long_b = four_faces(0,0) ^ four_faces(0,1)
    assert (1,0,0) in long_a-long_b and len(long_a)==len(long_b)==6
    # I_2/I_1 upper convergent and the recurrence for the radial eigenvalue of the single-link covariance.
    for k in range(50,700):
        a, b = Q(k,50), Q(k+1,50)
        upper=Q(0)
        for j in range(19,0,-1):
            upper=b/(2*(j+1)+b*upper)
        assert 1-3*upper/a-upper*upper>Q(7,1000)
    assert 6*Q(2299188,1000000) < 14 and Q(1,36)>Q(7,1000) and Q(1,18)>Q(7,1000)


def enumerate_model(eigen, weights, pairings, unseen, gain, net, true_h):
    """Independently condition all triples of the 32 states on old and new observations."""
    states=np.array(list(product((-1,1),repeat=5)),dtype=float)
    rates=np.array([*map(float,eigen),.5,.01])
    kernel=np.prod((1+states[:,None,:]*states[None,:,:]*rates)/2,axis=2)
    assert kernel.min()>0
    np.testing.assert_allclose(kernel.sum(axis=1),1,atol=2e-15,rtol=0)
    a=np.sqrt(np.array(list(map(float,weights))))
    g=states[:,:3]@a
    m=states[:,:3]@(np.array(list(map(float,pairings)))/(a*rates[:3]))+2*math.sqrt(float(unseen))*states[:,3]
    first=kernel@m; second=kernel@first; third=kernel@second
    f=first/256-11*second/64+third
    def expectations(mask):
        left,right=kernel[:,mask]/32,kernel[mask,:]
        d=left@right
        return d,(left*f[mask])@right/d,(left*g[mask])@right/d
    # The new prefix contains coordinates 0,1,2,4. Number 3 is always latent at the center.
    p_sq=p_fg=v=0.
    for old in (-1,1):
        mask=states[:,4]==old
        d,pf,pg=expectations(mask)
        p_sq+=float((d*pg**2).sum());p_fg+=float((d*pf*pg).sum())
        for visible in product((-1,1),repeat=3):
            dj,fj,_=expectations(mask & np.all(states[:,:3]==visible,axis=1))
            v+=float((dj*(fj-pf)**2).sum())
    np.testing.assert_allclose([p_sq,float(f@g)/32-p_fg],[float(true_h),float(net)],rtol=0,atol=5e-17)
    assert math.isclose(v,float(gain),rel_tol=2e-10,abs_tol=2e-30)


def moment_models(side, protected):
    """32-state independent-sign processes, with exact algebraic checks on all 13 rows."""
    import sympy as s
    r = s.Rational
    low, high = (11-s.sqrt(57))/128, (11+s.sqrt(57))/128
    z = r(1,100) if side==4 else r(1,80)
    weights = [r(1,25), r(1,500), r(34 if side==4 else 37,1000)]
    eigen = [low, high, z]
    q = lambda x:x*x-r(11,64)*x+r(1,256)
    assert s.simplify(q(low))==s.simplify(q(high))==0
    base_R = -r(1,2000) if side==4 else -r(3,10000)
    midpoint = r(1,20)
    visible = [base_R*(high-midpoint)/(high-low), base_R*(midpoint-low)/(high-low)]
    g2 = sum(weights)
    h = sum(w*2*v*v/(1+v*v) for w,v in zip(weights,eigen))
    ge = 2*sum(w*v for w,v in zip(weights,eigen))
    ee = 2*sum(w*(1+v*v) for w,v in zip(weights,eigen))
    group = {}
    for sign in (-1,0,1):
        pi = visible+[r(sign,100000)]
        unseen = r(1,4000)-sum(p*p/w for p,w in zip(pi,weights))
        assert unseen > 0
        vals = [g2,h,0,r(11,40),ge,ee,g2-h,
                pi[2]*q(z), unseen*q(r(1,2))**2 + pi[2]**2*q(z)**2/weights[2],
                2*pi[2]*q(z)*z,s.simplify(sum(pi)),r(1,4000),
                s.simplify(2*sum(p*v for p,v in zip(pi,eigen)))]
        margins = []
        for name, value in zip(NAMES, vals):
            lo, hi = protected[name]['interval']
            # Binary64 output endpoints are exact rationals here; the countermodel is algebraic.
            left = s.simplify(value - r(lo)); right = s.simplify(r(hi)-value)
            assert left > 0 and right > 0, (side,sign,name,value,lo,hi)
            margins.extend([float(left),float(right)])
        net = pi[2]*q(z)*(1-z*z)/(1+z*z)
        gain = pi[2]**2*q(z)**2/weights[2]*(1-z*z)/(1+z*z)
        assert s.sign(net)==sign and (gain==0)==(sign==0)
        enumerate_model(eigen,weights,pi,unseen,gain,net,h)
        group[str(sign)] = {'conditional_signed_exact':str(net), 'band_increment_exact':str(gain),
                            'source_square':float(vals[8]), 'smallest_row_slack':min(margins)}
    k, cap = (8,r(420,1000)) if side==4 else (6,r(256,1000))
    # Full single-step state also includes the hidden spin of rate 1/2 and old-only spin of rate 1/100.
    trace_excess=s.prod(1+x**k for x in [*eigen,r(1,2),r(1,100)])-1
    assert s.simplify(cap-trace_excess)>0
    return {'prediction':float(h),'trace_excess':float(trace_excess),'variants':group}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--upstream',action='store_true')
    parser.add_argument('--write',action='store_true',help='write the derived report once')
    args=parser.parse_args()
    for name,pin in PINS.items():
        assert sha256((HERE/name).read_bytes()).hexdigest()==pin, name
    mirror_check(); old_direction_geometry()
    with np.load(HERE/'frames.npz',allow_pickle=False) as a:
        frames=a['frames']
    with np.load(HERE/'legacy.npz',allow_pickle=False) as a:
        ids,gm,source=a['ids'],a['gm'],a['source']
    assert frames.shape==(2,8,12,16) and np.isfinite(frames).all()
    np.testing.assert_array_equal(frames[:,:,:,:2],ids)
    assert len({tuple(x) for x in ids.reshape(-1,2)})==192
    np.testing.assert_allclose(frames[:,:,:,8],frames[:,:,:,2]-frames[:,:,:,3],rtol=0,atol=4e-16)
    assert (frames[:,:,:,11]>=frames[:,:,:,3]).all()
    if args.upstream:
        fp=HERE.parent/'fejer-winding'/'frames.npz'
        assert sha256(fp.read_bytes()).hexdigest()=='bd61dd73c9ab45c690185e373e6876f29e31f58af0a88fbcecc63b82809209c6'
        with np.load(fp,allow_pickle=False) as a:
            full=a['frames']
        np.testing.assert_array_equal(ids,full[:,:,:,62:64])
        np.testing.assert_array_equal(gm,full[:,:,:,8:12])
        np.testing.assert_array_equal(source,full[:,:,:,[50,56]])
    result={}
    for i,side in enumerate((4,6)):
        result[str(side)]=row=summarize(side,frames[i],gm[i],source[i])
        row['compatibility_models']=moment_models(side,row['rows'])
        assert row['star']['near_signed'][0] < 0 < row['star']['near_signed'][1]
        assert row['first']['all_widths_signed'][1] < 0
    if args.write:
        with (HERE/'report.json').open('x') as out:
            json.dump(result,out,indent=2,allow_nan=False);out.write('\n')
    else:
        previous=json.loads((HERE/'report.json').read_text())
        def compare(a,b):
            if isinstance(a,dict):
                assert a.keys()==b.keys()
                for k in a: compare(a[k],b[k])
            elif isinstance(a,(tuple,list)):
                assert len(a)==len(b)
                for x,y in zip(a,b):compare(x,y)
            elif isinstance(a,(int,float)): assert math.isclose(a,b,rel_tol=1e-10,abs_tol=1e-16)
            else: assert a==b
        compare(result,previous)
    for side, row in result.items():
        print('L',side,'H',row['conditioned_prediction'],'f-star',row['star']['near_signed'],
              'PM fractions near, all',row['first']['near_relative_band_increment_lower'],
              row['first']['all_widths_relative_band_increment_lower'])
    print('All 192 parent fingerprints, signed controls, and six compatible reversible models passed.')


if __name__=='__main__':
    main()
