"""Opposite-slice spatial winding signs as a lower bound on the target Jeffreys divergence."""

import hashlib
import json
from math import atanh, log, sqrt
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.stats import t

if __package__:
    from .mixed_paired_internal_response import mul
else:
    from mixed_paired_internal_response import mul

DATA = Path(__file__).with_name('mixed_paired_fixed_anchor_probe_data')


def winding(slice_field):
    means = []
    for direction in range(3):
        path = np.moveaxis(slice_field[...,direction,:], 2-direction, 0)
        product = np.zeros_like(path[0])
        product[...,0] = 1
        for link in path:
            product = mul(product,link)
        means.append(product[...,0].mean())
    return np.array(means)


def geometry_check(field):
    reference = winding(field)
    for direction in range(3):
        flipped = field.copy()
        plane = [slice(None)]*3
        plane[2-direction] = 0
        flipped[tuple(plane)+(direction,)] *= -1
        expected = reference.copy()
        expected[direction] *= -1
        np.testing.assert_allclose(winding(flipped),expected,atol=2e-13,rtol=0)
    rotation = np.random.default_rng(316932).normal(size=field.shape[:3]+(4,))
    rotation /= np.linalg.norm(rotation,axis=-1,keepdims=True)
    inverse = rotation.copy()
    inverse[...,1:] *= -1
    transformed = field.copy()
    for direction in range(3):
        transformed[...,direction,:] = mul(mul(rotation,field[...,direction,:]),
                                           np.roll(inverse,-1,axis=2-direction))
    np.testing.assert_allclose(winding(transformed),reference,atol=2e-13,rtol=0)


def bound_from_interval(interval):
    low,high=interval
    magnitude=max(0.,low,-high)
    return magnitude*atanh(magnitude)


def main():
    values = []
    files = [DATA/'spatial_design.md',Path(__file__)]
    for i in range(24):
        file = DATA/f'root{i:02d}.f64'
        fields=np.fromfile(file,dtype='<f8').reshape(4,12,12,12,3,4)
        assert abs(np.sum(fields*fields,axis=-1)-1).max()<3e-12
        if i==0:
            geometry_check(fields[0])
        values.append(np.stack([winding(field) for field in fields]).reshape(2,2,3))
        files.append(file)
    values=np.array(values)
    assert np.abs(values).min()>1e-14
    product=np.sign(values[:,:,0])*np.sign(values[:,:,1])
    roots=product.mean(axis=(1,2))
    c=float(roots.mean())
    se=float(roots.std(ddof=1)/sqrt(len(roots)))
    width=float(t.ppf(.975,len(roots)-1)*se)
    interval=[max(-1.,c-width),min(1.,c+width)]
    hoeffding=sqrt(2*log(40)/len(roots))
    bounded=[max(-1.,c-hoeffding),min(1.,c+hoeffding)]
    ids=np.arange(len(roots))
    result=dict(c=c,se=se,working_interval=interval,protocol_hoeffding_interval=bounded,
                projected_mu_point=c*atanh(c),projected_mu_working_lower=bound_from_interval(interval),
                projected_mu_protocol_lower=bound_from_interval(bounded),
                finite_gate_c=brentq(lambda x:x*atanh(x)-.1082821384870017,0,.999),
                axis_means=product.mean(axis=(0,1)).tolist(),roots=roots.tolist(),
                min_absolute_loop=float(np.abs(values).min()),loop_means=values.tolist(),
                subgroup_c={label:float(roots[mask].mean()) for label,mask in
                            [('cold',ids%2==0),('hot',ids%2==1),('short_warm',ids%4<2),
                             ('long_warm',ids%4>=2),('first',ids<12),('second',ids>=12)]})
    result['sha256']={str(f.relative_to(DATA.parent)):hashlib.sha256(f.read_bytes()).hexdigest() for f in files}
    (DATA/'spatial_winding.json').write_text(json.dumps(result,indent=2)+'\n')
    print({k:v for k,v in result.items() if k not in ('sha256','loop_means','roots')})


if __name__=='__main__':
    main()
