"""Independent array replay of the color measurements and an exact conditional bare magnetic control."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from scipy.special import ive

from .shear_color_samples import CARD, CPP, ROOT


def multiply(a, b):
    scalar = a[..., :1]*b[..., :1]-np.sum(a[..., 1:]*b[..., 1:], axis=-1, keepdims=True)
    vector = a[..., :1]*b[..., 1:]+b[..., :1]*a[..., 1:]+np.cross(a[..., 1:], b[..., 1:])
    return np.concatenate((scalar, vector), axis=-1)


def array_observation(u):
    axes = (0, 3, 2, 1)
    spatial_axes = (1, 2, 3)
    beta = 2.299188
    inv = np.array([1., -1., -1., -1.])
    dot = lambda a, b: np.sum(a*b, axis=-1)
    def ahead(a, j):
        return np.roll(a, -1, axis=axes[j])
    edge = u[..., 3, :]
    volume = np.prod(u.shape[1:4])
    staple, face = [], []
    for j in range(3):
        side = u[..., j, :]
        top = ahead(side, 3)
        front = multiply(multiply(side, ahead(edge, j)), top*inv)
        back = np.roll(multiply(multiply(side*inv, edge), top), 1, axis=axes[j])
        staple.append(front+back)
        face.append(dot(edge, front))
        if j==0:
            time_difference = front-back
    force = beta*sum(staple)
    g = staple[1]-staple[2]
    projection = dot(g, edge)
    y = projection/4
    contrast = (dot(staple[1], staple[1])-dot(staple[2], staple[2]))/4
    dy = contrast*y
    left = lambda x: np.roll(x, 1, axis=axes[3])
    right = lambda x: np.roll(x, -1, axis=axes[3])
    multipliers = np.stack([np.ones_like(y), (left(dy)+right(dy))/2, left(y)*right(y)], axis=-1)
    scores = multipliers*(3*projection-dot(g, force)+projection*dot(edge, force))[..., None]
    tangent = g-projection[...,None]*edge
    response = (beta*dot(tangent, time_difference)[..., None]*multipliers).mean(axis=spatial_axes)/2
    magnetic = (face[1]-face[2]).mean(axis=spatial_axes)
    def electric(j):
        return dot(multiply(u[..., 0, :], ahead(u[..., j, :], 0)),
                   multiply(u[..., j, :], ahead(u[..., 0, :], j))).mean(axis=spatial_axes)
    bond = electric(1)-electric(2)+(magnetic+np.roll(magnetic, -1))/2
    source = bond-np.roll(bond, -1)
    cols = []
    for j in (1, 5, 9):
        cols.append(-volume*np.mean(np.roll(source, 2)*np.roll(source, -2*j)))
        legs = np.roll(source, -j)+np.roll(source, j+2)
        cols.extend(volume*np.mean(legs[:, None]*response, axis=0)/2)
    for i, j in zip(*np.triu_indices(3)):
        u1, u2 = scores[..., i], scores[..., j]
        cols.append(np.mean(u1*(left(u2)+u2+right(u2)))/2)
    # The trace and transverse eigenvalues give the exact conditional single-link variance.
    t = np.linalg.norm(force, axis=-1)
    a = np.divide(ive(2, t), ive(1, t), out=np.zeros_like(t), where=t>0)
    transverse = np.divide(a, t, out=np.full_like(t, .25), where=t>0)
    axis_projection = np.divide(dot(force, g), t, out=np.zeros_like(t), where=t>0)
    variance = transverse*dot(g, g)+(1-4*transverse-a*a)*axis_projection**2
    assert np.min(variance)>-1e-12
    return np.asarray(cols), float(variance.mean()/2)


def fixture():
    with TemporaryDirectory() as folder:
        binary = Path(folder)/'fixture'
        subprocess.run(['g++','-O3','-std=c++17',CPP,'-o',binary],check=True)
        buf = subprocess.check_output([binary, '--fixture'])
    shape = (32,4,4,4,4,4)
    size = int(np.prod(shape))*8
    raw = np.frombuffer(buf[:size],dtype=np.float64).reshape(shape)
    expected = np.fromstring(buf[size:].decode(),sep=',')[2:]
    array, bare = array_observation(raw)
    error = float(np.max(np.abs(array-expected)))
    assert error<2e-12
    # Change every z edge of a color simultaneously and compare with its linear expression.
    u = raw[0]
    edge = u[...,3,:]
    inv = np.array([1.,-1.,-1.,-1.])
    yz, xz = u[...,2,:], u[...,1,:]
    def magnetic_and_force(z):
        force = np.zeros_like(z)
        mean = 0.
        for side, axis, sign in ((xz,2,1),(yz,1,-1)):
            top = np.roll(side,-1,axis=0)
            front = multiply(multiply(side,np.roll(z,-1,axis=axis)),top*inv)
            back = np.roll(multiply(multiply(side*inv,z),top),1,axis=axis)
            mean += sign*np.sum(z*front,axis=-1).mean()
            force += sign*(front+back)
        return mean, force
    prior, force = magnetic_and_force(edge)
    _, y, x = np.indices(edge.shape[:3])
    new = edge.copy()
    color = (x+y)%2==0
    new[color] = np.roll(edge,1,axis=-1)[color]
    later, force_new = magnetic_and_force(new)
    linear_error = float(abs(later-prior-np.sum((new-edge)*force,axis=-1).mean()))
    assert linear_error<2e-14 and np.array_equal(force[color],force_new[color])
    return {'columns_compared':len(array), 'max_absolute_error':error, 'bare_control':bare,
            'joint_color_bare_linearity_error':linear_error}


def archive():
    hashes = json.loads((CARD.parent/'wilson-return-review/honeycomb-box.json').read_text())['sha256']
    raw_dir = ROOT/'scalar/mixed_paired_cover_probe_data'
    chains = []
    for chain in range(8):
        vals = []
        for draw in (16,48):
            name = f'chain{chain}_draw{draw}.f32'
            raw = (raw_dir/name).read_bytes()
            assert sha256(raw).hexdigest()==hashes[name]
            field = np.frombuffer(raw, dtype='<f4').reshape((6,12,12,12,4,4)).astype(float)
            field /= np.linalg.norm(field, axis=-1, keepdims=True)
            _, bare = array_observation(field)
            vals.append(bare)
        chains.append(vals)
    means = np.mean(chains, axis=1)
    return {'volume_scaled_bare_by_snapshot':chains, 'mean':float(means.mean()),
            'whole_chain_standard_error':float(means.std(ddof=1)/np.sqrt(len(means))),
            'input_hashes_checked':2*len(chains)}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode',choices=('fixture','archive'))
    args=parser.parse_args()
    print(json.dumps(fixture() if args.mode=='fixture' else archive(),indent=2))
