"""Independent replay on the sixteen original configurations of a 12^3 x 6 box.

Only a check of the spatial readout. This program does not fit conditional
prefix laws or measure the purity. Use OPENBLAS_NUM_THREADS=1.
"""
from hashlib import sha256
from pathlib import Path
import numpy as np
from scipy.special import iv
from quadrature import hopf

ROOT = Path(__file__).resolve().parents[4]
DATA = ROOT/'scalar'/'mixed_paired_cover_probe_data'
EXPECTED = "9186d8b9a221b50823d28de5e673fb8b5655d1f3951141043da0ca6897edaad4"
SHAPE = (6,12,12,12)
AX = (0,3,2,1)
B = 2.299188
CONJ = np.array([1.,-1.,-1.,-1.])
ID = np.array([1.,0.,0.,0.])


def mul(q,r):
    a,b,c,d = np.moveaxis(q,-1,0)
    e,f,g,h = np.moveaxis(r,-1,0)
    return np.stack((a*e-b*f-c*g-d*h,b*e+a*f+c*h-d*g,
                     c*e+a*g+d*f-b*h,d*e+a*h+b*g-c*f),axis=-1)


def shift(f,i,s=1):
    return np.roll(f,-s,AX[i])


def staple(u,i,j):
    f = mul(mul(u[j],shift(u[i],j)),shift(u[j],i)*CONJ)
    b = shift(mul(mul(u[j]*CONJ,u[i]),shift(u[j],i)),j,-1)
    return f,b


def plaquettes(u):
    return np.stack([np.einsum('...i,...i->...',u[i],staple(u,i,j)[0])
                     for i in range(4) for j in range(i)])


def geometry():
    t,z,y,x = np.indices(SHAPE)
    active = (t==0)|(t==3)
    tree = np.stack((t<0,x<11,(x==0)&(y<11),(x==0)&(y==0)&(z<11)))
    tree &= active
    assert tree.sum()==2*(12**3-1)
    colors = (x*0, 1*(y%2)^2*(z%2), 2^1*(x%2)^3*(z%2), 3^2*(x%2)^3*(y%2))
    for i in range(1,4):
        for j in range(1,i):
            vals = np.stack((colors[i],colors[j],shift(colors[i],j),shift(colors[j],i)))
            assert np.all(np.sort(vals,axis=0)==np.arange(4)[:,None,None,None,None])
    col = np.stack(colors)
    col[tree|~active] = -1
    col[0] = -1
    assert np.count_nonzero(col>=0)==2*3457
    return tree,col


def gauge(u,tree):
    h = np.zeros(SHAPE+(4,)); h[...,0]=1
    for t in (0,3):
        for r in range(11):
            h[t,r+1,0,0]=mul(h[t,r,0,0],u[3,t,r,0,0])
        for r in range(11):
            h[t,:,r+1,0]=mul(h[t,:,r,0],u[2,t,:,r,0])
        for r in range(11):
            h[t,:,:,r+1]=mul(h[t,:,:,r],u[1,t,:,:,r])
    v = np.stack([mul(mul(h,u[i]),shift(h,i)*CONJ) for i in range(4)])
    assert np.max(abs(v[tree]-ID))<3.e-14
    err = np.max(abs(plaquettes(u)-plaquettes(v)))
    assert err<6.e-14
    return v,err


def replay(u, tree, col, nodes, weights, rng):
    v,err = gauge(u,tree)
    c0 = plaquettes(v)
    cost = 0.
    fields = []
    ratios = []
    tally = []
    polarity = []
    for color in range(4):
        masks = col==color
        force = np.empty_like(u)
        for i in range(1,4):
            force[i] = B*sum(sum(staple(v,i,j)) for j in range(4) if j!=i)
        hh = force[masks]
        norms = np.linalg.norm(hh,axis=1)
        assert norms.max()<=6*B+1e-12
        ids = []
        for l in range(0,len(hh),96):
            a = hh[l:l+96]
            h = norms[l:l+96]
            mass = np.exp(a@nodes.T)*weights
            z = mass.sum(axis=1)
            ratios.extend(z/(2*iv(1,h)/h))
            cdf = np.cumsum(mass,axis=1)
            s = rng.random(len(a))*z
            ind = (cdf < s[:,None]).sum(axis=1)
            assert np.all(ind<len(nodes))
            ids.extend(ind)
        r = nodes[ids]
        cost += np.sum((r-v[masks])*hh)
        v[masks] = r
        fields.extend(norms)
        tally.extend(ids)
        c1 = plaquettes(v)
        polarity.append(abs(B*np.sum(c1-c0)-cost))
    assert np.max(polarity)<2e-9
    assert np.max(abs(np.array(ratios)-1))<5e-14
    return np.array(tally,dtype='<u2'), (err, max(polarity), max(fields), max(abs(np.array(ratios)-1.)))


def check():
    tree,col = geometry()
    nodes,weights = hopf(20)
    src = sha256()
    out = sha256()
    rng = np.random.default_rng(640265)
    all_errors = []
    labels = 0
    for c in range(8):
        for d in (16,48):
            raw = (DATA/('chain%d_draw%d.f32'%(c,d))).read_bytes()
            src.update(raw)
            u = np.frombuffer(raw,'<f4').astype(float).reshape(SHAPE+(4,4))
            w = np.linalg.norm(u,axis=-1,keepdims=True)
            assert abs(w-1).max()<2.e-6
            ids,errs = replay(np.moveaxis(u/w,-2,0),tree,col,nodes,weights,rng)
            out.update(ids.tobytes())
            labels += len(ids)
            all_errors.append(errs)
    assert src.hexdigest()==EXPECTED and labels==2*16*3457
    diag = np.max(all_errors,axis=0)
    return dict(source=src.hexdigest(),label_sha256=out.hexdigest(),
                links=labels, colors=[int(np.count_nonzero(col==i)) for i in range(4)],
                max_gauge_face=float(diag[0]),max_action_error=float(diag[1]),
                max_staple=float(diag[2]), max_normalizer_error=float(diag[3]))


if __name__=='__main__':
    print(check())
