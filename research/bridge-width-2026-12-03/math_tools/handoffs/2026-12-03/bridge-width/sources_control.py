import hashlib, json, sys
import numpy as np
from scipy.special import logsumexp
sys.path.insert(0, "scalar")
import mixed_paired_cold_absolute as a

hashes = json.loads((a.DIR/"sha256.json").read_text())
names = [f for f in hashes if f.endswith(".txt.gz")]
assert len(names) == 64
assert all(hashlib.sha256((a.DIR/f).read_bytes()).hexdigest() == hashes[f] for f in names)
S = np.array([[a.read(s,r)[0] for r in range(8)] for s in range(8)])/96

def logs(v):
    c = v.mean(-1)
    E = np.zeros(v.shape[:-1]+(6,))
    E[...,0] = 1
    for x in np.moveaxis(np.exp(v-c[...,None]), -1, 0):
        E[...,1:] += x[...,None]*E[...,:-1]
    f = c+np.log(1.25*E[...,5]/E[...,4])
    b = -c+np.log(1.25*E[...,3]/E[...,4])
    assert np.max(f+b) <= 1e-11
    return f,b

def audit(shuffle=False):
    rng = np.random.default_rng(265)
    rows = []
    for k in range(256):
        times = (np.arange(256)[None,:]+k*np.arange(8)[:,None]) % 256
        if shuffle:
            times = np.array([rng.permutation(256) for _ in range(8)])
        x = np.take_along_axis(S,times[None,:,:,None],axis=2)
        if shuffle:
            order = np.argsort(rng.uniform(size=(8,8,1,13)),axis=1)
            x = np.take_along_axis(x,order,axis=1)
        v = np.concatenate((x[:,:4,:,:-1],x[:,4:,:,1:]),axis=1).transpose(0,2,3,1)
        f,b = logs(v)
        rows.append([f.sum(-1),b.sum(-1)])
    out = np.concatenate(rows,axis=2)
    val = (logsumexp(out,axis=2)-np.log(out.shape[2])).sum(1)
    print("log of averages",val,"estimates",np.exp(val))
    print("same times", (logsumexp(rows[0],axis=2)-np.log(256)).sum(1))
    print("average logs",out.mean(2).sum(1),"G",-out.mean(2).sum())
    print("largest share",np.exp(out.max(2)-logsumexp(out,2)).max(1))

audit()
audit(True)
