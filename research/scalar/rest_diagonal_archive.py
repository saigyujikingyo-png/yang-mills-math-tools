"""Read the frozen three-box Wilson face archives and form the time-space diagonal difference."""
from hashlib import sha256
import numpy as np
from scipy.stats import t as student_t

if __package__:
    from .shear_wilson_archive import ARCHIVE, BASELINE, BASIS, LENGTHS, PAIRS, shear_modes
else:
    from shear_wilson_archive import ARCHIVE, BASELINE, BASIS, LENGTHS, PAIRS, shear_modes


def centered(values,step):
    return (values+np.roll(values,-step,axis=-1))/2


def diagonal(parts, faces, step):
    # The archive's second shear doublet is minus the perpendicular spatial face.
    scalar = 2*(faces[:,:,1]-centered(faces[:,:,0],step))
    shear = parts[:,:,0]+centered(parts[:,:,1],step)
    return scalar[:,:,None,:]-np.einsum('ai,fxat->fxit',BASIS,shear)


def check_orientation():
    fields = np.random.default_rng(325).normal(size=(3,4,6,12))
    parts,faces = shear_modes(fields)
    for step in (1,2):
        calc = diagonal(parts,faces,step)
        for time in range(4):
            space = [i for i in range(4) if i!=time]
            face = lambda i,j: fields[:,time,PAIRS.index(tuple(sorted((i,j))))]
            for k,i in enumerate(space):
                others = [j for j in space if j!=i]
                raw = sum(face(time,j)-centered(face(i,j),step) for j in others)
                np.testing.assert_allclose(calc[:,time,k],raw,atol=3e-15)


def read_box(length):
    step = 2 if length==24 else 1
    period = length//step
    chain_means = []
    count=0
    for chain in range(12):
        name = f"L{length}_chain{chain:02d}.npz"
        with np.load(ARCHIVE/name) as archive, np.load(BASELINE/name) as baseline:
            faces = baseline["faces"]
            if (sha256(faces.tobytes()).hexdigest()!=str(archive["reference_sha256"])
                    or float(archive["reference_error"])>=5e-13):
                raise ValueError(f"unmatched archive {name}")
            D = diagonal(archive["parts"],faces,step)
        count += len(D)
        # Use the combined signed two-point weights. Time differencing on both
        # histories gives minus their product at the central separation.
        diff = D-np.roll(D,-step,axis=-1)
        readings = [-period**3*np.mean(diff*np.roll(diff,-lag*step,axis=-1))
                    for lag in (3,4)]
        near,far = readings
        chain_means.append([near,far,near-9*far])
    data=1e3*np.asarray(chain_means)
    mean=data.mean(axis=0)
    se=data.std(axis=0,ddof=1)/np.sqrt(len(data))
    return count,mean,se,mean-student_t.ppf(1-.05/9,11)*se


if __name__ == "__main__":
    check_orientation()
    for length in LENGTHS:
        count,mean,se,lower=read_box(length)
        print(f"L={length}, configurations={count}, 1000 times C_b(b), C_b(2b), C_b(b)-9C_b(2b)")
        print("means",mean,"chain standard errors",se,"joint working lower",lower)
