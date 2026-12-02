"""Check sector-projected transfer products and their time-reflection bounds."""
import json
from pathlib import Path

import numpy as np

from scalar.mixed_odd_replica import z2_wilson


def trace_power(matrix, power):
    return np.trace(np.linalg.matrix_power(matrix,power)).real


def measure(transfer, shifts, k, J, threshold):
    t = np.linalg.matrix_power(transfer,k)
    tags = list(shifts)
    kernels = np.stack([t[:,shifts[g]] for g in tags])
    # Character (1,1) of Z3 x Z2. The one-site x shift gives angle 2*pi/3.
    phases = np.array([np.exp(-2j*np.pi*(x/3+y/2)) for x,y in tags])
    K0 = kernels.mean(axis=0)
    Kc = np.tensordot(phases,kernels,axes=(0,0))/len(tags)
    np.testing.assert_allclose(Kc.conj().T,Kc,atol=2e-16)
    kc_total = np.linalg.matrix_power(transfer,k*J)
    true_projected = sum(p*np.trace(kc_total[:,shifts[g]]) for p,g in zip(phases,tags))/len(tags)
    norm = trace_power(K0,J)
    true = trace_power(Kc,J)/norm
    np.testing.assert_allclose(true,true_projected.real/norm,atol=1e-15)
    modulus = np.abs(Kc)
    m = modulus/K0
    moved = kernels[[tags.index(((x+1)%3,y)) for x,y in tags]]
    overlap = np.minimum(kernels,moved).mean(axis=0)/K0
    np.testing.assert_array_less(m,1-.5*overlap+2e-14)
    bad = K0*(m>1-threshold)
    bad_fraction = trace_power(bad,J)/norm
    root = bad_fraction**(1/J)
    chessboard = (1-threshold+threshold*root)**J
    positive = trace_power(modulus,J)/norm
    assert true <= positive*(1+1e-10) and positive <= chessboard+1e-14
    weighted = K0*np.linalg.matrix_power(K0,J-1).T/norm
    average_overlap = np.sum(weighted*overlap)
    # The placement of bad links is not random in these checks.
    for subset in ((0,),(0,1),tuple(range(0,J,2)),tuple(range(J))):
        product = np.eye(len(t))
        for index in range(J):
            product = product@(bad if index in subset else K0)
        assert np.trace(product)/norm <= root**len(subset)+3e-14
    spectral_true = np.linalg.eigvalsh(Kc)[-1]
    spectral_envelope = np.linalg.eigvalsh(modulus)[-1]
    hs = np.linalg.norm(Kc)
    assert spectral_true <= spectral_envelope+2e-14 and spectral_envelope<=hs+2e-14
    return dict(k=k,J=J,threshold=threshold,mean_overlap=average_overlap,
                signed_trace_ratio=true,positive_product=positive,all_bad=bad_fraction,
                chessboard_upper=chessboard,sector_eigenvalue=spectral_true,
                envelope_eigenvalue=spectral_envelope,hilbert_schmidt=hs)


if __name__ == "__main__":
    t, shifts, _ = z2_wilson()
    t = np.asarray(t,dtype=float)
    t /= np.linalg.eigvalsh(t)[-1]
    result = [measure(t,shifts,k,J,d) for k,J,d in ((1,4,.5),(1,6,.75),(2,4,.75),(3,4,.95))]
    Path(__file__).with_suffix(".json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    for r in result:
        print(r["k"],r["J"],r["signed_trace_ratio"],r["positive_product"],r["all_bad"],r["chessboard_upper"])
