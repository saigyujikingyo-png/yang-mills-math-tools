"""Reconstruct all signed rows on the original frame and the same time circle."""
from fractions import Fraction as F

import numpy as np
from scipy.stats import t as student

from algebra import A, B, FLOOR, row


def weights(d, coefficients):
    out=[F(0)]*23
    for j, c in enumerate(row(coefficients),2):
        lag = min(j*d,48-j*d)
        out[lag-2] += c
    return out


def calculate(path):
    beta=2.299188
    rev=[weights(d,[1,B,A]) for d in (1,2,4)]
    summed=[sum(col) for col in zip(*rev)]
    diff=[F(int(lag==2)-int(lag==16)) for lag in range(2,25)]
    definitions=dict(R1=rev[0],R2=rev[1],R4=rev[2],sum=summed,
        sum_minus_floor=[x-FLOOR*y for x,y in zip(summed,diff)],
        ceiling_minus_sum=[y-x for x,y in zip(summed,diff)])
    cutoff=student.ppf(1-.05/(2*12),7)
    boxes={}
    with np.load(path,allow_pickle=False) as data:
        for side in (4,6):
            nm=side//2+1
            arr=data[f"L{side}"]
            assert arr.shape==(8,24,5*nm+4+23*nm)
            corr=arr[:,:,5*nm+4:].reshape(8,24,23,nm)[:,:,:,0]
            assert np.array_equal(arr[:,:,0],corr[:,:,0])
            def compile_row(coeff):
                cs=np.asarray(coeff,dtype=float)
                # Combine every signed term before either averaging or computing uncertainty.
                per_chain=(corr@cs).mean(axis=1)*beta**2
                mean=float(per_chain.mean())
                se=float(per_chain.std(ddof=1)/np.sqrt(len(per_chain)))
                pad=float(1.e-9*beta**2*sum(map(abs,coeff)))
                return dict(mean=mean,se=se,pad=pad,interval=[mean-cutoff*se-pad,mean+cutoff*se+pad],
                            cold=float(per_chain[::2].mean()),hot=float(per_chain[1::2].mean()))
            primary={name:compile_row(coef) for name,coef in definitions.items()}
            old={str(d):compile_row(weights(d,[A,B,1]))["mean"] for d in (1,2,4)}
            boxes[str(side)]={"working":primary,"W2":float(corr[:,:,0].mean()*beta**2),
                              "W16":float(corr[:,:,14].mean()*beta**2),"original_descriptive":old}
    return {"number_chains_per_box":8,"frames_per_chain":24,"family_size":12,
            "total_alpha":.05,"critical_t":float(cutoff),"beta":beta,"boxes":boxes}
