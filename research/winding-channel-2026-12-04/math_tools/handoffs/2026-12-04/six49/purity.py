"""Offline readback of the original ordinary six-cube, six-layer sewn ladders."""
import gzip
from hashlib import sha256
from io import BytesIO
import json
from math import exp, sqrt
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from scipy.optimize import brentq
from scipy.special import expit
from scipy.stats import t

HERE=Path(__file__).resolve().parent


def bar(score):
    influence=np.zeros(score.shape[:2])
    total=0.
    for k in range(40):
        x=score[...,k]/40
        y=score[...,k+1]/40
        root=brentq(lambda v: expit(x-v).mean()-expit(v-y).mean(),
                    min(x.min(),y.min())-40,max(x.max(),y.max())+40,xtol=3e-13)
        a,b=expit(x-root),expit(root-y)
        influence+=(a-b)/((a*(1-a)).mean()+(b*(1-b)).mean())
        total+=root
    return total,influence


def validate():
    archive=HERE/"purity.zip"
    assert sha256(archive.read_bytes()).hexdigest()=="96fb2f4cd4d02f67fa191d82ae2bcc036e1c08d01d5e3208b493e0f28e37d189"
    ladders=[]
    with ZipFile(archive) as z:
        ref=json.loads(z.read("sewn.json"))
        for i in range(16):
            with gzip.GzipFile(fileobj=BytesIO(z.read(f"ladder{i:02d}.txt.gz"))) as fp:
                words=fp.readline().decode().strip().split()[1:]
                meta=dict(zip(words[::2],words[1::2]))
                assert [int(meta[k]) for k in ("L","T","K","warm","measured","stride","hot","sewn")]==[
                    6,6,41,2048 if i<8 else 4096,6144,4,i%2,1]
                assert float(meta["beta"])==2.299188
                assert int(meta["seed"])==9036312512008+i*104729
                values=np.loadtxt(fp)
                assert values.shape[0]==1536
                ladders.append(values[:,1:42])
    data=np.stack(ladders)
    logz,influence=bar(data)
    jack=np.array([bar(np.delete(data,k,axis=0))[0] for k in range(16)])
    se=sqrt(15)*jack.std()
    for width in (128,256,512):
        blocks=influence.reshape(-1,width).mean(axis=1)
        se=max(se,blocks.std(ddof=1)/sqrt(len(blocks)))
    assert abs(ref["log_ratio"]-logz)<3e-12 and abs(ref["se_working"]-se)<3e-12
    lower=exp(logz-t.isf(.015,15)*se)
    assert .675653956<lower<.675653957 and (1+.256**2)/(1+.256)**2<lower and .256**(1/6)<.797
    return dict(log_purity=float(logz),working_se=float(se),purity_lower=lower,risk=.015)


if __name__=="__main__": print(validate())
