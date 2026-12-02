"""One-square seam, reconstructed from independent true free-end Wilson arcs."""

from fractions import Fraction
import gzip
import hashlib
import json
from math import factorial
from pathlib import Path

import numpy as np
from scipy.special import eval_chebyu, iv, roots_chebyu
from scipy.stats import t

try:
    from .mixed_paired_cold_final_star_run import DIR, chain_path
except ImportError:
    from mixed_paired_cold_final_star_run import DIR, chain_path


BETA = 2.299188
J = 5
SPIN = np.arange(J+1)
R = iv(SPIN+1,BETA)/iv(1,BETA)


def bessel_interval(n):
    x = Fraction(2299188,2000000)
    term = x**n / factorial(n)
    total = term
    for k in range(1,29):
        term *= x*x/(k*(k+n))
        total += term
    ratio = x*x / (29*(29+n))
    return total, total+term*ratio/(1-ratio)


def truncation():
    # For B_j=(j+1)^2 r_j^4 the ratio B_{j+1}/B_j is bounded by
    # ((j+2)/(j+1))^2 (beta/(2(j+2)))^4, decreasing with j.
    first = J+1
    x = Fraction(2299188,2000000)
    rmax = bessel_interval(first+1)[1]/bessel_interval(1)[0]
    ratio = Fraction(first+2,first+1)**2*(x/(first+2))**4
    eps = (first+1)**2*rmax**4/(1-ratio)
    return eps


def quadrature():
    # Integrate four single-link class kernels with the exact Haar Jacobi weight.
    nodes, weights = roots_chebyu(42)
    weights *= 2/np.pi
    z = 2*iv(1,BETA)/BETA
    def one(u,v):
        u=np.array(u).reshape(-1,1);v=np.array(v).reshape(1,-1)
        q=BETA*np.sqrt(np.maximum(0,1-u*u))*np.sqrt(np.maximum(0,1-v*v))
        sinc=np.divide(np.sinh(q),q,out=np.ones_like(q),where=q!=0)
        return np.exp(BETA*u*v)*sinc/z
    test = np.array([-1.,-.79,-.08,.34,.92,1.])
    middle = weights[:,None]*one(nodes,nodes)
    integrated = one(test,nodes)@middle@middle@(weights[:,None]*one(nodes,test))
    chars = eval_chebyu(SPIN[:,None],test)
    peak = float(np.max(abs(integrated-(chars.T*R**4)@chars)))
    assert peak < float(truncation())+3e-14
    return peak


def read(chain):
    with gzip.open(chain_path(chain),"rt") as source:
        raw = np.loadtxt(source,delimiter=",",skiprows=1)
    assert raw.shape == (192,39)
    assert np.all(raw[:,0]==chain) and np.all(raw[:,1]==chain%2)
    assert np.array_equal(raw[:,2],np.arange(192))
    m=raw[:,3:].reshape(-1,J+1,J+1)
    assert np.all(m[:,0,0]==1) and np.all(abs(m)<=(SPIN[:,None]+1)*(SPIN+1)+1e-12)
    return m


def u_product(x,y):
    return (x.sum()*y.sum()-x@y)/(len(x)*(len(x)-1))


def entries(raw):
    sym=(raw+raw.transpose(0,2,1))/2
    matrix=sym*R[:,None]**2*R**2
    result={}
    for last, prefix in ((J,""),(1,"fund_")):
        a=matrix[:,:last+1,:last+1]
        tr=np.trace(a,axis1=1,axis2=2)
        denominator=u_product(tr,tr)
        principal=0.
        for i in range(last+1):
            for j in range(i+1,last+1):
                principal+=2*(u_product(a[:,i,i],a[:,j,j])-u_product(a[:,i,j],a[:,i,j]))
        compressed_long=sum(u_product(a[:,i,j],a[:,i,j]) for i in range(last+1)
                            for j in range(last+1))
        assert abs(denominator-principal-compressed_long)<2e-14
        loss=principal/denominator
        if not prefix:
            result.update(short=tr.mean(),two_short=denominator,long=compressed_long,
                          normalization_difference=principal)
        result[prefix+"loss"]=loss
        result[prefix+"log_p"]=np.log1p(-loss)
    result["p"]=1-result["loss"]
    result["higher_loss_change"]=result["loss"]-result["fund_loss"]
    mu=sym[:,1,0]
    cov=sym[:,1,1].mean()-u_product(mu,mu)
    result["fund_chi_cov"]=cov
    result["fund_chi_corr"]=cov/(1+sym[:,0,2].mean()-u_product(mu,mu))
    result["left_minus_right_chi"]=(raw[:,1,0]-raw[:,0,1]).mean()
    result["mean_plaquette"] = mu.mean()/2
    return result


def summarize(samples):
    n,records=samples.shape[:2]
    means=samples.mean(axis=1)
    main=entries(means)
    delete_one=[entries(np.delete(means,i,axis=0)) for i in range(n)]
    blocksize=48
    nblocks=records//blocksize
    assert nblocks*blocksize==records and nblocks>=2
    blocks=samples.reshape(n,nblocks,blocksize,J+1,J+1).mean(axis=2)
    timesteps=[]
    for i in range(n):
        by_block=[]
        for piece in blocks[i]:
            altered=means.copy()
            altered[i]=(nblocks*means[i]-piece)/(nblocks-1)
            by_block.append(entries(altered))
        timesteps.append(by_block)
    result={}
    for key,value in main.items():
        chain_se=np.sqrt(n-1)*np.std([p[key] for p in delete_one])
        block_se=np.sqrt(sum((nblocks-1)*np.var([x[key] for x in row]) for row in timesteps))
        se=max(chain_se,block_se)
        width=t.ppf(.975,n-1)*se
        result[key]=dict(estimate=value,se=se,chain_se=chain_se,block_se=block_se,
                         low=value-width,high=value+width)
    return result


def main():
    eps=truncation()
    assert eps<Fraction(38,10**14)
    qa=quadrature()
    samples=np.stack([read(i) for i in range(24)])
    groups={"all":samples,"A":samples[:12],"B":samples[12:],"cold":samples[::2],
            "hot":samples[1::2],"first":samples[:,:96],"last":samples[:,96:]}
    result={g:summarize(q) for g,q in groups.items()}
    result["numerical_checks"]={"series_tail_upper":float(eps),"purity_error_upper":float(2*eps),
                                "independent_quadrature_difference":qa,"z":2*iv(1,BETA)/BETA}
    result["physical_working_p"]=[max(0.,result["all"]["p"]["low"]),
                                  min(1.,result["all"]["p"]["high"])]
    (DIR/"results.json").write_text(json.dumps(result,indent=2)+"\n")
    here=Path(__file__).parent
    files=[chain_path(i) for i in range(24)]
    files.extend([here/"mixed_paired_cold_final_star.cpp",Path(__file__),
                  here/"mixed_paired_cold_final_star_run.py",here/"mixed_paired_sewn.cpp",
                  here.parent/"slabs/heatbath.cpp",DIR/"results.json"])
    if (DIR/"design.md").exists():files.append(DIR/"design.md")
    manifest={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in files}
    (DIR/"sha256.json").write_text(json.dumps(manifest,indent=2)+"\n")
    for name,stat in result["all"].items():
        print(f"{name:28} {stat['estimate']:.13g} +/- {stat['se']:.6g}")
    for g in groups:
        print(g,result[g]["loss"])
    print(result["numerical_checks"])
    print("Physical working interval",result["physical_working_p"])


if __name__=="__main__":
    main()
