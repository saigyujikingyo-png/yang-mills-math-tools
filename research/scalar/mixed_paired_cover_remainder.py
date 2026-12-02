"""Three-circle covers: certified SU(2) spectral/one-bin checks and archived moment inputs."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.special import ive
from scipy.stats import t as student

if __package__:
    from .mixed_paired_fractional_scale import Interval as I
    from .mixed_paired_kernel_midpoint import bessel
else:
    from mixed_paired_fractional_scale import Interval as I
    from mixed_paired_kernel_midpoint import bessel


PI = I("3.14159265358979323846264338327950288419716939937510",
       "3.14159265358979323846264338327950288419716939937511")


def interval_pair(a):
    return [math.nextafter(float(a.low),-math.inf),math.nextafter(float(a.high),math.inf)]


def sin_bound(x):
    total=term=x
    for j in range(1,50):
        term = -term*x*x/((2*j)*(2*j+1))
        total = total+term
    error=x.power(101)/math.factorial(101)
    return total+I(-error.high,error.high)


def compact_anchor(beta,half_width="0.10",cutoff=30):
    """m=6, L=12. Integrate the equatorial product bin with interval arithmetic."""
    width = I(half_width)
    coeff = [bessel(d,beta) for d in range(1,cutoff+2)]
    rel = [x/coeff[0] for x in coeff]
    rel[0] = I(1)
    def spectral(exponent):
        s = [v.power(exponent) for v in rel[:cutoff]]
        next_term = rel[cutoff].power(exponent)
        ratio = (I(beta)/(2*(cutoff+2))).power(exponent)
        tail = next_term/(1-ratio)
        trace = sum(s,I(0))+I(0,tail.high)
        d0=cutoff+1
        poly_tail=next_term*((d0*d0+1)/(1-ratio)+2*d0*ratio/(1-ratio).power(2)
                           +ratio*(1+ratio)/(1-ratio).power(3))
        kcentre = sum(s[::2],I(0))+I(0,tail.high)
        delta = width.power(2)/(1-width.power(2)/2).power(2)*(
            sum(((d*d+1)*s[d-1] for d in range(2,cutoff+1)),I(0))+I(0,poly_tail.high))
        return s,tail,trace,(kcentre+delta)/(kcentre-delta)
    sh,ts,az,osc_s=spectral(36)
    lo,tl,bz,osc_l=spectral(108)
    z1=spectral(72)[2];z2=spectral(144)[2];z3=spectral(216)[2]
    # Gram of SU(2) characters restricted to |theta-pi/2|<=width.
    trig=[width]+[sin_bound(width*n)/n for n in range(1,2*cutoff+1)]
    def at(n):
        return trig[abs(n)]*((-1)**(abs(n)//2))
    binsquare={}
    for d in range(1,cutoff+1):
        for e in range(1,cutoff+1):
            if (d-e)%2==0:
                b = (at(d-e)-at(d+e))*2/PI
                square=b*b
                binsquare[d-1,e-1]=I(max(0,square.low),square.high)
    def prob(a,ta,za,b,tb,zb,norm):
        mass=sum((a[d]*b[e]*g for (d,e),g in binsquare.items()),I(0))
        return (mass+I(0,(ta*zb+za*tb).high))/norm
    p=prob(sh,ts,az,sh,ts,az,z1)
    q=prob(sh,ts,az,lo,tl,bz,z2)
    r=prob(lo,tl,bz,lo,tl,bz,z3)
    theta=q.power(2)/(p*r)
    oscillation=osc_s*osc_l
    factor=(1+oscillation).power(2)/(4*oscillation)
    exact=z1*z3/z2.power(2)
    upper=theta*factor
    assert theta.high<exact.low and exact.high<upper.low
    threshold=crossed_threshold(.94636)
    ps,qs,rs=(float(x.low) for x in (p,q,r))
    price=math.sqrt((1-ps)/ps+4*(1-qs)/qs+(1-rs)/rs)
    margin=math.log1p(threshold)-math.log(float(upper.high))
    enough=None if margin<=0 else (1.6448536269514722*price/margin)**2
    if beta==30:
        assert (z1-1).high < I(".02577903").low < I(".02673383").low
    return {"beta":beta,"m":6,"L":12,"width":half_width,"character_cutoff":cutoff,
            "short_bin_mass":interval_pair(p),"double_bin_mass":interval_pair(q),
            "triple_bin_mass":interval_pair(r),"purity":interval_pair(z2/z1.power(2)),
            "chi_squared_exact":interval_pair(exact-1),"one_bin_curvature_lower":interval_pair(theta-1)[0],
            "one_bin_curvature_upper":interval_pair(upper-1)[1],"log_ratio_oscillation_upper":interval_pair(oscillation.ln())[1],
            "beta_prefix_chi_upper":interval_pair(z1-1)[1],
            "iid_bin_delta_logtheta_se_multiplier":price,"forecast_iid_nominal_per_circle":enough}


def crossed_threshold(p):
    return (1-p)*(2*p-1)/(2*p*p)


def archived_spectrum():
    directory=Path(__file__).parent
    short=json.loads((directory/"mixed_paired_half_box_data/ordinary3.json").read_text())
    long=json.loads((directory/"mixed_paired_expansion_data/sewn.json").read_text())
    def intervals(sample):
        crit=student.ppf(1-.05/4,sample["df"])
        mean=sample["log_ratio"]
        err=crit*sample["se_working"]
        return math.exp(mean),[math.exp(mean-err),min(1.,math.exp(mean+err))]
    p,pb=intervals(short); q,qb=intervals(long)
    return {"m":3,"L":6,"beta":2.299188,"p3":p,"p6":q,"p3_working":pb,"p6_working":qb,
            "two_moment_c_point_interval":[max(1.,q**.75/math.sqrt(p)),math.sqrt(q/p)],
            "two_moment_c_working_interval":[max(1.,qb[0]**.75/math.sqrt(pb[1])),math.sqrt(qb[1]/pb[0])],
            "old_single_purity_c_upper_point":1/math.sqrt(p),"tails":4,"individual_tail":.0125}


def chebyshev_check(beta=32):
    d=np.arange(1,46)
    r=ive(d,beta)/ive(1,beta)
    w=r**72;w=w/sum(w)
    p=w@w
    v=w*w/p
    c=np.sum(v**1.5)/math.sqrt(p)
    rows={}
    for k in (1,2,4,8,16):
        coeff=np.zeros(k+1);coeff[0]=2/math.pi
        for j in range(1,k+1):
            coeff[j]=4/math.pi*(-1)**(j-1)/(4*j*j-1)
        polynomial=np.polynomial.Chebyshev(coeff,domain=[0.,1.]).convert(kind=np.polynomial.Polynomial)
        powers=np.array([np.sum(v**(j+1)) for j in range(k+1)])
        direct=v@np.polynomial.chebyshev.chebval(2*v-1,coeff)/math.sqrt(p)
        via_moments=polynomial.coef@powers/math.sqrt(p)
        error=2/(math.pi*(2*k+1)*math.sqrt(p))
        assert abs(direct-c)<error+1e-13
        rows[k]={"centre":float(direct),"rigorous_function_error":float(error),
                 "moment_coefficient_l1":float(np.sum(abs(polynomial.coef))/math.sqrt(p)),
                 "floating_monomial_discrepancy":float(abs(direct-via_moments))}
    return {"target_c":float(c),"orders":rows}


def symmetric_bins(beta=32,nodes=191):
    """Wilson SU(2) compact two-dimensional comparison using common short-arc score."""
    dims=np.arange(1,36)
    angle=np.pi*np.arange(1,nodes+1)/(nodes+1)
    probability=2*np.sin(angle)**2/(nodes+1)
    chars=np.sin(angle[:,None]*dims)/np.sin(angle[:,None])
    rho=ive(dims,beta)/ive(1,beta)
    slope=(ive(dims-1,beta)+ive(dims+1,beta))/(2*ive(dims,beta))
    b=12*(slope-slope[0])
    def mat(a):
        return (chars*a)@chars.T
    short=mat(rho**36);other=mat(rho**108)
    haar=probability[:,None]*probability
    mu=haar*short**2/np.sum(rho**72)
    nu=haar*short*other/np.sum(rho**144)
    assert abs(mu.sum()-1)+abs(nu.sum()-1)<1e-12 and mu.min()>0 and nu.min()>0
    mixed=(mu+nu)/2
    H=2*mat(b*rho**36)/short
    actual=float(6*np.sum((mu-nu)*H))
    rows={}
    for k in (1,4,8,16,32):
        idx=(angle/np.pi*k).astype(int)
        grid=(idx[:,None]*k+idx[None,:]).ravel()
        def group(x):
            return np.bincount(grid,weights=x.ravel(),minlength=k*k)
        p,q,z = group(mu),group(nu),group(mixed)
        mean=group(mixed*H)/z
        var=group(mixed*(H-mean[grid].reshape(H.shape))**2)/z
        rad=12*np.sum(np.sqrt(p*q*var))
        signed=6*(p-q)@mean
        assert signed-rad<actual<signed+rad
        rows[k]={"centre":float(signed),"radius_no_chi":float(rad),
                 "lower":float(signed-rad),"upper":float(signed+rad)}
    return {"true_slope":actual,"nodes":nodes,"bin_bounds":rows}


def finite_positive_check():
    """Four-state positive transfer; two endpoint bins, then add a hidden tensor factor."""
    t=np.array([[1.4,.7],[.7,1.1]])
    s=np.array([[1.6,.35],[.35,1.2]])
    def laws(k):
        short=k@k
        other=np.linalg.matrix_power(k,6)
        z=(short*short).sum();z2=(short*other).sum();z3=(other*other).sum()
        return short*short/z,short*other/z2,other*other/z3,z*z3/z2**2
    mu,nu,xi,base=laws(t)
    full=laws(np.kron(t,s))
    for original,joint in zip((mu,nu,xi),full[:3]):
        assert np.allclose(joint.reshape(2,2,2,2).sum(axis=(1,3)),original)
    assert abs(full[3]-base*laws(s)[3])<2e-14
    endpoints=np.array([[0.21,-.14],[-.14,.53]])
    predictor=np.array([[.13,-.08],[-.08,.38]])
    classifier=np.array([[.12,.08],[.08,-.16]])
    mixed=(mu+nu)/2
    bayes=(mu-nu)/(mu+nu)
    overlap=np.sum(2*mu*nu/(mu+nu))
    delta=np.sum((mu-nu)*endpoints)
    corrected=np.sum((mu-nu)*predictor)+2*np.sum(mixed*classifier*(endpoints-predictor))
    brier=np.sum((mu*(1-classifier)**2+nu*(-1-classifier)**2)/2)
    residual=np.sum(mixed*(endpoints-predictor)**2)
    assert abs(delta-corrected-2*np.sum(mixed*(bayes-classifier)*(endpoints-predictor)))<1e-14
    assert abs(brier-overlap-np.sum(mixed*(bayes-classifier)**2))<1e-14
    radius=2*math.sqrt((brier-overlap)*residual)
    assert abs(delta-corrected)<radius
    return {"base_c":base,"base_with_one_spectator_c":full[3],"actual_signed_difference":delta,
            "corrected_signed_difference":corrected,"label_overlap":overlap,"radius_using_overlap":radius}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path)
    args=parser.parse_args()
    result={"thresholds":{str(p):crossed_threshold(p) for p in (.94636,.942305524,.97703849)},
            "compact_anchor":[compact_anchor(b) for b in (28,30,32)],
            "archived_four_dimensional_spectrum":archived_spectrum(),"even_circles":chebyshev_check(),
            "symmetric_bins":[symmetric_bins(nodes=n) for n in (95,191,383)],
            "finite_positive_spectator_and_score":finite_positive_check()}
    report=json.dumps(result,indent=2)+"\n"
    if args.output:
        args.output.write_text(report)
    else:
        print(report,end="")
