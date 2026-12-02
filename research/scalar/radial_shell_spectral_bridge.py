"""Exact shell swap, finite annular Wilson sums, and four-dimensional separator checks."""

import argparse
from itertools import combinations, product
import json
import math
from pathlib import Path

import numpy as np


def swap(joint, inside, outside):
    """Endpoints need not be exchangeable. The exterior replica alone is transposed."""
    pi = joint.sum(axis=1)
    tau = joint.sum(axis=0)
    assert abs(joint.sum()-1) < 1e-12 and np.min(joint) >= 0
    d = joint[:, :, None, None]*joint[None, None, :, :]
    n = d.transpose(0, 3, 2, 1)
    m = (d+n)/2
    r = np.divide(d-n, d+n, out=np.zeros_like(d), where=d+n>0)
    f = np.asarray(inside).conj()
    g = np.asarray(outside)
    w = (f[:, None, None, None]-f[None, None, :, None])*(g[None, :, None, None]-g[None, None, None, :])
    cov = f@joint@g - (f@pi)*(tau@g)
    aff = float(np.sum(np.sqrt(d*n)))
    moment = float(np.sum(d*np.abs(w)**2))
    assert abs(cov - np.sum(m*r*w)/2) < 5e-12*max(1,abs(cov))
    assert abs(moment-np.sum(n*np.abs(w)**2)) < 4e-13*max(1,moment)
    assert np.sum(m*r*r) <= (1-aff)*(1+aff)+2e-13
    bound=.5*np.sqrt(max(0.,(1-aff)*(1+aff))*moment)
    assert abs(cov) <= bound+3e-10*max(1,abs(cov))
    return dict(affinity=aff, deficit=1-aff, covariance_real=float(cov.real),
                covariance_imag=float(cov.imag), W_second_moment=moment, upper=float(bound))


def finite_annulus(a=.75):
    """Open 3x3 square annulus with central plaquette removed, G=Z/2, eight Wilson faces."""
    # All horizontal links plus leftmost vertical links form a spanning tree.
    h = [(i,j,0) for j in range(4) for i in range(3)]
    v = [(i,j,1) for j in range(3) for i in range(4)]
    tree = h+[(0,j,1) for j in range(3)]
    chords = [e for e in v if e not in tree]
    assert len(tree)==15 and len(chords)==9
    fixed = {e:1 for e in tree}
    joint = np.zeros((2,2))
    def face(edge,i,j):
        return edge[i,j,0]*edge[i+1,j,1]*edge[i,j+1,0]*edge[i,j,1]
    for assignment in product((-1,1),repeat=len(chords)):
        edges = fixed | dict(zip(chords,assignment))
        plaquettes=[face(edges,i,j) for j in range(3) for i in range(3) if (i,j)!=(1,1)]
        inner=face(edges,1,1)
        outer=math.prod(edges[i,0,0]*edges[i,3,0] for i in range(3))
        outer*=math.prod(edges[0,j,1]*edges[3,j,1] for j in range(3))
        assert outer==inner*math.prod(plaquettes)
        joint[(inner+1)//2,(outer+1)//2]+=math.prod(1+a*p for p in plaquettes)
    joint/=joint.sum()
    corr=a**8
    expected=np.array([[1+corr,1-corr],[1-corr,1+corr]])/4
    assert np.max(abs(joint-expected))<2e-14
    stats=swap(joint,[-1.,1.],[-1.,1.])
    assert abs(stats["deficit"]-corr*corr/2)<2e-14
    return dict(gauge_fixed_configurations=2**len(chords),tanh_beta=a,faces=8,
                joint=joint.tolist(),analytic_corr=corr,**stats)


def test_conditional_readout():
    """Interior and exterior are independently sampled from their adjacent full separator."""
    j=np.array([[.04,.14,.05],[.09,.30,.03],[.19,.11,.05]])
    k_left=np.array([[.7,.2,.1],[.3,.4,.3],[.2,.2,.6]])
    k_right=np.array([[.3,.7],[.15,.85],[.8,.2]])
    f=np.array([1+.4j,.6-1.2j,-.8+.3j])
    g=np.array([1-.1j,-.5+.8j])
    joint_io=k_left.T@j@k_right
    bulk=swap(joint_io,f,g)
    boundary=swap(j,k_left@f,k_right@g)
    assert max(abs(bulk[k]-boundary[k]) for k in ("covariance_real","covariance_imag"))<5e-15
    assert bulk["affinity"]>=boundary["affinity"]-1e-13
    return dict(bulk=bulk,shell=boundary)


def rare_slow_channel(p=1.e-7,lam=.9999):
    pi=np.array([1-p,p])
    f=np.array([-p,1-p])/np.sqrt(p*(1-p))
    out=[]
    for n in (1,10,100,1000):
        r=lam**n
        joint=(1-r)*np.outer(pi,pi)+r*np.diag(pi)
        stats=swap(joint,f,f)
        det=np.sqrt(joint[0,0]*joint[1,1])-joint[0,1]
        assert abs(stats["deficit"]-2*det*det)<2e-14
        assert abs(stats["covariance_real"]-r)<2e-14
        assert 2*det*det<=2*p*(1-p)+1e-15
        out.append(dict(n=n,hgr=r,**stats))
    return dict(stationary_rare_probability=p,second_eigenvalue=lam,rows=out)


def phases(mean=.8,lam=.7,h=2):
    # Each phase is a strictly positive reversible two-state Markov law.
    def C(t):
        return mean**2+(1-mean**2)*lam**t
    out=[]
    for t in (2,8,24,40):
        r=C(t)
        j=np.array([[1+r,1-r],[1-r,1+r]])/4
        s=swap(j,[-1.,1.],[-1.,1.])
        four=C(t)-2*C(t+h)+C(t+2*h)
        target=(1-mean**2)*(1-lam**h)**2*lam**t
        assert abs(four-target)<3e-16
        out.append(dict(t=t,unfiltered=C(t),four_term_difference=four,
                        directly_filtered=target,unlabelled_swap_deficit=s["deficit"]))
    return dict(phase_means=[-mean,mean],individual_gap=-math.log(lam),
                limiting_global_swap_deficit=mean**4/2,rows=out)


def shared_outer_wall(lam=.7, gap=3):
    """Two differences between fixed endpoints of a stationary positive Ising chain."""
    transition = lam*np.eye(2)+(1-lam)*np.ones((2,2))/2
    spin = np.array([-1.,1.])
    field = np.diag(spin)
    rows = []
    for radius in (1,2,4,8,16):
        left, right = radius+1, radius+1+gap
        end = right+radius+1
        steps = [np.linalg.matrix_power(transition, n) for n in range(end+1)]
        cond_cov = wall_cov = wall_left = wall_right = swap_term = 0.
        for x,y in product(range(2),repeat=2):
            mass = steps[end][x,y]/2
            joint = (steps[left][x,:,None]*steps[gap]*steps[end-right][None,:,y]
                     /steps[end][x,y])
            # F = S_left - S_(left-1), G = S_right - S_(right+1).
            f = spin-(steps[left-1]@field@transition)[x,:]/steps[left][x,:]
            g = spin-(transition@field@steps[end-right-1])[:,y]/steps[end-right][:,y]
            stats = swap(joint,f,g)
            m_f = float(f@joint.sum(axis=1))
            m_g = float(joint.sum(axis=0)@g)
            cond_cov += mass*stats["covariance_real"]
            swap_term += mass*stats["upper"]
            wall_cov += mass*m_f*m_g
            wall_left += mass*m_f*m_f
            wall_right += mass*m_g*m_g
        exact = lam**gap*(1-lam)**2
        residual = np.sqrt(wall_left*wall_right)
        assert abs(cond_cov+wall_cov-exact)<2e-14
        assert abs(wall_cov)<=residual+2e-14
        assert abs(exact)<=swap_term+residual+2e-14
        rows.append(dict(radius=radius,unconditional=exact,conditional_cov=cond_cov,
                         wall_cov=wall_cov,wall_residual=float(residual),
                         conditional_swap_upper=swap_term))
    assert rows[-1]["wall_residual"]<2e-6 and rows[0]["wall_residual"]>.03
    return dict(second_eigenvalue=lam,distance=gap,rows=rows)


def wilson_shell_geometry(side=12,inner=1.25,outer=3.75,width=1.25):
    """Check the full four-dimensional plaquette factor graph including all periodic images."""
    sites=np.indices((side,)*4)
    dist=[]
    for axis in range(4):
        raw=sites.astype(float)
        raw[axis]+=.5
        displacement=(raw+side/2)%side-side/2
        dist.append(np.sqrt(np.sum(displacement**2,axis=0)))
    rs=np.stack(dist)
    labels=np.digitize(rs,[inner,inner+width,outer,outer+width])
    jumps=0.
    crossing=0
    for i,j in combinations(range(4),2):
        g=np.stack([labels[i],np.roll(labels[j],-1,axis=i),
                    np.roll(labels[i],-1,axis=j),labels[j]])
        r=np.stack([rs[i],np.roll(rs[j],-1,axis=i),np.roll(rs[i],-1,axis=j),rs[j]])
        jumps=max(jumps,float((r.max(axis=0)-r.min(axis=0)).max()))
        crossing+=int(np.count_nonzero(((g.min(axis=0)==0)&(g.max(axis=0)>=2))
                              |((g.min(axis=0)<=2)&(g.max(axis=0)==4))))
    assert crossing==0 and jumps<=1+1e-14
    # Parallel links in direction 2 at consecutive positions along direction 1
    # meet a common spatial plaquette, bypassing any list of time links.
    bypass=[int(labels[2,0,x,0,0]) for x in range(side//2+1)]
    assert bypass[0]==0 and bypass[-1]==4
    return dict(side=side,plaquettes=6*side**4,links=4*side**4,
                inner=inner,outer=outer,width=width,sets=np.bincount(labels.ravel()).tolist(),
                crossing_plaquettes=crossing,maximum_radial_jump=jumps,
                time_links_only_bypass_region_labels=bypass)


def loop_projection():
    # Two co-based SU(2) loops with traces zero. Zeros denote normalized traces.
    I=np.array([[0,1j],[1j,0]])
    K=np.array([[1j,0],[0,-1j]])
    assert max(abs(np.trace(I)),abs(np.trace(K)))==0
    pairs=[float((np.trace(I@v)/2).real) for v in (I,K)]
    assert pairs==[-1.,0.]
    return dict(individual_half_traces=[0.,0.],joint_word_half_traces=pairs)


def run():
    return dict(four_dimensional_separators=wilson_shell_geometry(),
                annular_z2_wilson=finite_annulus(),conditional= test_conditional_readout(),
                rare=rare_slow_channel(),phase_difference=phases(),
                common_outer_wall=shared_outer_wall(),su2_loops=loop_projection())


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,default=Path(__file__).with_suffix(".json"))
    args=parser.parse_args()
    result=run()
    args.output.write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result["four_dimensional_separators"],indent=2))
    print(json.dumps(result["annular_z2_wilson"],indent=2))
