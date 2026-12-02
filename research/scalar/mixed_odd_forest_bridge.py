"""Independent continuous SU(2) gauge bridges on a doubled-edge spatial cube."""

import argparse
from collections import deque
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from scipy.special import iv
from scipy.stats import beta as beta_dist
from scipy.stats import binom


ROOT=Path(__file__).resolve().parent
DATA=ROOT/"mixed_odd_forest_bridge_data"
OUT=ROOT/"mixed_odd_forest_bridge.json"
V=np.arange(8)
SRC=np.repeat(V,3)
AXIS=np.tile(np.arange(3),8)
DST=SRC^(1<<AXIS)
UNIT=np.array([1.,0,0,0])
INV=np.array([1.,-1.,-1.,-1.])
LABELS=(0,1,2,3)  # bit zero is x, bit one is y
SIGN=np.array([1,-1,-1,1])
BETA=(2.299188,2.510363)
EPS=.003
SIZE=98304
STRATIFIED=32768
CHUNK=512


def mul(a,b):
    scalar=(a[...,0]*b[...,0]-np.sum(a[...,1:]*b[...,1:],axis=-1))[...,None]
    vec=a[...,:1]*b[...,1:]+b[...,:1]*a[...,1:]+np.cross(a[...,1:],b[...,1:])
    return np.concatenate((scalar,vec),axis=-1)


def haar(rng,shape):
    q=rng.normal(size=(*shape,4))
    return q/np.linalg.norm(q,axis=-1,keepdims=True)


def central_vmf(rng,n,kappa):
    """Exact rejection in w=1-q0 from Gamma(3/2, scale=1/kappa)."""
    values=np.empty(n)
    pos=0
    while pos<n:
        w=rng.gamma(1.5,1/kappa,size=n-pos)
        ok=(w<2)&(rng.random(len(w))**2<1-w/2)
        n_ok=int(ok.sum())
        values[pos:pos+n_ok]=w[ok]
        pos+=n_ok
    axis=rng.normal(size=(n,3))
    axis/=np.linalg.norm(axis,axis=1,keepdims=True)
    return np.column_stack((1-values,np.sqrt(values*(2-values))[:,None]*axis))


def forest(x,z,s):
    edges=[]
    adj=[[] for _ in V]
    uf=list(range(8))
    def parent(u):
        while uf[u]!=u:
            u=uf[u]
        return u
    for u,w,i in zip(SRC,DST,AXIS):
        if u>=w:
            continue
        a=int(x[u,i]*z[u^s,i]+x[w,i]*z[w^s,i])
        if not a:
            continue
        pu,pw=parent(u),parent(w)
        if pu==pw:
            return None
        uf[pw]=pu
        edges.append((int(u),int(w),a))
        adj[u].append((int(w),a//2))
        adj[w].append((int(u),a//2))
    root=[]
    order=[]
    visited=set()
    for u in range(8):
        if u in visited:
            continue
        root.append(u)
        visited.add(u)
        queue=deque([u])
        while queue:
            v=queue.popleft()
            for w,sgn in adj[v]:
                if w in visited:
                    continue
                visited.add(w)
                order.append((v,w,sgn))
                queue.append(w)
    return dict(edges=edges,roots=root,order=order)


def find_endpoints():
    # A reproducible selection of center backgrounds using only integer geometry.
    rng=np.random.default_rng(2406473)
    for attempt in range(1,50001):
        x,z=rng.choice([-1,1],size=(2,8,3))
        forests=[forest(x,z,s) for s in LABELS]
        if any(net is None for net in forests):
            continue
        counts=np.array([len(net["edges"]) for net in forests])
        if np.sum(counts==max(counts))==3 and max(counts)-min(counts)==2 and SIGN[np.argmin(counts)]==-1:
            return attempt,x,z,forests
    raise ValueError("No registered center-forest count pattern found")


def perturb(x,z):
    rng=np.random.default_rng(8195653)
    chord=EPS*(.55+.4*rng.random((2,8,3)))
    direction=rng.normal(size=(2,8,3,3))
    direction/=np.linalg.norm(direction,axis=-1,keepdims=True)
    scalar=1-chord**2/2
    imaginary=chord[...,None]*np.sqrt(1-chord[...,None]**2/4)*direction
    return np.stack((x,z))[...,None]*np.concatenate((scalar[...,None],imaginary),axis=-1),chord


def center_fields(x,z):
    return np.stack((x,z))[...,None]*UNIT


def sample_forest(rng,net,n,beta):
    h=np.empty((n,8,4))
    roots=net["roots"]
    h[:,roots]=haar(rng,(n,len(roots)))
    for v,w,sgn in net["order"]:
        h[:,w]=sgn*mul(h[:,v],central_vmf(rng,n,2*beta))
    return h


def energy(fields,h,s):
    x,z=fields
    top=mul(h[:,SRC],z[SRC^s,AXIS])
    bottom=mul(x[SRC,AXIS],h[:,DST])
    return np.einsum("nej,nej->n",top,bottom)


def base_energy(net,h):
    return sum(j*np.einsum("ni,ni->n",h[:,v],h[:,w]) for v,w,j in net["edges"])


def magnetic(field):
    result=0.
    for i in range(3):
        for j in range(i+1,3):
            a=mul(field[V,i],field[V^(1<<i),j])
            b=mul(field[V,j],field[V^(1<<j),i])
            result+=np.einsum("ni,ni->",a,b)
    return result


def gauges_and_faces(x,z,fields,forests):
    rng=np.random.default_rng(832107)
    h=haar(rng,(20,8))
    old=center_fields(x,z)
    g,k=haar(rng,(2,8))
    def gauged(f,u):
        return mul(mul(u[SRC],f[SRC,AXIS]),u[DST]*INV).reshape(8,3,4)
    transformed=np.stack((gauged(fields[0],g),gauged(fields[1],k)))
    ground=np.stack((gauged(old[0],g),gauged(old[1],k)))
    max_center=max_energy=max_change=max_mag=0.
    for s,net in zip(LABELS,forests):
        new_h=mul(mul(g,h),k[V^s]*INV)
        e=energy(fields,h,s)
        e0=base_energy(net,h)
        max_center=max(max_center,np.max(abs(energy(old,h,s)-e0)))
        max_energy=max(max_energy,np.max(abs(energy(transformed,new_h,s)-e)))
        delta_new=energy(transformed,new_h,s)-energy(ground,new_h,s)
        max_change=max(max_change,np.max(abs(delta_new-(e-e0))))
        max_mag=max(max_mag,abs(magnetic(fields[1][V^s])-magnetic(fields[1])),
                    abs(magnetic(transformed[1][V^s])-magnetic(fields[1])),
                    abs(magnetic(transformed[0])-magnetic(fields[0])))
    if max(max_center,max_energy,max_change,max_mag)>1e-11:
        raise ArithmeticError("Oriented faces or endpoint gauge transforms disagree")
    return dict(center_24_faces=max_center,gauge_action=max_energy,gauge_correction=max_change,
                magnetic_gauge_and_labels=max_mag)


def group_expectation(x0,z0,fields,net,s,beta):
    alpha=float(iv(2,2*beta)/iv(1,2*beta))
    correlations=np.zeros((8,8))
    for v in net["roots"]:
        correlations[v,v]=1.
    for p,w,sgn in net["order"]:
        correlations[w]=sgn*alpha*correlations[p]
        correlations[:,w]=correlations[w]
        correlations[w,w]=1.
    cos_x=x0*fields[0,...,0]
    cos_z=z0*fields[1,...,0]
    coef=x0[SRC,AXIS]*z0[SRC^s,AXIS]*(cos_x[SRC,AXIS]*cos_z[SRC^s,AXIS]-1)
    return float(beta*np.sum(coef*correlations[SRC,DST]))


def center_prob(forests,beta):
    c=2*iv(1,2*beta)/(2*beta)
    weights=np.array([c**len(net["edges"]) for net in forests])
    return weights/weights.sum()


def signed_interval(weight,lower,upper):
    plus=SIGN==1
    val=[]
    for a,b in ((lower,upper),(upper,lower)):
        p=np.sum(weight[plus]*a[plus])
        m=np.sum(weight[~plus]*b[~plus])
        val.append((p-m)/(p+m))
    return [float(z) for z in val]


def cp(k,n,alpha=.05):
    return [0. if k==0 else beta_dist.ppf(alpha/2,k,n-k+1),
            1. if k==n else beta_dist.ppf(1-alpha/2,k+1,n-k)]


def majority(p,arr,width):
    signs=SIGN[arr]
    grouped=signs[:len(signs)//width*width].reshape(-1,width)
    right=(grouped==1).sum(axis=1)
    freq=np.bincount(right,minlength=width+1)
    k=np.arange(width+1)
    scale=np.abs(2*k/width-1)
    tie=(k==width//2).astype(float)
    predicted=binom.pmf(k,width,p)
    triple={}
    for name,values in (("upper",scale),("lower",scale-tie),("tie",tie)):
        obs=values[right]
        triple[name]=dict(mean=obs.mean(),se=obs.std(ddof=1)/math.sqrt(len(obs)),
                          reference=predicted@values)
    return dict(width=width,groups=len(right),counts=freq.tolist(),estimates=triple)


def reference(x,z,fields,forests,beta,cost,seed):
    base=center_prob(forests,beta)
    rng=np.random.default_rng(seed)
    rows=[]
    means=[]
    exact_means=[]
    bound=math.expm1(cost)-cost
    radius=bound*math.sqrt(math.log(8/.01)/(2*STRATIFIED))
    for s,net in zip(LABELS,forests):
        delta=[]
        energy0=[]
        for _ in range(STRATIFIED//CHUNK):
            h=sample_forest(rng,net,CHUNK,beta)
            e=base_energy(net,h)
            energy0.append(e)
            delta.append(beta*(energy(fields,h,s)-e))
        delta=np.concatenate(delta)
        e=np.concatenate(energy0)
        if max(abs(delta))>cost+1e-12:
            raise ArithmeticError("Oriented face perturbation bound failed")
        mu=group_expectation(x,z,fields,net,s,beta)
        exact_means.append(mu)
        residual=np.expm1(delta)-delta
        if min(residual)<-1e-14 or max(residual)>bound+1e-13:
            raise ArithmeticError("Control variate leaves its rigorous range")
        m=1+mu+residual.mean()
        means.append(m)
        rows.append(dict(label=s,n=len(delta),exact_delta_mean=mu,observed_delta_mean=delta.mean(),
                         delta_mean_se=delta.std(ddof=1)/math.sqrt(len(delta)),
                         raw_weight=np.exp(delta).mean(),controlled_weight=m,
                         controlled_se=residual.std(ddof=1)/math.sqrt(len(delta)),
                         bare_electric_mean=e.mean(),bare_electric_se=e.std(ddof=1)/math.sqrt(len(e)),
                         bare_electric_exact=2*len(net["edges"])*iv(2,2*beta)/iv(1,2*beta)))
    means=np.array(means)
    mu=np.array(exact_means)
    lower=np.maximum(np.exp(mu),means-radius)
    upper=np.minimum(np.exp(mu+cost**2/2),means+radius)
    if np.any(lower>upper):
        raise ArithmeticError("99% stratified intervals and deterministic enclosure are disjoint")
    p=base*means/(base@means)
    # First-order error for the ratio using the separate, fixed-label populations.
    d=base*(SIGN-p@SIGN)/(base@means)
    se=math.sqrt(sum((d[i]*rows[i]["controlled_se"])**2 for i in LABELS))
    return dict(seed=seed,per_label=rows,central_probabilities=base.tolist(),
                corrected_probabilities=p.tolist(),g=float(p@SIGN),g_working_se=se,
                simultaneous_99_hoeffding_radius_per_weight=radius,
                g_99=signed_interval(base,lower,upper),
                g_deterministic=signed_interval(base,np.exp(mu),np.exp(mu+cost**2/2)),
                acceptance=float(math.exp(-cost)*(base@means)),
                acceptance_99=[math.exp(-cost)*(base@v) for v in (lower,upper)],
                acceptance_deterministic=[math.exp(-cost)*(base@np.exp(v)) for v in (mu,mu+cost**2/2)])


def rejection(fields,forests,beta,cost,seed):
    rng=np.random.default_rng(seed)
    base=center_prob(forests,beta)
    labels=np.empty(SIZE,dtype=np.uint8)
    accepted=np.empty(SIZE,dtype=bool)
    all_delta=np.empty(SIZE)
    first_bit=np.empty(SIZE,dtype=np.uint8)
    examples=[]
    for lo in range(0,SIZE,CHUNK):
        hi=min(SIZE,lo+CHUNK)
        ids=rng.choice(4,size=hi-lo,p=base)
        time_links=np.empty((hi-lo,8,4))
        delta=np.empty(hi-lo)
        for s,net in zip(LABELS,forests):
            take=ids==s
            n=int(take.sum())
            if not n:
                continue
            u=sample_forest(rng,net,n,beta)
            time_links[take]=u
            delta[take]=beta*(energy(fields,u,s)-base_energy(net,u))
        if max(abs(delta))>cost+1e-12:
            raise ArithmeticError("Rejection envelope violated")
        keep=np.log(rng.random(hi-lo))<delta-cost
        labels[lo:hi]=ids
        accepted[lo:hi]=keep
        all_delta[lo:hi]=delta
        bit=rng.integers(0,2,size=hi-lo,dtype=np.uint8)
        first_bit[lo:hi]=bit
        d2=(ids>>1)&1
        d3=bit^(ids&1)
        if np.any(1-2*((bit+d2+d3)%2)!=SIGN[ids]):
            raise ArithmeticError("Eight raw signs differ from their four classes")
        if len(examples)<8:
            for j in np.flatnonzero(keep)[:8-len(examples)]:
                examples.append(dict(proposal=int(lo+j),label=int(ids[j]),raw_bits=[int(bit[j]),int(d2[j]),int(d3[j])],
                                     h=time_links[j].tolist(),delta=float(delta[j])))
    return (labels,accepted,all_delta,first_bit),examples


def run():
    attempt,x,z,forests=find_endpoints()
    fields,chord=perturb(x,z)
    if not (0<chord.min() and chord.max()<=EPS):
        raise ValueError("Fixed endpoint has the wrong perturbation size")
    np.testing.assert_allclose(np.linalg.norm(fields-center_fields(x,z),axis=-1),chord,atol=2e-15,rtol=0)
    gauges=gauges_and_faces(x,z,fields,forests)
    DATA.mkdir(exist_ok=True)
    result=dict(spatial=[2,2,2],time_links=8,positive_spatial_edges=24,labels=list(LABELS),
                signs=SIGN.tolist(),search_seed=2406473,selected_draw=attempt,center_x=x.tolist(),center_z=z.tolist(),
                forests=forests,n_edges=[len(net["edges"]) for net in forests],perturb_seed=8195653,
                max_allowed_chord=EPS,chords=chord.tolist(),x=fields[0].tolist(),z=fields[1].tolist(),
                gauge_checks=gauges,by_beta=[])
    saved={}
    for idx,beta in enumerate(BETA):
        c=beta*chord.sum()
        b=beta*np.square(chord).sum()/2
        cmax=beta*48*EPS
        bmax=beta*48*EPS**2/2
        base=center_prob(forests,beta)
        g0=float(base@SIGN)
        ref=reference(x,z,fields,forests,beta,c,77915773+idx*100003)
        p=(1+ref["g"])/2
        groups=[]
        all_labels=[]
        all_keep=[]
        for j,start in enumerate((41851111,55529207)):
            seed=start+idx*100003
            arrays,examples=rejection(fields,forests,beta,c,seed)
            labels,keep,delta,bit=arrays
            for name,raw in zip(("label","accept","delta","firstbit"),arrays):
                saved[f"beta{idx}_rep{j}_{name}"]=raw
            accepted=labels[keep]
            pc=np.bincount(labels,minlength=4)
            ac=np.bincount(accepted,minlength=4)
            positive=int(ac[SIGN==1].sum())
            count=int(keep.sum())
            groups.append(dict(seed=seed,proposed=len(labels),accepted=count,
                               proposal_counts=pc.tolist(),target_counts=ac.tolist(),positive=positive,
                               acceptance=count/len(labels),g=2*positive/count-1,
                               g95=(2*np.array(cp(positive,count))-1).tolist(),examples=examples,
                               sampled_delta_range=[float(min(delta)),float(max(delta))]))
            all_labels.append(labels)
            all_keep.append(keep)
        lab=np.concatenate(all_labels)
        keep=np.concatenate(all_keep)
        positive=int((SIGN[lab[keep]]>0).sum())
        n=int(keep.sum())
        # Blocks never straddle streams. Shuffle-free order is the proposal order.
        ties=[]
        for width in (4,8,16,32):
            blocks=np.concatenate([q[k][:int(k.sum())//width*width] for q,k in zip(all_labels,all_keep)])
            ties.append(majority(p,blocks,width))
        item=dict(beta=beta,center_g=g0,center_probabilities=base.tolist(),C=float(c),B=float(b),
                  uniform_conditional_accept_floor=math.exp(-2*c),C_full_ball=cmax,B_full_ball=bmax,
                  full_ball_average_accept_floor=math.exp(-cmax-bmax),
                  g_full_ball=[math.tanh(math.atanh(g0)+sign*(bmax+cmax*cmax/4)) for sign in (-1,1)],
                  g_fixed_quadratic=[math.tanh(math.atanh(g0)+sign*(b+c*c/4)) for sign in (-1,1)],
                  benchmark=ref,replicates=groups,accepted=n,total=len(lab),positive=positive,
                  acceptance=n/len(lab),acceptance95=cp(n,len(lab)),g=2*positive/n-1,
                  g95=(2*np.array(cp(positive,n))-1).tolist(),target_counts=np.bincount(lab[keep],minlength=4).tolist(),
                  majority=ties)
        result["by_beta"].append(item)
        print(f"beta {beta}: forest {g0:.8f}, rejection {item['g']:.8f} {item['g95']}, "
              f"controlled {ref['g']:.9f} {ref['g_99']}, accepted {n}/{len(lab)}",flush=True)
    raw_path=DATA/"draws.npz"
    np.savez_compressed(raw_path,**saved)
    result["raw_sha256"]=hashlib.sha256(raw_path.read_bytes()).hexdigest()
    OUT.write_text(json.dumps(result,ensure_ascii=False,indent=2,allow_nan=False)+"\n")


def verify():
    result=json.loads(OUT.read_text())
    raw_path=DATA/"draws.npz"
    if hashlib.sha256(raw_path.read_bytes()).hexdigest()!=result["raw_sha256"]:
        raise ValueError("Raw draws differ")
    x,z=[np.array(result[k]) for k in ("center_x","center_z")]
    fields=np.array([result["x"],result["z"]])
    center=center_fields(x,z)
    face_error=unit_error=0.
    with np.load(raw_path) as raw:
        for i,q in enumerate(result["by_beta"]):
            accepted=[]
            for j,part in enumerate(q["replicates"]):
                label,kept,delta,bit=[raw[f"beta{i}_rep{j}_{n}"] for n in ("label","accept","delta","firstbit")]
                if len(label)!=part["proposed"] or int(kept.sum())!=part["accepted"] or len(delta)!=len(label):
                    raise ValueError("Wrong proposal or accepted count")
                np.testing.assert_array_equal(np.bincount(label[kept],minlength=4),part["target_counts"])
                if np.max(abs(delta))>q["C"]+1e-12:
                    raise ValueError("Saved draw violates rejection envelope")
                accepted.append(label[kept])
                for ex in part["examples"]:
                    n=ex["proposal"]
                    s=int(label[n])
                    bits=ex["raw_bits"]
                    if (not kept[n] or s!=ex["label"] or bits[0]!=bit[n] or
                            ((bits[0]^bits[2])+2*bits[1])!=s or
                            (-1)**sum(bits)!=SIGN[s]):
                        raise ValueError("Example, raw sign or label differs")
                    h=np.array(ex["h"])
                    unit_error=max(unit_error,float(np.max(abs(np.linalg.norm(h,axis=1)-1))))
                    totals=[]
                    for X,Z in (fields,center):
                        path=mul(mul(mul(h[SRC],Z[SRC^s,AXIS]),h[DST]*INV),X[SRC,AXIS]*INV)
                        totals.append(path[:,0].sum())
                    face_error=max(face_error,abs(q["beta"]*(totals[0]-totals[1])-delta[n]))
            p=(1+q["benchmark"]["g"])/2
            for entry in q["majority"]:
                n=entry["width"]
                samples=np.concatenate([a[:len(a)//n*n] for a in accepted])
                got=majority(p,samples,n)
                if got["counts"]!=entry["counts"]:
                    raise ValueError("Majority tie data differ")
                values=got["estimates"]
                if abs(values["upper"]["mean"]-values["lower"]["mean"]-values["tie"]["mean"])>2e-15:
                    raise ArithmeticError("Majority upper minus lower differs from tie fraction")
    if max(face_error,unit_error)>2e-12:
        raise ArithmeticError("Independent four-link replay failed")
    print(f"4 independent streams, 393216 proposals, all majority counts; "
          f"raw four-link correction error {face_error:.3g}, quaternion norm error {unit_error:.3g}")
    theta=2*math.asin(EPS/2)
    ball=(theta-math.sin(2*theta)/2)/math.pi
    print("Ordinary 2^3 box, log10 lower endpoint-neighbourhood masses:",
          [(48*math.log(ball)-240*beta)/math.log(10) for beta in BETA])


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command",nargs="?",choices=("run","verify"),default="run")
    if parser.parse_args().command=="run":
        run()
    else:
        verify()
