"""Held-out comparison of paired time cells on the original 24^3 x 12 Wilson paths."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.stats import t as student


DEPTHS = (1,2,4,8,16)
GRID = (0.,-.25,-.5,-.75,-1.)


def read_data(directory, original):
    table, hashes, worst = [], [], 0.
    for i in range(12):
        path = directory/f"chain{i:02}.txt"
        parent = original/path.name
        run, ref = np.loadtxt(path), np.loadtxt(parent)
        if run.shape != (480,10) or ref.shape[0]!=480:
            raise ValueError(f"incomplete replay in {path}")
        np.testing.assert_array_equal(run[:,:4],ref[:,:4])
        np.testing.assert_array_equal(run[:,0],i)
        np.testing.assert_array_equal(run[:,1],np.repeat(np.arange(96),5))
        np.testing.assert_array_equal(run[:,2],np.tile(DEPTHS,96))
        diff = np.max(np.abs(run[:,[4,7]]-ref[:,[4,5]]))
        if diff > 1e-11:
            raise AssertionError(f"central read differs from original chain {i}: {diff}")
        worst = max(worst,diff)
        hashes.append({"chain":i,"source_sha256":hashlib.sha256(parent.read_bytes()).hexdigest(),
                       "replay_sha256":hashlib.sha256(path.read_bytes()).hexdigest(),
                       "central_max_difference":float(diff)})
        table.append(run[:,4:].reshape(96,5,2,3))
    return np.array(table),hashes,float(worst)


def summary(x):
    x = np.asarray(x,float)
    mean = np.mean(x,axis=0)
    se = np.std(x,axis=0,ddof=1)/np.sqrt(len(x))
    tail = student.ppf(.975,len(x)-1)*se
    return {"mean":mean.tolist(),"se":se.tolist(),"two_sided_95":[(mean-tail).tolist(),(mean+tail).tolist()],
            "upper_one_sided_95":(mean+student.ppf(.95,len(x)-1)*se).tolist(),"df":len(x)-1}


def ugram(data, reflected):
    # Each chain owns all its shifts, inner updates, times and both arms.
    a,b = data[:,:,0,:], data[:,:,1,:]
    if reflected:
        prod = (np.einsum("kti,ktj->ij",a,b)+np.einsum("kti,ktj->ij",b,a))/(2*a.shape[0]*a.shape[1])
    else:
        prod = (np.einsum("kti,ktj->ij",a,a)+np.einsum("kti,ktj->ij",b,b))/(2*a.shape[0]*a.shape[1])
    means = (a+b).mean(axis=1)/2
    k = len(means)
    return prod-(np.outer(means.sum(axis=0),means.sum(axis=0))-means.T@means)/(k*(k-1))


def jackknife_matrix(data,reflected):
    theta = ugram(data,reflected)
    k = len(data)
    jk = np.array([ugram(np.delete(data,a,axis=0),reflected) for a in range(k)])
    se = np.sqrt((k-1)*np.mean((jk-jk.mean(axis=0))**2,axis=0))
    return theta,se


def contrasts(data, ref, reflected):
    # E(D)=0 exactly; a fixed centre can be removed without changing either covariance.
    centre = data[:,:,:,0] - np.asarray(ref)[:,None,None]
    d = data[:,:,:,1]-data[:,:,:,0]
    if reflected:
        cov = (centre[:,:,0]*d[:,:,1]+centre[:,:,1]*d[:,:,0])/2
        var = d[:,:,0]*d[:,:,1]
    else:
        cov = np.mean(centre*d,axis=2)
        var = np.mean(d*d,axis=2)
    return cov.mean(axis=1),var.mean(axis=1)


def train_coefficient(data):
    centre = data[:,:,:,0].mean(axis=(1,2))
    ref = (centre.sum()-centre)/(len(centre)-1)
    cov,var = contrasts(data,ref,True)
    alpha = 0.
    if cov.mean()>0 and var.mean()>0:
        alpha = min(GRID,key=lambda a: (2*a*cov.mean()+a*a*var.mean(),abs(a)))
    return alpha,float(centre.mean()),{"cross_C_D":summary(cov),"cross_D_D":summary(var)}


def absolute(data,weights,reflected):
    theta = float(weights@ugram(data,reflected)@weights)
    k=len(data)
    jk=np.array([weights@ugram(np.delete(data,j,axis=0),reflected)@weights for j in range(k)])
    se=float(np.sqrt((k-1)*np.mean((jk-jk.mean())**2)))
    q = student.ppf(.975,k-1)
    return {"estimate":theta,"se":se,"two_sided_95":[theta-q*se,theta+q*se]}


def diagnose(rows,alpha,theta):
    estimates = {}
    for lbl,reflected in (("reflected",True),("single_arm",False)):
        cov,var = contrasts(rows,np.full(len(rows),theta),reflected)
        change=2*alpha*cov+alpha**2*var
        G,SE=jackknife_matrix(rows,reflected)
        estimates[lbl] = {
            "cov_centre_difference":summary(cov), "variance_difference_observable":summary(var),
            "variance_change":summary(change), "variance_change_by_chain":change.tolist(),
            "gram_centre_middle_edge":G.tolist(), "gram_se":SE.tolist(),
            "central":absolute(rows,np.array([1.,0,0]),reflected),
            "filtered":absolute(rows,np.array([1-alpha,alpha,0]),reflected),
        }
    return estimates


def analyse(table):
    train = table[:6,:,4]
    alpha,theta,training = train_coefficient(train)
    confirm = table[6:,:,4]
    primary = diagnose(confirm,alpha,theta)
    point = primary["reflected"]
    paired = {}
    for label,rows in (("training",train),("confirmation",confirm)):
        current = {}
        for j,name in ((1,"middle"),(2,"edge")):
            centre = rows[:,:,:,0]-theta
            other = rows[:,:,:,j]-theta
            diff = other-centre
            current[name] = {
                "variance_minus_central":summary(np.mean(
                    other[:,:,0]*other[:,:,1]-centre[:,:,0]*centre[:,:,1],axis=1)),
                "cov_central_difference":summary(np.mean(
                    (centre[:,:,0]*diff[:,:,1]+centre[:,:,1]*diff[:,:,0])/2,axis=1)),
                "variance_of_difference":summary(np.mean(diff[:,:,0]*diff[:,:,1],axis=1)),
            }
        paired[label] = current
    return {
        "alpha":alpha, "centre_for_confirmation_after_subtracting_point60":theta,
        "training_depth16":training, "confirmation_depth16":primary,
        "confirmation_sided_change_upper_below_zero":point["variance_change"]["upper_one_sided_95"]<0,
        "confirmation_absolute_conflict":any(point[k]["two_sided_95"][1]<0 for k in ("central","filtered")),
        "confirmation_depth_curve":{str(d): {
            "reflected":summary(np.stack(contrasts(table[6:,:,j],np.full(6,theta),True)).T
                                @ np.array([2*alpha,alpha*alpha])),
            "single_arm":summary(np.stack(contrasts(table[6:,:,j],np.full(6,theta),False)).T
                                @ np.array([2*alpha,alpha*alpha])),
        } for j,d in enumerate(DEPTHS)},
        "confirmation_centre_depth1_minus16":summary(
            (table[6:,:,0,:,0]-table[6:,:,4,:,0]).mean(axis=(1,2))),
        "confirmation_early_late":{name:summary(np.stack(contrasts(part,np.full(6,theta),True)).T
            @ np.array([2*alpha,alpha**2])) for name,part in (("early",confirm[:,:48]),("late",confirm[:,48:]))},
        "confirmation_cold_hot_chain_indices":[[6,8,10],[7,9,11]],
        "positive_weight_diagnostics_depth16":paired,
    }


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--directory",type=Path,default=Path(__file__).with_name("mixed_paired_time_filter_fine_data"))
    p.add_argument("--original",type=Path,default=Path(__file__).with_name("mixed_paired_refined_reflection_data"))
    p.add_argument("--output",type=Path)
    args=p.parse_args()
    rows,hashes,worst=read_data(args.directory,args.original)
    result=analyse(rows)
    here=Path(__file__).parent
    result.update(geometry={"L":24,"m":12,"beta":2.510363}, original_central_max_difference=worst,
                  hashes=hashes, archive_shape=list(rows.shape),
                  source_hashes={name:hashlib.sha256((here/name).read_bytes()).hexdigest() for name in
                      ("mixed_paired_time_filter_fine.cpp","mixed_paired_refined_reflection.cpp",
                       "../slabs/heatbath.cpp","mixed_paired_time_filter_fine_data/design.md")})
    content=json.dumps(result,indent=2)
    if args.output:
        args.output.write_text(content+"\n")
    else:
        print(content)
