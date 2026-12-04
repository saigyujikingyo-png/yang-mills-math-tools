"""Independent full-chain Gram calibration and ordered distinct-branch cost reconstruction."""
from fractions import Fraction as F
from pathlib import Path
from subprocess import check_output

import numpy as np

import measure
import replay

HERE = Path(__file__).resolve().parent


def compare(report):
    basis = np.array([[1., -1/32], [0., 1.]])
    chains = 0
    largest = 0.
    for mode in ("parent", "confirm"):
        with np.load(HERE/(mode+".npz"),allow_pickle=False) as file:
            data = file["frames"]
        for box, result in zip(data,report[mode]["boxes"].values(),strict=True):
            rows = box.mean(axis=1)
            c = rows[:,2:6].reshape(-1,2,2) @ basis
            raw = rows[:,6:10].reshape(-1,2,2)
            dm = basis.T @ ((raw+raw.transpose(0,2,1))/2) @ basis
            columns = np.column_stack((rows[:,:2], c.reshape(-1,4), dm[:,0,0], dm[:,0,1], dm[:,1,1]))
            moments = np.array([[e["mean"],e["se"]] for e in result["marginals"]])
            reconstructed = np.stack((columns.mean(axis=0),columns.std(axis=0,ddof=1)/np.sqrt(len(rows))),axis=1)
            error = np.abs(reconstructed-moments).max()
            largest = max(largest, float(error))
            np.testing.assert_allclose(reconstructed,moments,rtol=0,atol=2e-14)
            np.testing.assert_allclose(box[...,7],box[...,8],rtol=0,atol=5e-15)
            np.testing.assert_allclose(box[...,11],box[...,12],rtol=0,atol=5e-15)
            np.testing.assert_allclose(box[...,30:32],box[...,[3,5]]-box[...,[2,4]]/32,rtol=0,atol=1e-16)
            chains += len(rows)
    with np.load(HERE/"price.npz",allow_pickle=False) as file:
        p = file["frames"][0]
    branches = p[...,8:].reshape(*p.shape[:-1],8,4)
    # Explicitly include different sweep counts on each of the two independently drawn branches.
    cross = np.zeros(p.shape[:-1])
    for i in range(8):
        for j in range(8):
            if i != j:
                cross += np.einsum("...a,...b->...",branches[...,i,:],branches[...,j,:]) / (56*16)
    samples = np.stack((p[...,0]**2,p[...,1]*p[...,3],cross),axis=-1).mean(axis=(1,2))
    old = np.array([[row["mean"],row["se"]] for row in report["price"]["rows"]])
    new = np.stack((samples.mean(axis=0),samples.std(axis=0,ddof=1)/np.sqrt(len(samples))),axis=1)
    np.testing.assert_allclose(new,old,rtol=0,atol=5e-15)
    return {"mother_chain_entries":chains*9,"price_chain_entries":len(samples)*3,
            "ordered_branch_pairs":56,"sweep_pairs_per_branch_pair":16,
            "full_matrix_error":largest}


def anchor(folder):
    exe = replay.build(folder,"parent")
    with np.load(HERE.parent/"reflection-innovation/direct-frames.npz",allow_pickle=False) as f:
        upstream = f["data"]
    error = 0.
    for k,side in enumerate((4,6)):
        row = np.frombuffer(check_output([str(exe),str(side),"0","1","739361540052127"]),"<f8")
        values = np.r_[row[:6],row[10],(row[11]+row[12])/2,row[13],row[30:32],row[6]]
        reference = np.r_[upstream[k,0,0,:11],upstream[k,0,0,12]]
        delta = np.max(np.abs(values-reference))
        assert delta < 2e-13,(side,delta)
        error = max(error, float(delta))
    return {"upstream_frame_entries":24,"max_error":error}
