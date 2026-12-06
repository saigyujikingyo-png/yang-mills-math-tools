"""Independent reconstruction of Neon's finite single-face tetrahedral numbers."""
from pathlib import Path
from itertools import product
import importlib.util,json,time
import numpy as np
from scipy.linalg import expm,eigvalsh
from scipy.special import ive

spec=importlib.util.spec_from_file_location('direct_tetra_fusion',Path(__file__).resolve().with_name('tetrahedral_fusion_audit.py'))
f=importlib.util.module_from_spec(spec);spec.loader.exec_module(f)


def matrix(spokes,cutoff):
    lab=[v for v in product(range(cutoff+1),repeat=3) if f.valid_state(v,spokes)]
    W=np.array([[float(f.face_entry(a,b,spokes)) for b in lab] for a in lab])
    return lab,W


def main():
    started=time.perf_counter();entry_checks=[]
    for spokes in ((2,2,2),(2,2,4)):
        lab,W=matrix(spokes,4)
        entry_checks.append({'spokes_doubled':spokes,'spin_cutoff':2,'dimension':len(lab),'beta':4,'minimum_exponential_entry':float(expm(4*W).min())})
    lab,W=matrix((2,2,2),5);B=abs(W)
    suppression=1-eigvalsh(W)[-1]/eigvalsh(B)[-1]
    ratios=[]
    for beta in (1.,2.3,4.):
        # Fixed spokes contribute a common electric scalar, cancelling from this ratio.
        k=np.prod(ive(np.array(lab)+1,beta)/ive(1,beta),axis=1);root=np.diag(np.sqrt(k))
        t=eigvalsh(root@expm(beta*W)@root);q=eigvalsh(root@expm(beta*B)@root)
        ratios.append({'beta':beta,'absolute_top_eigenvalue_ratio':float(t[-1]/q[-1]),'rho_true':float(t[-2]/t[-1]),'rho_abs':float(q[-2]/q[-1])})
    print(json.dumps({'scope':'floating diagnostics of exact finite 3j/CG matrix; no infinite representation or magnetic-return tail bound',
                     'matrix_entry_reconstruction':entry_checks,
                     'weighted_spectrum_reconstruction':{'spokes_doubled':[2,2,2],'spin_cutoff':2.5,'dimension':len(lab),'magnetic_top_relative_suppression':float(suppression),'cases':ratios},
                     'elapsed_seconds':time.perf_counter()-started},indent=2))


if __name__=='__main__':main()
