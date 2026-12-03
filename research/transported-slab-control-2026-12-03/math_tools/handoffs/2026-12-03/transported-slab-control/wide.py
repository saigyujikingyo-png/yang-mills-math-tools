"""Eliminate every allowed coefficient in each of the two measured arms."""
import numpy as np
import json
from replay import BASE,BUNDLE,WIDE
from analysis import matrix,eig
from math import sqrt


def expanded(row):
    v = np.zeros((36,36))
    v[np.triu_indices(36)] = row
    return v+np.triu(v,1).T


def savings(mat, choose):
    # The arm variables are raw, even projection, odd projection, at
    # stages 0,1,2,3. Every block has three word components.
    selected=np.array([3*i+j for i in choose for j in range(3)])
    E=np.eye(36)[:3]
    D=np.tile(E,(len(choose),1))-np.eye(36)[selected]
    A=E@mat@D.T
    K=D@mat@D.T
    cond=np.linalg.cond(K)
    assert np.linalg.eigvalsh(K)[0]>0 and cond<1.e8
    return A@np.linalg.solve(K,A.T), cond


def calculate(G,arms,J):
    out={}
    # Reconstruct the t=3/2 average with exactly the same joint Gram.
    E=np.eye(36)[:3]
    C=sum(-.5*np.eye(36)[9*i:9*i+3]+.75*np.eye(36)[9*i+3:9*i+6]+
          .75*np.eye(36)[9*i+6:9*i+9] for i in range(4))/4
    fixed=sum(E@expanded(a)@E.T-C@expanded(a)@C.T for a in arms)
    # The above expression agrees with 2 E Cov(F,F-TF)-Var(F-TF).
    for name,choose in (("temporal_only",(1,2)),("spatial_only",(3,6,9)),
                        ("both_first",(1,2,3,4,5)),("both_full",range(1,12))):
        parts=[savings(expanded(a),choose) for a in arms]
        gain=sum(p[0] for p in parts)
        z=eig(gain,G)
        gain_j=(J@np.linalg.solve(G-gain,J))/(J@np.linalg.solve(G,J))
        assert z[0]>=0 and z[-1]<1
        out[name]=dict(range=z.tolist(),J_ratio=float(gain_j),
                       condition=float(max(p[1] for p in parts)),
                       central_cap=float((3-2*sqrt(2))/(1-z[-1])))
        if name=="both_full":
            assert eig(gain-fixed,G)[0]>-1.e-10
            out[name]["same_gram_fixed_range"]=eig(fixed,G).tolist()
            out[name]["same_gram_fixed_ratio"]=float((J@np.linalg.solve(G-fixed,J))/(J@np.linalg.solve(G,J)))
            out[name]["free_over_fixed"]=eig(gain-fixed,G).tolist()
    return out


def independent_rows(arms):
    raw=np.eye(36)[:3]
    P=[[np.eye(36)[9*t+3*k:9*t+3*k+3] for k in range(3)] for t in range(4)]
    U=[p[0] for p in P]
    Z=[(p[1]+p[2])/2 for p in P]
    avU, avZ = sum(U)/4,sum(Z)/4
    q=expanded(arms[0])+expanded(arms[1])
    def gram(x):return x@q@x.T
    def cov(x,y):return (x@q@y.T+y@q@x.T)/2
    D=[gram((P[0][1]-P[0][2])/2),
       sum(gram(u-avU) for u in U)/4,
       sum(gram(z-avZ) for z in Z)/4,
       sum(cov(u-avU,z-avZ) for u,z in zip(U,Z))/4,
       gram((Z[0]-Z[1])/2),gram(raw-Z[0]),gram(avU-avZ)]
    return np.array([x[np.triu_indices(3)] for x in D])


def analyze_wide():
    with np.load(WIDE,allow_pickle=False) as z:
        mats=z["gram"]
    with np.load(BASE,allow_pickle=False) as z:
        old=z["frames"]
    with np.load(BUNDLE,allow_pickle=False) as z:
        controls=z["frames"].mean(axis=2).reshape(2,12,7,6)
    with np.load(BASE.parent.parent/"joint-field"/"bridge-pilot.npz",allow_pickle=False) as z:
        responses=z["frames"][:,:,:,1,:3].mean(axis=2)
    assert mats.shape==(2,12,2,666)
    out={}
    for index,L in enumerate((4,6)):
        diffs=np.array([independent_rows(M)-S for M,S in zip(mats[index],controls[index])])
        err=abs(diffs).max()
        assert err<1.e-11
        def one(ids):
            G=matrix(old[index,ids,:,12:18].mean(axis=(0,1)))
            J=responses[index,ids].mean(axis=0)
            return calculate(G,mats[index,ids].mean(axis=0),J)
        full=one(np.arange(12))
        loo=[one(np.delete(np.arange(12),j)) for j in range(12)]
        for k in full:
            v=np.stack([x[k]["range"] for x in loo])
            r=np.array([x[k]["J_ratio"] for x in loo])
            full[k]["delete_one_range"]=[float(v.min()),float(v.max())]
            full[k]["delete_one_J"]=[float(r.min()),float(r.max())]
        full["two_implementations_max_difference"]=float(err)
        out[str(L)]=full
    return out


if __name__=="__main__":
    print(json.dumps(analyze_wide(),indent=2))
