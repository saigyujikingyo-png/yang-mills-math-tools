"""Check the two-coordinate working test and deterministic long-time estimates."""
import json
from itertools import product
from pathlib import Path
import sys
import numpy as np
import sympy as sp
ROOT = Path(__file__).resolve().parent
OLD = ROOT.parents[1] / "2026-12-04" / "zero-mode-strip"
sys.path.insert(0, str(OLD))
import analyze, exact
Q = sp.Rational
t = sp.symbols('t',real=True)
def pos(h,n):
    p=sp.Poly(h,t,domain=sp.QQ)
    return p.degree()==n and p.LC()>0 and p.count_roots(-sp.oo,sp.oo)==0

def old_test():
    archive=json.loads((OLD/"report.json").read_bytes())
    for L in [4,6]:
        z=archive[str(L)]
        raw,A,C,K=analyze.observations(L)
        np.testing.assert_allclose(raw.mean(axis=0),np.ravel(z["response_work"]),rtol=1e-12,atol=1e-19)
        np.testing.assert_allclose(np.cov(raw.T)/40,z["covariance_of_mean"],rtol=1e-12,atol=1e-27)
        np.testing.assert_allclose([a.mean(axis=0) for a in [A,C,K]],z["gram_means_A_global_cut"],rtol=1e-12,atol=1e-18)
        exact.check_measured(L,archive)
        exact.rank_one_joint(L,archive)
    assert exact.face_error()<1e-9
    assert (1+Q(9,39))**(-19)<Q(1,50)
    M=sp.Matrix(z["response_work"]).applyfunc(Q)
    S=sp.Matrix(z["covariance_of_mean"]).applyfunc(Q)
    # The binary64 cross covariance need not be bit symmetric.
    S=(S+S.T)/2
    assert all(S[:k,:k].det()>0 for k in range(1,5))
    inv=S.inv()
    rad=Q('1.001e-9')
    d=sp.diag(rad,rad*Q(75,64),rad,rad*Q(75,64))
    pad2=max((sp.Matrix(a).T*d*inv*d*sp.Matrix(a))[0] for a in product([-1,1],repeat=4))
    assert pad2<Q('.024')**2
    def upper(i,scale):
        x,b,c=map(Q,z["gram_means_A_global_cut"][i])
        l,j,k=[Q(w)+Q('1e-16') for w in z["gram_widths_A_global_cut"][i]]
        return sp.Matrix([[x+l+j*scale,b],[b,c+k+j/scale]])
    A,C=upper(0,128),upper(1,1)
    assert A.det()>0 and C.det()>0
    v=sp.Matrix([t,1]); vo=sp.Matrix([t-Q(1,256),1])
    B=sp.kronecker_product(sp.eye(2),v.T)
    V=B*S*B.T
    m=M*v
    D=sp.expand(V.det()); u=V.adjugate()*m
    H=sp.expand((m.T*u)[0])
    assert pos(D,4) and pos(H-Q('3.11547')**2*D,4)
    b=Q('3.115'); r=Q('3.024')
    P=(1-r/(2*b))*H-r*b*D/2
    assert pos(P,4)
    cost=(vo.T*A*vo)[0]*(u.T*C*u)[0]
    eta=Q('1.5e-10')
    assert pos(P**2-eta*cost,8)
    lower=exact.angle(6)*eta*Q(2,18)/Q('1.057')
    assert lower>Q('1.209e-145')
    print('six, retrospective only',float(sp.sqrt(pad2)),float(eta),float(lower))
    return P,cost

def diagnostics():
    from importlib.util import module_from_spec,spec_from_file_location
    spec=spec_from_file_location("new_tests",ROOT.parent/"sample50"/"check.py")
    new=module_from_spec(spec)
    spec.loader.exec_module(new)
    a=analyze.observations(6)[0]
    b=new.observations(6)[0][:,:4]
    for data,lower,upper,slope in [(a,"3.11547","3.11548",Q(46661,9794579)),
                                   (b,"1.24974","1.24975",Q(4253,863168))]:
        M=sp.Matrix(data.mean(0).reshape(2,2)).applyfunc(Q)
        S=sp.Matrix(np.cov(data.T)/40).applyfunc(Q)
        v=sp.Matrix([t,1])
        B=sp.kronecker_product(sp.eye(2),v.T)
        V=B*((S+S.T)/2)*B.T
        D=V.det()
        H=((M*v).T*V.adjugate()*(M*v))[0]
        assert pos(D,4) and pos(H-Q(lower)**2*D,4)
        assert (H-Q(upper)**2*D).subs(t,slope)<0
    stat=lambda u,v:np.max(np.abs(np.log(u.var(axis=-2)/v.var(axis=-2))),axis=-1)
    obs=stat(a,b)
    rng=np.random.default_rng(120050)
    count=0
    for i in range(0,99999,4096):
        m=rng.integers(2,size=(min(4096,99999-i),40,1)).astype(bool)
        count+=int((stat(np.where(m,a,b),np.where(m,b,a))>=obs).sum())
    print("variance ratios",a.var(0)/b.var(0),"exploratory swap count",count)
    assert count==2750

if __name__=="__main__":
    if not __debug__: raise RuntimeError("run without -O")
    old_test()
    diagnostics()
    import returns
    returns.check()
