"""Same-frame comparison of three Wilson score Gram estimators."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
HERE = ROOT/"math_tools/handoffs/2026-12-03/gradient-probe"
PILOT = ROOT/"math_tools/handoffs/2026-12-03/joint-field/bridge-pilot.npz"
INPUT = "f76e2ce5c6e9190b7c727bb9892cac246dce639f23fb1377c6dd3fe035481119"
OLD_COLUMNS = "212e91357e24dc9da8ba72753c54e917836d443a7406c3bd0d513621ac9ba591"
SRC = Path(__file__).resolve().parent
TRI = np.triu_indices(3)
NAMES = ["G_all","H_all","G_local","H_local","H_gradient","G_saved","H_saved"]


def build(folder,side):
    folder.mkdir()
    base = (SRC/"shear_propagated_inner.cpp").read_text()
    obs = (SRC/"shear_r1_bridge.cpp").read_text()
    assert sha256(obs.encode()).hexdigest()=="3b1137b8ab05811b50cad8297c8e8a848381c4137ba63017196d106b345027ea"
    decl = "constexpr int side=4, volume=64, width=4;"
    assert base.count(decl)==1 and obs.count("class BridgeScores {")==1
    (folder/"physical-transfer.hpp").write_text(base.split("\nint main(")[0].replace(
        decl,f"constexpr int side={side}, volume=side*side*side, width=4;"))
    (folder/"score-baseline.hpp").write_text(obs.split("std::array<VRow,2> read_frame(")[0].replace(
        "class BridgeScores {","class BridgeScores { public:")+"\n}\n")
    exe = folder/"gradient"
    subprocess.run(["g++","-std=c++17","-O3","-march=native","-ffp-contract=off",
                    "-fno-tree-vectorize","-I",str(folder),"-I",str(SRC),
                    str(SRC/"shear_gradient_probe.cpp"),"-o",str(exe)],check=True)
    return exe


def run(exe,i,frames,nt=288):
    raw = subprocess.check_output([exe,str(i),str(frames),"320" if nt==288 else "0",
                                   "6" if nt==288 else "1","12836618500019",str(nt)])
    return np.frombuffer(raw,np.float64).reshape(frames,-1)


def replay(jobs,folder):
    folder.mkdir(exist_ok=True,parents=True)
    if PILOT.exists():
        assert sha256(PILOT.read_bytes()).hexdigest()==INPUT
        with np.load(PILOT,allow_pickle=False) as data:
            old = data["frames"][:,:,:,0,3:15]
    else:
        with np.load(HERE/"pilot-costs.npz",allow_pickle=False) as data:
            old=data["frames"][:,:,:,:12]
    assert sha256(old.tobytes()).hexdigest()==OLD_COLUMNS
    assert old.shape == (2,12,48,12)
    with TemporaryDirectory() as t:
        exe = {n:build(Path(t)/str(n),n) for n in (4,6)}
        def one(key):
            l,i = key
            n=(4,6)[l]
            p=folder/f"{n}-{i}.npy"
            if p.exists():
                r=np.load(p,allow_pickle=False)
            else:
                r=run(exe[n],i,48)
            assert r.shape==(48,42) and np.isfinite(r).all()
            assert np.array_equal(r[:,:12],old[l,i]), (n,i,np.max(abs(r[:,:12]-old[l,i])))
            if not p.exists():
                np.save(p,r,allow_pickle=False)
            print("same frame",n,i,flush=True)
            return r
        with ThreadPoolExecutor(jobs) as pool:
            rows = list(pool.map(one,[(l,i) for i in range(12) for l in (0,1)]))
    ar = np.stack([rows[::2],rows[1::2]])
    HERE.mkdir(parents=True,exist_ok=True)
    dest = HERE/"pilot-parity.npz"
    oldfile=HERE/"pilot-costs.npz"
    if oldfile.exists():
        with np.load(oldfile,allow_pickle=False) as prev:
            assert np.array_equal(ar[:,:,:,:30],prev["frames"])
    if dest.exists():
        with np.load(dest,allow_pickle=False) as file:
            assert np.array_equal(file["frames"],ar)
    else:
        with dest.open("xb") as out:
            np.savez_compressed(out,frames=ar,source=INPUT)
    return {"exact_old_entries":int(old.size),"frames":int(ar.size//42)}


def independent(field):
    """Complex SU(2) matrices with left Lie derivatives, no C++ scores."""
    nt,L=field.shape[:2]
    a,b,c,d=np.moveaxis(field,-1,0)
    u=np.empty(a.shape+(2,2),complex)
    u[...,0,0],u[...,0,1],u[...,1,0],u[...,1,1]=a+1j*b,c+1j*d,-c+1j*d,a-1j*b
    gen=np.array([[[1j,0],[0,-1j]],[[0,1],[-1,0]],[[0,1j],[1j,0]]])
    def at(x,mu,s=1):
        return np.roll(x,-s,axis=(0,3,2,1)[mu])
    def adj(z):
        return np.swapaxes(z.conj(),-1,-2)
    def inn(x,y):
        return (x.conj()*y).sum(axis=(-1,-2)).real/2
    def staple(k,i):
        v,w=u[...,k,:,:],u[...,i,:,:]
        return w@at(v,i)@adj(at(w,k))+adj(at(w,i,-1))@at(v,i,-1)@at(at(w,i,-1),k)
    def vec(a):
        return a[...,None,None]
    htime=sum(staple(0,i) for i in (1,2,3))
    hlen=np.sqrt(inn(htime,htime))
    axis=htime/vec(np.where(hlen>0,hlen,1.))
    r=2.299188*hlen
    # Independent positive Bessel series for I_2(r)/(r I_1(r)).
    term=np.ones_like(r)
    den,num=term,term/4
    for j in range(1,61):
        term=term*r*r/(4*j*(j+1))
        den=den+term
        num=num+term/(2*(j+2))
    trans=num/den
    axial_extra=1-4*trans-(r*trans)**2
    unit=np.concatenate([np.eye(2)[None],gen])
    ax=np.stack([inn(axis,z) for z in unit],axis=0)
    def cv(x,y):
        return (trans*(x*y).sum(axis=0)+axial_extra*(ax*x).sum(axis=0)*(ax*y).sum(axis=0)).sum()
    output=[]
    for i,j,k in ((1,2,3),(2,3,1),(3,1,2)):
        link=u[...,k,:,:]
        plus,minus=staple(k,i),staple(k,j)
        g,h=plus-minus,(plus+minus)/4
        force=4*h+staple(k,0)
        p,z=inn(link,g),inn(link,h)
        gradients, scores = [], []
        for A,B,C in ((1,0,0),(z,1,0),(2*z*z-1,4*z,4)):
            v,s=0,0
            for X in gen:
                dl=X@link
                dp,dz=inn(dl,g),inn(dl,h)
                x=dp*A+p*B*dz
                v=v+vec(x)*dl
                s=s+p*A-2*dp*B*dz-p*(C*dz*dz-B*z)-2.299188*x*inn(force,dl)
            gradients.append(v/L**1.5)
            scores.append(s/L**1.5)
        def gram(f):
            return [(f(l,r)+f(r,l))/(2*nt) for l,r in zip(*TRI)]
        def layer(n):
            return scores[n].sum(axis=(1,2,3))
        tlink=u[...,0,:,:]
        def transport(n):
            return tlink@at(gradients[n],0)@adj(at(tlink,k))
        def near(n):
            s=scores[n]
            return s+at(s,i)+at(s,i,-1)+at(s,j)+at(s,j,-1)
        def polar(X,Y):
            # Read the four components by replacing the time link by each basis element.
            return -2.299188*np.stack([inn(X,q@Y@adj(at(tlink,k)))+
                        at(inn(X,tlink@Y@adj(q)),k,-1) for q in unit])
        lo=[polar(d,at(link,0)) for d in gradients]
        hi=[polar(link,at(d,0)) for d in gradients]
        output.append(gram(lambda l,r:layer(l)@layer(r))+
                      gram(lambda l,r:layer(l)@at(layer(r),0))+
                      gram(lambda l,r:(scores[l]*near(r)).sum())+
                      gram(lambda l,r:(scores[l]*at(scores[r],0)).sum())+
                      gram(lambda l,r:-2.299188*inn(gradients[l],transport(r)).sum())+
                      gram(lambda l,r:(cv(lo[l],lo[r])+cv(hi[l],hi[r]))/2)+
                      gram(lambda l,r:cv(lo[l],hi[r])/2))
    return np.mean(output,axis=0)


def fixture():
    result={}
    with TemporaryDirectory() as t:
        for side in (4,6):
            exe=build(Path(t)/str(side),side)
            errs=[]
            for i in (0,1):
                row=run(exe,i,1,24)[0]
                field=row[:-42].reshape(24,side,side,side,4,4)
                err=abs(independent(field)-row[-42:]).reshape(7,6).max(axis=1)
                assert err.max()<1e-10
                errs.append(err.tolist())
            result[str(side)]=errs
    return result


def matrix(v):
    c=np.zeros((3,3))
    c[TRI]=v
    return c+np.triu(c,1).T


def report():
    path=HERE/"pilot-parity.npz"
    with np.load(path,allow_pickle=False) as archive:
        assert str(archive["source"])==INPUT
        a=archive["frames"]
    assert a.shape==(2,12,48,42) and np.isfinite(a).all()
    assert sha256(a[:,:,:,:12].tobytes()).hexdigest()==OLD_COLUMNS
    with np.load(HERE/"pilot-costs.npz",allow_pickle=False) as archive:
        assert np.array_equal(archive["frames"],a[:,:,:,:30])
    out={"data":sha256(path.read_bytes()).hexdigest(),"scope":"reused training, descriptive, chain SE"}
    for n,box in zip((4,6),a):
        by_chain=box.mean(axis=1).reshape(12,7,6)
        mean=by_chain.mean(axis=0)
        se=by_chain.std(axis=0,ddof=1)/np.sqrt(12)
        g,h,g2,h2,h3,dg,dh=map(matrix,mean)
        def eig(G,H):
            c=np.linalg.inv(np.linalg.cholesky(G))
            return np.linalg.eigvalsh(c@H@c.T)
        raw= eig(g,h)
        lam= eig(g2,h3)
        assert np.max(np.abs(lam))<.5
        paired={}
        for i,j in ((0,2),(1,3),(1,4),(3,4)):
            d=by_chain[:,i]-by_chain[:,j]
            paired[NAMES[i]+"_minus_"+NAMES[j]]=(d.mean(axis=0)/(d.std(axis=0,ddof=1)/np.sqrt(12))).tolist()
        ev=np.linalg.eigvalsh(h3)
        def whitened_upper(n):
            # Descriptive deletion, not a simultaneous confidence bound.
            t=matrix(n[2])
            return eig(t,matrix(n[4]))[-1]
        loo=[whitened_upper((12*mean-x)/11) for x in by_chain]
        x=2*np.max(abs(lam))
        projected=eig(g2-dg,h3-dh)
        reduced=eig(g2,dg)
        band=np.concatenate([eig(g2+2*sg*h3,dg+2*sg*dh) for sg in (-1,1)])
        assert band.min()>0 and band.max()<1
        xp=2*np.max(abs(projected))
        assert xp<1
        out[str(n)]=dict(
            means=dict(zip(NAMES,mean.tolist())),se=dict(zip(NAMES,se.tolist())),
            se_gain_G=(se[0]/se[2]).tolist(),se_gain_H_local=(se[1]/se[3]).tolist(),
            se_gain_H_gradient=(se[1]/se[4]).tolist(),paired_t=paired,
            raw_whitened=raw.tolist(),gradient_whitened=lam.tolist(),
            gradient_eig=ev.tolist(),largest_leave_one_out=[min(loo),max(loo)],
            best_possible_gain_from_fit_matrix=(8-4*x*x)/(8-8*x*x+x**4),
            parity_projected_whitened=projected.tolist(),
            parity_reduction_single=reduced.tolist(),
            parity_reduction_all_profiles=[float(band.min()),float(band.max())],
            projected_gain_from_fit_matrix=(8-4*xp*xp)/(8-8*xp*xp+xp**4))
    return out


def main():
    cli=argparse.ArgumentParser()
    cli.add_argument("command",choices=["replay","report","fixture"])
    cli.add_argument("--jobs",type=int,default=6)
    cli.add_argument("--cache",type=Path)
    a=cli.parse_args()
    if a.command=="replay":
        with TemporaryDirectory() as folder:
            result=replay(a.jobs,a.cache or Path(folder))
    elif a.command=="fixture":
        result=fixture()
    else:
        result=report()
    print(json.dumps(result,indent=2,sort_keys=True))


if __name__=="__main__":
    main()
