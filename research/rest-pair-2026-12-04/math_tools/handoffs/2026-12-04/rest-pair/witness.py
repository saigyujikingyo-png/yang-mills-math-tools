"""Freeze two complete trial maps on the first hybrid sample, then test the next."""
from pathlib import Path
import json
import numpy as np
from scipy.stats import t as student
from analysis import make_rows, budget

HERE=Path(__file__).resolve().parent
def families():
    r=make_rows()
    def matrix(prefix):
        return np.array([[r[prefix+"00"],r[prefix+"01"]],[r[prefix+"01"],r[prefix+"11"]]])
    c=np.array([[r["a00"],r["a01"]],[r["a10"],r["a11"]]])
    return c,matrix("g"),matrix("w")

def price(mats,side,l,eta,rot):
    c,g,w=families()
    e=np.einsum("ji,jka->ika",l,c)+np.einsum("jia,jk->ika",c,l)
    e-=np.einsum("ji,jka,kl->ila",l,g,l)
    e-=eta*w
    z=np.array([[1.,rot],[0.,1.]])
    e=np.einsum("ji,jka,kl->ila",z,e,z)
    intervals=[]
    for i,j in [(0,0),(0,1),(1,1)]:
        a=mats.reshape(len(mats),21)@e[i,j]
        y=a.mean();radius=4*a.std(ddof=1)/np.sqrt(len(a))+abs(e[i,j])@budget(side).ravel()+1e-16
        intervals.append([float(y-radius),float(y+radius)])
    a,b,d=intervals
    determinant=a[0]*d[0]-max(abs(x) for x in b)**2
    return dict(eta=eta,lower_det=determinant,entries=intervals,passes=bool(a[0]>0 and d[0]>0 and determinant>0))

def freeze():
    c,g,w=families()
    ar=np.load(HERE/"joint.npz",allow_pickle=False)["frames"][:,:,:,45:66].mean(2)
    out={}
    for v,side in enumerate((4,6)):
        a=ar[v];m=a.mean(0)
        l=np.round(np.linalg.solve(g@m,c@m)*10**6)/10**6
        # Use the expectation Gram to balance the selected source coordinates.
        s=(c@m).T@l
        rot=round(-s[0,1]/s[0,0]*10**6)/10**6
        grid=[(price(a,side,l,j/100000,rot),j) for j in range(1,501)]
        valid=[j for row,j in grid if row["passes"]]
        eta=(max(valid)//2 if valid else 0)/100000
        out[str(side)]=dict(map=l.tolist(),rotate=rot,eta=eta)
    return out

def run():
    fixed=json.loads((HERE/"witness-freeze.json").read_text())
    ar=np.load(HERE/"final.npz",allow_pickle=False)["frames"][:,:,:,45:66].mean(2)
    ans=[]
    for side,a in zip((4,6),ar):
        d=fixed[str(side)]
        ans.append(price(a,side,np.array(d["map"]),d["eta"],d["rotate"]))
    return ans

if __name__=="__main__":
    import sys
    print(json.dumps(freeze() if "--freeze" in sys.argv else run(),indent=2))
