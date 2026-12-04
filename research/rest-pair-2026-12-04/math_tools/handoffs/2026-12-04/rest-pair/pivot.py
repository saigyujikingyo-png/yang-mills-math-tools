"""A centered signed row and exact bilinear remainder for a two-by-two nuisance pivot."""
import json
import numpy as np
from scipy.stats import t as student
from analysis import HERE,budget,make_rows

def report():
    train=np.load(HERE/"joint.npz",allow_pickle=False)["frames"][:,:,:,45:66].mean(2)
    hold=np.load(HERE/"final.npz",allow_pickle=False)["frames"][:,:,:,45:66].mean(2)
    rows=make_rows();j=np.array([[rows[f"p{i}{k}"] for k in range(3)] for i in range(3)])
    ans=[]
    for side,fit,test in zip((4,6),train,hold):
        jc=j@fit.mean(0);a=jc[:2,:2]
        left=np.round(np.linalg.solve(a.T,jc[2,:2]),6)
        right=np.round(np.linalg.solve(a,jc[:2,2]),6)
        l=np.r_[-left,1.];r=np.r_[-right,1.]
        w=np.einsum("i,ija,j->a",l,j,r)
        def interval(w,z):
            x=test@w;p=x.mean();s=x.std(ddof=1)/len(x)**.5
            e=z*s+abs(w)@budget(side).ravel()+1e-14
            return float(p-e),float(p+e)
        aa=[[interval(j[i,k],4.5) for k in range(2)] for i in range(2)]
        from analysis import det, times, add, sub, divide
        determinant=det(aa[0][0],aa[0][1],aa[1][0],aa[1][1])
        li=[interval(np.einsum("i,ia->a",l,j[:,k]),4.5) for k in range(2)]
        ri=[interval(np.einsum("ia,i->a",j[k,:],r),4.5) for k in range(2)]
        lu=[max(map(abs,b)) for b in li]
        rv=[max(map(abs,b)) for b in ri]
        adj=np.array([[max(map(abs,aa[1][1])), max(map(abs,aa[0][1]))],
                      [max(map(abs,aa[1][0])),max(map(abs,aa[0][0]))]])
        assert determinant[0]>0
        rem=float(lu@adj@rv/determinant[0])
        rr=divide(sub(add(times(li[0],times(aa[1][1],ri[0])),times(li[1],times(aa[0][0],ri[1]))),
                      add(times(li[0],times(aa[0][1],ri[1])),times(li[1],times(aa[1][0],ri[0])))),determinant)
        fixed=interval(w,student.ppf(.9925,len(test)-1))
        ans.append(dict(side=side,fit_left=left.tolist(),fit_right=right.tolist(),
                        fixed=fixed,remainder=rem,signed_remainder=rr,margin_lower=fixed[0]-rr[1],
                        margin_upper=fixed[1]-rr[0],
                        nominal_family=.03+2*(.0075+8*2*student.sf(4.5,len(test)-1))))
    return ans
if __name__=="__main__":print(json.dumps(report(),indent=2))
