"""Complex finite differences and an independent determinant check on the rational witness."""
import numpy as np
import json
from fibre import point,layout,loop,gradient,exact_det
def cq(q):
    a,b,c,d=map(float,q)
    return np.array([[a+1j*b,c+1j*d],[-c+1j*d,a-1j*b]])
def check():
    E,B=layout(2,3);paths=B+[loop((0,0,0),[1,1,3,-1,-1,-3])]
    f={e:point(1,e) for P in paths for e,_ in P};a={e:cq(v) for e,v in f.items()}
    mats=[cq(v) for v in np.eye(4)[1:]]
    exact=np.array([gradient(p,E,f) for p in paths])
    def calc():
        result=[]
        for row in paths:
            Q=np.eye(2)
            for e,sign in row:Q=Q@(a[e] if sign else a[e].conj().T)
            result.append(Q.trace().real/2)
        return np.array(result)
    test=[];eps=2.**-12
    # Each entry has at most one occurrence of this link; the sine difference is exact in real arithmetic.
    for e in E:
        q=a[e].copy()
        for t in mats:
            a[e]=q@(np.cos(eps)*np.eye(2)+np.sin(eps)*t);up=calc()
            a[e]=q@(np.cos(eps)*np.eye(2)-np.sin(eps)*t);down=calc()
            test.append((up-down)/(2*np.sin(eps)))
        a[e]=q
    J=np.array(test).T
    assert np.max(abs(J-np.array(exact,dtype=float)))<2e-12
    assert abs(np.linalg.det(J)/float(exact_det(exact))-1)<3e-8
    T=J[:-1]
    tangent=np.array([(-1)**(17+i)*np.linalg.det(np.delete(T,i,axis=1)) for i in range(18)])
    assert np.linalg.norm(T@tangent)<2e-16
    assert abs(tangent@J[-1]-np.linalg.det(J))<2e-18
    return dict(derivatives=J.size,cofactors=len(tangent),determinant_consistent=True)
if __name__=='__main__':print(json.dumps(check(),sort_keys=True,indent=2))
