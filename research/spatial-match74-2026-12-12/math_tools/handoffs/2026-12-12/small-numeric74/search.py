"""Proposal search using a sparse harmonic oscillator matrix. Not a certificate."""
from math import sqrt
from time import perf_counter
from scipy.sparse import csc_matrix
from scipy.sparse.linalg import splu
import numpy as np
from chaos import *


def dot(A,x):
    return sum(a*b for a,b in zip(A,x))


class Box:
    def __init__(self,degree_cutoff,spin,p=7,b=4):
        self.tags = basis(degree_cutoff,spin)
        self.N = len(self.tags)
        self.p = p
        self.b = b
        self.z = 8*p*p*b
        self.prec = 10**(degree_cutoff+50)
        self.index = {t:i for i,t in enumerate(self.tags)}
        self.scale = np.array([sqrt(fischer(t,t)) for t in self.tags])
        self.mat = [{self.index[k]:c for k,c in image(t,p,b).items() if k in self.index}
                         for t in self.tags]

    def solver(self,m,rhs,refine=3):
        tags = self.tags
        z = self.z
        N = len(tags)
        D = self.prec
        scale = self.scale
        a,b = m.numerator,m.denominator
        rhs_int = [b*z*rhs.get(t,0) for t in tags]
        rows,cols,data=[],[],[]
        for j,col in enumerate(self.mat):
            for i,c in col.items():
                rows.append(i)
                cols.append(j)
                data.append(b*c-(a*z if i==j else 0))
        A = csc_matrix((np.array(data,dtype=float)/(b*z)*scale[rows]/scale[cols],(rows,cols)),
                       shape=(N,N))
        lu = splu(A)
        solution = [0]*N
        for loop in range(refine):
            v = rhs_int.copy()
            for i,j,c in zip(rows,cols,data):
                v[i] -= c*solution[j]
            y = np.array([r/(b*z*D) for r in v])*scale
            x = lu.solve(y)/scale
            for i,t in enumerate(x):
                solution[i] += round(t*D)
        return dict(zip(tags,solution))

    def apply_h(self,v):
        return h(v,self.p,self.b)

    def state(self,shift):
        m=F(shift)
        v={self.tags[0]:self.prec}
        for k in range(2):
            v=self.solver(m,v,3)
            n2=inner(v,v)
            root=__import__('math').isqrt(n2)
            v={k:c*self.prec//root for k,c in v.items()}
        return v

    def response(self,w,shift):
        z = 2*self.p
        b = self.b
        s = mult(0,w)
        norm = inner(w,w)
        m = F(b*inner(s,w),z*norm)
        rhs = {k:(b*s.get(k,0)*m.denominator-z*m.numerator*w.get(k,0))//(z*m.denominator)
               for k in set(w)|set(s)}
        v = self.solver(F(shift), rhs,4)
        proj = F(inner(v,w),norm)
        return {k:c-proj.numerator*w[k]//proj.denominator for k,c in v.items()}

    def data(self,v):
        t=self.apply_h(v)
        z=self.z
        N=inner(v,v)
        m=F(inner(v,t),z*N)
        var=F(inner(t,t),z*z*N)-m*m
        r2=F(self.b*inner(mult(0,v),v),2*self.p*N)
        r4=F(self.b**2*inner(mult(0,v),mult(0,v)),4*self.p**2*N)
        return N,m,var,r2,r4

    def report(self,v):
        N,m,var,r2,r4=self.data(v)
        print("basis",len(v),self.p,self.b,"E %.15g"%float(m),"residual %.4g"%sqrt(float(var)),
             "r2",float(r2),"r4",float(r4),flush=True)

if __name__=="__main__":
    degree_cutoff=int(sys.argv[1])
    spin=int(sys.argv[2])
    aa=F(sys.argv[3]) if len(sys.argv)>3 else F(7,4)
    now=perf_counter()
    B=Box(degree_cutoff,spin,aa.numerator,aa.denominator)
    print("n",B.N,"built in",perf_counter()-now,flush=True)
    for shift in (["6.01449916"] if spin else ["4.116719735","6.38635822"]):
        w=B.state(shift)
        B.report(w)
        print("elapsed",perf_counter()-now,flush=True)
