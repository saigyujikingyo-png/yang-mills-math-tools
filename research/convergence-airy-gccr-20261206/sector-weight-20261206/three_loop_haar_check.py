"""Independent exact-degree Haar cubature check of all j<=1 loop matrices.

Constructs explicit D^(1/2), D^1 polynomials, couples them with CG/3j,
and integrates the quaternion commutator polynomial. No 6j/9j magnetic
formula is used in the quadrature path. The 120 S3 nodes' degree<=8 Haar
moments are verified with exact Q(sqrt(5)) arithmetic first. Matrix
contractions are then floating, reported separately from that exact gate.
"""
from fractions import Fraction as F
from itertools import product,permutations
from pathlib import Path
import importlib.util,json,math,time
import numpy as np
import sympy as s
from sympy.physics.wigner import clebsch_gordan,wigner_3j

def add(x,y):return (x[0]+y[0],x[1]+y[1])
def mul(x,y):return (x[0]*y[0]+5*x[1]*y[1],x[0]*y[1]+x[1]*y[0])
def neg(x):return (-x[0],-x[1])
Z=(F(0),F(0));ONE=(F(1),F(0));HALF=(F(1,2),F(0))

def nodes_exact():
    nodes=[]
    for i in range(4):
        for sign in (-1,1):
            v=[Z]*4;v[i]=(F(sign),F(0));nodes.append(tuple(v))
    for signs in product((-1,1),repeat=4):nodes.append(tuple((F(q,2),F(0)) for q in signs))
    base=(Z,HALF,(F(1,4),F(1,4)),(F(-1,4),F(1,4)))
    for perm in permutations(range(4)):
        if sum(perm[i]>perm[j] for i in range(4) for j in range(i+1,4))%2:continue
        v=[base[i] for i in perm];active=[i for i,x in enumerate(v) if x!=Z]
        for signs in product((-1,1),repeat=3):
            w=v.copy()
            for i,sign in zip(active,signs):
                if sign<0:w[i]=neg(w[i])
            nodes.append(tuple(w))
    assert len(nodes)==len(set(nodes))==120
    return nodes

def verify(nodes):
    st=set(nodes)
    for v in nodes:
        assert sum((mul(x,x)[0] for x in v),F(0))==1
        assert sum((mul(x,x)[1] for x in v),F(0))==0
        for i in range(4):
            w=list(v);w[i]=neg(w[i]);assert tuple(w) in st
    powers={}
    for x in {x for v in nodes for x in v}:
        seq=[ONE]
        for i in range(8):seq.append(mul(seq[-1],x))
        powers[x]=seq
    count=0
    for ms in product(range(5),repeat=4):
        if sum(ms)>4:continue
        total=Z
        for v in nodes:
            val=ONE
            for x,m in zip(v,ms):val=mul(val,powers[x][2*m])
            total=add(total,val)
        total=(total[0]/120,total[1]/120)
        expect=F(1,math.factorial(sum(ms)+1))
        for m in ms:expect*=F(math.factorial(2*m),4**m*math.factorial(m))
        assert total==(expect,F(0)),(ms,total,expect)
        count+=1
    return {'nodes':120,'exact_even_monomials_through_degree_8':count,
            'all_odd_monomials':'zero by independently verified coordinate sign closure',
            'arithmetic':'Fractions in Q(sqrt(5)); exact equalities'}

def local_functions(nodes):
    v=np.array([[float(a)+math.sqrt(5)*float(b) for a,b in point] for point in nodes])
    a,x,y,z=v.T
    u00=a+1j*z;u01=y+1j*x;u10=-y+1j*x;u11=a-1j*z
    D={0:np.ones((120,1,1),complex),1:np.array([[u00,u01],[u10,u11]]).transpose(2,0,1),
       2:np.array([[u00*u00,math.sqrt(2)*u00*u01,u01*u01],
                   [math.sqrt(2)*u00*u10,u00*u11+u01*u10,math.sqrt(2)*u01*u11],
                   [u10*u10,math.sqrt(2)*u10*u11,u11*u11]]).transpose(2,0,1)}
    lab=[];values=[]
    for J in range(3):
        j=s.Rational(J,2);ms=list(range(J,-J-1,-2))
        for k in range(J+1):
            for q in range(-k,k+1):
                f=np.zeros(120,complex)
                for row,m in enumerate(ms):
                    for col,n in enumerate(ms):
                        c=math.sqrt(J+1)*(-1)**((J-n)//2)*float(clebsch_gordan(j,j,k,s.Rational(m,2),-s.Rational(n,2),q))
                        f+=c*D[J][:,row,col]
                lab.append((J,k,q));values.append(f)
    T=np.array(values).T;G=T.conj().T@T/120
    assert np.max(abs(G-np.eye(len(lab))))<2e-15
    return v,lab,T,float(np.max(abs(G-np.eye(len(lab)))))

def apply(G,axis,C):return np.moveaxis(np.tensordot(G,C,axes=(1,axis)),0,axis)

def main():
    started=time.perf_counter();nodes=nodes_exact();exact=verify(nodes)
    v,ll,T,orth=local_functions(nodes);li={x:i for i,x in enumerate(ll)};d=len(ll)
    spec=importlib.util.spec_from_file_location('three_loop',Path(__file__).with_name('three_loop_model.py'))
    model=importlib.util.module_from_spec(spec);spec.loader.exec_module(model)
    lab,X,Y,Ws,meta=model.build(2);C=np.zeros((d,d,d,len(lab)),complex)
    for col,st in enumerate(lab):
        js=st[:3];ks=st[3:]
        for qs in product(*(range(-k,k+1) for k in ks)):
            if sum(qs):continue
            weight=float(wigner_3j(*ks,*qs))
            if weight:C[tuple(li[j,k,q] for j,k,q in zip(js,ks,qs))+(col,)]=weight
    flat=C.reshape(-1,len(lab));corth=float(np.max(abs(flat.conj().T@flat-np.eye(len(lab)))))
    u=v[:,1:];r2=np.sum(u*u,axis=1)
    def gram(f):return T.conj().T@(f[:,None]*T)/120
    R=gram(r2);Q={(i,j):gram(u[:,i]*u[:,j]) for i in range(3) for j in range(3)}
    errors=[]
    for (a,b,c),W in zip(model.PAIRS,Ws):
        image=C-2*apply(R,a,apply(R,b,C))
        for i in range(3):
            for j in range(3):image+=2*apply(Q[i,j],a,apply(Q[i,j],b,C))
        H=flat.conj().T@image.reshape(-1,len(lab))
        errors.append({'pair':[a,b],'max_matrix_difference':float(np.max(abs(H-W))),
                       'max_imaginary_part':float(np.max(abs(H.imag)))})
        assert np.max(abs(H-W))<1e-14
    result={'scope':'Factorized exact-degree SU(2)^3 product cubature, explicit D matrices and quaternion W polynomial, all 99x99 entries of each face at jmax=1',
            'exact_cubature_gate':exact,'local_Peter_Weyl_functions':d,'invariant_dimension':len(lab),
            'local_orthogonality_error':orth,'invariant_coefficient_orthogonality_error':corth,
            'face_comparisons':errors,'floating_arithmetic':'complex128; no outward rounding',
            'elapsed_seconds':time.perf_counter()-started}
    print(json.dumps(result,indent=2))

if __name__=='__main__':main()
