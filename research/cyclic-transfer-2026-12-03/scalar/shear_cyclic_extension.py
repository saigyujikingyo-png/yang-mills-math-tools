"""Post-validation extension at a low transfer eigenvalue, plus a joint time-zero/time-one row."""
from fractions import Fraction as Q
from itertools import permutations
from math import comb, prod
import json
import numpy as np

from .shear_cyclic_control import HERE, solve
from .shear_cyclic_trial_audit import contract
from .shear_k2_joint_control import distance


def qdot(x,y):
    return sum(a*b for a,b in zip(x,y))


def joint(v,order=2,fit=False):
    # Directly approximate the Dirichlet projection of P^2 v. The old J cancels.
    def g(k):
        a,b,c=v[3*k:3*k+3]
        return [[a,b],[b,c-v[19+k]]]
    n=2*order
    rhs=[v[12+i]-v[14+i] for i in range(n)]
    H=[[g(i//2+j//2)[i%2][j%2]-g(i//2+j//2+1)[i%2][j%2]
        for j in range(n)] for i in range(n)]
    j=[Q(1,64)]*2
    z=[-Q(4,10000),Q(1,10000),Q(176,10000)+j[0],-Q(70,10000)+j[1]]
    if fit:
        for k in range(n):
            assert solve([r[:k+1] for r in H[:k+1]],[Q(0)]*k+[Q(1)])[-1] > 0
        z=solve(H,rhs)
    else:
        assert order==2
    return 2*qdot(z,rhs)-qdot(z,[qdot(row,z) for row in H])-v[18]/16,z


def chain(nodes):
    # Nine positions (three copies of the three axes), each with eleven labels.
    n,unit=99,27720
    groups=[[list(range(11))]]
    for i in range(1,6):
        groups.append([[k] for k in range(i)]+[list(range(i,11))])
    singles=[[k] for k in range(5)]
    groups.append(singles+[[9,10],[5,6,7,8]])
    for j in range(5,9):
        groups.append(singles+[[9],[10]]+[[k] for k in range(5,j)]+[list(range(j,9))])
    assert len(groups)==len(nodes)==11 and nodes[7]==Q(".01155")
    projections=[]
    prev=np.full((n,n),unit//n,dtype=np.int64)
    for level in groups:
        E=np.zeros_like(prev)
        for i in range(9):
            for block in level:
                ids=[i*11+j for j in block]
                assert unit%len(ids)==0
                E[np.ix_(ids,ids)]=unit//len(ids)
        assert np.array_equal(E@prev,unit*prev) and np.array_equal(E@E,unit*E)
        projections.append(E-prev)
        prev=E
    assert np.array_equal(prev,np.eye(n,dtype=np.int64)*unit)
    assert [h.trace()//unit for h in projections]==[8]+[9]*10
    assert all(a>b>0 for a,b in zip([Q(1)]+nodes,nodes))
    chars=[]
    for perm in permutations(range(3)):
        parity=sum(perm[i]>perm[j] for i in range(3) for j in range(i+1,3))%2
        action=[11*(i-i%3+perm[i%3])+(19-j if parity and j>=9 else j)
                for i in range(9) for j in range(11)]
        assert all(np.array_equal(h[np.ix_(action,action)],h) for h in projections)
        chars.append([(int(h[np.arange(n),action].sum()),1-2*parity,
                       sum(a==i for i,a in enumerate(perm))-1) for h in projections])
    for j in range(len(nodes)):
        mult=[Q(sum(ch[j][0]*ch[j][r] for ch in chars),6*unit) for r in (1,2)]
        assert mult==[3 if j==7 else 0,3]
    heat=lambda k:1+8*nodes[0]**k+9*sum(t**k for t in nodes[1:])
    purity=[heat(2*k)/heat(k)**2 for k in (8,24)]
    assert purity[0]>Q(".583473007") and purity[1]>Q(".8716718") and heat(8)-1<Q(".43")
    eps=Q(1,256)
    assert ((nodes[0]-nodes[-1])*eps)**2 < ((1-nodes[0])/n)**2*(1-eps)
    return {"states":99,"entry_floor":str((1-nodes[0])/n),"purities":list(map(float,purity))}


def data():
    with np.load(HERE/"trial.npz",allow_pickle=False) as f:
        frames=f["frames"][:,:,1]
    assert frames.shape==(72,64,23)
    samples=[[sum(map(Q.from_float,y))/64 for y in f.T] for f in frames]
    means=[sum(col)/72 for col in zip(*samples)]
    cov=[[sum((r[i]-means[i])*(r[j]-means[j]) for r in samples)/(72*71)
          for j in range(23)] for i in range(23)]
    return samples,means,cov


def report():
    spec=json.loads((HERE/"pair.json").read_text())
    x=list(map(Q,spec["nodes"]))
    g=[list(map(Q,r)) for r in spec["base_gram"]]
    mass=Q(spec["angular_mass"])
    l=Q(spec["angular_node"])
    target=list(map(Q,(".16765",".17963",".38960")))
    D=[t-sum(r[j] for r in g)-(mass if j==2 else 0) for j,t in enumerate(target)]
    assert D[0]>0 and D[0]*D[2]>D[1]**2
    small=Q(1,10**12)
    knots=[small,Q(".02"),Q(".07"),Q(".30")]
    w={z:prod(-b/(z-b) for b in knots if b!=z) for z in knots}
    assert [sum(a*z**k for z,a in w.items()) for k in range(4)]==[1,0,0,0]
    ks=spec["perturbation_nodes"]
    change=[Q(1,10**7)/prod(x[i]-x[j] for j in ks if i!=j) if i in ks else Q(0)
            for i in range(len(x))]
    nodes=x+[small,l]
    cohort,mean,cov=data()
    stats=json.loads((HERE/"trial-report.json").read_text())["rows"]
    out={}
    for name,sign in (("negative",1),("positive",-1)):
        original=[r[:5]+[r[5]+sign*a] for r,a in zip(g,change)]
        original += [[Q(0)]*6,[Q(0),Q(0),mass,Q(0),Q(0),Q(0)]]
        tab=[[val+(w.get(t,Q(0))*D[j] if j<3 else 0) for j,val in enumerate(row)]
             for t,row in zip(nodes,original)]
        for a,h,k,b,c,f in tab[:len(x)]:
            assert a>0 and a*k>h*h and (a*k-h*h)*f>k*b*b-2*h*b*c+a*c*c
        assert w[small]>0 and tab[-2][3:]==[0,0,0]
        def mom(k,j):
            return sum(t**k*r[j] for t,r in zip(nodes,tab))
        for k in range(1,4):
            for j in range(3):
                assert mom(k,j)==sum(t**k*r[j] for t,r in zip(nodes,original))
        assert all(r[3:]==p[3:] for r,p in zip(tab,original))
        v=([mom(k,j) for k in range(4) for j in range(3)] +
           [mom(k,j) for k in range(2,5) for j in (3,4)]+[mom(4,5)]+[mass*l**k for k in range(4)])
        assert v[:3]==target
        a=contract(v)
        assert a["S"]==-sign*Q(1,160000000)
        for key in ("full","cost","trial","angular"):
            assert Q(stats[key]["lower"]) < a[key] < Q(stats[key]["upper"])
        d=distance(mean,cov,v)
        # T²_23 dominates T²_22 for the same Gaussian sample. For dimension 22
        # the survival function at h is I_{71/(71+h)}(25,11).
        h=Q(-((-100*d.numerator)//d.denominator),100)
        t=71/(71+h)
        tail=sum(comb(35,j)*t**j*(1-t)**(35-j) for j in range(25,36))
        assert h>=d and tail>Q(".035")
        bb=[v[i+12]-v[i+14]-((v[i+3]+v[i+4])-(v[i+6]+v[i+7]))/64
            for i in (0,1)]
        bb[1]+=(v[20]-v[21])/64
        H=[[v[0]-v[3],v[1]-v[4]],[v[1]-v[4],v[2]-v[5]-v[19]+v[20]]]
        assert H[0][0]>0 and H[0][0]*H[1][1]>H[0][1]**2
        opt0=qdot(bb,solve(H,bb))
        central=a["S"]+a["angular"]+opt0
        opt,coefs=joint(v,fit=True)
        fixed,_=joint(v)
        assert central*a["S"]>0 and opt>=fixed>0
        out[name]={"cost":float(a["cost"]),"old_fixed_row":float(a["full"]),
                   "optimized_central_only":float(central),"fixed_four_word":float(fixed),
                   "optimal_four_word":float(opt),"best_direct_coefficients":list(map(float,coefs)),
                   "distance_23":float(d),"survival_lower_via_22":float(tail)}
    wts=[joint([Q(i==k) for i in range(23)])[0] for k in range(23)]
    sample=[qdot(row,wts) for row in cohort]
    avg=sum(sample)/72
    sd=float(sum((v-avg)**2 for v in sample)/(72*71))**.5
    return {"extension":chain(sorted(nodes,reverse=True)),
            "G0_target":list(map(str,target)),"correction_knots":{str(k):str(v) for k,v in w.items()},
            "added_gram":list(map(float,D)),"controls":out,
            "retrospective_only":{"weights":list(map(str,wts)),"mean":float(avg),"se":sd,
                                   "cold":float(sum(sample[::2])/36),"hot":float(sum(sample[1::2])/36)}}


if __name__=="__main__":
    print(json.dumps(report(),indent=2))
