"""Exact counterpair for four moment cohorts plus the new cyclic angular data, with S3 acting on states."""
from fractions import Fraction as Q
from itertools import permutations
from math import comb, prod
import json
import numpy as np

from .shear_cyclic_control import HERE, fourth
from .shear_k2_joint_control import SPECS, archive, distance, moments, row


def accepts(n,d):
    # Round up to the next hundredth, then compare the integer-parameter beta tail exactly.
    high = Q(-((-100*d.numerator)//d.denominator),100)
    assert d <= high < d+Q(1,100)
    t = (n-1)/(n-1+high)
    a = (n-12)//2
    assert 2*a+12==n
    tail = sum(comb(a+5,i)*t**i*(1-t)**(a+5-i) for i in range(a,a+6))
    assert tail>Q(35,1000)
    return {"distance_squared":float(d),"tested_upper":str(high),"survival_lower":float(tail)}


def markov(x, sign):
    n, unit = 90, 2520
    grid = 10**5
    labels = [(i,j) for i in range(9) for j in range(10)]
    # First reveal the axis and its copy. Then split five ordinary labels,
    # the signed pair, the two signs, and finally the remaining ordinary labels.
    levels = [list(range(10))]
    parts = [levels]
    for j in range(5):
        levels = levels[:-1]+[[j],list(range(j+1,10))]
        parts.append(levels)
    tail = [[j] for j in range(5)]
    parts += [tail+[[8,9],[5,6,7]], tail+[[8],[9],[5,6,7]],
              tail+[[8],[9],[5],[6,7]], [[j] for j in range(10)]]
    lam = sorted(x+[sign],reverse=True)
    assert len(parts)==len(lam)==10 and lam[7]==sign
    assert all(a>b>0 for a,b in zip([Q(1)]+lam,lam))
    q0 = np.full((n,n),unit//n,dtype=np.int64)
    q = q0
    p = grid*q0
    projectors = []
    for level,z in zip(parts,lam):
        e = np.zeros_like(q)
        for i in range(9):
            for block in level:
                ids = [10*i+j for j in block]
                assert unit%len(ids)==0
                e[np.ix_(ids,ids)] = unit//len(ids)
        diff = e-q
        assert (z*grid).denominator==1
        p += int(z*grid)*diff
        projectors.append(diff)
        q = e
    assert np.array_equal(q,unit*np.eye(n,dtype=np.int64))
    assert np.array_equal(p,p.T) and p.min()>0 and np.all(p.sum(axis=1)==unit*grid)
    assert int(p.min()) == int(grid*(1-lam[0]))*(unit//n)
    # All products of the integer matrices are bounded by 90*2520^2*10^5.
    for z,h in zip(lam,projectors):
        assert np.array_equal(h@h,unit*h)
        assert np.array_equal(p@h,int(z*grid)*unit*h)
    mult = [int(h.trace()//unit) for h in projectors]
    assert mult == [8]+[9]*9
    chars = []
    for perm in permutations(range(3)):
        parity = sum(perm[i]>perm[j] for i in range(3) for j in range(i+1,3))%2
        action = [10*(i-i%3+perm[i%3])+(17-j if parity and j>=8 else j) for i,j in labels]
        assert sorted(action)==list(range(n))
        assert np.array_equal(p[np.ix_(action,action)],p)
        chars.append([(int(h[np.arange(n),action].sum()),1-2*parity,
                       sum(a==i for i,a in enumerate(perm))-1) for h in projectors])
    copies = [[sum(ch[j][0]*ch[j][k] for ch in chars)//(6*unit)
               for k in (1,2)] for j in range(len(lam))]
    assert copies==[[3 if j==7 else 0,3] for j in range(10)]
    trace = lambda k: 1+sum(m*z**k for m,z in zip(mult,lam))
    purities = [trace(2*k)/trace(k)**2 for k in (8,24)]
    assert purities[0]>Q(".583473007") and purities[1]>Q(".8716718") and trace(8)-1<Q(".43")
    eps = Q(1,256)
    assert ((lam[0]-lam[-1])*eps)**2 < ((1-lam[0])/n)**2*(1-eps)
    return {"states":n,"entry_min":str(Q(int(p.min()),unit*grid)),"eigenvalues_desc":list(map(float,lam)),
            "multiplicity":mult,"copies_sign_standard":copies,"S8":float(trace(8)-1),
            "purities_8_24":list(map(float,purities)),"common_input_rescaling":str(eps)}


def cyclic(mass, l):
    values = [mass*l**k for k in range(5)]
    delta = (9*values[2]/8+3*values[3]/2+values[4]/2)/4096
    r = json.loads((HERE/"analysis.json").read_text())["rows"]
    for name, z in (("A0",mass),("A1",mass*l),("time",delta)):
        assert Q(r[name]["lower"]) < z < Q(r[name]["upper"])
    with np.load(HERE/"validation.npz",allow_pickle=False) as f:
        sample = f["frames"][:,:,1,:5]
    assert sample.shape == (80,64,5)
    a = [[sum(map(Q.from_float,c))/64 for c in frame.T] for frame in sample]
    m = [sum(v)/80 for v in zip(*a)]
    cov = [[sum((w[i]-m[i])*(w[j]-m[j]) for w in a)/(80*79) for j in range(5)] for i in range(5)]
    d = distance(m,cov,values)
    # For the same Gaussian sample, Hotelling T²_5 dominates T²_2 pointwise.
    tail = (79/(79+d))**39
    assert tail > Q('.035')
    return {"angular_moments":list(map(float,values)), "time_increment":float(delta),
            "five_column_distance_sq":float(d), "working_survival_lower":float(tail),
            "new_signed_pairing":str(-(values[2]-values[3])/64)}


def report():
    spec = json.loads((HERE/"pair.json").read_text())
    x = list(map(Q,spec["nodes"]))
    base = [list(map(Q,r)) for r in spec["base_gram"]]
    u = Q(spec["angular_mass"])
    l = Q(spec["angular_node"])
    knots = spec["perturbation_nodes"]
    amplitude = Q(spec["perturbation_fourth_moment"])
    d = [amplitude/prod(x[i]-x[j] for j in knots if j!=i) if i in knots else Q(0)
         for i in range(len(x))]
    assert [sum(z**k*a for z,a in zip(x,d)) for k in range(5)] == [0]*4+[Q(1,10**7)]
    batches = [archive(*s) for s in SPECS]+[(192,*fourth()[:2])]
    summaries = {}
    raw = {}
    for name,sgn in (("negative",1),("positive",-1)):
        g = [r[:5]+[r[5]+sgn*a] for r,a in zip(base,d)]
        for a,h,k,b,c,f in g:
            assert a>0 and a*k>h*h and (a*k-h*h)*f>k*b*b-2*h*b*c+a*c*c
        vec = g+[[Q(0),Q(0),u,Q(0),Q(0),Q(0)]]
        assert all(sum(r[i] for r in vec)<1 for i in (0,2,5))
        first,second = (moments(x+[l],vec,k) for k in (1,2))
        raw[name] = (first,second)
        deriv = [second[i]-second[i+2]-(second[i+4]+second[i+5]-second[i+7]-second[i+8])/64
                 for i in (0,1)]
        assert deriv == [0,0]
        j = (Q(1,64),Q(1,64))
        older = row(first,(Q(26151,131072),-Q(123747,1048576)))
        previous,current = row(first,j),row(second,j)
        assert Q("-.0000515898")<older<Q("-.0000254340")
        assert Q(".000000545349")<previous<Q(".00000758451")
        assert current == -sgn*Q(1,160000000)
        assert Q("-.00000143553")<current<Q(".00000840604")
        checks = [accepts(n,distance(mean,cov,p)) for (n,mean,cov),p in
                  zip(batches,(first,first,second,second))]
        w5 = sum(t**5*r[5] for t,r in zip(x,g))
        actual = 15*second[-1]/16-w5
        assert actual>0
        # Direct sum of the doublet and the alternating line. The ALL-THREE
        # time projection is optimal in span(PM,PR,PU), without fixing t.
        a2,a3,a4 = (u*l**k for k in (2,3,4))
        mm,mr,rr = second[4:7]
        schur = rr-a2-mr*mr/mm
        assert schur>0
        doublet = ((a2-a3)/64)**2/(2*schur)
        angular_square = (a2-a3)**2/(8192*a2)
        angular_energy = (a2-a4)/8192
        add = doublet+angular_square+angular_energy
        assert (a2-a3)/4096 == angular_square+angular_energy
        assert Q(0)<add<Q(1,160000000) and current*(current+add)>0
        summaries[name] = {"two_k1_rows":list(map(float,(older,previous))),"k2":str(current),
                           "old_Y":list(map(str,deriv)), "four_cohorts":checks,
                           "best_time_P_M_R_U":float(doublet+angular_square),
                           "angular_two_step_half":float(angular_energy),
                           "combined_increment":float(add),"after_combined":float(current+add),
                           "actual_15W4_over16_minus_W5":float(actual)}
    negative,positive = raw["negative"],raw["positive"]
    assert negative[0]==positive[0] and negative[1][:-1]==positive[1][:-1]
    assert positive[1][-1]-negative[1][-1]==-Q(2,10**7)
    return {"chain":markov(x,l),"cyclic":cyclic(u,l),"controls":summaries}


if __name__=="__main__":
    print(json.dumps(report(),indent=2))
