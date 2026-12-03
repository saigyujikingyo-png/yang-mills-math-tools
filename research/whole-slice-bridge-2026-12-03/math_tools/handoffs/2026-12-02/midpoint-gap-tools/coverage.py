"""Exact finite-direction and scale checks for a physical Wilson bridge."""
import argparse
from fractions import Fraction as F
import json
from math import comb, prod
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/"model-methods-round2"))
from tool import gram, rational


def dot(x, y):
    return sum(a*b for a,b in zip(x,y,strict=True))


def matvec(matrix, vector):
    return [dot(row,vector) for row in matrix]


def inertia(matrix):
    return gram([[str(x) for x in row] for row in matrix])


def projected_row(data):
    """One fixed, nonzero direction in a common source basis."""
    role = data["matrix_role"]
    if role not in ("exact","lower","upper"):
        raise ValueError("matrix_role must be exact, lower, or upper")
    G,D = [[[rational(x) for x in row] for row in data[k]] for k in ("source_gram","bridge")]
    w = [rational(x) for x in data["direction"]]
    kappa = rational(data["kappa"])
    n = len(w)
    if not 0 < kappa <= 1 or n < 1 or len(D) != n or len(G) != n:
        raise ValueError("use matching dimensions and 0 < kappa <= 1")
    if any(len(row)!=n for row in G+D):
        raise ValueError("both matrices must be square")
    if any(D[i][j]!=D[j][i] for i in range(n) for j in range(i)):
        raise ValueError("bridge matrix must be symmetric")
    gram_result = inertia(G)
    if gram_result["negative_witness"]:
        raise ValueError("source Gram is indefinite")
    gw = matvec(G,w)
    mass = dot(w,gw)
    if mass <= 0:
        raise ValueError("the declared direction must have positive norm")
    # col[j] is e_j - <w,e_j> w / ||w||^2 in the original basis.
    col = [[F(i==j)-gw[j]*w[i]/mass for i in range(n)] for j in range(n)]
    diff = [[D[i][j]-kappa*G[i][j] for j in range(n)] for i in range(n)]
    image = [matvec(diff,g) for g in col]
    check = inertia([[dot(c,u) for u in image] for c in col])
    witness = check["negative_witness"]
    if witness:
        a = list(map(F,witness["v"]))
        original = [dot(a,row) for row in zip(*col)]
        assert dot(original,gw)==0 and dot(original,matvec(diff,original))==F(witness["q"])<0
        result = "finite coverage disproved" if role in ("exact","upper") else "chosen lower certificate fails"
        example = {"source_coefficients":original,"residual":F(witness["q"])}
    else:
        result = "finite coverage certified" if role in ("exact","lower") else "upper bound inconclusive"
        example = None
    return {"interpretation":result,"projected_inertia":check["inertia"],
            "operative_source_rank":gram_result["inertia"][0]-1,"witness":example}


def wilson_boxes():
    base = HERE.parent
    first = json.loads((base/"wilson-return-review/return-box.json").read_text())["moments"]
    second = json.loads((base/"joint515-volume/volume.json").read_text())["large_vacuum"]["moments"]
    out = {}
    for side,upper,third in ((4,first[1]["exact"][1],first[2]["exact"][1]),
                             (6,second[1][1],second[2][1])):
        c2 = F(upper)
        s = (1-c2)/(1+c2)
        out[str(side)] = {"two_step_upper":c2,"rank_one_floor_lower":s,"floor_decimal":float(s),
                          "micro_form_separate_floor":1-F(third)}
    return out


def gaussian_example():
    # Stationary Gaussian bridge with both time endpoints and w.X observed.
    p = (F(1,2),F(3,4))
    A = [(1-x*x)/(1+x*x) for x in p]
    w = [1-x*x for x in p]
    aw = [a*wj for a,wj in zip(A,w)]
    D = [[F(i==j)*A[i]-aw[i]*aw[j]/dot(aw,w) for j in range(2)] for i in range(2)]
    assert matvec(D,w) == [0,0]
    kappa = prod(A)*dot(w,w)/dot(aw,w)
    s = dot(w,w)/sum(1-x**4 for x in p)
    packet = {"kappa":str(kappa),"matrix_role":"exact","source_gram":[[1,0],[0,1]],
              "direction":list(map(str,w)),"bridge":[list(map(str,row)) for row in D]}
    assert projected_row(packet)["interpretation"] == "finite coverage certified"
    too_strong = dict(packet,kappa=str(kappa+F(1,100)))
    negative = projected_row(too_strong)
    assert negative["interpretation"] == "finite coverage disproved"
    assert projected_row(dict(too_strong,matrix_role="lower"))["interpretation"] == "chosen lower certificate fails"
    return {"packet":packet,"orthogonal_floor":kappa,"paid_direction_floor":s,
            "source_edge_loss_lower":s*kappa,"actual_edge_loss":min(A),
            "negative_exact_row":negative}


def slow_moment(power):
    return sum(F(63*(-1)**j*comb(power,j),2**(6+j)-1) for j in range(power+1))


def matched_model():
    points = [F(j,1000) for j in (10,18,34,42)]
    eps = F(1,10**40)
    weights = []
    for x in points:
        poly = [F(1)]
        denom = 1
        for y in points:
            if x==y:
                continue
            poly = [a-y*b for a,b in zip([0]+poly,poly+[0])]
            denom *= x-y
        weights.append(F(1,4)-eps*sum(c*slow_moment(j) for j,c in enumerate(poly))/denom)
    assert min(weights)>0 and sum(weights)+eps==1
    moments = []
    for j in range(4):
        m = sum(x**j for x in points)/4
        assert m==sum(w*x**j for x,w in zip(points,weights))+eps*slow_moment(j)
        moments.append(m)
    truncation = 20
    atoms = list(zip(points,weights))+[(1-F(1,2**k),eps*F(63,64**k)) for k in range(1,truncation+1)]
    tail = eps/64**truncation
    assert sum(w for _,w in atoms)+tail==1
    return atoms,tail,moments,points,weights,eps


def archive_blind_score(points,weights,eps):
    base=HERE.parent
    seam=json.loads((base/"signed-shift-audit/seam.json").read_text(),parse_float=F)
    rect=dict(zip(seam["labels"],seam["same_data_two_sided_endpoints"],strict=True))
    pad=seam["thermal_to_vacuum_max_error_on_purity_event"]
    extended=json.loads((HERE/"long-circle.json").read_text(),parse_float=F)["vacuum_rectangle"]
    def vacuum(k):
        lo,hi=rect[k]
        return lo-pad,hi+pad
    w0=F(11,200)
    j0=F(63,125)
    cost=F(483,50)
    cases={}
    for name,masses,added in (("gapped",[F(1,4)]*4,0),("gapless",weights,eps)):
        def c(k):
            return sum(w*p**k for w,p in zip(masses,points))+added*slow_moment(k)
        scale=j0/(w0*(1-c(2)))
        observed={"B":cost}
        for j in range(0,11,2):
            observed[f"W{j}"]=w0*c(j)
        for j in range(8):
            observed[f"J{j}"]=scale*w0*(c(j)-c(j+2))
        for key,value in observed.items():
            assert rect[key][0]<value<rect[key][1]
        k0,cross_cost,cost2=F(-23,1000),F(-64,125),F(143,1000)
        scale2=k0/(w0*(1-c(2)))
        for j in (1,3,5,7):
            observed[f"W{j}"]=w0*c(j)
        for j in range(8):
            observed[f"K{j}"]=scale2*w0*(c(j)-c(j+2))
        observed.update(B12=cross_cost,B22=cost2)
        for key,value in observed.items():
            assert extended[key][0]<value<extended[key][1],key
        energy=w0*(1-c(4))
        extra_cost=cost-scale**2*energy
        extra12=cross_cost-scale*scale2*energy
        extra22=cost2-scale2**2*energy
        determinant=extra_cost*extra22-extra12**2
        assert min(extra_cost,determinant)>0
        small=json.loads((base/"wilson-return-review/return-box.json").read_text())["moments"]
        large=json.loads((base/"joint515-volume/volume.json").read_text())["large_vacuum"]["moments"]
        for j in (1,2,3):
            for row in (small[j-1]["exact"],large[j-1]):
                assert F(row[0])<c(j)<F(row[1])
        cases[name]={"original_rectangle_entries":len(rect),"new_rectangle_entries":len(observed),
                     "model_J1":float(observed["J1"]),"model_K1":float(observed["K1"]),
                     "nuisance_cost_first_pivot":float(extra_cost),"nuisance_cost_determinant":float(determinant),
                     "both_scores_on_projected_sources":"0 exactly"}
    j0_lo=vacuum("J0")[0]
    j2_hi=vacuum("J2")[1]
    assert j0_lo>j2_hi
    explained=(j0_lo-j2_hi)**2/(vacuum("B")[1]*vacuum("W0")[1])
    j1_lo=vacuum("J1")[0]
    j5=vacuum("J5")
    assert j1_lo>0 and j5[0]<0<j5[1]
    return {"224_layer_joint_working_coverage":str(F(935,1000)),
            "stored_input_hash":seam["input_sha256"],
            "old_score_fraction_on_paid_direction_lower":F((explained*10**9).__floor__(),10**9),
            "plain_order_0_lower":float(j1_lo**2/(vacuum("B")[1]*vacuum("W2")[1])),
            "plain_order_1_lower":0,"controls":cases}


def gapless_ray(n, atoms, tail):
    # Conditional covariance of the *actual* two-endpoint Gaussian bridge is A.
    powers = [x**(4*n+1) for x,_ in atoms]
    filt = [1-x*x for x,_ in atoms]
    mass = sum(w*y*y for (_,w),y in zip(atoms,filt))
    cross = sum(w*y*v for (_,w),y,v in zip(atoms,filt,powers))
    blo,bhi = cross/(mass+tail),(cross+tail)/mass
    den_lo=num_lo=F(0)
    den_hi=num_hi=tail*(1+bhi)**2
    for (x,w),v,m in zip(atoms,powers,filt):
        l,r=v-bhi*m,v-blo*m
        lo = 0 if l<=0<=r else min(l*l,r*r)
        hi = max(l*l,r*r)
        a = (1-x*x)/(1+x*x)
        den_lo+=w*lo
        den_hi+=w*hi
        num_lo+=w*a*lo
        num_hi+=w*a*hi
    assert den_lo>0
    l,r=num_lo/den_hi,num_hi/den_lo
    unit=10**9
    return {"n":n,"lower":F((l*unit).__floor__(),unit),"upper":F(-(-r*unit).__floor__(),unit)}


def scale_check():
    # Dirichlet path forms, with diagonal 1/2 and off-diagonal -1/4.
    cases=[]
    for n in (1,2,4,8,16,32):
        # LDL pivots of the N-site block and then its boundary inverse entry.
        pivot=F(1,2)
        for _ in range(1,n):
            pivot=F(1,2)-F(1,16)/pivot
        angle=F(1,4)/pivot
        assert angle==F(n,n+1)
        cases.append({"block_size":n,"relative_cross":angle,"constant_rayleigh":F(1,2*n)})
    return {"critical_path":cases,"diagonally_dominant_path_floor":F(1,4),
            "dominant_path_adjacent_relative_cross_lower":F(1,4)}


def report():
    atoms,tail,moments,points,weights,eps = matched_model()
    readings=[gapless_ray(n,atoms,tail) for n in (0,1,2,3,4,6,8,16,32,64,128)]
    assert readings[0]["lower"]>F(99,100) and readings[-1]["upper"]<F(1,50)
    return {"box_calibration":wilson_boxes(),"positive_example":gaussian_example(),
            "matched_moments_0_to_3":moments,"gapped_comparison_uniform_floor":(1-max(points)**2)/(1+max(points)**2),
            "fifteen_column_screen":archive_blind_score(points,weights,eps),
            "gapless_projected_bridge":readings,"scale_checks":scale_check()}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--row",type=Path,help="exact rational finite matrix input")
    args=parser.parse_args()
    result=projected_row(json.loads(args.row.read_text())) if args.row else report()
    print(json.dumps(result,indent=2,default=str))
