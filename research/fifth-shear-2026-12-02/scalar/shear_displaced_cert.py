"""Exact spatial support and one-link variance bounds for the isotropic shear measurements."""
from collections import Counter, defaultdict, deque
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import ceil, prod

from columns.certificate import bessel, exp_upper
from .shear_spatial_cancel import exterior_geometry, geometry
from .wilson_shear_force_range import face_edges


PERIODS = (12, 4, 4, 4)
SITES = tuple(product(range(4),repeat=3))
ZERO = (0,0,0)
AXES = tuple(tuple(int(i==j) for i in range(3)) for j in range(3))


def offset(x, y, sign=1):
    return tuple((u+sign*v)%4 for u,v in zip(x,y))


def source_separations(lags):
    adjacent = defaultdict(set)
    support = set()
    for s in product(*(range(n) for n in PERIODS)):
        for i,j in combinations(range(4),2):
            edges = face_edges(s,i,j,1,PERIODS)
            for edge in edges:
                adjacent[edge].update(edges)
            if s==(0,*ZERO) or (s==(1,*ZERO) and i>0):
                support.update(edges)
    dist = dict.fromkeys(support,0)
    todo = deque(support)
    while todo:
        e = todo.popleft()
        for candidate in adjacent[e]:
            if candidate not in dist:
                dist[candidate] = dist[e]+1
                todo.append(candidate)
    assert len(support)==22 and len(dist)==3072
    sep = {}
    for t in lags:
        for w in SITES:
            sep[t,w] = min(dist[tuple((u+d)%n for u,d,n in zip(site,(t,*w),PERIODS)),axis]
                           for site,axis in support)
    return sep


def odd_placements():
    sep=source_separations((2,3,4,6,8,9,10))
    allowed = {}
    selected,_ = geometry()
    for z in SITES:
        radius = (sep[6,z]-2)//2
        def outside(t,w):
            return min(sep[t,w],sep[(t-6)%12,offset(w,z,-1)])>radius
        if z in selected:
            w = selected[z]
            assert outside(3,w) and outside(3,offset(w,z))
        sites = [w for w in SITES if outside(2,w) and outside(4,w)]
        if sites:
            allowed[z] = sites
    return allowed


def fifth_single_block():
    # w=0. The near insertion at t=1 overlaps the left block alone, and t=5 is exterior.
    sep=source_separations((1,5,6,7,11))
    groups=defaultdict(list)
    for z in SITES:
        r=(sep[6,z]-2)//2
        back=offset(ZERO,z,-1)
        if sep[1,ZERO]<=r and min(sep[7,back],sep[5,ZERO],sep[11,back])>r:
            groups[r].append(z)
    return dict(sorted(groups.items()))


def crossed_fifth():
    sep=source_separations((1,5,6,7,11))
    results={}
    for z in SITES:
        radius=(sep[6,z]-2)//2
        distances=(sep[5,ZERO],sep[11,offset(ZERO,z,-1)],sep[1,z],sep[7,ZERO])
        if min(distances)>radius:
            results[z]=(radius,distances)
    z=(2,2,2)
    assert results=={z:(3,(4,4,4,4))}
    even=exterior_geometry()[z]
    assert set(even)=={(1,1,1),(3,3,3)} and z not in odd_placements()
    assert all(offset(u,z,-1)==offset(ZERO,u,-1) for u in even)
    return {"z":list(z),"radius":3,"support_distances":list(results[z][1]),"third_sheet":even,
            "second_fourth_sheet":0,"orthogonal_to_existing_spaces":True}


def covariance_floor():
    # A radial grid covers every possible norm of the six Wilson staples.
    step = F(1,32)
    highest = 6*F("2.299188")
    grid_minimum = F(1,4)
    for j in range(1,ceil(highest/step)+1):
        r = j*step
        i1_lo,i1_hi = bessel(1,r)
        i2_lo,i2_hi = bessel(2,r)
        lo,hi = i2_lo/i1_hi,i2_hi/i1_lo
        grid_minimum = min(grid_minimum,lo/r,1-3*hi/r-hi**2)
    # Nearest grid point is within step/2, so the density ratio is at least exp(-step).
    eigenvalue = grid_minimum/exp_upper(step)
    assert eigenvalue>F(73,10000)
    return F(73,10000)


def centre_plaquette_signs(tip, axis, x):
    # Only this spatial link is -1. All electric conditional means on S -> S agree.
    read = []
    for i in range(3):
        j,k = (i+1)%3,(i+2)%3
        boundary = {(x,j),(offset(x,AXES[j]),k),(offset(x,AXES[k]),j),(x,k)}
        read.append(-1 if (tip,axis) in boundary else 1)
    return read


def invisible_to_four_steps():
    """Independent spatial sites with exact positive spin transfers on a 12-step circle."""
    xs = tuple(map(F,("1/200","1/40","1/10","3/20","2/5","14/25")))
    def kernel(x,t):
        return (x**t+x**(12-t))/(x+x**11)
    # Signed maximal minors annihilate all five measured time rows.
    def minor_without(j):
        nodes = xs[:j]+xs[j+1:]
        total = F(0)
        for order in permutations(range(5)):
            inversions = sum(a>b for i,a in enumerate(order) for b in order[i+1:])
            total += (-1)**inversions*prod(kernel(nodes[i],k) for k,i in enumerate(order))
        return (-1)**j*total
    signed = [minor_without(i) for i in range(len(xs))]
    if signed[-1]<0:
        signed = [-v for v in signed]
    assert all(sum(v*kernel(x,t) for v,x in zip(signed,xs))==0 for t in range(5))
    rows = []
    for sign in (-1,1):
        weights = [max(F(0),sign*v) for v in signed]
        weights = [3*w/(4*sum(weights)) for w in weights]+[F(1,4)]
        nodes = (*xs,F(1,1000))
        assert sum(weights)==1
        values = [sum(w*kernel(x,t) for w,x in zip(weights,nodes)) for t in range(7)]
        weight = sum(w for w,x in zip(weights,nodes) if x>=F(5,9))
        rows.append((weight,values))
    (slow0,data0),(slow1,data1) = rows
    eta = kernel(F(5,9),6)/64
    assert data0[:5]==data1[:5] and data0[5]!=data1[5]
    assert slow0==0 and slow1>F(1,64) and data0[6]<eta<data1[6]
    cross5 = 2*(data1[5]-data0[5])/100
    assert cross5>F(8243,10**9)
    return {"common_lags":list(range(5)),"slow_weight":list(map(float,(slow0,slow1))),
            "crossed_fifth_score_difference_at_1_over_100":float(cross5),
            "H6_over_W1":list(map(float,(data0[6]-eta,data1[6]-eta))),
            "W5_over_W1":list(map(float,(data0[5],data1[5])))}


def exact_checks():
    variance = covariance_floor()
    selected,_ = geometry()
    counts = Counter()
    witnesses = {}
    for z in selected:
        remote = {z,*(offset(z,u) for u in AXES)}
        tips = [u for u in AXES if u not in remote]
        assert all(sum(min(v,4-v) for v in offset(u,w,-1))==2
                   for u,w in combinations(tips,2))
        counts[len(tips)] += 1
        for x,i in product(SITES,range(3)):
            delta = [a-b for a,b in zip(centre_plaquette_signs(x,i,ZERO),
                                        centre_plaquette_signs(x,i,z))]
            if max(delta)>min(delta):
                witnesses[z] = (x,i)
                break
    assert len(witnesses)==len(selected)==57 and counts=={2:9,3:48}
    # Each raw electric-minus-magnetic component lies in [-2,2]. The convex squared
    # norm of the traceless difference takes its maximum on a vertex of [-4,4]^3.
    gram_ceiling=max(sum((x-F(sum(v),3))**2 for x in v)/6 for v in product((-4,4),repeat=3))
    assert gram_ceiling==F(64,9)
    odd = odd_placements()
    assert odd==exterior_geometry(odd_times=(2,4))
    fifth=exterior_geometry(odd_times=(1,5))
    assert len(fifth)==22 and sum(map(len,fifth.values()))==198
    assert all(w!=ZERO and w!=z for z,sites in fifth.items() for w in sites)
    single=fifth_single_block()
    return {"nonzero_selected":len(selected), "at_origin":sum(w==ZERO for w in selected.values()),
            "single_time_link_variance_floor":str(variance),
            "strict_equal_time_floor_all_57":str(2*variance/9), "private_tip_counts":dict(counts),
            "nonzero_conditioned_difference_witnesses":len(witnesses),
            "equal_time_upper_all_57":str(gram_ceiling),
            "gain_from_12_squared_cross_terms":str(1/(4*gram_ceiling)),
            "odd_displacements_including_zero":len(odd), "odd_placements":sum(map(len,odd.values())),
            "odd_placements_histogram":dict(sorted(Counter(map(len,odd.values())).items())),
            "fifth_exterior":{"displacements":len(fifth),"positions":sum(map(len,fifth.values())),
                              "same_site_endpoints":0},
            "fifth_same_site_single_block_by_radius":{r:sites for r,sites in single.items()},
            "crossed_fifth":crossed_fifth(),
            "same_spatial_readouts_control":invisible_to_four_steps()}


if __name__=="__main__":
    import json
    print(json.dumps(exact_checks(),indent=2))
