"""Directed rational enclosures of true Wilson moments on the periodic 2^3 cube."""
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from math import comb, factorial


def exp_bounds(x, terms=80):
    assert 0 <= x < terms + 2
    term = total = F(1)
    for k in range(1, terms+1):
        term *= x/k
        total += term
    return total, total + term*x/(terms+1)/(1-x/(terms+2))


def bessel_i(order, x, terms=13):
    term = total = (x/2)**order/factorial(order)
    for j in range(1, terms+1):
        term *= x*x/(4*j*(j+order))
        total += term
    ratio = x*x/(4*(terms+1)*(terms+1+order))
    return total, total + term*ratio/(1-ratio)


def bounds(lo, hi, digits=72):
    assert lo <= hi
    scale = 10**digits
    return F((lo*scale).__floor__(),scale), F((hi*scale).__ceil__(),scale)


def display(interval, digits=18):
    def fixed(q):
        n = int(q*10**digits)
        a,b = divmod(abs(n),10**digits)
        return ("-" if n < 0 else "")+f"{a}.{b:0{digits}d}"
    return [fixed(q) for q in bounds(*interval,digits)]


def times(x,y):
    vals = [a*b for a in x for b in y]
    return bounds(min(vals),max(vals))


def cube_faces():
    faces = []
    for site in range(8):
        for i,j in combinations(range(3),2):
            right, up = site ^ (1<<i), site ^ (1<<j)
            faces.append(((3*site+i,1),(3*right+j,1),(3*up+i,-1),(3*site+j,-1)))
    return faces


def surface_integral(loops):
    # Integrate two matrix entries on each of the eight links of a sheet.
    groups = list(range(4*len(loops)))
    def union(i,j):
        a,b = groups[i],groups[j]
        groups[:] = [a if x == b else x for x in groups]
    entries = {}
    for h,loop in enumerate(loops):
        for k,(link,sign) in enumerate(loop):
            i,j = 4*h+k,4*h+(k+1)%4
            entries.setdefault(link,[]).append((sign,(i,j) if sign==1 else (j,i)))
    for pair in entries.values():
        assert sorted(v[0] for v in pair) == [-1,1]
        for a,b in zip(pair[0][1],pair[1][1]):
            union(a,b)
    return F(2)**(len(set(groups))-len(entries)-len(loops))


def haar_moments():
    faces = cube_faces()
    masks = [sum(1<<link for link,_ in face) for face in faces]
    assert len(set(masks))==24 and all(m.bit_count()==4 for m in masks)
    closed = []
    for i,j,k,l in combinations(range(24),4):
        if masks[i]^masks[j]^masks[k]^masks[l] == 0:
            closed.append(surface_integral([faces[a] for a in (i,j,k,l)]))
    assert closed == [F(1,256)]*6
    flip = {3*x+i for x in range(8) for i in range(3) if (x & ((1<<i)-1)).bit_count()%2}
    assert all(sum(link in flip for link,_ in face)%2 for face in faces)
    second = F(len(faces),4)
    fourth = F(len(faces),8) + F(6*comb(24,2),16) + 24*sum(closed)
    assert (second,fourth)==(6,F(1713,16))
    return second,fourth


def first_charge_shell():
    # Enumerate all assignments of at most three fundamental label units.
    # A vertex needs even total degree and no spin larger than all others together.
    windings = [0]*8
    for degree in range(1,4):
        for edges in combinations_with_replacement(range(24),degree):
            vertex = [[] for _ in range(8)]
            flux = 0
            for edge in set(edges):
                n = edges.count(edge)
                site,axis = divmod(edge,3)
                vertex[site].append(n)
                vertex[site^(1<<axis)].append(n)
                if n%2 and site & (1<<axis):
                    flux ^= 1<<axis
            if all(not v or (sum(v)%2==0 and 2*max(v)<=sum(v)) for v in vertex):
                assert degree==2 and len(set(edges))==2
                windings[flux] += 1
    assert windings == [0,4,4,0,4,0,0,0]
    return windings


def magnetic_mean(beta, second, fourth):
    x = 24*beta
    low,high = exp_bounds(x)
    a2 = 1+second*beta**2/2
    return bounds(a2+fourth*beta**4/24,
                  a2+fourth*((high+1/low)/2-1-x*x/2)/24**4)


def zero():
    return [[(F(0),F(0)) for _ in range(3)] for _ in range(3)]


def raw_cube():
    beta = F(1,8)
    second,fourth = haar_moments()
    a = magnetic_mean(beta,second,fourth)
    a2 = magnetic_mean(2*beta,second,fourth)
    x = 24*beta
    _,ehi = exp_bounds(x)
    sinh_hi = (ehi-1/ehi)/2
    off = bounds((second*beta+fourth*beta**3/6)/12,
                 (second*beta+fourth*(sinh_hi-x)/24**3)/12)
    b1,b2 = bessel_i(1,beta),bessel_i(2,beta)
    c = bounds(b2[0]/b1[1],b2[1]/b1[0])
    c2,c4 = times(c,c),times(times(c,c),times(c,c))
    d = beta/4
    gamma = bounds(F(0),ehi*d*d)[1]
    assert gamma < a[0]/2
    a_block = zero()
    a_block[0][0] = a
    a_block[0][1] = a_block[1][0] = times(c2,off)
    diag_mag = (F(1),1+4*(a[1]-1))
    a_block[1][1],a_block[2][2] = times(c4,diag_mag),times(c2,diag_mag)
    eps_square = d*d*(a2[1]-2*a[0]+1)
    shell = first_charge_shell()
    gamma4 = bounds(F(0),ehi*d**4)[1]
    magnetic_variance = a2[1]-2*a[0]+1
    neutral_eps = d**4*magnetic_variance
    weights = (F(1),2*c2[1],2*c[1])
    returns = [zero(),a_block]
    # Each of the other 23 orthonormal faces is in the high complement of this probe.
    floor = 23*a_block[1][0][0]**2
    for length in range(2,14):
        u = zero()
        for i,j in product(range(3),repeat=2):
            if (i==2)!=(j==2):
                continue
            charge_bound, tail = (gamma,eps_square) if i==2 else (gamma4,neutral_eps)
            radius = tail*weights[i]*weights[j]*charge_bound**(length-2)
            u[i][j] = bounds(0 if i==j else -radius,radius)
        if length==2:
            u[0][0] = bounds(floor,u[0][0][1])
        returns.append(u)
    identity = zero()
    for i in range(3):
        identity[i][i] = (F(1),F(1))
    mats = [identity]
    for n in range(1,14):
        table = zero()
        for i,j in product(range(3),repeat=2):
            parts = [times(returns[r][i][k],mats[n-r][k][j])
                     for r in range(1,n+1) for k in range(3)]
            table[i][j] = bounds(sum(p[0] for p in parts),sum(p[1] for p in parts))
        for i,j in combinations(range(3),2):
            v,w = table[i][j],table[j][i]
            table[i][j] = table[j][i] = bounds(max(v[0],w[0]),min(v[1],w[1]))
        for i in range(3):
            lo,hi = table[i][i]
            table[i][i] = bounds(max(lo,a_block[i][i][0]**n),hi)
        lo,hi = table[2][2]
        table[2][2] = bounds(lo,min(hi,a_block[2][2][1]*gamma**(n-1)))
        mats.append(table)
    top_hi = a[1]+neutral_eps/(a[0]-gamma4)
    # The other four sectors and the neutral second eigenvalue are all below the digon.
    assert gamma4 < c2[0]
    odd_low_upper = c2[1]*(1+16*(a[1]-1))
    odd_tail_square = 16*c2[1]*d**4*magnetic_variance
    odd_hi = odd_low_upper + odd_tail_square/(c2[0]-gamma4)
    second_ratio = bounds(c2[0]/top_hi, min(gamma,odd_hi)/a[0])
    neutral_low = c4[0]*(a[0]-off[1]**2)/(a[1]+a_block[1][1][1])
    neutral_ratio = bounds(neutral_low/top_hi,gamma4/a[0])
    assert 0 < neutral_ratio[0] < neutral_ratio[1] < second_ratio[0]
    assert 0 < second_ratio[0] < second_ratio[1] < F(17,10000)
    assert mats[13][0][1][0]>0 and mats[13][2][2][0]>0
    return {
        "isotropic_beta":"1/8","sites":8,"links":24,"plaquettes":24,
        "Haar_sigma_2":"6","Haar_sigma_4":"1713/16",
        "kinetic_fundamental":display(c),"Haar_magnetic_mean":display(a),
        "vacuum_eigenvalue":display((a[0],top_hi)),
        "second_to_vacuum":display(second_ratio),
        "neutral_second_to_vacuum":display(neutral_ratio),
        "degree_1_to_3_nonconstant_charge_counts":shell,
        "first_excitation_multiplicity_at_least":3,
        "first_return_00_floor":display((floor,floor)),"pencil_b":display((gamma,gamma)),
        "raw_charge_columns":["1","trace of xy plaquette","trace of x winding digon"],
        "raw_matrices":[[[display(pair,64) for pair in row] for row in table] for table in mats],
    }
