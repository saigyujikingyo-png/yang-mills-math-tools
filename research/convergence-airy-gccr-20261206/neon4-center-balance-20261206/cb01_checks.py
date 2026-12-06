"""Exact finite controls for CB-0/CB-1; no interacting SU(2) estimate."""
from fractions import Fraction as F
from itertools import product, combinations
from pathlib import Path
import json, math
import sympy as sp


def rank(rows):
    basis={}
    for a in rows:
        while a:
            h=a.bit_length()-1
            if h not in basis:
                basis[h]=a
                break
            a^=basis[h]
    return len(basis)


def solve_binary(rows, target, ncols):
    """Solve row equations over F2, free variables zero."""
    basis={}
    for a,b in zip(rows,target):
        while a:
            h=a.bit_length()-1
            if h not in basis:
                basis[h]=(a,b)
                break
            aa,bb=basis[h]
            a^=aa;b^=bb
        if not a:assert not b
    x=0
    for h,(a,b) in sorted(basis.items()):
        if ((a & x).bit_count() & 1)^b:x|=1<<h
    assert all(((a&x).bit_count()&1)==b for a,b in zip(rows,target))
    assert x < 1<<ncols
    return x


def cell_complex(periods):
    d=len(periods);vertices=list(product(*(range(n) for n in periods)))
    edges=[(x,i) for x in vertices for i in range(d)]
    ei={e:i for i,e in enumerate(edges)}
    def plus(x,i):
        y=list(x);y[i]=(y[i]+1)%periods[i];return tuple(y)
    faces=[];rows=[]
    for x in vertices:
        for i,j in combinations(range(d),2):
            faces.append((x,i,j))
            rows.append((1<<ei[x,i])^(1<<ei[plus(x,i),j])
                        ^(1<<ei[plus(x,j),i])^(1<<ei[x,j]))
    return vertices,edges,ei,faces,rows,plus


def twist_movement_checks():
    p2=(4,4)
    _,edges2,_,faces2,rows2,_=cell_complex(p2)
    _,edges4,_,faces4,rows4,_=cell_complex((2,2,4,4))
    target_base=(0,0)
    checks=0
    for r in product(range(4),repeat=2):
        target=[int(x==r)^int(x==target_base) for x,i,j in faces2]
        eta2=solve_binary(rows2,target,len(edges2))
        eta4=0
        for ei,(x,i) in enumerate(edges4):
            if i>=2:
                e2=(x[2:],i-2)
                if eta2>>edges2.index(e2)&1:eta4|=1<<ei
        for row,(x,i,j) in zip(rows4,faces4):
            actual=(row&eta4).bit_count()&1
            expected=(int(x[2:]==r)^int(x[2:]==target_base)) if (i,j)==(2,3) else 0
            assert actual==expected
            checks+=1
    return {"lifted_coboundary_face_checks":checks,
            "all_temporal_and_other_faces_unchanged":True,
            "representatives":16}


def rough_monopole_active_witness():
    # Contractible 3-cube with one negative trace face and five positive ones.
    local_vertices=list(product(range(2),repeat=3))
    le=[(x,i) for x in local_vertices for i in range(3) if x[i]==0]
    li={e:i for i,e in enumerate(le)}
    lf=[];mat=[];flux=[]
    def inc(x,i):
        y=list(x);y[i]+=1;return tuple(y)
    # Oriented boundary signs: F12(1)-F12(0)-F02(1)+F02(0)+F01(1)-F01(0).
    for i,j in combinations(range(3),2):
        k=next(a for a in range(3) if a not in (i,j))
        for side in (0,1):
            x=[0,0,0];x[k]=side;x=tuple(x)
            row=[0]*len(le)
            for e,s in [((x,i),1),((inc(x,i),j),1),((inc(x,j),i),-1),((x,j),-1)]:
                row[li[e]]+=s
            orientation=((-1)**k)*(2*side-1)
            f=sp.S(1) if (i,j,k,side)==(0,1,2,0) else sp.Rational(orientation,5)
            lf.append((x,i,j));mat.append(row);flux.append(f)
    A=sp.Matrix(mat);b=sp.Matrix(flux)
    solution=next(iter(sp.linsolve((A,b))))
    free=set().union(*(x.free_symbols for x in solution))
    theta=[sp.simplify(x.subs({a:0 for a in free})) for x in solution]
    assert A*sp.Matrix(theta)==b
    signs=[int(bool(sp.cos(sp.pi*f)<0)) for f in flux]
    assert sum(signs)%2==1
    # Embed away from the full 23 witness plane x0=x1=0.
    _,edges,ei,faces,rows,plus=cell_complex((4,4,4,4))
    phases={e:sp.S(0) for e in edges}
    anchor=(1,1,1,2)
    for (x,i),v in zip(le,theta):
        gx=tuple(anchor[a]+(x[a] if a<3 else 0) for a in range(4))
        phases[gx,i]=v
    def plaquette_phase(x,i,j):
        return phases[x,i]+phases[plus(x,i),j]-phases[plus(x,j),i]-phases[x,j]
    E=len(edges)
    Brow=[];t=[];z=[]
    for row,(x,i,j) in zip(rows,faces):
        if (i,j)==(2,3) and x[0]==x[1]==0:
            Brow.append(row)
            t.append(int(x[2]==3 and x[3]==3))
            phase=plaquette_phase(x,i,j)
            assert phase==0
            z.append(0)
    assert len(Brow)==16
    assert rank(Brow)==15
    assert rank([r|(a<<E) for r,a in zip(Brow,t)])==16
    # z_B=0 is compatible with m=0; m=1 is not.
    assert rank([r|(a<<E) for r,a in zip(Brow,z)])==15
    embedded_cube_signs=[]
    for (x,i,j),target in zip(lf,flux):
        gx=tuple(anchor[a]+(x[a] if a<3 else 0) for a in range(4))
        assert plaquette_phase(gx,i,j)==target
        embedded_cube_signs.append(int(bool(sp.cos(sp.pi*target)<0)))
    return {"cube_plaquette_angles_in_pi_units":[str(x) for x in flux],
            "cube_sign_bits":embedded_cube_signs,
            "cube_monopole_bit":sum(embedded_cube_signs)%2,
            "active_detecting_plane_faces":16,
            "active_D_rank":15,"augmented_rank":16,
            "reference_support_compatible_m":0,
            "global_sign_cochain_closed":False,
            "nonzero_cube_link_angles_in_pi_units":[
                {"vertex":list(x),"direction":i,"angle":str(v)}
                for (x,i),v in zip(le,theta) if v!=0]}


def container_control():
    # Exact Z2 finite control on a 4x2 torus, two width-2 containers.
    _,edges,ei,faces,rows,_=cell_complex((4,2))
    E=len(edges);Fnum=len(faces)
    groups=[[i for i,(x,_,__) in enumerate(faces) if x[0]//2==r] for r in range(2)]
    boundary=[i for i,(x,d) in enumerate(edges) if d==1 and x[0] in (0,2)]
    interiors=[]
    for r in range(2):
        touched=set(j for i in groups[r] for j in range(E) if rows[i]>>j&1)
        interiors.append(sorted(touched-set(boundary)))
    assert not set(interiors[0])&set(interiors[1])
    assert set(boundary)|set(interiors[0])|set(interiors[1])==set(range(E))
    q=[2+(i%2) for i in range(Fnum)]
    denominator=math.prod(q)
    twist_faces=[groups[r][0] for r in range(2)]
    def weight(x,inds,m,tface):
        ans=1
        for i in inds:
            bit=((rows[i]&x).bit_count()&1)^(int(i==tface)&m)
            if bit==0:ans*=q[i]**2
        return ans
    direct={}
    for ms in product(range(2),repeat=2):
        total=0
        for x in range(1<<E):
            total+=math.prod(weight(x,groups[r],ms[r],twist_faces[r]) for r in range(2))
        direct[ms]=F(total,(1<<E)*denominator)
    assert direct[0,0]==direct[1,1]
    assert direct[0,1]==direct[1,0]
    factored={ms:F(0) for ms in product(range(2),repeat=2)}
    Qnorm=F(0);product_numerator=F(0);single_ratio_examples=[]
    marginal_numerators=[F(0),F(0)];negative_weight=F(0)
    for b in range(1<<len(boundary)):
        xb=sum((1<<e) for a,e in enumerate(boundary) if b>>a&1)
        local=[]
        for r in range(2):
            values=[]
            den=(1<<len(interiors[r]))*math.prod(q[i] for i in groups[r])
            for m in (0,1):
                total=0
                for y in range(1<<len(interiors[r])):
                    x=xb|sum((1<<e) for a,e in enumerate(interiors[r]) if y>>a&1)
                    total+=weight(x,groups[r],m,twist_faces[r])
                values.append(F(total,den))
            local.append(values)
        for ms in factored:factored[ms]+=math.prod(local[r][ms[r]] for r in range(2))/(1<<len(boundary))
        qw=math.prod(v[0]+v[1] for v in local)/(1<<len(boundary))
        Qnorm+=qw
        for r in range(2):
            marginal_numerators[r]+=qw*(local[r][0]-local[r][1])/(local[r][0]+local[r][1])
        if local[0][0]<local[0][1]:negative_weight+=qw
        product_numerator+=math.prod(v[0]-v[1] for v in local)/(1<<len(boundary))
        single_ratio_examples.append([str((v[0]-v[1])/(v[0]+v[1])) for v in local])
    assert factored==direct
    bglobal=(direct[0,0]-direct[1,0])/(direct[0,0]+direct[1,0])
    assert product_numerator/Qnorm==bglobal
    assert marginal_numerators==[F(0),F(0)]
    assert negative_weight/Qnorm==F(1,2)
    # Full skeleton: each plaquette is one container, b_p=sign(U_p)*tanh(beta_p).
    singleface_b=math.prod(F(a*a-1,a*a+1) for a in q)
    assert singleface_b==bglobal
    return {"group":"Z2 exact finite control, not SU2 Monte Carlo",
            "geometry":[4,2],"total_links":E,"boundary_links":len(boundary),
            "interior_links":[len(x) for x in interiors],
            "direct_global_configurations_per_twist":1<<E,
            "twist_assignments":4,"boundary_assignments":1<<len(boundary),
            "parity_equivalent_partition_functions":{str(k):str(v) for k,v in direct.items()},
            "two_container_identity_b":str(bglobal),
            "single_plaquette_container_identity_b":str(singleface_b),
            "individual_signed_means":[str(x/Qnorm) for x in marginal_numerators],
            "probability_both_local_biases_negative":str(negative_weight/Qnorm),
            "local_ratio_values":sorted(set(tuple(x) for x in single_ratio_examples))}


def correlated_means_countercontrol():
    n=16;c=F(99,100)
    mean=c/2
    true_product=c**n/2
    claimed=F(1,2)**n
    assert mean<=F(1,2) and true_product>claimed
    return {"containers":n,"common_latent_probability":"1/2",
            "b_each_when_latent_zero":"0","b_each_when_latent_one":str(c),
            "each_absolute_mean":str(mean),
            "actual_product_mean":str(true_product),
            "invalid_product_of_half_bounds":str(claimed),
            "all_local_partition_factors_strictly_positive":True}


def main():
    if not __debug__:raise RuntimeError("Run without -O")
    out={"scope":"Exact algebra/topology and finite Z2 container controls; no SU2 interacting probability estimate",
         "twist_movement":twist_movement_checks(),
         "rough_q_with_active_detection":rough_monopole_active_witness(),
         "container_control":container_control(),
         "correlated_mean_countercontrol":correlated_means_countercontrol()}
    print(json.dumps(out,indent=2,ensure_ascii=False))


if __name__=="__main__":main()
