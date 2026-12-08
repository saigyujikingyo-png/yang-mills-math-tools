"""Finite AT controls: exact geometry/Fraction identities and floating Haar diagnostics.

This checker does not certify reflection positivity or sample the Wilson Gibbs law.
"""
from fractions import Fraction as F
from itertools import product, combinations
from collections import Counter
import math, json
import numpy as np
from scipy.integrate import quad
from scipy.special import ive
counts=Counter()
results={}
def ck(ok,key):
    assert bool(ok), key
    counts[key]+=1


def shifted(x, mu, amount, shape):
    y=list(x); y[mu]=(y[mu]+amount)%shape[mu]
    return tuple(y)


def face_links(x, mu, nu, shape):
    return {(x,mu),(shifted(x,mu,1,shape),nu),
            (shifted(x,nu,1,shape),mu),(x,nu)}


class Forest:
    def __init__(self, vertices):
        self.parent={x:x for x in vertices}
    def find(self,x):
        while self.parent[x]!=x:
            self.parent[x]=self.parent[self.parent[x]]
            x=self.parent[x]
        return x
    def join(self,a,b):
        a,b=self.find(a),self.find(b)
        ck(a!=b,'forest_acyclic_edge')
        self.parent[a]=b


def geometry():
    orientations=list(combinations(range(4),2))
    summaries=[]
    for shape in [(4,4,4,4),(4,6,4,4),(4,4,6,8)]:
        vertices=list(product(*(range(n) for n in shape)))
        v=len(vertices); temporal=max(range(4),key=lambda i:shape[i]); n=shape[temporal]
        links={(x,mu) for x in vertices for mu in range(4)}
        # An explicit nonwrapping maximal tree, rather than only counting E-V+1.
        tree=set(); uf=Forest(vertices)
        for x in vertices:
            if any(x):
                mu=next(i for i in range(4) if x[i])
                lower=shifted(x,mu,-1,shape)
                tree.add((lower,mu)); uf.join(lower,x)
        ck(len(tree)==v-1 and len({uf.find(x) for x in vertices})==1,'maximal_tree_connected')
        ck(len(links-tree)==3*v+1,'maximal_tree_remaining_n_plus')
        # Exact temporal forest and retained plaquette variables after gauge fixing.
        forest={(x,temporal) for x in vertices if x[temporal]<n-1}
        fu=Forest(vertices)
        for x,mu in forest: fu.join(x,shifted(x,mu,1,shape))
        component_sizes=Counter(fu.find(x) for x in vertices)
        ck(len(forest)==v-v//n,'temporal_forest_edge_count')
        ck(len(component_sizes)==v//n and set(component_sizes.values())=={n},'temporal_forest_components')
        chains={}; retained=[]
        for x in vertices:
            for mu in range(4):
                if mu==temporal: continue
                key=(tuple(x[i] for i in range(4) if i!=temporal),mu)
                chains.setdefault(key,[]).append((x,mu))
                if x[temporal]<n-1:
                    y=shifted(x,temporal,1,shape)
                    p=face_links(x,temporal,mu,shape)
                    ck(len(p & forest)==2 and p-forest=={(x,mu),(y,mu)},'retained_face_two_chain_variables')
                    retained.append((x,mu))
        ck(len(chains)==3*v//n and all(len(c)==n for c in chains.values()),'temporal_chain_count_and_length')
        ck(len(retained)==3*v*(n-1)//n,'temporal_chain_n_minus')
        # Every closed four-cell has all 24 boundary faces, each counted once.
        multiplicity=Counter()
        disseminated={o:Counter() for o in orientations}
        for x in vertices:
            cellfaces=set()
            for mu,nu in orientations:
                rem=[j for j in range(4) if j not in (mu,nu)]
                for bits in product([0,1],repeat=2):
                    y=x
                    for j,b in zip(rem,bits): y=shifted(y,j,b,shape)
                    cellfaces.add((y,mu,nu))
                # Alternating reflections of the six lower-base assigned faces.
                y=x
                for j in rem: y=shifted(y,j,x[j]%2,shape)
                ck((y,mu,nu) in cellfaces,'reflected_assigned_face_inside_closed_cell')
                disseminated[(mu,nu)][(y,mu,nu)]+=1
            ck(len(cellfaces)==24,'closed_cell_face_count')
            multiplicity.update(cellfaces)
        ck(len(multiplicity)==6*v,'all_torus_faces_present')
        for value in multiplicity.values(): ck(value==4,'closed_cell_face_multiplicity_four')
        for mask in range(64):
            chosen=[o for k,o in enumerate(orientations) if mask>>k & 1]
            mult=Counter()
            for o in chosen: mult.update(disseminated[o])
            ck(sum(mult.values())==v*len(chosen),'all_orientation_subsets_disseminated_total')
            ck(max(mult.values(),default=0)<=4,'all_orientation_subsets_multiplicity_bound')
            # A deterministic nonconstant rational deficit field also checks
            # the weighted disseminated-exponent comparison, not just counts.
            action=sum((F((sum(face[0])+face[1]+2*face[2])%13,7)
                        for face in multiplicity),F(0))
            marked=sum((copies*F((sum(face[0])+face[1]+2*face[2])%13,7)
                        for face,copies in mult.items()),F(0))
            ck(marked<=4*action,'all_orientation_subsets_action_budget')
        summaries.append({'periods':shape,'V':v,'n_plus':3*v+1,'n_minus':len(retained),
                          'closed_faces':len(multiplicity),'orientation_subsets':64})
    results['geometry']=summaries


def mm(a,b):
    return [[sum((a[i][k]*b[k][j] for k in range(len(b))),F(0))
             for j in range(len(b[0]))] for i in range(len(a))]


def posterior_countermodels():
    records=[]
    for amp in [F(1,3),F(3,4),F(99,100),F(999,1000)]:
        for name,pattern in [('coherent',[[1,1],[1,1]]),('frustrated',[[1,-1],[1,1]])]:
            xi=[[amp*entry for entry in row] for row in pattern]
            b=[[sum((xi[x][y]*xi[x][z] for x in range(2)),F(0))/2
                for z in range(2)] for y in range(2)]
            bop=[[entry/2 for entry in row] for row in b]
            delta=1-sum((abs(entry) for row in b for entry in row),F(0))/4
            pfr=(1-sum((entry*entry for row in b for entry in row),F(0))/4)/2
            lam=amp*amp/(1 if name=='coherent' else 2)
            expected_delta=1-amp*amp/(1 if name=='coherent' else 2)
            expected_pfr=(1-amp**4)/2 if name=='coherent' else F(1,2)-amp**4/4
            ck(delta==expected_delta,'AT4_exact_delta_formula')
            ck(pfr==expected_pfr,'AT4_exact_frustration_formula')
            ck(mm(bop,bop)==[[lam*x for x in row] for row in bop],'AT4_exact_spectral_polynomial')
            ck(sum(bop[i][i] for i in range(2))>0 and lam>0,'AT4_nonzero_PSD_spectrum')
            total=F(0); negative=F(0); marg=[Counter() for _ in range(4)]; states=0
            for x,y,xp,yp in product(range(2),repeat=4):
                edges=[(x,y),(x,yp),(xp,yp),(xp,y)]
                for signs in product([-1,1],repeat=4):
                    weight=F(1,16)
                    for (u,v),s in zip(edges,signs): weight*=(1+s*xi[u][v])/2
                    ck(weight>0,'AT4_positive_augmented_state')
                    total+=weight
                    if math.prod(signs)<0: negative+=weight
                    for e,((u,v),s) in enumerate(zip(edges,signs)): marg[e][u,v,s]+=weight
                    states+=1
            ck(states==256,'AT4_all_256_states_enumerated')
            ck(total==1,'AT4_augmented_normalization')
            ck(negative==pfr,'AT4_parity_vs_operator_identity')
            for e,u,v,s in product(range(4),range(2),range(2),[-1,1]):
                ck(marg[e][u,v,s]==(1+s*xi[u][v])/8,'AT4_actual_four_edge_marginals')
            records.append({'amplitude':str(amp),'channel':name,'states':states,
                            'delta':str(delta),'p_fr':str(pfr),'odd_norm_squared':str(lam)})
    results['posterior_controls']=records


def haar_quadratures():
    rows=[]; max_abs=0.0; max_rel=0.0
    for beta in [.125,.5,1.,2.,4.,16.,64.,256.,1024.]:
        integ=lambda t:2/math.pi*math.exp(-beta*(1-math.cos(t)))*math.sin(t)**2
        z,err=quad(integ,0,math.pi,epsabs=1e-14,epsrel=2e-13,limit=300)
        exact=2*ive(1,beta)/beta
        ae=abs(z-exact); re=ae/exact
        max_abs=max(max_abs,ae);max_rel=max(max_rel,re)
        ck(ae<3e-13 and re<3e-11,'Haar_z_quadrature_Bessel_agreement')
        ck(z<=math.sqrt(2/math.pi)*beta**(-1.5)+1e-13,'Haar_z_upper_bound')
        row={'beta':beta,'z_quadrature':z,'z_scaled_Bessel':exact,'absolute_error':ae,
             'quad_error_estimate':err}
        if beta>=1:
            r=beta**(-.5)
            cap,caperr=quad(lambda t:2/math.pi*math.sin(t)**2,0,r,epsabs=1e-15,epsrel=2e-13)
            ck(cap>=beta**(-1.5)/(6*math.pi)-1e-15,'Haar_cap_lower_bound')
            ck(abs(cap-(r-math.sin(2*r)/2)/math.pi)<1e-14,'Haar_cap_exact_formula')
            ck(z>=math.exp(-.5)*cap-1e-14,'single_link_cap_partition_lower')
            row.update(cap_mass=cap,cap_lower=beta**(-1.5)/(6*math.pi),cap_quad_error_estimate=caperr)
        rows.append(row)
    results['continuous_Haar']={'quadratures':rows,'max_absolute_z_error':max_abs,'max_relative_z_error':max_rel,
                                'scope':'Floating continuous quadrature diagnostics, not interval enclosures.'}


def wrap_angle(x):
    return (x+math.pi)%(2*math.pi)-math.pi


def path_deficits():
    xa=[0.,math.pi/2];ya=[math.pi/4,3*math.pi/4]
    max_endpoint_error=0.; tested=0
    for x,y,xp,yp in product(range(2),repeat=4):
        # Traverse y -> x -> y' -> x' -> y with relative edge parities.
        bases=[ya[y],xa[x],ya[yp],xa[xp],ya[y]]
        for signs in product([-1,1],repeat=4):
            lift=1;angles=[bases[0]];increments=[]
            for j,s in enumerate(signs):
                lift*=s
                target=bases[j+1]+(math.pi if lift<0 else 0)
                inc=wrap_angle(target-angles[-1])
                increments.append(inc);angles.append(angles[-1]+inc)
                ck(abs(inc)<=3*math.pi/4+2e-14,'AT4_each_leg_angle_bound')
            if math.prod(signs)<0:
                endpoint_error=abs(abs(wrap_angle(angles[-1]-angles[0]))-math.pi)
                max_endpoint_error=max(max_endpoint_error,endpoint_error)
                ck(endpoint_error<3e-14,'negative_loop_antipodal_endpoint')
                for w in [1,2,3,5,16,64]:
                    deficits=[2*math.sin(inc/(2*w))**2 for inc in increments]
                    total=w*sum(deficits)
                    ck(total>=2/(4*w)-2e-13,'whole_path_deficit_lower')
                    ck(max(deficits)<=2*math.sin(3*math.pi/(8*w))**2+1e-14,'AT4_all_face_deficit_envelope')
                    beta=float(w*w)
                    for u in [.1,.5,.9]:
                        lhs=1.5*u*beta*max(deficits)
                        ck(lhs<=27*math.pi**2/64+1e-12 and lhs<48,'AT4_action_moment_kinematic_budget')
                    tested+=1
    results['geodesic_controls']={'negative_loop_width_cases':tested,'max_endpoint_error':max_endpoint_error,
                                  'scope':'Great-circle path diagnostics; not full Wilson sampling.'}


def source_diagnostics():
    # sqrt(2) times the four fundamental matrix coefficients are Haar
    # orthonormal, by the exact S3 moments E q_i q_j=delta_ij/4.
    coeff=[[(1,0),(0,0),(0,0),(0,1)],
           [(0,0),(0,1),(1,0),(0,0)],
           [(0,0),(0,1),(-1,0),(0,0)],
           [(1,0),(0,0),(0,0),(0,-1)]]
    for i,j in product(range(4),repeat=2):
        real=sum(F(ar*br+ai*bi,2) for (ar,ai),(br,bi) in zip(coeff[i],coeff[j]))
        imag=sum(F(ai*br-ar*bi,2) for (ar,ai),(br,bi) in zip(coeff[i],coeff[j]))
        ck(real==int(i==j) and imag==0,'PeterWeyl_fundamental_exact_Haar_Gram')
    sources=[(0j,np.array([2,0,0,0],complex)),
             (-1+0j,np.array([1,0,0,0],complex)),
             (0j,np.array([0,1,1j,0],complex)),
             (1+.5j,np.array([1j,2,-.5j,1],complex))]
    generator=np.random.default_rng(20261208); rows=[]
    for source_id,(c,b) in enumerate(sources):
        norm=abs(c)**2+float(np.vdot(b,b).real)/4
        dim=4 if c==0 else 5
        for _ in range(64):
            q=generator.normal(size=4);q/=np.linalg.norm(q)
            u=np.array([[q[0]+1j*q[3],q[2]+1j*q[1]],[-q[2]+1j*q[1],q[0]-1j*q[3]]])
            ck(abs(2*np.sum(abs(u)**2)-4)<4e-14,'PeterWeyl_reproducing_kernel_diagonal')
            ck(abs(c+np.dot(b,q))**2<=dim*norm+1e-12,'PeterWeyl_Nikolskii_pointwise')
        av=lambda t:abs(c+b[0]*math.cos(t))**2+math.sin(t)**2*float(np.vdot(b[1:],b[1:]).real)/3
        for h in [0.,.5,2.,6.,12.]:
            density=lambda t:2/math.pi*math.exp(h*(math.cos(t)-1))*math.sin(t)**2
            z=1. if h==0 else 2*ive(1,h)/h
            eg=quad(lambda t:density(t)*av(t),0,math.pi,epsabs=1e-13,epsrel=3e-12)[0]/z
            ck(eg>=math.exp(-2*h)*norm-2e-13,'heatbath_source_denominator_lower')
            theta=2.2
            ey=quad(density,theta,math.pi,epsabs=1e-14,epsrel=3e-12)[0]/z
            egy=quad(lambda t:density(t)*av(t),theta,math.pi,epsabs=1e-14,epsrel=3e-12)[0]/z
            ck(egy/eg<=dim*math.exp(2*h)*ey+1e-12,'heatbath_normalized_source_event_price')
            rows.append({'source':source_id,'h':h,'Haar_norm_squared':norm,'actual_mean_source':eg,
                         'source_lower_bound':math.exp(-2*h)*norm})
    results['source_controls']={'finite_basis_dimension':'4 or 5','heatbath_cases':rows,
                                'scope':'One-link continuous diagnostic and exact finite-basis Gram; not a full Wilson source bound certification.'}


def main():
    geometry()
    posterior_countermodels()
    haar_quadratures()
    path_deficits()
    source_diagnostics()
    floating_keys={'Haar_z_quadrature_Bessel_agreement','Haar_z_upper_bound',
                   'Haar_cap_lower_bound','Haar_cap_exact_formula','single_link_cap_partition_lower',
                   'AT4_each_leg_angle_bound','negative_loop_antipodal_endpoint',
                   'whole_path_deficit_lower','AT4_all_face_deficit_envelope','AT4_action_moment_kinematic_budget',
                   'PeterWeyl_reproducing_kernel_diagonal','PeterWeyl_Nikolskii_pointwise',
                   'heatbath_source_denominator_lower','heatbath_normalized_source_event_price'}
    floating_count=sum(counts[key] for key in floating_keys)
    output={'status':'PASS','checks_by_kind':dict(counts),'total_assertions':sum(counts.values()),
            'exact_integer_or_rational_assertions':sum(counts.values())-floating_count,
            'floating_diagnostic_assertions':floating_count,
            'results':results,
            'limitations':['No verification of corrected-label reflection positivity or closed-cell gluing.',
                           'No interacting Wilson Gibbs samples, continuum construction, Lean run, or interval quadrature.',
                           'Geometry and Fraction posterior checks are exact; NumPy/SciPy quadratures and path values are floating diagnostics.',
                           'Verification contributes zero ETD cycles.']}
    print(json.dumps(output,indent=2))


if __name__=='__main__':
    main()
