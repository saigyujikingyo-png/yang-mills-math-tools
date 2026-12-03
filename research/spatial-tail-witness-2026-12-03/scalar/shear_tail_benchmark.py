"""Three-moment benchmark and signed spatial tests of the extremizing two-atom spectrum."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations_with_replacement
import json
from pathlib import Path

import numpy as np
from scipy.stats import t as student

from .shear_tail_experiment import DESIGN, ROOT, STAGE
from .wilson_spatial_ritz import certificate_kernel, linear_row


OLD=ROOT/'math_tools/handoffs/2026-12-02/wilson-return-review/return-box.json'
TRAIN=STAGE/'training.npz'
HOLD=STAGE/'holdout.npz'
FIT=STAGE/'fit.json'
B=F(4,5)
PAIRS=list(combinations_with_replacement(range(4),2))


def K(x,a):
    return (x-a)**2*(x+2*a)


def benchmark():
    old=json.loads(OLD.read_text())
    moments=[list(map(F,row['exact'])) for row in old['moments']]
    ell=moments[0][0]; upper=moments[2][1]
    def node(p): return (ell-p*B)/(1-p)
    def third(p): return p*B**3+(1-p)*node(p)**3
    lo,hi=F(0),ell/B
    assert third(lo)<upper<third(hi)
    for _ in range(80):
        mid=(lo+hi)/2
        if third(mid)<=upper: lo=mid
        else: hi=mid
    scale=10**9
    assert (node(lo)*scale).__floor__()==(node(hi)*scale).__floor__()
    a=F((node(lo)*scale).__floor__(),scale)
    assert B<=F(old['rho']) and F(0)<a<B
    actual=[lo*B**j+(1-lo)*node(lo)**j for j in (1,2,3)]
    assert all(l<=m<=u for m,(l,u) in zip(actual,moments))
    # Also bracket the second moment at the exact limiting root by interval arithmetic.
    sec_lo=lo*B**2+(1-hi)*node(hi)**2; sec_hi=hi*B**2+(1-lo)*node(lo)**2
    assert moments[1][0]<sec_lo<=sec_hi<moments[1][1]
    dual=(upper-3*a*a*ell+2*a**3)/K(B,a)
    assert lo<=hi and lo<=dual and dual-lo<F(1,10**15)
    return {'third_only':str(upper/B**3),'sharp_primal_lower':str(lo),'root_upper':str(hi),
            'rational_cubic_upper':str(dual),'tangent':str(a),'bulk_primal_node':str(node(lo)),
            'feasible_primal_second':str(actual[1]),'normalized_old_moments':[[str(x) for x in row] for row in moments],
            'rounded':{'third_only':float(upper/B**3),'sharp':float(dual),'bulk':float(node(lo))}}


def contact_polynomials(a,weighted):
    r=[a*B,-(a+B),F(1)]
    if weighted:
        c=max(B**2,(1+2*a)*(1-B))
        r=[2*a*r[0],r[0]+2*a*r[1],r[1]+2*a*r[2],r[2]]
        s=[2*a*c,c]
    else:
        s=[max(B**2/(2*a),1-B)]
    return r,s


def chain_table(path,group):
    spec=json.loads(DESIGN.read_text())[group]
    with np.load(path,allow_pickle=False) as data:
        assert data['group'].item()==group
        assert data['design_sha256'].item()==sha256(DESIGN.read_bytes()).hexdigest()
        x=data['frames']
    assert x.shape==(spec['chains'],spec['frames'],50) and np.isfinite(x).all()
    return x.mean(axis=1)


def gram(x):
    g=np.zeros((3,4,4))
    for s in range(3):
        for k,(i,j) in enumerate(PAIRS):
            g[s,i,j]=g[s,j,i]=x[10*s+k]
    return g


def rationalized_solve(cost,linear,shrink):
    eig,u=np.linalg.eigh(cost)
    floor=max(0.,eig[-1])*.002+1.e-10
    vec=shrink*u@((u.T@linear)/np.maximum(eig,floor))
    ticks=np.rint(np.clip(vec,-3.,3.)*2**20).astype(int)
    return [F(int(t),2**20) for t in ticks]


def contact_row(a,weighted,c):
    r,s=contact_polynomials(a,weighted)
    out=[F(0)]*50
    for j,coef in enumerate(r):
        for i,weight in enumerate(c): out[30+4*j+i]=2*weight*coef
    for j,coef in enumerate(s):
        for k,(u,v) in enumerate(PAIRS):
            if v<len(c): out[10*j+k]=-coef*c[u]*c[v]*(1 if u==v else 2)
    return out


def ritz_row(c,centers,young):
    result=linear_row(c,centers,B,max(centers),young)
    row=[F(0)]*50
    for label,value in result.items():
        if label=='source_norm': ix=46
        elif label.startswith('source_word'): ix=30+int(label.split('_')[-1])
        else:
            m,i,j=label.split('_')
            ix=int(m[1:])*10+PAIRS.index((int(i),int(j)))
        row[ix]=F(value)
    return row


def fit(training):
    a=F(benchmark()['tangent'])
    avg=chain_table(training,'training').mean(axis=0)
    grams=gram(avg); mixed=avg[30:46].reshape(4,4)
    entries=[]
    def add(name,kind,c,row,**more):
        entries.append({'name':name,'kind':kind,'coefficients':[str(x) for x in c],
                        'raw_row':[str(x) for x in row],**more})
    c=[-F(1,2000)]
    add('fixed_M','contact',c,contact_row(a,False,c))
    for weighted in (False,True):
        r,s=contact_polynomials(a,weighted)
        vec=np.asarray(r,float)@mixed[:len(r)]
        cost=np.einsum('k,kij->ij',np.asarray(s,float),grams[:len(s)])
        for n in (2,4):
            c=rationalized_solve(cost[:n,:n],vec[:n],.75)
            add(('weighted_' if weighted else 'quadratic_')+str(n),'contact',c,contact_row(a,weighted,c))
    patterns=((F(0),)*4,(F(1,32),F(1,16),F(1,16),F(1,32)),
              (F(1,32),F(1,16),F(1,8),F(1,16)))
    for n in (1,2,4):
        best=None
        for centers in dict.fromkeys(p[:n] for p in patterns):
            lam=np.array(centers,float)
            rhs=np.asarray(certificate_kernel(*grams[:,:n,:n],lam,float(B),max(lam)))
            for t in (F(1,8),F(1,4),F(1,2),F(1),F(2),F(4)):
                cost=(1+float(t))*grams[0,:n,:n]+(1+1/float(t))*rhs
                c=rationalized_solve(cost,(1+float(t))*mixed[0,:n],1.)
                row=ritz_row(c,centers,t)
                rank=float(np.asarray(row,float)@avg)
                if best is None or rank<best[0]:
                    best=(rank,c,row,centers,t)
        _,c,row,centers,t=best
        add('ritz_'+str(n),'ritz',c,row,centers=list(map(str,centers)),young=str(t))
    return {'training_sha256':sha256(training.read_bytes()).hexdigest(),
            'design_sha256':sha256(DESIGN.read_bytes()).hexdigest(),'selected':entries}


def validate(holdout,fitfile):
    chosen=json.loads(fitfile.read_text())
    assert chosen['design_sha256']==sha256(DESIGN.read_bytes()).hexdigest()
    x=chain_table(holdout,'holdout')
    old=benchmark(); a=F(old['tangent']); base=F(old['rational_cubic_upper'])
    env=np.asarray([256]*30+[1024]*16+[4096]*4)
    thermal=.43**27+.43**28
    crit=student.isf(.035/10,len(x)-1)
    def bounds(row):
        vf=np.asarray(row,float); means=x@vf
        bias=float(abs(vf)@env)*thermal+(1+sum(abs(vf)))*1e-11
        spread=float(crit*means.std(ddof=1)/np.sqrt(len(means))+bias)
        mean=float(means.mean())
        return mean-spread,mean+spread,mean,[float(means[i::2].mean()) for i in (0,1)],bias
    unit=[F(0)]*50; unit[46]=1
    wlo,whi,_,_,_=bounds(unit)
    assert wlo>0
    lowerW=F(int(np.floor(wlo*1e12)),10**12)
    upperW=F(int(np.ceil(whi*1e12)),10**12)
    rows=[]
    for e in chosen['selected']:
        c=list(map(F,e['raw_row']))
        lo,hi,point,boots,bias=bounds(c)
        if e['kind']=='contact':
            val=max(F(0),F(int(np.floor(lo*1e14)),10**14))
            deduction=val/(upperW*K(B,a))
            upper=base-deduction
        else:
            val=F(int(np.ceil(hi*1e14)),10**14)
            deduction=F(0)
            upper=min(F(1),val/lowerW)
        assert upper>=0
        # Positive semidefiniteness uses the signed cross terms. Their raw
        # contribution by itself is descriptive and never used as a certificate.
        off=[10*j+i for j in range(3) for i,(u,v) in enumerate(PAIRS) if u!=v]
        off_mean=float(x[:,off].mean(axis=0)@np.array([float(c[k]) for k in off]))
        rows.append({'name':e['name'],'kind':e['kind'],'row_mean':point,'hot_cold_means':{'cold':boots[0],'hot':boots[1]},
                     'paid_endpoint':str(val),'raw_endpoint_before_physical_clamp':lo if e['kind']=='contact' else hi,
                     'thermal_and_numeric_allowance':bias,'signed_gram_cross_mean':off_mean,
                     'relative_mass_deduction':str(deduction),'tail_upper':str(upper),'tail_upper_decimal':float(upper)})
    assert 2+len(rows)==10
    best=min((r for r in rows if r['kind']=='contact'),key=lambda r:F(r['tail_upper']))
    return {'training_sha256':chosen['training_sha256'],'fit_sha256':sha256(fitfile.read_bytes()).hexdigest(),
            'holdout_sha256':sha256(holdout.read_bytes()).hexdigest(),'working_joint_with_old':.915,
            'critical_one_sided':crit,'norm_bounds':list(map(str,(lowerW,upperW))),
            'benchmark':old,'rows':rows,'best':best['name'],'best_upper':best['tail_upper_decimal'],
            'strict_improvement_over_feasible_old_witness':F(best['tail_upper'])<F(old['sharp_primal_lower'])}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode',choices=('benchmark','fit','validate'))
    parser.add_argument('--training',type=Path,default=TRAIN)
    parser.add_argument('--holdout',type=Path,default=HOLD)
    parser.add_argument('--fit',type=Path,default=FIT)
    args=parser.parse_args()
    if args.mode=='benchmark': result=benchmark()
    elif args.mode=='fit': result=fit(args.training)
    else: result=validate(args.holdout,args.fit)
    print(json.dumps(result,indent=2))
