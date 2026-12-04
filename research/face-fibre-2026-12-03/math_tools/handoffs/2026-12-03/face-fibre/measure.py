"""Two existing Wilson batches are audited separately. JSON retains all signed core costs."""
from itertools import combinations
import json
from scipy.stats import t
from bounds import *

def precise(x):
    return [str(u) for u in x]
def core(archive,base):
    old=json.loads((here.parent/'net-time'/('net.json' if archive=='hold' else 'second.json')).read_text())
    A,N=convert_bounds(old)
    u=3+6*BETA
    size=[2*u,u,(2+Z)*u]
    C=[[None]*3 for _ in range(3)]
    measured={}
    k=1
    for i in range(3):
        for j in range(i+1):
            band,pair=estimate([r[k] for r in base],size[i]*size[j],4)
            C[i][j]=C[j][i]=band
            measured['G'+str(i)+str(j)]=[precise(band),pair]
            k+=1
    E=[]
    for j in range(2):
        data=[(r[8+j]-r[10+j]-(STEP*(r[8]-r[10]) if j else 0))/2 for r in base]
        band,pair=estimate(data,4*u*(1+STEP if j else 1),4)
        measured['Eold'+str(j)]=[precise(band),pair];E.append(band)
    allE=[E]+N
    Cu=lower_upper(C,+1)
    cert={}
    for ids in [(1,2),(0,1),(0,2),(0,1,2)]:
        cup=[[Cu[i][j] for j in ids] for i in ids]
        cert[''.join(str(i) for i in ids)]=intact(A,cup,[allE[i] for i in ids])
    # Principal angle between the old score O and the two new scores in path L2.
    K=[[C[i][j] for j in (1,2)] for i in (1,2)]
    Ki=inverse(lower_upper(K,-1))
    c=[C[0][i] for i in (1,2)]
    rho2=max(sum(a*Ki[i][j]*b for i,a in enumerate(z) for j,b in enumerate(z))
             for z in product(*c))/C[0][0][0]
    rho=min(Q(1),rt(rho2))
    diagnostics={}
    for label,values in [('old_b_minus_lambda_over_8',[r[7]-r[0]/8 for r in base]),
              ('lambda',[r[0] for r in base])]+[('raw_full_future_'+str(j+1),[(r[8+j]+r[10+j])/2 for r in base]) for j in range(2)]:
        diagnostics[label]=[float(s) for s in vstat(values)]
    risk=14*t.sf(3.4,len(base)-1)+16*t.sf(4,len(base)-1)
    return dict(batch=len(base),A=[[precise(x) for x in row] for row in A],core_intervals=measured,
       diagnostics_mean_se=diagnostics,certificates=cert,angle_upper=up(rho,D)/D,
       separate_over_joint_lower=floor(1-rho),sampling_union_risk=float(risk)),A
def table(raw):
    a=np.empty((6,8,8),dtype=object)
    J,K=np.tril_indices(8)
    a[:,J,K]=np.array(raw,dtype=object).reshape(6,36)
    a[:,K,J]=a[:,J,K]
    orig=a.copy()
    a[:,7,:]-=STEP*a[:,6,:]
    a[:,:,7]-=STEP*a[:,:,6]
    assert all(a[g,7,7]==orig[g,7,7]-2*STEP*orig[g,6,7]+STEP**2*orig[g,6,6] for g in range(6))
    return a
def schur_surplus(A,charge):
    res={}
    for p in ((1,0),(0,1),(STEP,1)):
        lo=isum(sc(A[i][j],p[i]*p[j]) for i in range(2) for j in range(2))[0]
        hi=sum(bil([add(sc(row[0],p[0]),sc(row[1],p[1])) for row in C],
                   [[pt(x) for x in line] for line in G],
                   [add(sc(row[0],p[0]),sc(row[1],p[1])) for row in C])[1]*w for w,G,C in charge)
        res[str(tuple(map(str,p)))]=floor(max(Q(0),1-hi/lo)) if lo>0 else 0.
    upper=[[isum(sc(bil([r[i] for r in C],[[pt(x) for x in line] for line in G],[r[j] for r in C]),w)
                          for w,G,C in charge) for j in range(2)] for i in range(2)]
    def pays(i):
        H=[[sub(sc(A[x][y],1-Q(i,10**6)),upper[x][y]) for y in (0,1)] for x in (0,1)]
        return H[0][0][0]>=0 and H[1][1][0]>=0 and H[0][0][0]*H[1][1][0]>=sq(H[0][1])[1]
    lo,hi=0,10**6
    while hi-lo>1:
        mid=(lo+hi)//2
        if pays(mid):lo=mid
        else:hi=mid
    res['min']=lo/10**6
    return res
def fourier(raw,A):
    data=[table(r) for r in raw]
    weights=[Q(i,8) for i in (1,4,2,4,4,1)]
    charge=[];rows={():[]}
    for subkeys in [(0,),(1,),(2,),(0,1,2)]:rows[subkeys]=[]
    conditioning=[]
    for g,w in enumerate(weights):
        T=[[None]*8 for _ in range(8)]
        for i in range(8):
            for j in range(i+1):
                s=(1+STEP if i==7 else 1)*(1+STEP if j==7 else 1)
                T[i][j]=T[j][i]=estimate([r[g,i,j] for r in data],64*s,Q(27,5))[0]
        G=[r[:3] for r in T[:3]];Bi,Bplus=inverval(G)
        C=[r[6:] for r in T[:3]]
        charge.append((w,Bplus,C))
        conditioning.append(up(max(sum(abs(x) for x in r) for r in Bplus),10**7)/10**7)
        E=[[sub(T[i][j],bil(T[i][:3],Bi,[r[j-6] for r in C])) for j in (6,7)] for i in range(3,6)]
        # Residualized new cost is <= the full signed cost of the same columns.
        for subset in rows:
            if not subset:continue
            idx=[k+3 for k in subset]
            U=lower_upper([[T[i][j] for j in idx] for i in idx],+1)
            rows[subset]+=whitener(U,[E[i] for i in subset],w)
    return dict(full_face_residual=schur_surplus(A,charge),mode_inverse_row_caps=conditioning,
        residual_witnesses={str(subset):certificate(A,rs) for subset,rs in rows.items() if rs},
        fourier_sampling_union_risk=432*float(t.sf(5.4,len(data)-1)))
def report():
    out={'exact_cost_checks':cases(),'cases':{}}
    for name in ('hold','box'):
        rows=mean_raw(np.load(here/(name+'.npz'),allow_pickle=False)['x'])
        s,A=core(name,[r[216:] for r in rows]);s.update(fourier([r[:216] for r in rows],A))
        out['cases'][name]=s
    out['joint_working_risk']=.015+sum(s['sampling_union_risk']+s['fourier_sampling_union_risk'] for s in out['cases'].values())
    return out
if __name__=='__main__':print(json.dumps(report(),indent=2,sort_keys=True))
