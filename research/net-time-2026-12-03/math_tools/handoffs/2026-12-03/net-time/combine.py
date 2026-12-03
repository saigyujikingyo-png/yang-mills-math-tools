"""Consequences of the same locked intervals. No extra measurement or re-fit."""
from net import *
from scipy.stats import t as student

def loadreport(fname):
    return json.loads((here/fname).read_text())

def gram_floor(A,E,K):
    d=det(E)
    v=ps(ps(adj(A),tr(E)),ps(adj(K),E))
    c=plus(v[0][0],v[1][1])[1]
    assert c>0
    return gap(d)**2/c

def derive(fname):
    u=loadreport(fname)
    x={k:(Q(v[0],D),Q(v[1],D)) for k,v in u['bounds'].items()}
    A,E,K=[letter(x,L) for L in 'AEK']
    v=x['C1'],minus(x['A00'],scale(x['C1'],STEP))
    d=minus(x['C1'],x['A00']),minus(v[1],x['A01'])
    k0=x['C0']
    d0=minus(x['C0'],x['C1'])
    empty=(Q(0),Q(0))
    c=Q('0.117463037526')
    cap=2*(2+6*BETA)/c
    both=cap*(1+(2+Z)**2)
    # Opposite edges at distance two have zero complete-score covariance.
    # The projected column thus pays only half of the local alternating price.
    alt=(1+4*BETA)/2
    one=plus(scale(x['K00'],Q(1,2)),(alt,alt))
    alt2=alt*(1+(2+Z)**2)
    altcost=[[scale(k,Q(1,2)) for k in row] for row in K]
    for j in range(2):
        altcost[j][j]=plus(altcost[j][j],(alt2,alt2))
    out={}
    for key,old,a0,cost in [('space',v,k0,x['K00']),
                            ('time_purity',d,d0,scale(x['K00'],10)),
                            ('time_pin',d,d0,(cap,cap)),
                            ('time_alternating',d,d0,one)]:
        # On the exact old blind line, coefficients (-old[1],old[0]).
        R=[list(old),E[0]]
        den=[[a0,empty],[empty,cost]]
        dR=det(R)
        p=[scale(old[1],-1),old[0]]
        pp=[p,[empty,empty]]
        amp=ps(ps(pp,A),tr(pp))[0][0][1]
        assert amp>0
        out[key]=dict(combined_min=fs(gram_floor(A,R,den),10**18),
                      old_blind_relative=fs(gap(dR)**2/cost[1]/amp,10**18),
                      det_1e16=[down(dR[0],10**16),up(dR[1],10**16)])
    out['time_pin_two_net_min']=fs(gram_floor(A,E,[[(both,both),empty],[empty,(both,both)]]),10**20)
    out['alternating_one_cost_upper']=up(one[1],10**12)/10**12
    out['time_alternating_two_net_min']=fs(gram_floor(A,E,altcost),10**20)
    out['space_two_net_min']=fs(gram_floor(A,E,K),10**18)
    assert down(gram_floor(A,E,K))==round(u['certificate']['space_min']*D)
    return out

def summarize():
    ladder=json.loads((here.parents[2]/'frontier_2026/midpoint-purity-seam.json').read_text())
    z=np.array(ladder['per_ladder_logs'])
    # The seam uses pooled Bennett increments and the largest blocked working
    # standard error. The mean and scatter of the 16 single fits are diagnostics.
    assert len(z)==16 and ladder['min_roundtrips_per_label']==0
    low=np.exp(ladder['log_estimate']-student.ppf(.985,len(z)-1)*ladder['se_working'])
    assert low>.583473 and abs(low-ladder['one_sided_985_lower'])<1e-13
    assert (1+pur**2)/(1+pur)**2<Q('.583473') and Q('.90')**8>pur
    pins=json.loads((here.parent/'bounded-arm/pins.json').read_text())
    assert Q(pins['rows'][1]['one_end_floor'])>=Q('0.117463037526')
    risks=[student.sf(3.4,df)*30 for df in [39,63]]
    assert all(r+.015<.05 for r in risks)
    return dict(old_purity_lower_down=fs(Q(float(low)),10**10),single_risks_up_1e8=[up(Q(float(r+.015)),10**8) for r in risks],
                common_risk_up_1e8=up(Q(float(sum(risks)+.015)),10**8),
                hold=derive('net.json'),box=derive('second.json'))
if __name__=='__main__':print(json.dumps(summarize(),sort_keys=True,indent=2))
