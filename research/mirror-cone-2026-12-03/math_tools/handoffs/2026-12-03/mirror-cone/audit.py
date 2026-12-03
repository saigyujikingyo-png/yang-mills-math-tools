"""Independent rational scoring matrix, applied before the chain average."""
from fractions import Fraction as F
from pathlib import Path
import json,numpy as np
from scipy.stats import t
p=Path(__file__).resolve().parent
X=[F(1,32),F(1,625),F(1,120)]
pairs=[(i,j) for i in range(3) for j in range(i,3)]
def score(i,j,e,two=False):
    v=[F(0) for _ in range(17)]
    for a,b in ((i,j),(j,i)):
        v[6+a]+=X[b]
        if two:v[9+a]+=X[b]
    h=X[i]*X[j]
    v[12]-=(2 if two else 1)*h
    v[3]-=(256 if two else 127)*h
    if two:v[13]-=254*h
    v[pairs.index((i,j))]-=(1+127*e)/128
    return v
def main():
    S=[score(i,j,F(1,32)) for i,j in pairs]
    for e,two in [(F(1,6),False),(F(1,3),True)]:
        S.append([2*a+b for a,b in zip(score(1,1,e,two),score(2,2,e,two))])
    v=[F(0) for _ in range(17)];v[5]=F(9,10);v[14]=-1;S.append(v)
    matrix=np.array(S,float)
    m=json.loads((p/'measure.json').read_text())['primary']
    s=json.loads((p/'starts.json').read_text())['results']
    def check(y,k,ref):
        t0=t.isf(.05/k,len(y)-1)
        se=np.linalg.norm(y-y.mean())/np.sqrt(len(y)*(len(y)-1))
        z=y.mean()-se*t0
        assert z>0 and abs(z-ref['lower'])<max(1.e-18,abs(z)*1.e-10)
    for key in ['rows','starts']:
        a=np.load(p/(key+'.npz'),allow_pickle=False)['rows']
        r=(a[:,:,1,:]@matrix.T).mean(1)
        assert np.isfinite(r).all()
        if key=='rows':
            for k in range(9):check(r[:,k],9,m['rows'][k])
        else:
            for k in [3,6,7]:
                for i,g in enumerate(['cold','hot']):
                    check(r[i::2,k],6,s[m['rows'][k]['name']][g])
    print(json.dumps(dict(entries=2*64*64*34,certificates=15,whole_chains=128,
             pooled=False,physical_bound=False,score=[[str(x) for x in row] for row in S]),indent=2))
if __name__=='__main__':main()
