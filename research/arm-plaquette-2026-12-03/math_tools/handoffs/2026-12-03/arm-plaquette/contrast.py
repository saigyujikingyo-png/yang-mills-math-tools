"""Paired contrasts after composing legal time displacements with the exact face projection."""
from measure import Q,bern2,bern4var,interval,cone,exactpoly,summaryrow,Z,HERE,sha256,np,json
def band(h):
    v=bern4var(h);n=len(h)
    assert min(v)>0
    # Degree-four Bernstein coeffs for square of sum of n rows
    w=h.sum(0)
    num=np.array([w[0]**2,w[0]*w[1],(w[0]*w[2]+2*w[1]**2)/3,w[1]*w[2],w[2]**2])
    return interval(max(x/y for x,y in zip(num,v))*Q(n-1,n))[1]
def ratio(x,y):
    r=[a/b for a,b in zip(bern4var(x),bern4var(y))]
    assert min(r)>0
    return [interval(min(r))[0],interval(max(r))[1]]
def main():
    src=HERE/'strides.npz'
    assert sha256(src.read_bytes()).hexdigest()=='b3f456aaaaf03cf130ea8a6b5507f39f666049a09d92b7fcea3c9093bfae191c'
    mixed=np.load(src,allow_pickle=False)
    orig=np.load(HERE/'data.npz',allow_pickle=False)
    out=[]
    for i,L in enumerate([4,6]):
        u=Q(str(json.loads((Z/'reference.json').read_text())['boxes'][str(L)]['u'][1]))
        y=mixed['rows'][i]
        ref=orig['rows'][i]
        assert np.max(abs(y[:,:,:, :, :,0]-ref[:,:,2,None,:,:,0]))<1e-13
        a,f=map(exactpoly,[ref[:,:,0],ref[:,:,2]])
        m,z=map(exactpoly,[y[:,:,0],y[:,:,1]])
        c0,c1=[([ ],[2,5]),([38],[17])] if L==4 else [([2,23],[]),([2,35],[])]
        b0=cone(m,u,c0);b1=cone(z,u,c1)
        info=[]
        for lag,r,t in [(1,Q(15,4),4),(2,Q(7,9),1)]:
            def pair(d):return bern2(r*d[:,:,0]-t*d[:,:,lag],u)
            def mainrow(d):return pair(d)[:,3]
            def zero(d):return pair(d)[:,5]-mainrow(d)
            ratios=ratio(mainrow(a),mainrow(m))
            assert ratios[0]>36
            info.append(dict(raw_over_mixed=ratios,four_over_mixed=ratio(mainrow(f),mainrow(m)),
                     raw_null_t_upper=band(zero(a)),four_null_t_upper=band(zero(f)),
                     mixed_null_t_upper=band(zero(m)),last_null_t_upper=band(zero(z)),
                     mixed_t_upper=band(mainrow(m)),last_t_upper=band(mainrow(z)),
                     mixed_minus_raw_t_upper=band(mainrow(m)-mainrow(a)),
                     mixed_minus_four_t_upper=band(mainrow(m)-mainrow(f)),
                     zero_mixed_minus_raw_t_upper=band(zero(m)-zero(a))))
        out.append(dict(side=L,u=str(u),mixed_cone=b0,last_cone=b1,absolute_t_and_SE=info,
                        second_moments=mixed['norms'][i].mean((0,1)).tolist(),
                        averaged=summaryrow(y,float(u),0),last=summaryrow(y,float(u),1)))
    return dict(scope='32 original chains per spatial box, no new external data, exploratory only',boxes=out)
if __name__=='__main__':print(json.dumps(main(),indent=2))
