"""Cross-check the sharper radial and anisotropy bounds by independent composition."""
from profiles import D,A2,B2,B,W, E,T,ground,scalar,coeffs,lines,parse,F


def rows():
    change,da=parse("5.62109420835,5.62109420841 -1.100331814633,-1.100331814619")
    g=parse("""18.348705429404,18.348705429407 1.10767161628,1.10767161636
    15.098505896941,15.098505896943 11.092433915109,11.092433915111""")
    t=parse("""41.62320917930,41.62320917944 4.380348688,4.380348717
    30.05050300603,30.05050300608 13.84811248678,13.84811248683""")
    a=parse("""56.120029612315,56.120029612319 8.15660977,8.15661031
    38.827123848299,38.827123848302 16.065700826081,16.065700826083""")
    result={}
    for label,row,aux,v in [('0',ground,g,0),('E',E,t,F(3,5)),('T',T,t,F(-2,5)),('A',scalar,a,0)]:
        e,m,p=row[:3]
        r4,G,b,q=aux
        u=(3*r4-8*e/3)/5+v*change
        A=F(15,4)-q/2+v*da
        vals=(r4,G,u)
        for s,broad in zip(vals,row[3:]):
            assert broad.a < s.a <= s.b < broad.b, (s,broad)
        result[label]=W*e/12+B*r4+(A2-B)*u-8*D**3*G, (A-b/6)/4
    return [(label,*[z-y for z,y in zip(pair,result['0'])]) for label,pair in result.items() if label!='0'], -(A2-B)*change,-da


def tight():
    tab,s4,s3=rows()
    for label,c,a in tab:
        print(label,'finite',lines(c),'bare',lines(a))
    print('T-E',lines(s4),'cubic', lines(s3))


if __name__=='__main__':
    tight()
