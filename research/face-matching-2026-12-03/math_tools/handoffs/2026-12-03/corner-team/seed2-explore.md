# 一盒两向的碰撞量与三个普通时间圆

2026 年 12 月 3 日，发散线。四维各向同性 \(SU(2)\) Wilson 普通周期盒，未投影中心，所有几何使用同一裸耦合。记 \(Z(t;X,Y,Z)\) 为普通配分，\(p_t(X,Y,Z)=Z(2t;X,Y,Z)/Z(t;X,Y,Z)^2\)。三边相等时缩写为 \(p_t(L^3)\)。

**主结果是一个单独的净条件。** 在 \(10\times12^3\) 同一盒取两个方向的碰撞纯度
\[
 P=p_{10}(12^3),\qquad U=p_{12}(10,12,12).
\]
则
\[
 \boxed{\quad 1-P-.89(1-U)\le .003968\quad}
 \quad\Longrightarrow\quad
 a_{\rm lat}\Delta_K>.0042704\quad(K\ge512).                         \tag{1}
\]
左端无需另加 \(P>1/2\) 或其他预筛条件。两方向共用归一分母，(1) 等价于
\[
 Z(20;12^3)\ \ge\ .89 Z(24;10,12,12)+.106032 Z(10;12^3)^2 .          \tag{2}
\]
三项总格点数相同。若按这三个正权构造联合系综，只需验证首标签的平衡概率至少一半。两套对照标签必须按式中系数加权。这样写消去了未知的公共归一，如何在这三种几何间充分混合仍须另验。

**另一入口只测 \(12^3\) 的三个时间圆。** 例如
\[
 p_6(12^3)\ge .20,\qquad p_{12}(12^3)\ge .99985                       \tag{3}
\]
也够得到 (1) 右侧的结论。弱的六步输入需要极强的冷圆输入配合。下文还给出只用同一空间九步纯度的入口。以上均为有限格充分条件。既有样本没有验证这些新前提。

## 1　同盒两向怎样支付首轴

令起始边长 \(L=12\)。短时间为 \(n\)，长时间为 \(L\)，首轮将三个空间轴依次从 \(L\) 增至 \(M\)。记 \(s=L/n,\ b=M/L,\ \eta=M/n=sb\)。第一根待增轴上的两个归一谱分别为
\[
 w=\operatorname{spec}\left(T_{L,L,L}^n/Z(n;L^3)\right),\qquad
 z=\operatorname{spec}\left(T_{n,L,L}^L/Z(L;n,L,L)\right).
\]
分母由轴置换相等。对 \(M_v(w)=\sum w_i^v\)，由[原轴交换公式](../adaptive-seed/GROWTH.md)得
\[
 Q_1=\frac{Z(L;M,L,L)}{Z(n;M,L,L)^s}
     =\frac{M_\eta(w)}{M_b(z)^s}.                                    \tag{4}
\]
新盒矩至多一。对所有整数 \(M\) 取 \(M\) 次根再送无穷得 \(z_0\ge w_0\)，下标 0 表最大权。取 \(M=2L\) 另得
\[
 U=M_2(z)\ge M_{2s}(w)^{1/s}.                                        \tag{5}
\]
这两个限制都无需测量辅助几何的额外矩。[旧首轴分母稿](axis-proof.md)已用第一个限制；这里再用 (5) 排除低纯度下净条件的伪通过。

在 \(n=10,M=18\) 有 \(s=6/5,b=3/2,\eta=9/5\)。先证 (1) 左端会自行推出 \(P>.96\)。若 \(P\le1/2\)，用 \(w_i\) 自身作概率权的 Jensen 给 \(U\ge P^{2-1/s}=P^{7/6}\)。在这个区间 \(P+.89(1-P^{7/6})\) 递增，最大值小于 .994。若 \(1/2\le P\le .96\)，设 \(x=(1+\sqrt{2P-1})/2\)。由[固定碰撞时的两态极值](../../../../scalar/mixed_paired_spatial_gluing.md)及 (5) 得
\[
 U\ge H(P)=\big(x^{12/5}+(1-x)^{12/5}\big)^{5/6}.
\]
\(H\) 关于 \(P\) 凹。事实上置 \(v=2P-1\)，展开
\((1+\sqrt v)^{12/5}+(1-\sqrt v)^{12/5}\)，从 \(v^2\) 起所有系数均为负，再复合正的递增凹幂。故 \(P+.89(1-H(P))\) 最大值在两端，都小于 .996。两段均违反 (1) 所需的 .996032。

现有 \(P>.96\)，故 \(w_0\ge x\)，由 \(z_0\ge w_0\) 得 \(e=1-z_0<.021\)。将尾部合并控制 \(M_b(z)\)，并在 \([0,1]\) 用 \(t^{4/3}\) 的导数上限 \(4/3\)，得到
\[
 \begin{aligned}
 M_{3/2}(z)^{4/3}
 &\le\big((1-e)^{3/2}+e^{3/2}\big)^{4/3}
 \le (1-e)^2+\tfrac43e^{3/2} \\
 &\le U+\frac{2\sqrt e}{3(1-e)}(1-U)
 \le 1-.90(1-U).
 \end{aligned}                                                       \tag{6}
\]
这里 \(1-U\ge2e(1-e)\)。范数单调性给 \(M_\eta(w)^{2/\eta}\ge P\)。于是
\[
 Q_1^{2/\eta}\ge\frac{P}{M_b(z)^{2/b}}
 \ge \frac{.996032-.89(1-U)}{1-.90(1-U)}\ge .996032.                  \tag{7}
\]
最后一步因 \(.90\cdot .996032>.89\)。分母与热权都在原全物理空间。不能把中心中性碰撞或转移轴换错的旧档代入。

## 2　接回两根未伸轴与整数扩盒

写 \(F_s(r)=(1+r^s)/(1+r)^s\)。若 \(Q_1\ge F_s(r_1)\)，在第二、第三轴各只丢本轴分母一次。按两态极值，取三个有理赔率满足
\[
 F_\eta(r_1)\ge F_s(r_2),\quad F_\eta(r_2)\ge F_s(r_3),\quad
 -\eta\log r_3\ge -2\log r(.9382),\qquad
 r(p)=\frac{1-\sqrt{2p-1}}{1+\sqrt{2p-1}}.
\]
三个新边长都满足 \(\lfloor(25M+22)/44\rfloor=n\)。第三轴后仍在新空间的同一转移上，把长时间从 12 移至 \(M\)，得到原[变长热圆](../adaptive-seed/GROWTH.md)所需的 \(y_M\ge-\eta\log r_3\)。用旧程序的 .9382 参数仅代表这一初始 \(y\) 的下端，未推断真实 \(p_{M/2}(M^3)\ge .9382\)。

| \(n\) | \(M\) | \(F_s(r_1)\) 的上舍入 | 单独的 \(p_n(12^3)\) 充分下端 | \(K\ge512\) 的 \(a_{\rm lat}\Delta_K\) 严格下端 |
|---:|---:|---:|---:|---:|
| 8 | 14 | .982427374 | .97995 | .0050307 |
| 9 | 16 | .990933168 | .98981 | .0045974 |
| 10 | 18 | .996426420 | .996032 | .0042704 |

第四列用 \(Q_1\ge p_n^{\eta/2}\)，因 \(\eta<2\)，适用于无需换轴测量的情形。第 10 步也可按 (7) 用同盒两向的净条件覆盖。与六步单一输入比较，改测较冷时间的误差要求更细，优势在于能够辨认迅速冷却的多态尾部。这里没有声称只用一个更小的六步纯度就能证明正隙。

## 3　用两项纯度同时包住首轴分子和分母

这里测同一空间的 \(6,12,24\) 三个普通时间圆，给定下端 \(0<P_6<Q_{12}<1\)。令 \(u_i=\lambda_i^6/\sqrt{Z(12;12^3)}\)，故
\[
 \sum u_i\le B=P_6^{-1/2},\qquad \sum u_i^2=1,\qquad \sum u_i^4\ge Q_{12}.
\]
取 \(A\in(1/B,1)\)，置
\[
 v=\frac{1-A^2}{B-A},\qquad
 A^4+(B-A)v^3=Q_{12},\qquad T_k=A^k+(B-A)v^{k-1}.                     \tag{8}
\]
方程左侧关于 \(A\) 的导数为 \(2(A-v)(2A^2+2Av-v^2)>0\)，端点值为 \(P_6,1\)。于是
\[
 \boxed{\quad \sum u_i^k\le T_k\ (1<k<2),\qquad
               \sum u_i^k\ge T_k\ (2<k\le4).\quad}                    \tag{9}
\]
同一个 \(A,v\) 对全部这些阶次有效。若 \((B-A)/v\) 恰是整数，一项 \(A\) 和这么多项 \(v\) 同时取等。非整数时未声称对整数重数最优。[旧的六格三圆界](../../../../scalar/mixed_paired_renyi_aspect.md)在单个中间阶将首权下端与尾部 Hölder 组合，这里还保留冷端四次矩对首权和尾部的共同约束。

**证明。** 写 \(a=\max u_i,\ \gamma=k-1\)。若 \(a\ge A\)，对尾部按正权 \(u_i\) 用 Jensen。若其质量小于 \(B-a\)，可加入位于零的缺额。得到 \(k<2\) 时的上界和 \(k>2\) 时的下界
\[
 T_k(a)=a^k+(B-a)\left(\frac{1-a^2}{B-a}\right)^{k-1}.
\]
在 \(1/B<a<1\) 写 \(v_a=(1-a^2)/(B-a)\)，\(y=a/v_a>1\)。导数除以 \(v_a^{k-1}\) 是 \(k y^{k-1}-2(k-1)y+k-2\)，在 1 为零，之后随 \(k<2\) 递减、随 \(k>2\) 递增。故可用 \(T_k(A)\)。端点按连续性处理。

若 \(a<A,\ 0<\gamma<3,\ \gamma\ne1\)，用 \(C(x)=c_0+c_1x+c_3x^3\) 在 \(v\) 与 \(x^\gamma\) 相切，又在 \(A\) 相交。由切线余项，\(c_3\) 在 \(\gamma<1\) 时负，在 \(\gamma>1\) 时正。\(x^\gamma-C(x)\) 的二阶导数在正半轴至多一根，故函数在正半轴至多三根，重数计入。已知 \(v\) 双根、\(A\) 单根，结合无穷远的符号，\((0,A)\) 上差的符号为 \(c_3\) 的符号，接触点可等零。因此 \(\gamma<1\) 时 \(C\) 是上界且 \(c_0\ge0\)，\(\gamma>1\) 时它是下界且 \(c_0\le0\)。以 \(u_i\) 加权求和，用 \(\sum u_i\le B,\ \sum u_i^4\ge Q_{12}\) 即得相应方向的 \(c_0 B+c_1+c_3Q_{12}=T_k\)。\(k=4\) 是输入本身。

对于 \(6<n<12<M\le24\)，将 (9) 用在 (4) 的首轴分子，得到
\[
 Q_1\ge \frac{Z(M;12^3)}{Z(n;12^3)^{M/n}}
       \ge \frac{T_{M/6}}{T_{n/6}^{\,M/n}} .                          \tag{10}
\]
下列各行单独足够。下端从有理输入和 (8) 的根区间向下舍入。

| \(P_6\) | \(Q_{12}\) | \(n\) | \(M\) | (10) 的下端 |
|---:|---:|---:|---:|---:|
| .20 | .99985 | 10 | 18 | .99657329 |
| .60 | .99968 | 10 | 18 | .99649325 |
| .80 | .99949 | 10 | 18 | .99645740 |
| .90 | .99903 | 9 | 16 | .99095463 |
| .92 | .99877 | 9 | 16 | .99096534 |
| .93 | .99844 | 8 | 14 | .98245290 |

固定任意 \(P_6>0\)，让 \(Q_{12}\) 充分接近一便有 \(A\to1,v\to0\)，(10) 趋一。这个量词不提供与 \(P_6\) 无关的统一冷端门槛。原六步[普通纯度工作下端 .20549](../../../../scalar/mixed_paired_cold_absolute.md)可以提示 (3) 的设计规模。它和未来的十二步结果若要作联合统计判断，仍需统一的误差事件。

## 4　四轴同一压力模型能把旧递推拖到哪里

沿用[原压力反例](axis-proof.md)的线因子与体积因子，改成两条不同线谱和两种体积尺度。任意四条正整数周期 \(l_i\)，\(V=\prod_i l_i\)，取
\[
 Z(\boldsymbol l)=
 \prod_i\big[(1+a^{l_i/3})(1+b^{l_i/3})\big]^{V/l_i}
 (1+c^{V/1296})(1+10d^{V/81}),\qquad 0<a,b,c,d<1.                     \tag{11}
\]
任意轴作时间 \(t\)，其他三根线因子给一个常数的 \(t\) 次幂。本轴因子是两态谱的整数张量积，体积因子给两态与十一态谱。可各用 \(r I+(1-r)\mathbf1\mathbf1^T/N\) 实现首值 1、其余 \(r\) 的严格正对称核，故所有整数盒都具有一致的轴置换和正迹解释。对立方空间，真实隙为
\[
 \min\{-\log a/3,-\log b/3,-L^3\log c/1296,-L^3\log d/81\}.
\]
两模型都有正的大盒隙。它们反驳的是从热读数到某个比较法必能起步的推断，没有给出无隙 Wilson 场。

用下面代码中的两组十进有理数，均将同裸耦合的[三格三步 .08671](../../../../scalar/mixed_paired_matched.md)、[六格三步 .00053610](../../../../scalar/mixed_paired_half_box.md)、[六格六步 .80071](../../../../scalar/mixed_paired_expansion.md)三个普通点估计复现到 \(10^{-12}\)。模型 A 同时复现[十二格六步 .6130](../../../../scalar/mixed_paired_cold_absolute.md)，模型 B 落在其工作范围 \([.20549,1]\)。只拟合这四项普通纯度，未匹配平移、中心扭转或局域相关。

| 模型 | \(p_6(12^3)\) | \(p_9(12^3)\) | \(P=p_{10}(12^3)\) | \(p_{12}(12^3)\) | \(U=p_{12}(10,12,12)\) | (1) 左端 |
|---|---:|---:|---:|---:|---:|---:|
| A | .61300000 | .99570389 | .99910656 | .99996118 | .99996765 | .00086465 |
| B | .37833004 | .98382565 | .99583459 | .99972653 | .99977211 | .00396258 |

**模型 A。** 仅给六步纯度，即使向上给到 .614，原变长方案由 \(L=12,n=7\) 起做三次 \(12\to13\)，第三轴所报的下界已经小于 .584，低于二态支端点 \(2^{1-12/7}>.609\)。另一种直接把三轴翻倍、保持六步的尝试也会失去强度。三次准确的分母碰撞依次为 .99998058、.99996118、.99992237，三次扩轴后的六步纯度依次为 .37576901、.14120235、.01993810。它们由同一个压力式同时产生，不能指望把第一根轴的修正在后两根上重复使用就足够。改用 (3) 或单测九步都能过线。

**模型 B。** 原六步已在二态支外，直接九步和十步都未达到表中各自门槛。固定 \(n=10,M=18\) 时，(4) 的准确首轴分子是 .9962503895，低于该分支所用 .996426420。补入同盒另一方向后，首轴真实 \(Q_1=.9964547301\)。更粗的 (1) 也能判过。这说明保留很小的分母损失可能改变能否过线的判断。模型 B 不满足 (3) 的冷端要求。

以上只给有限裸耦合层面的条件推论。向指定连续族传递还需在同一物理尺度控制各细化层的输入、原四点配对和真空相。未把以上拟合当作原场证书。

## 5　复算

在项目根运行下行命令。只读本页和原区间程序，不写文件。沿用 [seed.py](../adaptive-seed/seed.py) 和[外向区间类](../../../../scalar/mixed_paired_fractional_scale.py)，前置判定使用 50 位十进制外向运算。只在打印模型小数时转浮点。

    python3 -B -c 'from pathlib import Path; p=Path("math_tools/handoffs/2026-12-03/corner-team/seed2-explore.md"); exec(compile(p.read_text().rsplit("~~~python\n",1)[1].split("~~~",1)[0],str(p),"exec"))'

~~~python
import sys
from decimal import Decimal as D
sys.path.insert(0,'math_tools/handoffs/2026-12-03/adaptive-seed')
from seed import I, n as nt, odds, propagate
def F(s,r):
    return (1+r.power(s))/(1+r).power(s)
P0=I('.996032')
lam=I('.89')
def capital(p):
    return (1+(2*p-1).sqrt())/2
def gate(p):
    a=capital(p)
    return (a.power(I(12)/5)+(1-a).power(I(12)/5)).power(I(5)/6)
half=I('.5')
assert (1-lam*I(7)/6*half.power(I(1)/6)).low>0
assert (half+lam*(1-half.power(I(7)/6))).high<D('.994')
assert (I('.96')+lam*(1-gate(I('.96')))).high<D('.996')
assert (1-capital(I('.96'))).high<D('.021')
e=I('.021')
assert (2*e.sqrt()/(3*(1-e))).high<D('.10')
assert (P0*I('.90')).low>lam.high
rs={(8,14):('.0128745883','.0160828148','.0202506935','.97995'),
    (9,16):('.0080782951','.0129439880','.0215229491','.98981'),
    (10,18):('.0041436985','.0091969837','.0225674889','.996032')}
need={}
for (n,M),(x,y,z,cut) in rs.items():
    s=I(12)/n
    eta=I(M)/n
    r1,r2,r3=map(I,(x,y,z))
    assert nt(M)==n
    assert F(eta,r1).low>F(s,r2).high
    assert F(eta,r2).low>F(s,r3).high
    assert (-eta*r3.ln()).low>(-2*odds(I('.9382')).ln()).high
    need[n]=F(s,r1)
    assert I(cut).power(eta/2).low>need[n].high
    print('time, length, first, certified lattice rate',n,M,need[n].high,
          propagate(M,512,p='.9382')['lattice_rate_lower'])
def envelope(P,Q,n,M):
    B=1/I(P).sqrt()
    def h(a):
        v=(1-a*a)/(B-a)
        return a*a*a*a+(B-a)*v*v*v
    lo,hi=(1/B).high,D(1)
    assert h(I(lo)).high<D(Q)<h(I(hi)).low
    for _ in range(90):
        mid=(lo+hi)/2
        val=h(I(mid))
        if val.high<D(Q): lo=mid
        else:
            assert val.low>D(Q)
            hi=mid
    A=I(lo,hi)
    v=(1-A*A)/(B-A)
    def T(k): return A.power(k)+(B-A)*v.power(k-1)
    return T(I(M)/6)/T(I(n)/6).power(I(M)/n)
for P,Q,n,M in [('.20','.99985',10,18),('.60','.99968',10,18),
                ('.80','.99949',10,18),('.90','.99903',9,16),
                ('.92','.99877',9,16),('.93','.99844',8,14)]:
    val=envelope(P,Q,n,M)
    print('two inputs',P,Q,n,val.low)
    assert val.low>need[n].high

models=[('A','.009764623956424679','.006802157796122727',
         '.08806884748942796','.05705209384029056'),
        ('B','.01677247017339826','.0001',
         '.05315418095962986','.05650104024845885')]
def logZ(*sides):
    V=1
    for l in sides: V*=l
    ans=sum((V//l)*((1+a.power(I(l)/3)).ln()+(1+b.power(I(l)/3)).ln()) for l in sides)
    return ans+(1+c.power(I(V)/1296)).ln()+(1+10*d.power(I(V)/81)).ln()
def pur(t,*C): return (logZ(2*t,*C)-2*logZ(t,*C)).exp()
def box(t,L): return pur(t,L,L,L)
def f(i):return float(i.low)
for name,*pars in models:
    a,b,c,d=map(I,pars)
    for t,L,v in [(3,3,'.08671'),(3,6,'.00053610'),(6,6,'.80071')]:
        out=box(t,L)
        assert D(v)-D('1e-12')<out.low<=out.high<D(v)+D('1e-12')
    P=box(10,12)
    U=pur(12,10,12,12)
    net=1-P-lam*(1-U)
    print(name,'p6 p8 p9 p10 p12, U, net',*[f(box(t,12)) for t in [6,8,9,10,12]],f(U),f(net))
    assert net.high<D('.003968')
    if name=='A':
        assert box(6,12).low>D('.612999999999') and box(6,12).high<D('.613000000001')
        assert box(12,12).low>D('.99985')
        print('fixed six, spatial doubling')
        for k in range(3):
            U0=pur(12,6,*([24]*k+[12]*(2-k)))
            P1=pur(6,*([24]*(k+1)+[12]*(2-k)))
            print(k+1,f(U0),f(P1))
    else:
        assert D('.20549')<box(6,12).low<box(6,12).high<D('.5')
        assert P.high<P0.low and box(9,12).high<D('.98981')
        v=(logZ(18,12,12,12)-I(18)/10*logZ(10,12,12,12)).exp()
        v1=(logZ(18,12,12,12)-I(12)/10*logZ(18,10,12,12)).exp()
        assert v.high<need[10].low and v1.low>need[10].high
        print('B exact numerator, first corrected',f(v),f(v1))
# Upper bounds on the old lower-bound iteration, using .614 above the A value.
s=I(12)/7
t=I(13)/7
r=odds(I('.614')).power(I(7)/6)
for _ in range(2):
    lo,hi=D('1e-20'),D(1)
    target=F(t,r)
    for __ in range(80):
        mid=(lo+hi)/2
        if F(s,I(mid)).low>target.high:lo=mid
        else:hi=mid
    assert F(s,I(lo)).low>target.high
    r=I(lo)
assert F(t,r).high<I(2).power(1-s).low
print('old step, third-axis bound at .614',F(t,r).high)
~~~
