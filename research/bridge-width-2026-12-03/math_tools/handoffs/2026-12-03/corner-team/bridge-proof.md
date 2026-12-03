# 时间键整层积分后的换接面积界

**结论。** 两张独立的普通 Wilson 圆在一处交换副本的时间接法。即使把这层两副本的时间键全部精确积分，只保留缝两侧的四张空间片，也有严格面积界。设空间为周期 \(L^3\)，\(L\ge4\)，圆长 \(m\ge4\)，裸耦合 \(\beta>0\)，\(V=L^3\)。直连和交叉的归一律分别记为 \(\mu,\nu\)，亲和度为 \({\cal A}=\int\sqrt{d\mu\,d\nu}\)。则
\[
 {\cal A}\le(1-\epsilon_\beta)^N\le e^{-N\epsilon_\beta},
 \qquad N\ge V/23,\qquad N=V/6\quad(6\mid L).                     \tag{1}
\]
下文给出 \(\epsilon_\beta>0\) 的原式。两处不共端片的切口也适用，若 \(6\mid L\) 可取 \(N=2V/6\)。该界适用于共同保留场坐标不动的换标。常数很小。对两档生产格，另一个单方环证人给出的实际数值更强。

| \(L,m,\beta\) | 每块 \(\epsilon_\beta\) 严格下端 | 单方环 \(1-{\cal A}\) 严格下端 |
|---|---:|---:|
| \(12,6,2.299188\) | \(1.424\,10^{-32}\) | \(5.634\,10^{-10}\) |
| \(24,12,2.510363\) | \(1.707\,10^{-35}\) | \(5.270\,10^{-10}\) |

两项可取较大者，不能将二者相乘来放大。数值不支持在这两档规模直接换接已经失效的判断。[保留所有时间键或一个棋色时的上界](../net-orbit/SEAM.md)强得多。

## 1. 两种接法的充分统计量

空间片上的边 \(U_e\) 是单位四元数，半迹为实部，所有 Haar 概率归一。写
\[
 z(s)=\int_{S^3}e^{su_0}\,du
 =\sum_{n\ge0}\frac{(s^2/4)^n}{n!(n+1)!},\qquad
 t(s)=\frac{z'(s)}{z(s)},\quad a=t(\beta),\quad c_\beta=t'(6\beta).
\]
缝核中每条电面使用归一权 \(k_\beta(x,y)=e^{\beta x\cdot y}/z(\beta)\)。令
\[
 D(X,Y)=\int \prod_{e=(i,j)} k_\beta(X_e,g_iY_e g_j^{-1})\prod_i dg_i .
\]
把四张空间片依次记成下片 \(X,X'\) 和上片 \(Y,Y'\)。同一未归一正基底上，直连与交叉各自只多出
\[
 D(X,Y)D(X',Y'),\qquad D(X,Y')D(X',Y).
\]
基底含其余时间层和所有磁面。故给定四片，两律的其余场条件分布严格相同。亲和度和总变差在只保留四片、保留全部空间历史、再补回所有非缝时间键时完全相等。下文补回共用的非缝场用于证明。这个等式也适用于同时交换两处切口，只需保留两处端片。

直连的全配分为 \(Z(m)^2\)，单切口交叉为 \(Z(2m)\)，双切口为 \(Z(m)^2\)。这里 \(Z(n)=\operatorname{Tr}T^n\) 是物理全空间的普通周期迹，含 Gauss 投影，保留所有中心扇区。交叉是副本置换。没有插入空间平移、中心扭转或电通量投影。若记配分比 \(b\)，则 \(b\le1\)。等先验直接 Metropolis 接受率满足
\[
 \int\min(d\mu,b\,d\nu)\le\min\{\sqrt b\,{\cal A},\,1-\operatorname{TV}(\mu,\nu)\}.
\]
二标签热浴换接概率至多为 \(\sqrt b\,{\cal A}/2\)。

## 2. 五条空间边足以分辨接法

选一个空间 \(xy\) 方环。在第一副本下片放开它的四条边，在同副本上片放开同一圈的一条边。其余空间边和非缝时间键先给定。用 \(P_X,P_Y,P_{Y'}\in[-1,1]\) 记三个对应方环的半迹。先观察上片释放的边，再观察下片四边。

给定上片后，令 W 为涉及这四条下边的全部**非缝**权，略去无关常数。它在两种接法中相同，且
\[
 W=\exp\left(\beta P_X+\sum_{e\subset X} h_e\cdot X_e\right),
 \qquad |h_e|\le4\beta .                                          \tag{2}
\]
每条下边除本方环外还有三个磁面和一个向前一层的电面。\(L\ge4\) 时这些面各只含一条释放的下边。

把这四边的两种条件律分别写成 \(W\,dP/Z_P\) 和 \(W\,dQ/Z_Q\)。去掉 W 后，给定隐藏的缝时间键，P 是四条独立 \(k_\beta\) 边的混合，中心为 \(g_iY_e g_j^{-1}\)，Q 的中心换成 \(g_iY'_e g_j^{-1}\)。两边的混合权允许完全不同。每条边的条件均值为 a 乘中心，反向边的共轭是实线性。沿闭路相乘时顶点规范旋转逐个消去，因此
\[
 E_P P_X=a^4P_Y,\qquad E_Q P_X=a^4P_{Y'}.                          \tag{3}
\]
该等式对任意隐藏时间键的分布成立。它用到全部四条下边是一个闭圈。只保留单条开放边时中心旋转不会消掉。

由 \(\int e^{\pm h\cdot x}k_\beta(x,u)\,dx=z(|\beta u\pm h|)/z(\beta)\)，有
\[
 E_P W^{\pm1},\ E_Q W^{\pm1}\le M_\beta,\qquad
 M_\beta=e^\beta\left[\frac{z(5\beta)}{z(\beta)}\right]^4 .
\]
令 \(\Delta=P_Y-P_{Y'}\)，\(F=P_X-a^4(P_Y+P_{Y'})/2\)，\(B=1+a^4\)。记恢复 W 的两条件律的亲和度为 \(A_X\)。由 (3)，试函数 \(F/W\) 的两均值之差为 \(a^4\Delta(Z_P^{-1}+Z_Q^{-1})/2\)。将两概率密度之差写成平方根的差乘和，用 Cauchy 得
\[
 \frac{a^8\Delta^2}{4}(Z_P^{-1}+Z_Q^{-1})^2
 \le4(1-A_X)B^2 M_\beta (Z_P^{-1}+Z_Q^{-1}) .
\]
从而
\[
 1-A_X\ge\frac{a^8\Delta^2}{8(1+a^4)^2 M_\beta^2}.                 \tag{4}
\]

上片只放一条边，使 \(P_Y\) 成为该四元数的单位线性坐标。再给定所有其他原场，包括缝时间键后，它是场强 \(s\le6\beta\) 的指数倾斜 Haar。协方差的纵向和横向本征值分别为 \(t'(s)\) 和 \(t(s)/s\)，均至少为 \(c_\beta>0\)。因此对任一接法均有 \(E\Delta^2\ge c_\beta\)，也允许对未知环境作任意混合。

为核对这一纵向下界，正级数给 \(t'=1-3t/s-t^2\)，导数也是方差。近零 \(t=s/4-s^3/96+O(s^5)\)。若 \(t''\) 从负侧首次碰到零，则在该点 \(t'<t/s\)，而
\[
 t'''=-2(t')^2+6(t'-t/s)/s^2<0 ,
\]
与首次碰零矛盾。故 \(t'\) 递减且 \(t'\le t/s\)，零点取连续值。

以 \(p_Y,q_Y\) 表示上边的两边缘密度，将 \(\sqrt{p_Yq_Y}\le(p_Y+q_Y)/2\) 代入五边联合的亲和度 \(\int\sqrt{p_Yq_Y}\,A_X\)。由 (4) 得到每块统一上端 \(1-\epsilon_\beta\)，其中
\[
 \boxed{\displaystyle
 \epsilon_\beta=\frac{c_\beta\,a^8}{8(1+a^4)^2 M_\beta^2}>0 .}      \tag{5}
\]
所有实际分辨量均由闭圈半迹给出。W 在原场中是非缝面权的乘积，补回的非缝变量只用于控制条件律。

## 3. 条件链如何给面积

取多个下圈，任何两个都不落在同一磁面上，即不存在磁面同时含来自两圈的释放边。上片选其对应的一条边。先观察全部块外场，其后逐块观察。对每个已给出的前缀，尚未观察的其他块不会进入 (2)。先固定缝时间键，积分后面的块，产生的因子与当前四条下边无关，因而 (3) 的未知混合论证逐个前缀仍然成立。上边的条件方差下界可先给定完整环境，再取条件期望。故从最后一块向前依次积分条件亲和度，每一块都付出同一因子 \(1-\epsilon_\beta\)。这里没有假设各块边缘独立。

在同一 z 层，两个 \(xy\) 圈的锚点平面格距至少三即无冲突。相邻 z 层只需平面格距至少二。以周期最短格距计，冲突图每点至多有 \(12+2\cdot5=22\) 个邻点，贪心选出至少 \(V/23\) 个。若 \(6\mid L\)，用
\[
 x+2y+3z=0\pmod6
\]
恰得 \(V/6\) 个。两切口不共片时，在第二切口用余数 3。相同空间边不会被两类同时选择，故即使两个切口只隔一个非缝时间步，也没有非缝电面同时触及两块。一般 L 的双切口只选第一处的块即可。由此得 (1)。

## 4. 生产盒更强的单方环界

用四张端片上的同一方环，置
\[
 G=(P_X-P_{X'})(P_Y-P_{Y'}),\quad
 R_\beta=\frac{(1+4/\beta)^4-1}{4},\quad \kappa=\frac m{m-2}.
\]
有
\[
 \boxed{\displaystyle
 1-{\cal A}\ge\frac{c_\beta^3}{4(R_\beta+\kappa c_\beta)^2},\qquad
 \operatorname{TV}(\mu,\nu)\ge\frac{c_\beta^2}{2(R_\beta+\kappa c_\beta)} .} \tag{6}
\]
这条证明用[同一普通热圆的逆一步](../../../../scalar/shear_charged_inverse.md)式 (1)–(2)。记 \(W_j^{(n)}=\operatorname{Tr}(T^{n-j}fT^j f)/Z(n)\)，取 \(f=P-\langle P\rangle_n\)。四边多仿射延拓在共轭边上仍线性。各坐标独立的方差 \(1/\beta\) 高斯噪声中，含 h 条噪声边的每一项给实部方差 \(4^{h-1}\beta^{-h}\)，不同支撑正交。故
\[
 W_{-1}^{(n)}\le W_1^{(n)}+R_\beta\le W_0^{(n)}+R_\beta .
\]
下文用的是原热迹的正谱和，负指数按该式控制。逆一步的高斯分解只要求正耦合及普通热迹，时间奇偶不影响迹配对。

写 \(u=W_0^{(m)},\ v=W_0^{(2m)}-W_m^{(2m)}\)。单边释放给 \(u\ge c_\beta\)。倍圆上释放相差 m 的对应两边，给定其余后独立，方环差的二阶矩至少为 \(2c_\beta\)，所以 \(v\ge c_\beta\)。单切口接成倍圆时
\[
 E_\mu G=2W_1^{(m)},\qquad
 E_\nu G=-2[W_1^{(2m)}-W_{m-1}^{(2m)}] .
\]
短圆 Cauchy 给 \(W_1^{(m)}\ge u^2/(R_\beta+u)\)。对倍圆，将两个方向的物理跃迁配对，取 \(x=\lambda_{\rm 小}/\lambda_{\rm 大}\in(0,1)\)。相等本征值在下列差中消失。除共同正权外，\(v,\ W_1-W_{m-1},\ W_{-1}-W_m\) 的各对贡献分别为
\[
 (1-x^m)^2,\quad x(1-x^{m-2})(1-x^m),\quad x^{-1}(1-x^{m+1})^2.
\]
用
\[
 \frac{1-x^m}{x(1-x^{m-2})}
 =x^{-1}+\frac{x^{m-3}(1+x)}{1+\cdots+x^{m-3}}
 \le x^{-1}+\frac2{m-2}
\]
对前两个差作 Cauchy，得到
\[
 W_1^{(2m)}-W_{m-1}^{(2m)}
 \ge\frac{v^2}{W_{-1}^{(2m)}-W_m^{(2m)}+2v/(m-2)}
 \ge\frac{v^2}{R_\beta+\kappa v}.
\]
于是 \(E_\mu G-E_\nu G\ge2(u+v)c_\beta/(R_\beta+\kappa c_\beta)\)。又 \(E_\mu G^2\le8u,\ E_\nu G^2\le8v\)，因为第二个差至多为 2。对两概率密度的平方根差作 Cauchy，得
\[
 (E_\mu G-E_\nu G)^2\le4(1-{\cal A})(E_\mu G^2+E_\nu G^2).
\]
合用 \(u+v\ge2c_\beta\) 和 \(|G|\le4\) 即为 (6)。双切口时把两段重新编号，G 在交叉律的分布是原律中 \(-G\) 的分布，故设 \(v=u,\ \kappa=1\) 即可。

## 5. 范围和复算

(1) 对每个固定 \(\beta>0\) 随切面体积指数下降，系数没有在连续极限中保持统一。对任一已冻结的四片端点，条件亲和度无需满足面积界。预先运输空间片、分段改变耦合、让中间窗更新空间场会改变比较对象。若删去更多端片信息，亲和度一般会增大。以上推导没有把直接换接困难等同于普通圆纯度小。

以下只用有理数，正级数从第 64 项起同时包住 z 及其导数，另核验生产格每圈的 13 个磁面没有冲突。两栏下端皆按严格方向舍入。

~~~bash
python3 -B - <<'PY'
from fractions import Fraction as F
from math import factorial
def zpair(s):
    # Positive sums for z and z', with an upper geometric remainder.
    a=z=F(1)
    zp=F(0)
    for j in range(1,65):
        a*=s*s/(4*j*(j+1))
        z+=a
        zp+=2*j*a/s
    r=s*s/(4*64*66)
    return z,z+a*r/(1-r),zp,zp+128*a/s*r/(1-r)
def elo(s):
    a=y=F(1)
    for j in range(1,65):
        a*=s/j
        y+=a
    return y+a*(s/65)/(1-s/65)
for l,m,b,ca,cs in [(12,6,F('2.299188'),F('1.424e-32'),F('5.634e-10')),
                    (24,12,F('2.510363'),F('1.707e-35'),F('5.270e-10'))]:
    z,Z,d,D=zpair(b)
    t=d/Z
    y,Y,h,H=zpair(6*b)
    u=H/y
    c=1-3*u/(6*b)-u*u
    M=elo(b)*(zpair(5*b)[1]/z)**4
    area=c*t**8/(8*(1+t**4)**2*M**2)
    R=((1+4/b)**4-1)/4
    k=F(m,m-2)
    single=c**3/(4*(R+k*c)**2)
    assert c>0 and area>ca and single>cs
    print(l,'t,c,M,area,single',*(float(j) for j in (t,c,M,area,single)))
    def key(a):
        x,y,z=a
        return (x+2*y+3*z)%6
    from itertools import product
    for k in (0,3):
        pts=[a for a in product(range(l),repeat=3) if key(a)==k]
        assert len(pts)==l**3//6
        faces=set()
        for x,y,z0 in pts:
            B={(0,(x+i)%l,(y+j)%l,z0) for i,j in [(0,0),(1,0),(-1,0),(0,1),(0,-1)]}
            B|={(1,x,(y+j)%l,(z0-h)%l) for j,h in product(range(2),repeat=2)}
            B|={(2,(x+j)%l,y,(z0-h)%l) for j,h in product(range(2),repeat=2)}
            assert len(B)==13 and not faces&B
            faces|=B
    assert all((i+2*j)%6!=3 for i,j in [(0,0),(1,0),(-1,0),(0,1),(0,-1)])
PY
~~~
