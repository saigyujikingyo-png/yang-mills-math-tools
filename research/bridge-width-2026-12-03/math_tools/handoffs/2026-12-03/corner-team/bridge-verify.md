# 普通 Wilson 真空的试验空间计数与整圈条件方差

[原单面程序](../bridge-width/tower.py)的高斯无偏性、谱方向和计数成立。条件独立有两处，分别需要把相邻片搬到同一规范框，以及在给定完整欧氏外场后放开指定边。只给定同一空间片的其余边，真空波函数的平方一般不会因子化。

固定四维纯 SU(2) Wilson 作用，空间周期 \(L^3\)，\(\beta\ge2\)，\(V=L^3\)。用 \(T\) 表示含 Gauss 投影、未作中心或动量筛选的普通物理转移，\(P=T/\lambda_0\)。下表每一行都独立给出
\[
 \operatorname{Tr}P^m\ \ge\ (1+B^{-m})^N,\qquad m\ge1.             \tag{1}
\]

| 试验面 | N | 全带 B 上端 | \(\beta=2.299188\) | \(\beta=2.510363\) |
|---|---:|---:|---:|---:|
| 原底边，偶 \(L\ge4\) | \(V/2\) | 2639 | 2266 | 2079 |
| 三层同名底边，偶 \(L\ge4\) | \(V/2\) | 1681 | 1509 | 1420 |
| 整圈，\(6\mid L\) | \(V/6\) | **533** | **440** | **395** |

## 1. 整圈的几何和方差

取 \(xy\) 面，锚点 \((x,y,z)\) 满足 \(x+2y+3z=0\bmod6\)。在 \(6\mid L\) 时每个 \((y,z)\) 有 \(L/6\) 个横坐标可选，故 \(N=V/6\)。每面四边触及 13 个空间磁面，包括自身及同层四个近邻、四个 \(xz\) 面和四个 \(yz\) 面。同 z 层中，两个锚点的周期平面格距至少三，因为距离一或二的非零向量均不满足 \(\Delta x+2\Delta y=0\bmod6\)。相邻 z 层的平面格距至少二，因为距离至多一时该线性式不取余数 3。于是不同圈的 13 面集合不相交。电面在本片只含一条空间边。给定本片其余边和前后片及时间键后，各圈条件独立。

对一个圈，按环行方向把四边写成 \(u_j\)，逆向边先取共轭。令 \(Z=u_1u_2u_3u_4,\ p=\operatorname{Re}Z\)。该圈条件律相对于四份 Haar 的密度正比于
\[
 \exp\left(\beta p+\sum_{j=1}^4 h_j\cdot u_j\right),\qquad |h_j|\le5\beta .
\]
每条边在本圈外还有三个磁面与两个电面。记 Z 的 Haar 密度为 \(\rho\)，\(\ell=\log\rho\)。在单位三球面上有
\[
 \operatorname{Hess}\ell\ge-KI,\qquad K=\frac{9\beta}{4}.          \tag{2}
\]
证明取前缀 \(q_j=u_1\cdots u_j,\ q_0=1,\ q_4=Z\)，前三个前缀按独立 Haar 积分。沿任一单位测地线 \(Z(s)=e^{sA}Z\)，A 为单位纯虚四元数，换元 \(q_j(s)=e^{jsA/4}q_j\)。则 \(u_j(s)=q_{j-1}^{-1}e^{sA/4}q_j\)，二阶导为 \(-u_j(s)/16\)。外场对数积分的二阶导等于二阶导的平均加一阶导的方差，故至少为 \(-4\cdot5\beta/16\)。本圈对数权另付 \(-\beta\)，合为 (2)。

**D 二次式的来源。** 所有期望均按上述单圈条件律。置 \(D=E(1-p^2)=E|\nabla p|^2,\ J=E[p\nabla p\cdot\nabla\ell]\)。单位三球上 \(\Delta p=-3p,\ \operatorname{Hess}p=-p I\)。对 \(\rho p\nabla p\) 和 \(\rho p^2\nabla\ell\) 的散度积分分别给
\[
 J=3-4D,\qquad E[p^2|\nabla\ell|^2]=-E[p^2\Delta\ell]-2J
 \le3K(1-D)-2J .
\]
用 Cauchy 得 \(J^2\le D[3K(1-D)-2J]\)，即
\[
 (8+3K)D^2-(18+3K)D+9\le0,\qquad
 D\ge\frac6{6+K+\sqrt{K^2+4}}\ge d=\frac{3K}{K^2+3K+1}.          \tag{3}
\]
最后用了 \(\sqrt{K^2+4}\le K+2/K\)。

令 \(\mathcal L=-\Delta-\nabla\ell\cdot\nabla\)。分部积分和 (2) 给
\[
\begin{aligned}
 E[(p-Ep)\mathcal Lp]&=D,\\
 E[(\mathcal Lp)^2]&=E[\nabla p\cdot\nabla\mathcal Lp]
 =3D-E[\operatorname{Hess}\ell(\nabla p,\nabla p)]+J\le3+(K-1)D .
\end{aligned}
\]
所以 \(\operatorname{Var}(p)\ge D^2/[3+(K-1)D]\)。若单面高斯噪声为 \(F+H(1-p^2)\)，\(F,H\ge0\)，则
\[
 1+\frac{E[\mathrm{噪声}]}{\operatorname{Var}(p)}
 \le 1+\frac{(F+Hd)[3+(K-1)d]}{d^2}=:B_2 .                       \tag{4}
\]
这里右侧代入 d 合法，因为展开后关于 D 的各项只有非负系数的 \(D^{-2},D^{-1},1\)。

## 2. 无偏性和条件方向

令 \(X,Y\) 是相邻真空片，用本步时间键将 Y 搬入 X 的规范框。普通真空波函数 \(\phi_0\) 与空间磁权平方根 M 均规范不变，因此在此框中联合密度正比于
\[
 M(X)\phi_0(X)\,e^{\beta X\cdot Y}\, M(Y)\phi_0(Y).
\]
引入 \(G=\sqrt\beta(X+Y)+\xi\)，其中 \(\xi\) 是独立标准实高斯向量。给 G 后，两片条件独立同分布，因高斯密度中的交叉项抵消 \(e^{\beta X\cdot Y}\)。写 \(t=1/\beta,\ \lambda=1/(1+15t),\ U=G/\sqrt\beta-Y=X+\sqrt t\,\xi\)。对第 i 圈的四边作多仿射延拓 \(p_i\)，置
\[
 A_i=p_i(U)\left[1+\frac{\lambda}2(4+24t-|U_i|^2)\right].
\]
其中 \(|U_i|^2\) 是四条边共 16 个实坐标的平方和。四次齐次调和性给 \(E[p_i(U)|U_i|^2\mid X,Y]=(4+24t)p_i(X)\)，故 \(E[A_i\mid X,Y]=p_i(X)\)。各圈无公共边，所以给定两片后各噪声独立。

令 \(x=p_i(X)^2,\ r=1-2ty\)。完成平方后 16 维高斯给 \(r^{-8}e^{4y/r}\)，新均值为 \(X_i/r\)，方差为 \(t/r\)。再提取四次多仿射平方的 \(r^{-8}\)，得到
\[
 E[e^{y|U_i|^2}p_i(U)^2\mid X,Y]
 =r^{-16}e^{4y/r}\left[x+\frac{(1+4tr)^4-1}{4}\right].
\]
括号内来自非空噪声边集，大小 j 的项各贡献 \(4^{j-1}(tr)^j\)。对 y 取零到二阶导数就得
\(\operatorname{Var}(A_i\mid X,Y)=F+H(1-x)\)，具体计算在文末。\(F\ge0\) 是 \(x=1\) 的方差，\(H=8\lambda t-(4t+32t^2)\lambda^2\ge0\)。

对总次数至多 k 的多仿射多项式 f 置 \(A=f((A_i))\)。先积掉辅助高斯，二阶矩只再依赖 X。其后给定第 1 节所述欧氏环境，使各 \(p_i\) 条件独立，条件均值为 \(m_i\)，方差为 \(v_i>0\)。在基 \(\prod_{i\in S}(p_i-m_i)\) 下展开 f，系数记为 \(b_S\)。给定环境后，\(A_i\) 也相互独立，均值 \(m_i\)，方差不超过 \(Bv_i\)。故
\[
 E[|A|^2\mid环境]\le\sum_{|S|\le k}|b_S|^2B^{|S|}\prod_{i\in S}v_i
 \le B^k E[|f|^2\mid环境].
\]
这里 B 可取 (4)。A 只读 \(G,Y\)，而 \(E[A\mid X,Y]=f(X)\)。给 G 后用条件独立和 Cauchy，
\[
 \|f\|^4=|E[\overline{f(X)}A]|^2
 \le E|E[f(X)\mid G]|^2\,E|A|^2
 =\langle f,Pf\rangle E|A|^2 .
\]
内积按真空片边缘，等价于物理 Haar 空间中取向量 \(\phi_0 f\)。所以所有这些向量的 Rayleigh 商至少为 \(B^{-k}\)。

## 3. 谱计数和动量

条件方差严格为正，中心化变换可逆，故次数至多 k 的空间维数是 \(D_k=\sum_{j\le k}\binom Nj\)。由 min–max，按降序排列的 \(P\) 的前 \(D_k\) 个本征值至少是 \(B^{-k}\)。第 \(D_{k-1}+1\) 至 \(D_k\) 的一段恰有 \(\binom Nk\) 个，逐段求 m 次幂即得 (1)。不同打包方案的下端可取较大者，不能直接加上各自的非真空部分。

整圈打包对偶平移群 \(G_2=(2\mathbb Z/L)^3\) 的子群
\(H_0=\{g\in G_2:g_x+2g_y+3g_z=0\bmod6\}\) 不变。其阶为 \(V/24=N/4\)，作用自由，故一次单项式有四个不变方向。其余 \(N-4\) 个方向与 H₀ 不变空间正交，当然也与 \(G_2\) 不变空间正交。由相同的 min–max，
\[
 \operatorname{Tr}[(I-\Pi_{G_2})P^m]\ge(N-4)B^{-m}.
\]
这里分母用真空本征值的 m 次幂，若要热概率还须除以全热迹。原底边方案可用整个 \(G_2\)，次数 k 的不变维数是群中各 g 的不变 k 元子集数的平均。每个 g 的轨道长度都是其阶 o，因而计数为 \(\binom{N/o}{k/o}\) 或在 \(o\nmid k\) 时为零，与原程序一致。

在两档生产盒，分别取整圈 \(B=440,395\)，\(\log\operatorname{Tr}P^m\ge N/(1+B^m)\) 的下端为 \(3.9689\,10^{-14}\) 与 \(1.5970\,10^{-28}\)。这是热迹的下端，不能由此推出质量间隙下端。

## 4. 保留原来 \(V/2\) 个面时的加强

取锚点坐标和为偶数的 \(xy\) 面。四边无重叠，底部 x 边互不共面。记 \(a(s)=z'(s)/z(s)\)，\(z(s)=\int_{S^3}e^{s u_0}du\)，\(\tau(s)=a(s)/s,\ v(s)=a'(s)\)。倾斜 Haar 的横、纵方差为 \(\tau,v\)。令 \(r=6\beta\)。

给定完整环境仅放一条底边时，[单边分部积分](../../../../scalar/shear_temporal_noise.md)给 \(v(s)\ge3\tau(s)/(3+2s),\ \tau(s)\ge1/(4+s)\)。若 p 的坐标轴平行外场，\(E(1-p^2)=3\tau(s)\)。若垂直则 \(E(1-p^2)=1-\tau(s)\)。任意方向按平方投影线性组合，得
\[
 E(1-p^2)\le(3+2r)\operatorname{Var}p,\qquad
 B_0=1+(3+2r)[(4+r)F/3+H] .
\]

将每条底边在前后相邻两层的同名 x 边也放开，给定最外侧 \(-2,+2\) 两片及中间三层其余边，时间键固定或取时间规范。不同的三边列仍条件独立。中央边的场为 \(h=\beta(C+V_++V_-)\)，\(|C|\le4\)，其中 \(V_\pm\) 是两邻边在同一规范框的像。给定中央边后，\(V_\pm\) 相互独立，各自场强至多 r。于是 \(s=|h|\le r\)，并且对 p 的单位坐标轴的垂直投影 Q 有
\[
 E s^2\le\beta^2(18+16a(r)+2a(r)^2),\qquad
 E|Qh|^2\ge2\beta^2[2\tau(r)+v(r)].
\]
第一项展开平方后用邻边的均值范数。第二项保留独立条件方差，三维投影至少留两个横向及一个纵向本征值。给定两邻边时 p 方差为 \(v(s)+[\tau(s)-v(s)]|Qh|^2/s^2\)。再取平均用全方差，前面的 \(E(1-p^2)\) 上界仍有效。

以下给出所需标量界。写 \(y=1/r\)，\(T_+=1-3y/2+3y^2/8+y^3/2,\ V_-=1-3yT_+-T_+^2\)。对 \(r\ge12,\ 0\le s\le r\)，
\[
 v(s)\ge V_-+\frac65\frac{r^2-s^2}{r^4},\qquad
 \frac{\tau(s)-v(s)}{s^2}\ge\frac{\tau(r)-v(r)}{r^2},\qquad
 \tau(r)-v(r)\ge y-3y^2 .
\]

* \(a'=1-3a/s-a^2>0\)。近零 \(a=s/4-s^3/96+O(s^5)\)。若 \(a''\) 首次从负侧碰零，则此点 \(a'''=-2(a')^2+6(a'-a/s)/s^2<0\)，矛盾，故 v 递减。置 \(w=s^2,\ U(w)=\tau(s)\)，则 \(U'<0,\ 2wU'=1-4U-wU^2\)。近零 \(U''>0\)，若首次碰零则 \(2wU'''=-2U'(2U+wU')>0\)，矛盾。因此 \(-2U'=(\tau-v)/s^2\) 递减。
* 对 \(s\ge7\)，用 \(h=1/s\) 写 \(T_0=1-3h/2+3h^2/8\)。Riccati 比较给 \(T_0\le a(s)\le T_0+h^3/2\)。文末有理核对 s 为 7 的初值及两侧微分余量。这也给 \(V_-\le v(r)\le3y^2/2\) 和 \(\tau(r)\ge y-3y^2/2\)。在这个区间，\((2a+3h)(1-3ha-a^2)-3h^2a\) 对 a 递减，代入上端得 \(-s^3v'(s)>12/5\)。积分给 \(v(s)\ge v(r)+(6/5)(s^{-2}-r^{-2})\)。当 \(s<7\) 用 \(v(s)\ge v(7)\) 和 \(r^2\ge98\) 即可。

合并得到三边列条件下
\[
 \operatorname{Var}p\ge C_*=
 V_-+\frac65\frac{(18-16T_+-2T_+^2)y^2}{36}
 +\frac{(y-3y^2)(2y-3y^2+V_-)}{18},\qquad
 B_1=1+F/C_*+(3+2r)H .
\]

## 5. 独立复算

以下按有理系数重建生成函数，三个全带上界都检查 \(\beta-2\) 中分子分母系数严格为正。另对两档几何逐个枚举 13 个面和偶平移子群。

~~~bash
python3 -B - <<'PY'
from itertools import product
from fractions import Fraction as Q
import sympy as s
t,l,p,y,h,b=s.symbols("t l p y h b")
R=1-2*t*y
gen=R**(-16)*s.exp(4*y/R)*(p+((1+4*t*R)**4-1)/4)
z=1+l*(2+12*t)
A2=sum(a*gen.diff(y,j).subs(y,0) for j,a in enumerate([z*z,-z*l,l*l/4]))
f=s.factor((A2-p).subs(p,1))
g=s.factor(A2.subs(p,0)-f)
assert s.expand(A2-p-f-g*(1-p))==0
f,g=[s.cancel(a.subs(l,1/(1+15*t))) for a in [f,g]]
u=t/6
T=1-s.Rational(3,2)*u+s.Rational(3,8)*u**2+u**3/2
v=s.factor(1-3*u*T-T**2)
c=v+s.Rational(6,5)*(18-16*T-2*T**2)*u**2/36+(u-3*u*u)*(2*u-3*u*u+v)/18
K=9/(4*t)
d=3*K/(K*K+3*K+1)
B0=1+(3+12/t)*((4+6/t)*f/3+g)
B1=1+f/c+(3+12/t)*g
B2=1+(f+g*d)*(3+(K-1)*d)/d**2
for fun,M in [(B0,2639),(B1,1681),(B2,533)]:
    num,den=s.cancel((M-fun).subs(t,1/(2+b))).as_numer_denom()
    assert all(a>0 for a in s.Poly(num,b).all_coeffs()+s.Poly(den,b).all_coeffs())
for r in [s.Integer(2),s.Rational('2.299188'),s.Rational('2.510363')]:
    print(r,*(float(fun.subs(t,1/r)) for fun in [B0,B1,B2]))
# Enclose t(7) = z'(7)/z(7) and check both Riccati comparison signs.
a=Z=Q(1)
D=Q(0)
for n in range(1,49):
    a*=Q(49,4*n*(n+1)); Z+=a; D+=2*n*a/7
q=Q(49,4*48*50)
x=Q(1,7)
t0=1-3*x/2+3*x*x/8
assert D/(Z+a*q/(1-q))>t0
assert (D+96*a*q/(7*(1-q)))/Z<t0+x**3/2
r=1-s.Rational(3,2)*h+s.Rational(3,8)*h**2
for T0,eps in [(r,-1),(r+h**3/2,1)]:
    cmp=s.cancel(eps*(-h**2*T0.diff(h)-1+3*h*T0+T0**2)/h**3)
    num,den=s.cancel(cmp.subs(h,1/(7+b))).as_numer_denom()
    assert all(a>0 for a in s.Poly(num,b).all_coeffs()+s.Poly(den,b).all_coeffs())
T0=r+h**3/2
V0=1-3*h*T0-T0**2
slope=s.cancel(((2*T0+3*h)*V0-3*h*h*T0)/h**3)
assert all(a<0 for a in s.Poly(slope.diff(h),h).all_coeffs())
assert slope.subs(h,s.Rational(1,7))>s.Rational(12,5)
for L,m,B in [(12,6,440),(24,12,395)]:
    pts=[v for v in product(range(L),repeat=3) if (v[0]+2*v[1]+3*v[2])%6==0]
    N=len(pts)
    assert N==L**3//6 and sum(all(i%2==0 for i in v) for v in pts)==N//4
    faces=set()
    for x,y,z in pts:
        S={(0,(x+i)%L,(y+j)%L,z) for i,j in [(0,0),(1,0),(-1,0),(0,1),(0,-1)]}
        S|={(1,x,(y+i)%L,(z-j)%L) for i,j in product(range(2),repeat=2)}
        S|={(2,(x+i)%L,y,(z-j)%L) for i,j in product(range(2),repeat=2)}
        assert len(S)==13 and not S&faces
        faces|=S
    print(L,N,float(Q(N,1+B**m)),float(Q(N-4,B**m)))
PY
~~~
