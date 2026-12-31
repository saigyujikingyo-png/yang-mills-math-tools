# 一个有限次数的短边判据及全部相邻长边的积分界

沿 [#315 Tilt](Tilt.md)、[Profile](Profile.md)、[Rigid](Rigid.md) 的同史条件及 [Peak](Peak.md) 的记号。固定充分大整数 \(m\)，在任一充分晚的 A277.9 峰上，\(T\) 为原网格长边，\(A(x)\) 为短边 \((x,1,1)\) 作空间时的首指数，\(t=T_x\) 解 \(Z(t,x)=2h\)，\(h=h_n\)。换轴读
\[
  M(Y,x)=\sum_i k_i(Y)^2 e^{x\mu_i(Y)},\qquad
  R(Y,x)=M(Y,x)/Z(Y,x).
\]
\(k_i\) 为长边真实有符号整数，按全部副本求和。以下没有频率截断。

## 结论

可选只依赖 \(m\) 和同史常数的固定区间 \(I=[1-d_m,1+d_m]\)，在其上有**同一只**实解析函数 \(G_T\) 满足
\[
 \boxed{
 \sup_{T/2\le Y\le2T}R(Y,x)\le C_m T^5 G_T(x),\quad
 1\le G_T\le C_m T,\quad \int_I G_T\,dx\le C_m .}                    \tag{H2}
\]
该函数只用首簇的普通热轴谱构造，无须标记或缝的额外假设。对每个 \(b>0\)，\(\{G_T>b\}\) 至多有 \(C_m\log T\) 个分支，且单调性区间的分割可与 \(b\) 无关。因而
\[
  \left\{x\in I:\sup_{T/2\le Y\le2T} R(Y,x)> b T^5\right\}
\]
可用至多 \(C_m\log T\) 个区间覆盖，总长至多 \(C_m/b\)。在足够早于校准点的段，另有
\[
    T/2\le Y\le T_x-B_m\log T\quad\Longrightarrow\quad
                    R(Y,x)\le C_m T^3 .                              \tag{H3}
\]
增大 \(B_m\) 可以把 H3 的右端降到任意预先指定的负幂。

H2 的积分包括每个短边重新校准的 \(T_x\)、[实际热容最大点](Peak.md)和完全不移动的原长边 \(Y=T\)，以及让长边依赖短边作任意选择。没有由此得到 \(x=1\) 上的一般 \(O_m(T^5)\)。第 4 节给出障碍和可检验的充分条件。

## 1　一个固定秩的解析矩阵

在一的固定邻域内，存在共同半径的复盘和大小 \(d\le C_m\) 的实轴厄米全纯矩阵 \(H(x)\)，谱恰为最上面的 \(d\) 个 \(\lambda_i(x)\)。它与若干固定阶导数有共同上端。余根低于首值一个固定量。矩阵可逐层选，允许 \(d\) 变化。

为直接得到**真谱**而避免近碰撞的导数问题，可在 [#313 N1](../physical-plateau313/Operator.md) 取幂和
\[
             P_l(x)=e^{-Cl} Z(l,x),\qquad l=1,2,\ldots .
\]
对 \(\Re x\) 在一附近，沿短轴取模，沿长轴留一时的首因子，得
\( |P_l(x)|\le C_n e^{-l}\)
只须令 \(C\) 大于紧段上首指数上端加一。前常数可依层。实径的行列式系数有阶乘上端，复盘有几何上端，用 [#302 C6–8](../physical-peakturn302/Cone.md) 的矩形两常数论证缩盘得阶乘正幂界，行列式在单位圆内无零。N1 给实径正紧、复盘范数至多一的 \(B(x)\)，实径非零谱为 \(e^{\lambda_i(x)-C}\)。

在 \(x=1\) 用 A277.2，在 \([1/(2m),3/(4m)]\) 选距全部指数至少 \(c_m>0\) 的分点。指数化后仍有固定谱间隔。用 Riesz 围道取 \(B(x)\) 的上簇投影 \(P(x)\)，再缩盘使 \(\|P(x)-P(1)\|\le1/4\)。在 \(P_0=P(1)\) 的像上用
\[
 V(x)=P(x)P_0[P_0 P(x)P_0]^{-1/2},\qquad
 H(x)=CI+\log[V(\bar x)^* B(x)V(x)] .
\]
解析函数取近实正轴的分支。实径 \(V\) 是到 \(P(x)\) 像上的等距映射。压缩的谱有固定正下端，故经固定缩盘可取对数，Cauchy 上端只依赖 \(m\)。这也可逐层以 \(P(x)\) 的任一固定初始基实施。缩小 \(I\) 使其稍宽实邻域仍在复盘内部。

记 \(B_Y=\operatorname{Tr}e^{YH(x)}\)，则一致有
\[
 \partial_x^j[Z(Y,x)-h-B_Y]=O_m(e^{Y(A(x)-\epsilon_m)}),
 \qquad 0\le j\le2,\quad Y\ge2 .                                    \tag{H4}
\]
实值由删簇谱的一时初值、一阶割线、二阶热矩及固定间隔，沿长时积分两次。为核对短边导数，对充分大 \(Y\) 可在 \(|x'-x|\le 4/Y\) 由 A277.2 积分得 \(|Z(Y,x')-h|\le C_m e^{YA(x)}\)，其中 \(A(x)\ge1/(3m)\) 且一致 Lipschitz。将 \(x'\) 的实部限于稍窄段，短轴正谱用双侧步长 \(1/Y\) 和 \(v^2\le2(\cosh v-1)\) 控制二阶导，在竖线上模仍由实部处的二阶导控制。一阶用割线，积分两次即有去平台后的复盘上端 \(C_m e^{YA(x)}\) 于半径 \(c/Y\)。\(B_Y\) 在该盘由 \(H(x)\) 厄米及 \(H\) 的导数上端满足同阶界。对差在上下半盘用两常数原理，底边的固定指数节省在内盘保留固定比例。Cauchy 的两个 \(Y\) 因子吸收到稍小 \(\epsilon_m\) 即证。剩下有界的 \(Y\) 段直接用 A277.2。

## 2　用行列式控制全部 Kubo 权

以下先取 \(H\) 的 Taylor 截断 \(D(x)\)，阶 \(N\le C_m\log T\)，使
\[
           \|D-H\|_{C^2(I)}\le T^{-3}.
\]
可直接用共同全纯小盘及缩小的实段，系数矩阵厄米。定义 \(u=u(x)>\lambda_{\max} D(x)\) 为唯一使
\[
  P(x,u)=\det(uI-D(x)),\qquad P_u=T P,\qquad
  Q=\tfrac1T (uI-D)^{-1},\quad \operatorname{Tr}Q=1
\]
成立的实数。实根全在 \(u\) 左侧，\(1/T\le u-\lambda_{\max}D\le d/T\)，方程的对数形式严格下降，故 \(u\) 实解析。置
\[
 f=u-T^{-1}\log P(x,u),\qquad
 G_T=C_0+f'',\qquad C_0=1+\sup_{I}\|D''\| .
\]
导数现在指 \(x\)。由 \(u\) 的驻值等式，直接微分得
\[
 \begin{split}
 f'&=\operatorname{Tr}Q D',\qquad
 u'=\operatorname{Tr}(Q^2D')/\operatorname{Tr}Q^2,\\
 f''&=\operatorname{Tr}Q D''+
        T\min_{r\in\mathbb R}\operatorname{Tr}
                Q(D'-rI) Q(D'-rI) .                                 \tag{H5}
 \end{split}
\]
最小值取在 \(r=u'\)。从而 \(1\le G_T\le C_mT\)，且积分由 \(f'\) 端值给 \(O_m(1)\)。

对真矩阵 \(H\) 设 \(J=H'\)，\(\sigma_Y=e^{YH}/B_Y\)，\(W_Y\) 为 [#315 P8](Tilt.md) 的 Kubo 方差，包含所有非对角项。对 \(T/3\le Y\le3T\) 有
\[
                          1+T W_Y\le C_m G_T(x).                      \tag{H6}
\]
先以同一驻值方程对 \(H\) 取 \(u_H,Q_H\)。在 \(H\) 的本征基写 \(g_i=T(A-\lambda_i)\)。对 \(g_i\le g_j\)，Kubo 的第 \(ij\) 权至多
\[
 \int_0^1 e^{-[z g_i+(1-z)g_j]/3}\,dz
  \le\frac{C e^{-g_i/3}}{1+g_j-g_i}
  \le\frac{C}{(1+g_i)(1+g_j)}
  \le C_m (Q_H)_{ii}(Q_H)_{jj}.
\]
中间用 \((1+g_i)^2 e^{-g_i/3}\) 有界及 \(1+g_j\le (1+g_i)(1+g_j-g_i)\)。由序根扰动及方程单调性，有 \(|u_H-u|\le\|D-H\|\le T^{-3}\)。故 \(u_H I-H\succeq (1-2/T^2)(uI-D)\)，从而 \(Q_H\preceq2Q\)。对任一厄米 \(U\)，Hilbert–Schmidt 范数给
\[
       \operatorname{Tr} Q_H U Q_H U\le4\operatorname{Tr} Q U Q U.
\]
确实用 \(\|Q_H^{1/2}Q^{-1/2}\|\le\sqrt 2\) 在两端夹住 \(Q^{1/2}UQ^{1/2}\)。在 Kubo 方差中代入 \(r=u'\)，再将 \(J\) 换为 \(D'\)，用平方和的二倍界及 \(\operatorname{Tr}Q=1\)，附加误差乘 \(T\) 后至多 \(O_m(T^{-5})\)。H5 即给 H6。

**区间个数。** \(F=P_u-TP\) 对 \((x,u)\) 的次数分别至多 \((dN,d)\)。在选定支 \(F_u\ne0\)。由 \(f'=-P_x/(TP)\) 及沿支微分 \(\partial_x-(F_x/F_u)\partial_u\)，可将 \(G_T'\) 写成有理式，分母在该支不消失，分子 \(W\) 的双次数至多 \((C_m N,C_m)\)。若沿支恒为零则 \(G_T\) 为常数。否则取 \(F\) 在 \(\mathbb C[x,u]\) 中沿该支恒消失的不可约因子 \(F_0\)。它存在，因为有限乘积沿解析支恒零，且 \(F_0\) 必依赖 \(u\)。\(F_0\) 不整除 \(W\)，故二者关于 \(u\) 的结式在 \(x\) 上非零，次数至多 \(C_mN\)，覆盖全部实导数零点。分割后每段单调，因此任意超水平集的分支数至多 \(C_m\log T\)。这个个数控制针对的是上界函数，未假定全矩本身只有这么多极值。

## 3　普通长边的左右两段

给出一条能覆盖全部 \(Y\) 的粗界。这一步用 [#313 O1](../physical-plateau313/Odd.md) 替换 Tilt P6 中的 E1，因此长边可以离 \(T\) 一个固定比例。

\[
        M(Y,x)\le C_m T^{10} e^{YA(x)}
            \qquad (T/2-O(1)\le Y\le 2T+O(1)).                     \tag{H7}
\]

先取 \(Y=jx\in[T/3,3T]\)，\(j\) 正整数。用 [#315 G2](Profile.md) 的 \(q=j+\delta, c=Y/\sqrt{q^2-\delta^2}, S=cq\)，\(0<\delta<1/8\)，\(Z_0=Z(S,c)\)。记固定斜缝的函数为 \(F_q\)。在全部实节点 \(w=r+\delta\)，整数 \(|r|\le\rho T\)，[B3](../physical-farangle314/Angle.md) 给
\[
 Z_0F_q(r+\delta)=\sum_i e^{s_r\mu_i(R_r)}
                         e^{2\pi i k_i(R_r)\theta_r},\qquad
 \theta_r=\frac{r+\delta}{q^2-(r+\delta)^2},
\]
其中 \(s_r=x+O(1/T+r^2/T^2)\)，\(R_r=Y+O(1+r^2/T)\)。只须选取与 \(m\) 无关的小固定 \(\rho\) 使 \(s_r\) 落在共同正紧段。对该段任意 \(s\) 和 \(R\asymp T\)，即使 \(A(s)=0\)，仍有
\[
              |Z(R,s)-h|\le C(1+T)^2 e^{R A(s)} .
\]
这由 A277.2 从一时初值积两次，未用 \(1/A(s)\)。于是对 \(s=s_r,s_r+d,s_r+2d\)，\(d=s_r/(2\lceil T\rceil)\)，都可将指数上控为 \(YA(x)+C(1+r^2/T)\)，此处首指数的 Lipschitz 常数与 \(m\) 无关。O1 取乘子一和 \(2\lceil T\rceil+1\) 段，三迹正二差恰消平台，给真非零纵标记的总热权上端 \(C T^6 e^{YA(x)+C r^2/T}\)。按 \(|e^{2\pi i k\theta}-1|\le2\mathbf1_{k\ne0}\) 仅在此处取模，得
\[
 \left|F_q(r+\delta)-h/Z_0\right|
       \le C T^6 e^{YA(x)+C r^2/T}/Z_0.                           \tag{H8}
\]
没有把实节点的角移入复平面，也没有在斜口上假定一份真实平台。

由 H4 在 \(I\) 稍宽段有 \(Z(Y,x)\asymp_m h+e^{YA(x)}\)，并在上述 \(\delta\) 范围有 \(Z_0\asymp_m Z(Y,x)\)。在 [B5、B12 之前的留数公式](../physical-farangle314/Angle.md) 取
\[
 [F_q(w)-h/Z_0] e^{-D w^2/T}\operatorname{sinc}(w/16)^8.
\]
先按 \(\log(2+h)\le T\) 及预定正紧段取 B5，再令 \(D\) 大过 B5 和 H8 的增长常数。取小固定 \(d_0>0\) 使围道的实部 \(\delta\pm(\lfloor d_0T\rfloor+1/2)\)、虚部 \(\pm d_0T\) 都在共同盘内。\(\sin\pi(w-\delta)\) 的倒数在边上给 \(O(e^{-\pi |\Im w|})\)，八次因子至多付 \(e^{\pi |\Im w|/2}\)。横边按 \(d_0\) 足够小、竖边按实高斯衰减，\(|w|\le1\) 上余项 \(O_m(e^{-bT})\)，\(b>0\) 与 \(m\) 无关。节点和用 H8 和八次衰减求和。在单位盘除去阻尼并用 Cauchy 后得到
\[
 \sup_{|w|\le\delta}|F_q''(w)|
    \le C_m[T^6 e^{YA(x)}/Z_0+e^{-bT}].
\]
[B4](../physical-farangle314/Angle.md) 的长时紧截面缝误差也有与 \(m\) 无关的指数率。现在才令 \(m\) 足够大，使两处 \(h e^{-bT}=O(1)\)，需要时统一缩小 \(b\)。

代入 G2 的普通形状项时，\(L=\log Z\) 满足
\[
 |\partial_x^i\partial_Y^j L(Y,x)|\le C_m T^i e^{YA(x)}/Z(Y,x),
 \qquad 1\le i+j\le2.
\]
对 \(Z-h\) 在归一变量 \((T(x'-x),Y'-Y)\) 的固定小盒用实段上端、割线和正二差，再沿各自虚轴积分二次，用 [#314 Squares 末段](../physical-farangle314/Squares.md) 的两向 Chebyshev 控制混合导数，即为此式。故修订 C1 及 G2 给 H7。全部 \(\delta\) 的极限按 G2 的原顺序，先固定形状和真实相容分母。对非整数倍 \(Y\) 取左右最近的 \(jx\)，用 [P2](Tilt.md) 对 \(M\) 插值，误差因子 \(e^{O(1/T)}\)，而 \(YA(x)\) 在两端精确线性。若中心 \(M<1\) 则 H7 直接成立。

由 \(t A(x)=\log h+O_m(1)\) 和 H7，在 \(Y\le t-B_m\log T\) 就有
\[
            R(Y,x)\le C_m T^{10}e^{-(t-Y)A(x)} ,
\]
即为 H3 及其任意固定幂的版本。

**右段。** 若 \(Y\ge t+B_m\log T-O(1)\)，取 \(B_m\) 足够大，有 \(h/e^{YA}\le C_mT^{-4}\)。将 H4 用到 \(L_{xx}\)，删去余项只付指数小量。头内对数二阶导为
\[
         Y\operatorname{Tr}(\sigma_Y H'')+Y^2 W_Y .
\]
混合平台项至多 \(C_mT^{-4}T^2\)。用 H6 得 \(L_{xx}\le C_m T G_T(x)\)。其余普通项只用 \(|L_x|+|L_{xY}|\le C_m T\)、\(|L_Y|+L_{YY}\le C_m\)。在 \(Y=jx\) 此次直接用 G2 及 B7 即可。再用相邻倍数及 P2，得到
\[
   M(Y,x)\le C_m T^5 G_T(x)e^{YA(x)}\qquad
          (t+B_m\log T\le Y\le2T).                               \tag{H9}
\]
**中段。** 对 \(|Y-t|\le B_m\log T\)，取左端 \(t-\sqrt T\) 用 H7，右端 \(t+(B_m+1)\log T\) 用 H9。P2 的左权 \(O_m((\log T)/\sqrt T)\)，二次费用 \(O_m((\log T)/\sqrt T)\)，左端额外五幂支付
\(T^{O_m((\log T)/\sqrt T)}=1+o(1)\)。
因此中段同样有 H9 形式的上端。用 \(Z\ge e^{YA}\) 和 H3 得 H2。这里没有对取整函数或 \(x\mapsto T_x\) 求导。

## 4　峰心与例外集

[曲率稿 H10–H14](Curvature.md) 给校准点及真实热容最大点的极限测度上端 \(\tfrac12 A_\infty''\)，并给原峰 \(O_m(T^5)\) 的普通三点充分条件。原峰纵矩若达到六次幂，首指数极限在 \(x=1\) 必须有严格折点，且 \(\limsup R(T,1)/T^6\le [A_\infty''(\{1\})]^2/(16\pi^2)\)。下穿的均值符号并未排除这种折点。

下面保留短热轴的正 Laplace 权、实角整数及原始余弦，说明 H2、H10、G1 和 R1 的标量信息仍允许 \(T^6\)。该例不满足全部 Wilson 前件。

固定 \(a=1/m\)，令 \(h\) 为趋于无穷的正整数，\(T=m\log(h/3)\)。对三短边 \(s_i=1+v_i\) 在足够小固定邻域设
\[
 f_j=a+\sum_{i=1}^3[-(3+j)v_i+e^{-v_i}-1],
 \qquad j=-1,0,1.
\]
取 \(Z=h+\sum_j e^{Yf_j}\)，长热轴确有 \(h+3\) 份整数重数的根，平台及三根在立方上给精确 \(Z(T,o)=2h\)，首值为 \(a\)。换到任一短热轴，每一项有正 Laplace 表示。在 \(s_i=1\) 的单项归一权是均值 \(Y\) 的 Poisson 变量 \(N\)，热指数 \(-(3+j)Y-N\)。所有首根短轴二阶导均正，且中心向下穿越的均值符号严格成立。

记 \(K=\lceil e^{T/10}\rceil\)，\(\eta=1/(100\pi^2)\)。在 \(T/2\le Y\le2T\) 上从中间项每份取比例 \(\eta Y^6/K^2\) 平分给 \(\pm K\)，剩余全部放在零整数。这给出实角表
\[
 Z^\theta= Z-\eta Y^6 K^{-2}e^{Y f_0}(1-\cos 2\pi K\theta),
 \qquad M(Y,s)=\eta Y^6 e^{Y f_0}.
\]
其角值为正，角亏的一次项系数指数小，指数截断成立。\(\log M\) 对 \(x=s_1\) 凸，在长边上二阶导为 \(-6/Y^2\)，满足 P2 的费用。取余下两短边为一，\(z=Y(x-1)\)。则
\[
 B_Y=Z-h=e^{Y f_0}(1+2\cosh z),\qquad
 B_Y(\log B_Y)_{xx}
  \ge Y^2 e^{Y f_0}\frac{2\cosh z+4}{1+2\cosh z}
  \ge Y^2 e^{Yf_0}.
\]
因此去平台的方差本身足够付款。联合剖面
\[
 H(u)=e^{-4w}(1+2\cosh w)/3,\quad
 U(u)=\eta e^{-4w}/3,\qquad w=u_1+u_2+u_3
\]
满足 [G1 与 R1](Rigid.md)，共同支撑向量为 \((-4,-4,-4)\)，中间向量在两端向量的凸包内。校准时
\[
 R(T_x,x)=\frac{\eta T_x^6}{2[1+2\cosh(T_x(x-1))]},\qquad
 R(T,1)=\eta T^6/6 .
\]
这里 \(T_x\asymp_m T\)。固定 \(u\) 时 \(T_{1+u/T}/T\to1\)，故
\[
 \frac{R(T_x,x)}{T_x^5}\,dx
    \rightharpoonup \frac{\eta\pi}{3\sqrt3}\,\delta_1,
 \qquad \int_{\mathbb R}\frac{du}{1+2\cosh u}
       =\int_0^\infty\frac{ds}{1+s+s^2}=\frac{2\pi}{3\sqrt3}.
\]
首值极限斜率跳量为二，满足 H10。实际热容最大时刻相差 \(O_m(1/T)\)，同一原子仍在。上述例子的短轴 Laplace 权是实权，未给出整数重数，更没有 [#312 (3)](../physical-angleshift312/Tilt.md) 的同角两次换基和斜口谱。故只排除从这些标量不等式直接升级的推论。

**范围与复算。** 同 [Peak](Peak.md) 的四维各向同性纯基本表示 \(SU(2)\) Wilson 历史。正边概率 Haar，反边取逆，正面一次 \(\exp[-\beta_{\rm W}(1-\operatorname{ReTr}U_p/2)]\)。保留真实时间键、完整 Gauss 迹、真整数与整数重数、通量、指定支撑相和每行实际四体积的共同减法。原格先定有限物理菜单、共同分母及相容偶步，按原提取加细扩盒。在同层表上才作参数连续化、有限角色取尽、复盘与各固定 \(m\) 的晚峰极限。没有验证普通 S1、排除 A277.4 或证明指定相共同正隙。复算用 Python 标准库，自项目根运行 `python3 -IB horizon.py`。有限例只核解析式中的有限代数和尺度。

本次复算全部通过。H5 有 320 组有理数行列式恒等式，H6 有 1350 组双权测试，H12 有 2000 组三点矩阵测试，H1 有 60 组热容峰测试。另核 1476 个实角节点、257 个三支标量界、257 个 H13 等号及 16641 组 H14 优化界。原子质量除以 \(\eta\) 的数值在 \(T=1280000\) 时为 \(0.60460546\)，理论极限为 \(0.60459979\)。
