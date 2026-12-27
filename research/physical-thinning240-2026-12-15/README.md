# 第 240 轮　保留任意一批原场后，多列信息里还剩多少热熵

2026-12-27。式号 THN。原理、同一原史的适用范围与复算分开给出。[核对表](math_tools/handoffs/2026-12-15/physical-thinning240/INPUT.md) · [离线程序](math_tools/handoffs/2026-12-15/physical-thinning240/check.py) · [有限引理](math_tools/handoffs/2026-12-15/physical-thinning240/Audit.lean)。

取一张时间圆的 \(n\) 张空间片，每张留 \(q\) 个不交的完整横口。上下同位置的口归为一列，给出全部余行。问题是，要用多少个共同号码，才能使给号后的各列独立，仍覆盖原场的一部分？

* 在前一轮的物理合取上，**每个自由位置**至少要付保留份额对应的热熵下端，加 \(\log(n/T)\)，再减与加密无关的余量。这里按 \((n-1)(q-1)\) 除总量。沿整圆等距加密到 \(n\ge T^2\) 时，固定正份额的余量为常数。
* 使用全部原场取期望，热熵一项可以取完整的 Shannon 值。即使热分布有多个不同斜率，也不必用一个固定阶的 Rényi 值代替它。固定正份额允许最坏的筛选，按这份热概率从最大根起计。
* 加密项的系数从 [DEN41](math_tools/handoffs/2026-12-15/physical-positive239/Dense.md) 的 \(1/2\) 增至 \(1\)，依靠两条轴的真实平移缝。小球证明只用有限群上的加倍及余类计数，不假定颜色旋转、扩散的高斯近似或极限路径连续。
* [矩形比较](math_tools/handoffs/2026-12-15/physical-rectangle240/README.md) 给出同一量的局部上端。[真短带](math_tools/handoffs/2026-12-15/physical-slit240/README.md) 在只留单臂后强制大量接近一的奇异值。[有符号张量](math_tools/handoffs/2026-12-15/physical-tree240/README.md) 另计各试项自选切口的费用。[单轴对照](math_tools/handoffs/2026-12-15/physical-diffusion240/README.md) 说明为什么要实用第二个平移方向。

## 1　输入、限序及符号

沿 [SEC1–7](math_tools/handoffs/2026-12-15/physical-sectors238/README.md)、[POS1–5](math_tools/handoffs/2026-12-15/physical-positive239/README.md) 的同一合取。四维各向同性基本表示 \(SU(2)\) Wilson，正向边取概率 Haar，反向边取逆。每正面按半迹一次，真实时间键全积，普通 Gauss 全迹保留全部整数重数、动量和通量。保持原提取、指定支撑相、共同四体积减法、普通全尾 S1、标准空间 \(4,8,32\) 单位热长的热秩有界、[DAP10](math_tools/handoffs/2026-12-15/physical-aperture199/README.md) 正峰列及 [BU28](math_tools/handoffs/2026-12-15/physical-bulk201/README.md) 各指定首分量固定开窗信号全消失。后三项是本轮要检验的分支。

\[
 (t,x,y,z)=(4,T,8,32),\quad T\ge4,\quad N=4k,\quad
 S\phi_i=e^{-E_i/k}\phi_i,\quad
 Z_s=\sum_i e^{-sE_i},\quad K=Z_4,\quad w_i=e^{-4E_i}/K .
 \tag{THN1}
\]
物理单位为 \(u_m=2^m u_0\)，每单位 \(k=u_md_N\) 格。这里 \(N\) 为工作圈格数，与原提取下标分开。\(S\) 是普通 \(t\) 向的首根归一一步核，列实正交，略去零根。先在原格计算，本节同名符号用于其物理极限。每个 \(T\) 先定有限物理菜单、所有正宽和正时距、相容整数分母、正余量、门槛及截断。取共同充分晚外盒再逐盒充分细格，传原二重限后升层号，标记误差最后送零，消失量记 \(o_*(1)\)。再增长 \(T\)。可先定极大的 \(n(T),q(T)\)，不允许与细化一起增长。每次加密都取正物理间距。

以 \(x\) 暂记整片状态，写
\[
 \begin{split}
 \pi(dx)&=K^{-1} S^N(x,x)\,dx,\quad
 n(x)=S^{N/2}(x,\cdot)/\sqrt{S^N(x,x)},\\
 E_\pi n_i n_j&=w_i\,1_{i=j},\quad
 d(x,y)=\|n(x)-n(y)\|,\quad \bar E=\sum_i w_i E_i,\\
 H&=\sum_i w_i\ell_i=\log K+4\bar E,\qquad \ell_i=-\log w_i.
 \end{split}                                                       \tag{THN2}
\]
\(n_i\) 为单位列 \(n(x)\) 在谱基上的坐标，\(n\) 无自变量时为片数。\(dx\) 是积 Haar。以下所有温度和时距均沿原传递。由 POS3、SEC2，\(\log Z_2,\log K,H,\bar E=O(T)\)。固定 \(T\) 时正热长的迹尾及熵尾一致可和。

将热概率按 \(w_i\) 从大到小排列，给 \(0<\xi\le1\)，定义
\[
 H_{\downarrow}(\xi)
 =\frac1{\xi}\min_{0\le b_i\le w_i,\ \sum_i b_i=\xi}
                      \sum_i b_i\ell_i .
 \tag{THN3}
\]
即按此序装满 \(\xi\)，最后一项可用一部分。它递增，\(H_\downarrow(1)=H\)。SEC2 的尾界及有限前缀逼近给极限连续性。任意固定 \(s>0\) 有
\[
 H_\downarrow(\xi)\ge
      -s^{-1}\log\sum_i w_i^{1+s}-s^{-1}\log(1/\xi).
 \tag{THN4}
\]
这是对 \(b_i/\xi\) 用 Jensen 后以 \(w_i\) 支配。故在 [NCH9–10](math_tools/handoffs/2026-12-15/physical-charge239/README.md) 的额外热曲率输入下，固定份额仍可承下 \(\log X+cT-O_{\xi}(1)\)，\(X=K^2/Z_8\) 指长盒热秩。未假定热容在所有 \(T\) 一致有界。

取 \(n\) 张预定片，真联合 \(P\)，独立底 \(Q=\pi^{\otimes n}\)，\(I=\log(dP/dQ)\)。每片的 \(q\ge2\) 个口按 [DEN8–11](math_tools/handoffs/2026-12-15/physical-positive239/Dense.md) 分配。列为 \(C_j\)，余行 \(Z\)。令
\[
 \mathcal D_P=\log
 \frac{\prod_{j=1}^q p(C_j\mid Z,C_{-j})}{p(C\mid Z)},\qquad
 \lambda_0=\log(2r).
 \tag{THN5}
\]
\(r\) 为沿 \(x\) 的首簇数，充分大 \(T\) 后固定。删任一列后，每张片都缺一段有固定正宽的完整横口，位置可预先随行改变。DEN8 给共同次概率 \(P^\circ\le P\)，质量至少 \(1-Ce^{-cT}-o_*(1)\)，删任一列的投影受 \(e^{(n-1)\lambda_0}Q_{-j}\) 支配。只有这里用了开窗消失。

## 2　有限平移群的小球比较

### 2.1　先在真实整圆排除近不动点

用 \(D\) 个坐标轴，按各自周期的 \(1/M\) 平移，\(G=(\mathbb Z/M)^D\)，\(M\) 为二幂。令 \(V_g\) 表示在整片上的正交作用。\(S\) 与之对易，\(V_g n(y)=n(gy)\)。定义
\[
 \alpha(y)=\min_{0\ne e\in G[2]}\tfrac12\|(I-V_e)n(y)\| .
 \tag{THN6}
\]
\(G[2]=\{e:2e=0\}\)。\(\alpha\) 在各轨道上恒定。取 \(D=2\) 的 \(x,z\) 两轴，[XZH](math_tools/handoffs/2026-12-15/physical-shifts240/README.md) 给每个这样的非零半移
\[
                  K^{-1}\operatorname{Tr} S^N V_e
                          \le C e^{-cT}+o_*(1).
 \tag{THN7}
\]
在这个输入以前，以下有限群论证也适用于其他 \(D\)。若想用三轴，必须先落实七种缝。

实核非负给 \(\langle n,V_e n\rangle\ge0\)，均值为缝比。对每一半移直接套 [DEN29–31](math_tools/handoffs/2026-12-15/physical-positive239/Dense.md) 的真圆首次进入估计，再作有限并。取 \(\delta=\exp(-C_0T)\)，\(C_0\) 固定充分大，有
\[
 \begin{split}
 P(\mathcal B)&\le C e^{-cT}+o_*(1),\quad
 \mathcal B=\{\text{全圆某一裸时刻 }\alpha(X_i)<\delta\},\\
 E_\pi[-\log\max(\alpha,\delta)]&\le C .
 \end{split}                                                       \tag{THN8}
\]
首行在全原场上定义，稍后只在取次概率时投影到片表。逐时刻并界会丢掉对 \(n\) 的一致性。

### 2.2　把命中位置按二幂放大

固定单位中心 \(v=n(x)\)，单位输入 \(v'=n(y)\)。写
\[
 A_z=\{g:\|V_gv'-v\|\le z\},\qquad
 \Delta(g)=\|V_gv'-v'\|.
\]
对 \(0<z\le R\le1\) 有
\[
 \boxed{\displaystyle
 \alpha(y)^D\frac{|A_z|}{M^D}
      \le \frac1M+\left(\frac{16z}{R}\right)^D\frac{|A_R|}{M^D}.}
 \tag{THN9}
\]
若 \(A_z\) 为空或 \(\alpha R\le16z\)，直接成立。否则选 \(g_0\in A_z\)，\(B=A_z-g_0\)，\(H'=\langle B\rangle\)。\(\Delta\) 次可加且在 \(B\) 上至多 \(2z\)。取最大二幂 \(k'\le\alpha R/(8z)\)，故 \(k'>\alpha R/(16z)\)。

若 \(|H'|\le M^{D-1}\)，第一项足够。其余情形须检查 \(H'\) 的最小循环因子。设群的非平凡循环因子阶为 \(m_1,\ldots,m_d\)，用二群的有限分解，\(d\le D\)。从 \(B\) 中选生成元 \(b_1,\ldots,b_d\)，这里指其模 \(2H'\) 像组成基。确有这样的子集，且它们生成 \(H'\)，因为遗漏的商群会等于自身的两倍，迭代即为零。在 \(H'/k'H'\) 的每个余类中，取一份
\[
 l=\sum_{\nu=1}^d i_\nu b_\nu,\qquad 0\le i_\nu< k'.
\]
对 \(D\le3\)，这些位置都有 \(\Delta(l)\le 2d(k'-1)z\)。对每个余类生成
\[
                     g_0+l+k' B .
\]
它们都在 \(A_R\)，因为距中心至多 \(z+2z[d(k'-1)+k']\le R\)。不同余类互不相交。\(b,b'\in B\) 时 \(\Delta(b-b')\le2z\)，因为两命中都距中心至多 \(z\)。\(B\) 内乘 \(k'\) 也单射，否则某个非零差的阶为二幂 \(m'\le k'\)，乘 \(m'/2\) 给非零半移，距离至多 \(k'z<2\alpha\)，矛盾。故
\[
 |A_R|\ge |B|\prod_{\nu=1}^d \min(k',m_\nu).
 \tag{THN10}
\]
所有 \(D\) 个因子均达 \(k'\) 时即有 THN9。若缺一个或有一个不足 \(k'\)，用单射 \(B\to k'H'\) 给
\(|B|\le\prod_\nu\max(1,m_\nu/k')\le M^{D-1}\)，也得 THN9。这里与以下取 \(1\le D\le3\)。更高固定维只须把 8 换成 \(2(D+1)\) 并相应改 16。

沿单片真律平均，定义 \(p_x(R)=\pi\{y:d(x,y)\le R\}\)，得
\[
 E_\pi[\alpha(Y)^D1_{d(x,Y)\le z}]
       \le M^{-1}+(16z/R)^D p_x(R).
 \tag{THN11}
\]
这一步把小球质量和大球质量相乘。只用单一角色的等分估计很容易丢掉右边的 \(p_x(R)\)。

## 3　逐中心把谱尾积分成 Shannon 熵

取截点 \(L=C_1T\)，\(C_1\) 充分大，必要时增到 1。写
\[
 m(x)=\sum_i n_i(x)^2\min(\ell_i,L),\qquad
 a_x(t)=\sum_{\ell_i\ge t} n_i(x)^2,\qquad
 \int_0^L a_x(t)\,dt=m(x).
 \tag{THN12}
\]
对 \(0\le t\le L\)，令 \(B=\{i:\ell_i\ge t\}\)，\(a=a_x(t)>0\)。独立取 \(Y\sim\pi\)。投影内积在 \(d(x,Y)\le\sqrt a/2\) 时至少 \(a/2\)，其二矩至多 \(a e^{-t}\)，故
\[
 p_x(\sqrt a/2)\le4e^{-t}/a,\qquad
 E_\pi[\alpha(Y)^D1_{d(x,Y)\le z}]
       \le M^{-1}+4(32z)^D e^{-t} a^{-(1+D/2)}
                 \quad(4z^2\le a).
 \tag{THN13}
\]
未对路径本身删去低频或高频。小球半径根据**中心**的完整谱尾选择。

对 \(0<z\le1/2\)，记 \(\kappa=1+D/2\)，令
\[
 s_z=\sup_{t\in[0,L],\ a_x(t)\ge4z^2}
          \{t+\kappa\log a_x(t)\}\ge0 .
\]
在门槛以上 \(a_x(t)\le\min(1,e^{(s_z-t)/\kappa})\)。把门槛以下的贡献整个放入 \(4Lz^2\)，得
\[
                      m(x)\le s_z+\kappa+4Lz^2 .
 \tag{THN14}
\]
把 THN13 中的两个上端沿逼近 \(s_z\) 的阈值取极限，得
\[
 \begin{split}
 p_x(z)&\le4e^{\kappa-m(x)+4Lz^2},\\
 E_\pi[\alpha(Y)^D1_{d(x,Y)\le z}]
     &\le M^{-1}+4(32z)^D e^{\kappa-m(x)+4Lz^2}.
 \end{split}                                                       \tag{THN15}
\]
\(z>1/2\) 时由 \(m\le L\) 直接成立。上述尾积分只付常数 \(\kappa\)，与热分布的方差无关。

取 \(b\ge1\)，在传限前固定二幂 \(M\ge b^D e^L\) 并选整分格。用
\[
 W_b(x,y)=\big(1+(b\alpha(y))^D\big)
           \exp\{m(x)-(b^2+8L)d(x,y)^2\}.
 \tag{THN16}
\]
对每个 \(x\) 有
\[
       E_\pi W_b(x,Y)\le C_D,\qquad
 C_D=1+8 e^\kappa[1+32^D\Gamma(1+D/2)] .
 \tag{THN17}
\]
确实用 \(2\lambda z e^{-\lambda z^2}dz\) 积分 THN15，\(\lambda=b^2+8L\)，有 \(\lambda/(\lambda-4L)\le2\) 和 \(b^2\le\lambda-4L\)。群阶余量至多 \(b^De^L/M\le1\)。不需要 \(W_b\) 双向归一，逐叶积分只用子端。

**可直接按真实谱计算的削尾。** 对任意质量 \(\xi\) 的次律 \(0\le\zeta\le\pi\)，令 \(b_i=\int n_i(x)^2\,d\zeta\)。THN2 给 \(b_i\le w_i,\ \sum b_i=\xi\)，所以
\[
 \int m\,d\zeta\ge \xi H_\downarrow(\xi)-\epsilon_L,\qquad
 \epsilon_L=\sum_i w_i(\ell_i-L)_+
           \le 2 e^{-L/2}Z_2/\sqrt K\le C e^{-cT}.
 \tag{THN18}
\]
用 \(x_+\le 2e^{x/2}\) 即得。若 \(\xi\ge1-Ce^{-cT}\)，同一左端还至少为 \(H-\epsilon_L-L(1-\xi)=H-O(Te^{-cT})\)，常数和指数可调整。若 \(0<\xi<1\) 固定，就保留 THN3。以纯谱概率表为例，两个等总重的平带分别有 \(m,m^2\) 个根，\(H_\downarrow(1/2)=\log(2m)\)，\(H=\log 2+\tfrac32\log m\)。光凭次律的支配不能补回完整熵。

## 4　同一个事件上结算全部列

取 \(n\) 片任意预定有根树 \(\mathcal T\)，边从父到子，\(\Delta_e\) 为两端的圆上物理短距，\(b_e\ge1\)。记
\[
 W=\prod_{e=(i,j)\in\mathcal T}\left(W_{b_e}(X_i,X_j)/C_D\right),\qquad
       E_Q W\le1,\qquad E_P e^{\log W-I}\le1 .
 \tag{THN19}
\]
平移分母同时兼容所有 \(b_e\)。沿 \(Q\) 从叶开始用 THN17。沿 \(P\) 只需 [DEN18](math_tools/handoffs/2026-12-15/physical-positive239/Dense.md)
\[
                   E_P d(X_i,X_j)^2\le4\bar E\Delta_e .
 \tag{THN20}
\]

取 \(P^\flat\le P^\circ\)，同时位于 THN8 的整圆好集，质量
\[
                 \mu\ge1-Ce^{-cT}-o_*(1).
 \tag{THN21}
\]
先在原完整场按 \(dP^\circ/dP\) 削量，再去除 \(\mathcal B\)，投影回片表。原条件密度一律不随削量改变。以下允许**任何** \(0\le\nu\le P^\flat\)，\(0<\xi=\|\nu\|\le\mu\)，用 \(\widehat\nu=\nu/\xi\)。若 \(E_P e^V\le1\) 则 \(E_{\widehat\nu} V\le\log(1/\xi)\)。由 THN16–20，
\[
 \begin{split}
 E_{\widehat\nu}I\ \ge\
  &(n-1)\left[H_\downarrow(\xi)-\epsilon_L/\xi
                    -\log C_D-C D/\xi\right]\\
  &+\sum_e\left[D\log b_e-\frac{4\bar E}{\xi}(b_e^2+8L)\Delta_e\right]
              -\log(1/\xi).
 \end{split}                                                        \tag{THN22}
\]
每条边在父端用 THN18，子端用 \(\log(1+(b\alpha)^D)\ge D\log b+D\log\max(\alpha,\delta)\)。截断后的损失才由原律平均，费用和保留概率相除。总和无需各边失率相加。若某些边很长，可对那些边直接置 \(W_b/C_D=1\)，并从第一行和第二行同时移走相应份数。

再用 DEN9。\(I_0=\log(dP_Z/dQ_Z)\) 在 \(\widehat\nu\) 下均值至少 \(-\log(1/\xi)\)，DEN11 给 \(E_{\widehat\nu}\mathcal D_Q\ge -n(q-1)\log(1/\xi)\)。每个 \(I_j=\log(dP_{-j}/dQ_{-j})\) 满足 \(\int e^{I_j}\,d\nu\le e^{(n-1)\lambda_0}\)。因此
\[
 \boxed{\displaystyle
 E_{\widehat\nu}\mathcal D_P\ge
 (q-1)E_{\widehat\nu}I-q(n-1)\lambda_0
             -[n(q-1)+q+1]\log(1/\xi).}
 \tag{THN23}
\]
不需要在筛选后的律上重证开口消失，或在那张律上假定单片边缘不变。

### 4.1　等距圆、期望及低分位

\(n\) 张等距片去掉最后一边形成链，\(\Delta_e=4/n,\ b=\sqrt{n/T}\)，\(n\ge T\)。对任一 \(\xi\ge\eta>0\) 有
\[
 \begin{split}
 \frac{E_{\widehat\nu} I}{n-1}
    &\ge H_\downarrow(\xi)+\tfrac D2\log(n/T)
                 -C_\eta(1+T^2/n),\\
 \frac{E_{\widehat\nu}\mathcal D_P}{(q-1)(n-1)}
    &\ge H_\downarrow(\xi)+\tfrac D2\log(n/T)
                 -C_{\eta,r}(1+T^2/n).
 \end{split}                                                       \tag{THN24}
\]
物理极限后写式，下端指原信息量的 \(\liminf_*\)，常数与 \(T,n,q\) 及口宽无关。两式分别给低分位。把右边 \(\xi\) 换成 \(\eta\)，扣任意小固定余量，则每项各自低于门槛的 \(\limsup_*\) 质量沿 \(P^\flat\) 至多 \(\eta\)，否则取该项的失败部分作 \(\nu\)。要同时控制两项就各用 \(\eta/2\)，回到真律只补一次 \(1-\mu\)。不要求原薄带内存在某个逐格可求的充分统计量。

**完整原律的均值。** 余下质量 \(1-\mu\) 上用 \(E_P e^{-I}\le1\)，以及由 THN5 链式给出的 \(E_P e^{-\mathcal D_P/(q-1)}\le1\)，负部积分至多各为 1 与 \(q-1\)。在 \(P^\flat\) 上用 THN18 的完整熵版本。代入 \(D=2\)，得
\[
 \boxed{\displaystyle
 \frac{E_P\mathcal D_P}{(q-1)(n-1)}
 \ \ge\ H+(1-Ce^{-cT})\log(n/T)-C_r(1+T^2/n).}
 \tag{THN25}
\]
\(E_P I/(n-1)\) 也满足同一下端。对普通均值保留小指数失率与 \(\log(n/T)\) 的乘积，未让固定 \(T\) 下的这一整项消失。若要固定份额，THN24 的加密系数是精确的 1。

### 4.2　近似公共号

让 \(\widetilde P\) 任意给 \(Z\)，再依 \(Z\) 选至多 \(R\) 个号的概率混合，给 \(Z\) 和号后各列独立。每列内部可任意相关，号和混合均不要求可由短程序生成。令 \(\theta=\int\min(dP,d\widetilde P)\)。在 \(\min(P,\widetilde P)\) 下由 [PA17](math_tools/handoffs/2026-12-15/physical-path213/README.md) 及 [DEN14](math_tools/handoffs/2026-12-15/physical-positive239/Dense.md) 对不同余片底的 Hölder 界得
\(\int e^{\mathcal D_P/q}\,d\min(P,\widetilde P)\le R^{1/q}\)。
现在取 \(\nu=\min(P^\flat,\widetilde P)\)，质量 \(\xi\ge\theta-(1-\mu)\)。Jensen 给
\[
                  \log R\ge E_{\widehat\nu}\mathcal D_P
                                      -q\log(1/\xi).
 \tag{THN26}
\]
若 \(\theta\ge\eta>0\) 固定，\(T\) 充分大，以 \(\xi\ge\eta/2\) 代入。还可在 THN18 改用 \(\eta\) 份的热熵，因为补足至 \(\eta\) 的截断成本至多 \(L(1-\mu)\)，全尾损失至多 \(\epsilon_L\)。得到
\[
 \boxed{\displaystyle
 \frac{\log R}{(q-1)(n-1)}
     \ge H_\downarrow(\eta)+\log(n/T)-C_{\eta,r}(1+T^2/n).}
 \tag{THN27}
\]
若表是带符号的列积和，绝对值归一后各系数绝对值和至多 \(A\) 且余片按真底，则在左边分子加上 \((q-1)\log A\) 仍成立，重叠用其绝对值与原律的较小部分。证法是 PA17 先用绝对值积和支配，再乘 \(A^{1-1/q}\)。不同项可在不同切口上分离时见 [TCU](math_tools/handoffs/2026-12-15/physical-tree240/README.md)，不能一概按公共号计费。

## 5　筛选可以看内部，包括实际中墙

取 [RECT1–4](math_tools/handoffs/2026-12-15/physical-rectangle240/README.md) 的布置。相邻口之间留余行，选宽 \(2g\) 的矩形，时间高 \(4/n\)，绕满另两轴。\(F_e\subset Z\) 为两底，\(E_e\) 为两端的私墙，\(M_e\) 为正中私墙。交线上的横键归底。记 \(E,M\) 为全部端、中墙。\(C\) 是全部口列。由真分隔，
\[
 P_{C\mid M,Z}=\bigotimes_j P_{C_j\mid M,Z},\qquad
 P_{M\mid C,E,Z}=\bigotimes_e G_e(\cdot\mid F_e,E_e).
 \tag{THN28}
\]
两式各在自己的条件下成立。固定每处矩形的真实底和两端，\(G_e\) 是积分内部全部其余键后的归一真桥。

任取 \(\sigma\ll P\)，允许按全部实际场选择，令 \(a=D(\sigma\|P)<\infty\)。在有限格，
\[
 \boxed{\displaystyle
 E_\sigma\mathcal D_P\le \sum_e I_\sigma(M_e:E_e\mid F_e)+q a .}
 \tag{THN29}
\]
当筛选只看 \(C,Z\) 时右端可直接改付 \(a\)，见 RECT11。一般情形分三步。令 \(d_C=E_\sigma D(\sigma_{C\mid Z}\|P_{C\mid Z})\)，\(d_M=E_\sigma D(\sigma_{M\mid C,E,Z}\|P_{M\mid C,E,Z})\)，有 \(d_C+d_M\le a\)。用 \(\mathfrak d_\sigma\) 表在 \(\sigma\) 下的条件双总相关。

1. THN5 换分母得 \(E_\sigma\mathcal D_P\le\mathfrak d_\sigma(C\mid Z)+d_C\)。分子条件密度比贡献一串非正 KL。
2. 链式给 \(\mathfrak d_\sigma(C\mid Z)\le I_\sigma(C:M\mid Z)+\mathfrak d_\sigma(C\mid M,Z)\)。最后一项至多 \((q-1)a\)。确实，按列排开，每项条件信息均不超过相对给 \(M,Z\) 的原乘积律的平均 KL，只需用其一列做预测并去掉非负项。
3. 给 \(C,E,Z\) 预测 \(M\)，参考底取 \(\prod_e \sigma_{M_e\mid F_e}\)。其平均 KL 至少 \(I_\sigma(C:M\mid Z)\)。在每个分子插入 THN28 的第二式，平均 KL 恰为
\[
 d_M+\sum_e\{ I_\sigma(M_e:E_e\mid F_e)-
 E_\sigma D(\sigma_{M_e\mid E_e,F_e}\|G_e)\}.
 \tag{THN30}
\]
故得 THN29。各信息量在有限格可先按积分 Haar 底计算，紧致正密度与 \(a<\infty\) 保证相关子表熵均有限。不能把筛选后的桥直接认成原桥。

取 \(\sigma\) 为任一次律 \(0\le\nu\le P\) 归一，质量 \(\xi\ge\eta>0\)，此时 \(a\le\log(1/\xi)\)。用 THN24 时，先对原场作 THN21 的削量，再与 \(\nu\) 相交。失掉质量至多 \(1-\mu\)，THN18 的温度截断损失至多再付 \(L(1-\mu)\)，其余部分的负尾仍按 THN25 在原律下付。于是
\[
 \begin{split}
 \frac1{nq}\sum_e I_\sigma(M_e:E_e\mid F_e)
 \ \ge\ &(1-1/n)(1-1/q)\\
 &\cdot\left[H_\downarrow(\xi)+(1-C_\eta e^{-cT})\log(n/T)
               -C_{\eta,r}(1+T^2/n)\right].
 \end{split} \tag{THN31}
\]
严格地，若被保留份额为 \(\xi'<\xi\)，用
\(\xi'H_\downarrow(\xi')\ge \xi H_\downarrow(\xi)-L(\xi-\xi')-\epsilon_L\)。
若 \(\nu\) 已受好次律支配则加密系数可取 1。未作筛选时，每项由平移相等，因而任一个这样的单矩形就满足 THN31，且熵用 \(H\)。取 \(g\) 固定、\(q\asymp T\) 并给口和矩形都留开余量，若 \(n\ge T^2,\ \log n=O(T)\)，原单个矩形被迫给出
\[
                I_P(M_e:E_e\mid F_e)\ge H+\log(n/T)-O(1).
 \tag{THN32}
\]
这里用了 \(H=O(T)\)。选择全部内部后的断言仍是平均式 THN31。对未筛选的原律，把 THN25 分别与 RECT12、16 合用，按平移取同一规则，单矩形开积分分解费用 \(W(K_e,\rho_e)\) 和交叉比试验 \(E_P J_e\) 也各自满足 THN32 的下端。\(W\) 是所有正分解的下确界，可比真中墙的信息小。三个下端不相加。

## 6　短时有效作用有多少不能由缺口项相加给出

这一节只需要**两张**时间片和两份独立原场。取 \(h=4/n\)，\(n\ge T\)，以 \(P\) 表间隔 \(h\) 的两片原律，\(Q=\pi\otimes\pi\)。沿 \(t\) 的指数用物理长，\(S_h=S^{hk}\)。写
\[
 F_h(x,y)=\frac{S_h(x,y)}{\sqrt{\pi(x)\pi(y)}},\qquad
 I=\log(P/Q)=\log F_h+\log F_{4-h}-\log K ,
 \tag{THN33}
\]
其中分母的 \(\pi(x)\) 是相对于原片积 Haar 的密度。这里 \(F_h\) 含真空间半磁权和所有内部积分。记
\[
 \Delta f=f(x,y)+f(x',y')-f(x,y')-f(x',y).
 \tag{THN34}
\]
\(\Delta\log F_h\) 是单个高度 \(h\) 的开带上四个端对积分的交叉对数比，所有分母、端点势和首根归一都消去。两份原场各自保留长回程，不把原律换成开带。

### 6.1　一般的单带下端

先不涉及开窗。记
\[
 \mathcal L_h(\xi)=H_\downarrow(\xi)+\log(n/T).
\]
只用 THN19–22 的一条边，在整圈 \(\mathcal B^c\) 上，任意所选质量 \(\xi\ge\eta>0\) 满足
\[
 E_{\widehat\nu}\log F_h,\quad E_{\widehat\nu} I
              \ \ge\ \mathcal L_h(\xi)-C_\eta(1+T^2/n).
 \tag{THN35}
\]
这里 THN22 的 \(n-1\) 取一，片数为二，\(b=\sqrt{n/T}\) 仍按实际时距取。由正核的平方根分解，
\[
 F_{4-h}(x,y)/K\le \sqrt{d_h(x)d_h(y)},\qquad
 d_h(x)=S_{4-h}(x,x)/S_4(x,x),\qquad E_\pi d_h=Z_{4-h}/K.
 \tag{THN36}
\]
\(\log(Z_{4-h}/K)\le (h/2)\log(Z_2/K)=O(hT)\)，用对数凸性。故 \(\log(F_{4-h}/K)\) 在所选律下的均值至多 \(O(hT)+\log(1/\xi)\)。这一步只用长回程的对角迹。把 \(H_\downarrow(\xi)\) 换成 \(H\) 并积分于近满次律时，热项只损失 THN18 的截断余尾与 \(L(1-\xi)\)。另有
\[
       E_Q F_h=\langle\sqrt\pi,S_h\sqrt\pi\rangle\le1 .
 \tag{THN37}
\]
在原 \(P^{\otimes2}\) 下每个交叉端对恰有底 \(Q\)。因而对任意固定 \(0<\eta<1\)，以至少 \(1-\eta-Ce^{-cT}-o_*(1)\) 的概率有
\[
 \tfrac12\Delta\log F_h\ge \mathcal L_h(\eta/4)-C_\eta(1+T^2/n).
 \tag{THN38}
\]
对两份原端各用 THN35 的低分位形式，对两份交叉端各用 THN37 的正尾。此判据可不选首簇标签。它只断言相应交叉比大，不说明将一个开带换端后的整套算法耗时。

### 6.2　同一批真根压住所有局部试项

现在使用开口消失。令 \(L_{\rm try}(x,y)=\sum_\ell l_\ell(x,y)\)。每一项可读一张完整片，另一张须漏掉一段预定正宽的完整横口。不同项、不同端都可换口，位置和宽度只需有事前给定的有限候选表。因而一个有限物理作用范围的写法，只要每项至少有一端的支撑能避开这样的一口，便可按漏口归组。任意单端势可另加。我们要求归组后的交叉差在原 \(P^{\otimes2}\) 下一致可积。例如
\[
       \sup_*\sum_\ell\|\Delta l_\ell\|_{L^2(P^{\otimes2})}<\infty
 \tag{THN39}
\]
足够。上确界只对固定 \(T,n\) 内的传限取，有限上界允许任意依赖这两个物理参数。归组数也可依赖它们。每一固定物理菜单在细化时只对同一有限组作估计。

由 [EA10、16](math_tools/handoffs/2026-12-15/physical-arms204/README.md)，可取
\[
 P^+=\sum_{\nu\ne0} p_\nu P_\nu\le P,\qquad
     p=\sum_\nu p_\nu\ge1-Ce^{-cT}-o_*(1),\qquad p_\nu\ge1/(2r).
 \tag{THN40}
\]
构造时，在同一微移布局取非零标记次律，设微移未条件律为 \(\check P\)，标记次律为 \(\check\mu_\nu\)。逐一取 \(p_\nu P_\nu=(1\wedge dP/d\check P)\check\mu_\nu\)，总削量至多 \(\operatorname{TV}(P,\check P)\)。[QA9–10](math_tools/handoffs/2026-12-15/physical-quiet202/README.md) 可使其任意小，[SEC4](math_tools/handoffs/2026-12-15/physical-sectors238/README.md) 给每个非零标记在削回前至少 \(1/(r+Ce^{-cT})-o_*(1)\)。整圈好集只在估下端时加入，届时乘 \(P(\mathcal B^c\mid x,y)\)。令 \(\pi_{\nu,1},\pi_{\nu,2}\) 为 \(P_\nu\) 的边缘，则
\[
 B=\sum_\nu p_\nu\pi_{\nu,1}\otimes\pi_{\nu,2}\le 2r Q,\qquad
 W=\sum_\nu p_\nu P_\nu\otimes P_\nu\le 2r P^{\otimes2}.
 \tag{THN41}
\]
第一式用 \(p_\nu\pi_{\nu,2}\le\pi\)，第二式在一份上用 \(p_\nu P_\nu\le P\)。\(P^+,B\) 有完全相同的两侧边缘。由 EA10，它们对每个漏口项所见坐标的 TV 距离可任意小。同样，\(W\) 在每组所见的两份坐标上，对换两份的第二端前后 TV 距离可任意小。证明是在每个标记内用相应边缘积替换两次，若删口在第一端则它只留余片，若在第二端则正好交换两个余片。削回只付预先可任意小的 TV 误差。必须在消去标记后才将真联合移回原位。

交换使交叉差变号。记 \(D_\ell=\Delta l_\ell\)，\(\epsilon_\ell\) 为本组可见坐标在 \(W\) 与换端后的 TV。截到 \([-R,R]\) 保持变号，由 THN41
\[
 \left|\int D_\ell\,dW\right|\le R\epsilon_\ell+
      2r E_{P^{\otimes2}} |D_\ell|1_{\{|D_\ell|>R\}} .
\]
尾部只按未换端的 \(W\) 估计。先选 \(R\)，再取菜单精度，便有
\[
 \int\Delta L_{\rm try}\,dW=o_*(1),\qquad
 \tfrac12\int\Delta f\,dW=\int f\,d(P^+-B).
 \tag{THN42}
\]
后一式对有限格上可积的 \(f\) 成立。即使单端势发散，只要逐格可积，其贡献也恰为零。对有固定门槛的证伪，可先定所用截断精度，后用 EA10 的任意小量。没有利用随细化的 TV 速率。

### 6.3　两种无需估计隐藏标签的检验

写
\[
              \mathcal J=H+(1-Ce^{-cT})\log(n/T)-C_r(1+T^2/n).
\]
常数可在各式中扩大。对 \(f=I\) 有 \(\int f\,dP^+\ge\mathcal J\)，由 THN35 的近满版本及真负尾 \(E_P e^{-I}=1\)。对 \(f=\log F_h\) 在同一次律上应用 THN36，均值积分上端 \(p\log[Z_{4-h}/(pK)]\) 可吸收。两项在 \(B\) 上的积分至多 \(p\log(2r/p)\)，分别用 \(E_Q e^I=1\) 和 THN37。于是
\[
 \boxed{\displaystyle r E_{P^{\otimes2}}(\Delta(f-L_{\rm try}))_+
       \ \ge\ \mathcal J,\qquad f=I\ \text{或}\ \log F_h.}
 \tag{THN43}
\]
右端均指相应限序的下端。只须一组**正部**上控。它允许全部局部试项互相抵消，也允许贴端的任意大裸磁权自行消掉。若以负对数记作用，需相应交换差的符号。

第二种检验把对数试表变成概率律。取
\(P_L=e^{L_{\rm try}} Q/E_Q e^{L_{\rm try}}\)，要求逐格分母有限正且各项逐格可积。则
\[
                   \boxed{ D(P\|P_L)\ge\mathcal J .}               \tag{THN44}
\]
确由 THN42，\(\int\log(P_L/Q)dP^+=\int\log(P_L/Q)dB+o_*(1)\le p\log(2r/p)+o_*(1)\)。其余次律对 \(\log(P/P_L)\) 的积分至少为 \((1-p)\log(1-p)\)，用总质量不超过一。原零标记上即使有很大的裸场信息，也没有从两份无穷费用作差。

特别地若对一个固定比例的正峰高度，存在 THN39 的开口和使 THN43 左边或 THN44 左边为 \(o(T)\)，可在 \(n\ge T^2\) 直接否定本轮合取。若 \(T\) 先固定到充分大再让 \(n\) 任意大，\(o(\log n)\) 也够。证明检验的是积掉内部后的函数。原 Wilson 权自身按面相加，含有这些内部自由度，不能把它当成满足 THN39 的两端试表。

### 6.4　一个极端例子和物理边界

独立均匀取 \(d\ge2\) 个模 \(m\) 数作第一排 \(x\)。概率 \(s\) 时在 \(\sum y_i=\sum x_i\bmod m\) 上均匀取第二排，其余时间独立取。取 \(0<s<1\)。两排律严格正，各有一项缺口就和独立底一致，甚至只漏一排的一项就够。相对于底的密度为 \(1-s+sm\,1_{\sum y_i=\sum x_i}\)。任何可积缺口和给的拟合律 \(P_L\) 满足
\[
  D(P\|P_L)=D(P\|Q)+D(Q\|P_L),\qquad
  D(P\|Q)\ge s\log m-\log 2 .
 \tag{THN45}
\]
第一式因 \(E_P L_{\rm try}=E_Q L_{\rm try}\)，第二式揭示是否用了和约束，至多多一位。没有缺口项的全片和恰可实现真律。因此不能仅用局部不可辨认来断言全片互信息小。例子只是双行概率律。

本轮的物理问题仍是能否给出违反 THN32、38、43、44 或某条伴随必要条件的 Wilson 上端。未经核实的局部近似若只给独立场或只给原场的单边均方误差，不能直接替代 THN43。紧致 \(U(1)\) 的角及通量须在原迹计，三色 Maxwell 在 [BFR](math_tools/handoffs/2026-12-15/physical-bandfree237/README.md) 的局部横向读数留下正信号，不能在没有开窗消失时使用 THN40。纵向首模在 \(x=Y\) 给 \(YE\to2\pi\)，固定 \(Y\) 令 \(x\to\infty\) 给零。Banks–Zaks 和热边界 \(\mathcal N=4\) 的物质、边界、全迹与缝须重验。固定解禁闭临界长度 \(Z_c=1/T_c\) 对应 \(Z_c/u_m\to0\)，不在本轮固定正比例盒族。几项比较都没有给这些模型或原四维理论的物理正隙。
