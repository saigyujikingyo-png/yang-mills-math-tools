# 第 229 轮　单角的有界评分、双私墙的全分割纯度与删列近核

2026-12-27，EX 爱因斯坦，EXN。[离线复算](check.py) · [有限引理](Audit.lean) · [DJ](../physical-junction227/README.md) · [EXW](../physical-wedges228/README.md) · [DX](../physical-crossroads228/README.md) · [原稿指定段](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/The-Birch-and-Swinnerton-Dyer-conjecture-for-abelian-varieties-over-number-fields-December-25-2026/build/main.tex#L3390-L4954)

**只需追踪一个有界实数。** 取一只角，给定实得两条射线。条件独立地补全 \(n\) 份真圆，随机打乱外框编号。预测第一份内端原配外框的一个预定等分正负号。把后验均值平方再取平均，记为 \(\eta_n\)。对偶数 \(n\)，有逐格双边式
\[
 \Pr\{Z_0>\log n+w\}-e^{-w}-\frac1{n-1}
 \ \le\ \eta_n\ \le\
 \Pr\{Z_0>\log n-w\}+2\sqrt e\,e^{-w/2},\quad 0<w<\log n.          \tag{EXN1}
\]
\(Z_0\) 是 [DJ1](../physical-junction227/README.md) 的原角信息。故上尾紧等价于这个有界量在星上限后随 \(n\) 消失。用四等分给两个平衡号，固定只读一位，集中漏位与互异漏位的能量差恰为 \(\eta_n/4\)。

**多份圆可以少共用很大一部分资料。** 在双私墙的两行上预定 \(r\) 段正宽缺口，各段的两行内横键一起作一列。只共用缺口外和所有纵键，打乱每一列及右端，各列独立。沿原定合取，完整列表能认对固定正比例的**整行**。少给任意一列，即使另给缺口左右各自的内部配对，认对右端的期望比例也至多 \(2\sqrt{e C_i/n}\)，\(C_i\) 只付两道普通热迹和可忽略纵键费用。由此得到 \((n-1)^2\) 维的有信息的近核，及真实条件投影有符号合成的成本下端。

**几何估计。** 把原条件联合密度开平方，只乘高信息事件 \(1_{\{J>v\}}\)。对私墙及缺口的任意非平凡二分割，所得核的奇异值四次方和的期望都不超过 \(C e^{-v}\)。只有一道普通缺口的支配常数也能管两私墙在同侧的分割。全程用同一个事件，不需枚举后逐刀删坏根。最大奇异值平方在后一类分割一般只能压到 \(O(e^{-v/2})\)。

**仅靠点规、真实回程和普通热迹还不够。** §8.5–6 给出同格、同读边位置的改作用 \(SU(2)\) 例子。局部权严格正且实解析，点规不变，沿 \(x\) 反射正，定长热迹趋一，单角与双私墙仍同时有横面积量级的信息下端。§8.7 找到它与真正 Wilson 一步的定量区别。固定标架上同时拟合三个墙的六个核值，最大对数误差至少 \((\beta-O(1))/10\)。论证停在固定标架，原条件积分上的评分上端或相应搬运估计尚缺。没有推出四维正隙。

## 1　原稿给了什么

使用 OpenAI 的 [The Birch and Swinnerton-Dyer conjecture for abelian varieties over number fields，2026-12-25 版](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/The-Birch-and-Swinnerton-Dyer-conjecture-for-abelian-varieties-over-number-fields-December-25-2026/build/main.tex#L3390-L4954)。固定 `openai/math@0364b3e06d1c3b91010358658966a9ae79491f15`，文件为该版 `build/main.tex`，本次逐行核对的文件 SHA-256 为 `a662cbbd56ad64324d16bd596c1aefd145dbedad208b189cec1fde0b36736ee4`。这里只取以下分析结构，不依赖稿件的数论结论。

| 原稿位置 | 使用边界 |
| --- | --- |
| [3390–3440](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/The-Birch-and-Swinnerton-Dyer-conjecture-for-abelian-varieties-over-number-fields-December-25-2026/build/main.tex#L3390-L3440)、[3442–3608](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/The-Birch-and-Swinnerton-Dyer-conjecture-for-abelian-varieties-over-number-fields-December-25-2026/build/main.tex#L3442-L3608) | 先固定截高，在同一对象上对读数取一个共同试验。原稿用带可加长度的子对象、递降左连续旗标、交的长度给出的配对。能量由逐门槛最优值积分，等于均值范数平方及一次变分最优值。下文只用可测事件格，直接证明。 |
| [3610–3624](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/The-Birch-and-Swinnerton-Dyer-conjecture-for-abelian-varieties-over-number-fields-December-25-2026/build/main.tex#L3610-L3624)、[3625–3723](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/The-Birch-and-Swinnerton-Dyer-conjecture-for-abelian-varieties-over-number-fields-December-25-2026/build/main.tex#L3625-L3723) | 平面三直线例的能量为零，独立配对均值却是 \(-1/3\)。直接算术平均需要共同分解。原稿有核上赋固定高度的拉回、映射亏损与逐层差。事件格中只需同一耦合下的绝对误差。 |
| [3725–3847](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/The-Birch-and-Swinnerton-Dyer-conjecture-for-abelian-varieties-over-number-fields-December-25-2026/build/main.tex#L3725-L3847)、[3953–4009](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/The-Birch-and-Swinnerton-Dyer-conjecture-for-abelian-varieties-over-number-fields-December-25-2026/build/main.tex#L3953-L4009) | 等大胞的平衡观测经特定编码和锚点产生评分，互信息与配对的比较有这些前提。下文均匀的隐藏编号来自真实随机排列，方差等距由置换对称性证明。未把一般实随机变量的协方差换成互信息。 |
| [4093–4153](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/The-Birch-and-Swinnerton-Dyer-conjecture-for-abelian-varieties-over-number-fields-December-25-2026/build/main.tex#L4093-L4153)、[4201–4277](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/The-Birch-and-Swinnerton-Dyer-conjecture-for-abelian-varieties-over-number-fields-December-25-2026/build/main.tex#L4201-L4277)、[4317–4407](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/The-Birch-and-Swinnerton-Dyer-conjecture-for-abelian-varieties-over-number-fields-December-25-2026/build/main.tex#L4317-L4407)、[4470–4492](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/The-Birch-and-Swinnerton-Dyer-conjecture-for-abelian-varieties-over-number-fields-December-25-2026/build/main.tex#L4470-L4492) | 比较各条腿需要可控的核、余核及重数调整后的共同识别。同一终点的读数要一起对齐。共同前缀和联合长度估计也有专用的交叠证明。单条读数边缘同律不足以搬运整组。 |
| [4494–4520](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/The-Birch-and-Swinnerton-Dyer-conjecture-for-abelian-varieties-over-number-fields-December-25-2026/build/main.tex#L4494-L4520)、[4630–4745](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/The-Birch-and-Swinnerton-Dyer-conjecture-for-abelian-varieties-over-number-fields-December-25-2026/build/main.tex#L4630-L4745)、[4747–4853](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/The-Birch-and-Swinnerton-Dyer-conjecture-for-abelian-varieties-over-number-fields-December-25-2026/build/main.tex#L4747-L4853)、[4855–4954](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/The-Birch-and-Swinnerton-Dyer-conjecture-for-abelian-varieties-over-number-fields-December-25-2026/build/main.tex#L4855-L4954) | 固定每人读入量，比较漏位集中与分散。原稿的首端用辅助检验，末端先变换坐标再用不交缺位。下文独立给出公共排列空间上的精确式，比例因子由真后验决定。原稿的正差常数及搬运图不作为物理输入。 |

## 2　原圆和漏读一段的支配

四维各向同性基本表示 \(SU(2)\) Wilson，正边概率 Haar，反边取逆，每正基本面一次 \(e^{-\beta(1-\Re U_p)}\)，\(\Re\) 为实半迹。保留实得时键、点规、普通全 Gauss 迹、动量通量全部重数、同一裸史、指定支撑相、共同四体积扣除。用 \(u_m=2^m u_0\) 量长，每单位 \(k\) 步，\(\beta\to\infty,\ \beta=O(\log k)\)。星限先定物理布局、正余量、相容整步、门槛和有限菜单，取晚外盒及各盒自己的充分细格，再增层。辅助长管如使用则最后增大。以下 \(n,r,v\) 在取星限时固定，移动参数只用于单格不等式。

在 \((t,x,y,z)=(4,4,8,32)k\) 真正周期圆上，以下读数均绕满 \(y,z\)。记 \(P\) 为普通圆概率，所有条件密度取本格严格正的原积分版。给 \(C\)，两端 \(A,B\) 的真联合及真边缘记 \(p_c(a,b),a_c(a),b_c(b)\)。写
\[
 J=i(A:B\mid C)=\log\frac{p_c(a,b)}{a_c(a)b_c(b)}.             \tag{EXN2}
\]

* **单角**按 [DJ1–4](../physical-junction227/README.md)、[DX1](../physical-crossroads228/README.md) 取 \((x,t)=(0,0)\) 为心，最大范数半径 \(\lfloor k/2\rfloor\)，\(h=\lfloor k/16\rfloor\)。\(A=G\) 取 \(x=0,\ 0<t<h\) 横键，\(B=K\) 取周界切向及横键。\(C=W\) 取从原点沿 \(+x,+t\) 到边界的纵键含触界法向键，以及两射线全部横键扣掉 \(G,K\)，原点算一次。此时 \(J=Z_0\)。
* **双私墙**按 [DRP1–2](../physical-returns226/README.md) 的未抹表，\(A,B\) 为 \(x=0,2k\) 正半私墙，含 \(0\le t<2k\) 的全部时键及 \(0<t<2k\) 的横键。给 \(t=0,2k,\ 0\le x\le 2k\) 的两行内全部 \(x,y,z\) 键 \(C\)，含四角。此处 \(J\) 对应 DRP 的 \(I\)。所有积分均含真实回程。

仅推物理必要条件时，使用 [DBC4](../physical-bifurcate225/README.md)、[DRP2、11](../physical-returns226/README.md)、DJ1 的同一合取。标准空间 \((4,8,32)\) 普通 S1 单位热长概率 \(p_j\) 有 \(X_m=(\sum_j p_j^2)^{-1}=O(1)\) 和 \(X_m\sum_jp_j(X_mp_j-1)^2=O(1)\)。同一提取有 \(u_m^4P(\infty,u_m,u_m,u_m)\) 共同正峰及每个指定换轴首分量的 [BU28](../physical-bulk201/README.md) 固定开窗单片消失。用两头 \(x\) 墙同一非零标记 \(V=V_\epsilon\)，先星限再令 \(\epsilon\downarrow0\)。对上面各实验分别有
\[
  \lim_V P(V)=p=p_{\rm vis}(4)>0,\qquad
  \overline{\lim}_V P(V,J\le v)=0,\qquad
  \underline{\lim}_*P(J>v)\ge p\quad(v\ \text{固定}).            \tag{EXN3}
\]
不按标记选样，不把标记交给预测器。

### 2.1　双私墙才用的附加输入

取 \(r\ge1\) 个预定、相隔且距两头有固定正距的正宽区间，按 \(x\) 递增。在第 \(i\) 个缺口两行同步取严格内部横键 \(H_i\)。记 \(H=(H_1,\ldots,H_r),\ D=C\setminus H\)，\(D\) 包含**全部**行内纵键。给 \(D=d\) 后的联合密度记 \(p_d(z)\)，\(z=(a,h_1,\ldots,h_r,b)\)。设 \(L_i=(A,H_{<i}),\ R_i=(H_{>i},B)\)。真积分掉 \(H_i\) 有
\[
  p_d(L_i,R_i)\le M_i(d)\ell_{i,d}(L_i)\rho_{i,d}(R_i),\qquad
  E_D M_i\le C_i=e^{\epsilon_i} Z_{g_i} Z_{g'}/Z_4.              \tag{EXN4}
\]
\(\ell,\rho\) 是概率密度。沿 \(x\) 的普通传递除以自身首值，\(Z_g\) 表物理长 \(g\) 的原迹，\(g_i,g'\) 各为第 \(i\) 段和真回程中选定的一段正宽，按整步取。\(\epsilon_i=k^{-Q}\) 可取任意固定 \(Q>0\) 的充分细格。固定正长普通热迹 \(Z_g=O_g(1)\) 沿 [BU3 前](../physical-bulk201/README.md) 使用。

先把缺口的纵键一道积掉。两处无插入平直核各因正半定受到两端对角平方根之积支配。剩下两块真开积分分别只管各自一边，端向量的二范平方为 \(Z_{g_i}, Z_{g'}\)。各块积掉全部读数后中间传递是收缩，所以两块质量之积至多 \(Z_{g_i} Z_{g'}\)。除以 \(Z_4\) 得 [CL9](../physical-closure220/README.md) 的未条件化支配。这里把所有 \(H_{<i},H_{>i}\) 分别作为左右报告，保留各自内部依赖。

恢复被积掉的纵键用 [NT6](../physical-torsion223/README.md) 及 [NCX5–7](../physical-central195/README.md)。一条长 \(l\asymp k\) 的直柱在给其它键后各边不共面，四元数单边倾斜至多 \(6\beta\)。柱积对 Haar 的密度偏差至多 \(C(1+\beta)^{3/2}e^{-c(l-2)/(1+\beta)}\)。逐柱对已给各积作条件平均，总柱数 \(2(8k)(32k)\)。严格内部没有已给横键，内部顶点规在固定总积的分解上传递，所以逐根的其余坐标具有精确的 Haar 分解。两边报告与缺口纵键的联合密度只多 \(e^{\epsilon_i}\) 和独立 Haar 底。最后在支配表两侧分别给各自的公开值，再除以真 \(D\) 密度，得到 EXN4。\(M_i\) 允许在异常 \(d\) 上很大。

写 \(s=(d,h_{-i})\)，分解 \(\ell,\rho\) 给定其余各包后的端密度为 \(\phi_i(a\mid s),\chi_i(b\mid s)\)。把 EXN4 除以真 \(p(h_{-i}\mid d)\)，即
\[
 p(a,b\mid s)\le\omega_i(s)\phi_i(a\mid s)\chi_i(b\mid s),\qquad
 E[\omega_i\mid d]\le M_i(d).                                  \tag{EXN5}
\]
这里 \(\omega_i=M_i\ell_{H_{<i}}\rho_{H_{>i}}/p(h_{-i}\mid d)\)。没有把给齐两行后的 \(p_c\) 当成有同一支配。单角尚无相同的径向漏段估计，单角下文只用 \(r=0,D=C\)。

## 3　同一高信息事件的所有二分割

给 \(d\)，各组原边用各自概率 Haar 为底。令
\[
   E_v=\{J>v\},\quad \Psi_d=\sqrt{p_d},\quad F_d=1_{E_v}\Psi_d .
\]
非空 \(U\subseteq\{1,\ldots,r+1\}\) 表一边的列，\(1,\ldots,r\) 为缺口，\(r+1\) 为右墙，另一边总含左墙。按此二分割把 \(F_d\) 看成积分核 \(F_{d,U}\)。记
\[
  M_U(d)=
  \begin{cases}1,&r+1\in U,\\ \min_{i\in U} M_i(d),&r+1\notin U,\end{cases}
  \qquad C_*=\max(1,C_1,\ldots,C_r).
\]
给定 \(d\)，同一 \(F_d\) 满足
\[
 \boxed{\quad
 \sum_j s_j(F_{d,U})^4
   =\operatorname{Tr}\big[(F_{d,U}F_{d,U}^*)^2\big]\le e^{-v}M_U(d).
 \quad}                                                        \tag{EXN6}
\]
\(s_j\) 为奇异值。两端分居时更有 \(\|F_{d,U}\|_{\rm op}^2\le e^{-v}\)。纯度指上式未归一四次和。若 \(P(E_v\mid d)=\alpha>0\)，单位化后纯度至多 \(e^{-v}M_U(d)/\alpha^2\)。

### 3.1　分开两端

逐 \(c\) 有
\[
  1_{E_v}\sqrt{p_c(a,b)}
  \le e^{-v/2}\frac{p_c(a,b)}{\sqrt{a_c(a)b_c(b)}} .            \tag{EXN7}
\]
右侧去掉常数后是收缩。对任意两头试词，用 \(p_c\) 作 Cauchy，除掉两边平方根后恰回到各自 Haar 二范。把 \(h\) 分为两边 \(h_L,h_R\)，试词可分别读本侧。再对 \(h\) 将 \(\sqrt{p(h\mid d)}\) 与两试词纤维范数之积作 Cauchy，后者平方积分因乘积底分离。就得所称算子界。乘以 \(\|F_d\|_2^2\le1\) 得 EXN6。这里核的二范记 Hilbert–Schmidt 范数。

### 3.2　两端同侧时的正反权

选任一 \(i\in U\)。令 \(s=(d,h_{-i})\)，\(c=(s,h_i)\)，定义
\[
 t_i=\sqrt{\frac{a_c b_c}{\phi_i\chi_i}},\qquad
 N_i=F_d/\sqrt{t_i},\qquad P_i=F_d\sqrt{t_i}.
\]
由边缘和 Cauchy，
\[
 \int p_c/t_i\le
    \left(\int p_c\phi_i/a_c\right)^{1/2}
    \left(\int p_c\chi_i/b_c\right)^{1/2}=1,\quad
 \int 1_{E_v}\phi_i\chi_i t_i
       \le e^{-v}\int p_c/t_i\le e^{-v}.                       \tag{EXN8}
\]
两个积分均对 \(a,b\)。故 \(\|N_i\|_2^2\le1\)。固定 \(s\)，对任意读第 \(i\) 包的试词 \(f\)，先在该包上作 Cauchy，再用 EXN5、8，
\[
\begin{aligned}
 &\int da\,db\left|\int dh_i\sqrt{p(a,b,h_i\mid s)}
                  1_{E_v}\sqrt{t_i} f(h_i)\right|^2\\
 &\ \le\int da\,db\, p(a,b\mid s)\int dh_i\,1_{E_v}t_i|f(h_i)|^2
 \le \omega_i(s)e^{-v}\|f\|^2 .                                 \tag{EXN9}
\end{aligned}
\]
其余包任意分居两边。再与同端侧试词配对，对 \(h_{-i}\) 用 \(\sqrt{p(h_{-i}\mid d)\omega_i(s)}\) 和两侧纤维范数积作 Cauchy。第一项平方积分至多 \(M_i(d)\)，第二项仍可分离。得到
\[
  \|N_i\|_2^2\le1,\qquad \|P_{i,U}\|_{\rm op}^2\le e^{-v}M_i(d).
                                                                    \tag{EXN10}
\]

写二分割坐标为 \(x,y\)。省下标记 \(F,N,P\)。纯度积分的四项顺序为 \((x,y),(x',y),(x',y'),(x,y')\)。因 \(F^2=NP\)，四项之积为交替选 \(N,P,N,P\) 和 \(P,N,P,N\) 两项的几何均值。算术均值上控，交换 \(x,x'\) 使两项积分相等。记 \(K=NP^*\)，即得
\[
 \operatorname{Tr}[(FF^*)^2]\le\int K(x,x')K(x',x)
       \le\|K\|_2^2\le\|N\|_2^2\|P\|_{\rm op}^2.                \tag{EXN11}
\]
这证明 EXN6。也可沿 \(y\) 用一次 Cauchy 直接得 \((FF^*)(x,x')^2\le K(x,x')K(x',x)\)，见有限引理 `matrixPurity`。两种权都在真分母上算。逐 \(c\) 的第一项只花一次边缘归一，第二项才花一次缺口支配。未给任何错配交叉比取正矩，可与 [EXW26](../physical-wedges228/README.md) 的发散例并存。

若确需最大奇异值的 \(e^{-v}\) 平方上端，取 \(0<\delta\le1\)，删去任一 \(t_i<\delta\) 的根。EXN8 控总删量至多 \(r\delta\)，保留核 \(F'\) 同时有
\[
 \|F'_{d,U}\|_{\rm op}^2\le e^{-v}M_U(d)/\delta .                \tag{EXN12}
\]
两端同侧用 \(F'\le P_i/\sqrt\delta\)，分居直接用 EXN7。非负核逐点上控时先取试词绝对值。

**无删减的最大值指数确有损失。** 取一个等概率二值包，端取值 \(1,\ldots,s,\star\)。包值零时基表在 \((j,j)\) 各置 \(1/s^2\)，在 \((\star,\star)\) 置 \(1-1/s\)，再掺 \(s^{-5}\) 的均匀积。包值一时用两个独立的端分布，星号质量 \(s^{-5}\)，余下均分。删包后由 \(4q\otimes q\) 支配，其中 \(q(\star)=1/2,\ q(j)=1/(2s)\)，逐格核即可。取 \(e^v=s^2/2\)。充分大 \(s\) 上高信息事件恰是零值包的 \(s\) 个普通对角点。包对两端的核只有一条非零行，最大奇异值平方 \((1+o(1))/(2s)\)，四次和 \((1+o(1))/(4s^2)\)。EXN6 的 \(v\) 指数和开根后最大值的指数同时达到。

### 3.3　原平方根的近似费用

对任一预定分割的逐 \(d\) 秩至多 \(R\) 的实核 \(G_d\)，用联合二范 \(\|G\|^2=E_D\|G_d\|_2^2\)。把 \(F_d\) 投向 \(G_d\) 的像，只能收取前 \(R\) 项奇异值平方。由 Cauchy 及 EXN6，
\[
  |E_D\langle F_d,G_d\rangle|
    \le (R C_* e^{-v})^{1/4}\|G\|.
\]
故对允许各走不同预定分割的有符号和，令 \(\alpha=P(E_v)>0\)，有
\[
 \left\|\Psi-\sum_jG_j\right\|
    \ge\sqrt{\alpha}
       -\frac{(C_*e^{-v})^{1/4}}{\sqrt{\alpha}}
             \sum_j R_j^{1/4}\|G_j\|.                           \tag{EXN13}
\]
若分割依赖 \(d\)，用 \(1+\sum_i C_i\) 代 \(C_*\) 即可。同一事件对所有项作见证，项数只由右侧实付。只用一刀，任意正交投影秩 \(R\)，则 \(\alpha\le \sqrt\alpha\,\|(1-\Pi)\Psi\|+(R C_*e^{-v})^{1/4}\)。沿 EXN3 先定 \(R\) 再增 \(v\)，任一固定秩的均方漏量下限至少 \(p\)。

普通传递在正长 \(g\) 有迹 \(Z_g\)，故物理能量 \(\le L\) 的态数至多 \(Z_g e^{gL}\)。在某一侧若用这些态经任意逐 \(d\) 线性读法张成试验空间，秩仍受这个数控制。固定 \(a>0\)，取 \(g a<1\)，即使 \(L=av\) 仍有同一迭代下限。这里没有证明强条件化的 \(\sqrt{p_d}\) 由这种线性读法逼近。普通墙态切成私半墙后的任意非线性重组也没有这个秩保证。

## 4　从真平方根到整行识别

固定 \(n\ge2\)。先取一次真 \(D\)，给 \(D\) 后独立补全 \(n\) 份原圆。按抽样次序保留左墙 \(A\) 一列。余下 \(m=r+1\) 列各自独立均匀打乱。记第 \(j\) 列原第 \(a\) 行移到槽 \(\sigma_j(a)\)，末列为右墙。完整观测 \(Y\) 只含 \(D\) 和这些列表。给 \(Y\) 后，整组排列的后验权正比于
\[
  \prod_{a=1}^n p_d(A_a,H_{1,\sigma_1(a)},\ldots,
                          H_{r,\sigma_r(a)},B_{\sigma_m(a)}).     \tag{EXN14}
\]
相同数值占不同槽时也分开计数。所有 \(p_d\) 都在实验前由同一原积分定义。

### 4.1　错行计数与检测

看左墙第一行的 \(n^m\) 个候选。给 \(d\)，所有错候选的期望计数密度记 \(\nu_d\)。按从其它真行取值的非空列集 \(U\) 分组，得到
\[
   \nu_d=\sum_{U\ne\varnothing}\nu_{U,d},\qquad
   \nu_{U,d}= (n-1)^{|U|}\,p_{U^c,d}\,q_{U,d}.                  \tag{EXN15}
\]
\(U^c\) 含左端，\(p_{U^c,d}\) 为其真边缘。对每个 \(U\) 内位置任选其它 \(n-1\) 个来源。相同来源的坐标用该行的联合边缘，不同来源才相乘。对此求等权平均给概率密度 \(q_{U,d}\)。它与第一行独立，所以两边成积。不要求错候选之间独立。

验一个候选 \(z\) 时仅看 \(f_d(z)=p_d(z)1_{E_v}(z)>\nu_d(z)\)。仅有一个通过才报整行，余者弃答。正确、错误概率记 \(c_{\rm ok},c_{\rm err}\)。逐样本有
\[
  1_{\rm 正确}-1_{\rm 错误}\ge
    1_{E_v}(\text{真行})-1_{\{\text{真行在 }E_v\text{ 内未通过}\}}
                          -\#\{\text{通过的错行}\}.
\]
故
\[
   c_{\rm ok}-c_{\rm err}\ge P(E_v)-\epsilon,\qquad
   c_{\rm err}\le\epsilon,\qquad
   \epsilon=E_D\int\min(f_d,\nu_d).                             \tag{EXN16}
\]
右边损失直接按 \(f_d\le\nu_d\) 与 \(>\) 两段积分。逐组上控 \(\min\)。写 \(N_U=(n-1)^{|U|}\)。若 \(m\in U\)，几何均值和 EXN7 给 \(\int\min(f_d,\nu_{U,d})\le\sqrt{N_U e^{-v}}\)。若 \(m\notin U\)，用 EXN10 与 Hölder 得
\[
\begin{aligned}
 \int\min(f_d,\nu_{U,d})
 &\le\int f_d^{2/3}\nu_{U,d}^{1/3}
 =\int (N_i^2)^{1/3}(P_i\sqrt{\nu_{U,d}})^{2/3}\\
 &\le (N_U M_i(d)e^{-v})^{1/3}\quad(i\in U).
\end{aligned}
\]
\(\sqrt{\nu_{U,d}}\) 是秩一试词，二范为 \(\sqrt{N_U}\)。积分 \(d\) 用 Jensen，按列集求和，
\[
 \boxed{\ 
 \epsilon\le e^{-v/2}\sqrt{n-1}\,(1+\sqrt{n-1})^r+
     (C_* e^{-v})^{1/3}\big[(1+(n-1)^{1/3})^r-1\big].
 \ }                                                           \tag{EXN17}
\]
逐格 \(r\) 固定、\(C_*\) 有界、\(n^{r+1}e^{-v}\to0\) 时损失趋零。EXN3 只给定门槛，因此在物理应用中先定 \(n,r,v\) 取星限，后增 \(v\)。每个固定 \(n,r\) 上最优整行命中率的星下限至少 \(p\)，无须先选移动门槛。

**只共用完整 \(C\) 的实验。** 此时 \(r=0,\ m=1\)，也可直接按 \(J>v\) 判候选。错项计数密度是 \((n-1)a_c b_c\)，通过的错项数期望至多 \((n-1)e^{-v}\)。所以 EXN16 的损失可换成 \((n-1)e^{-v}\)。单角始终可用此式。

### 4.2　少给一列

删去 \(H_i\) 整列，所得列表记 \(Y^{-i}\)。加强观测者可再得 \(L_i\) 每一列相对左端的配对，以及 \(R_i\) 每一列相对右端的配对。把列组对齐后只剩 \(n\) 对独立的 \((L_i,R_i)\)，右列组按右端槽编号。各内部重排是与 \(\sigma_m\) 及对齐值独立的均匀币。这一步不把不同侧的配对交出。

给 \(d\)，考虑一般的两列问题。真对密度 \(p\) 可只在某个好集上满足 \(p\,1_{\rm 好}\le M\ell\rho\)。让任意算法对每一左行报一个右槽，可重复。令 \(Q\) 是报对且该真对在好集内的行数。取任一指定的 \(j\) 行，揭示其余真配对后，余下的排列仍先验均匀。用 \(M\ell\rho\) 换掉这 \(j\) 对的好集密度。积底下猜中全部指定配对的条件概率至多 \(1/j!\)，无论算法如何依赖看到的列表。故
\[
 E\binom Qj\le\binom nj M^j/j!,\qquad
 E Q\le j-1+\binom nj^{1/j}M\le j-1+enM/j.                    \tag{EXN18}
\]
中式用 \((Q-j+1)_+^j\le j!\binom Qj\) 和 Jensen。取 \(j=\lceil\sqrt{enM}\rceil\)，超过 \(n\) 时直接用 \(Q\le n\)。用 EXN4、全空间作好集再对 \(D\) 用 Jensen，得
\[
 \sup_{\rm 算法} E\,\frac{\#\{\text{右槽报对}\}}n
       \le 2\sqrt{eC_i/n}.                                      \tag{EXN19}
\]
对只共用 \(C\) 的实验，取好集 \(J\le v,\ M=e^v,\ \ell=a_c,\rho=b_c\)，另付坏集概率，得 \(P(J>v)+2\sqrt{e^{v+1}/n}\)。

平方根级仅靠 EXN4 已不能普遍改进。取 \(n=j^2\)，两列同一标签，有 \(j\) 个标签各占 \(1/n\)，另一个占 \(1-1/j\)。令 \(q_l\propto\sqrt{p_l}\)，联合由 \(4q\otimes q\) 支配。每个出现的标签期望可中一行，期望命中数至少 \((1-e^{-1})j\)。若需严格正，可掺 \(n^{-3}\) 的 \(q\otimes q\)，仍由同一乘积常数支配，整批改动概率至多 \(n^{-2}\)。

### 4.3　漏段补入任意额外报告

令 \(O\) 为普通删列或上面的加强删列。给额外报告 \(U\) 后某算法的平均右槽命中率为 \(\lambda\)。信息用自然对数。满足
\[
 I(\sigma_m:U\mid O)
       \ge n\big(\lambda\log n-1-\log2-\log C_i\big).            \tag{EXN20}
\]
实际真对相对 \(\ell\rho\) 的相对熵至多 \(\log M_i(d)\)。给了加强删列的内部配对后，拿与真排列无关的 \(n\) 份乘积律作预测，故 \(I(\sigma_m:O)\le nE\log M_i\le n\log C_i\)，少给资料仍成立。对每行先记猜对与否再在错误时补槽，条件熵总和至多 \(n\log2+n(1-\lambda)\log n\)。从 \(\log n!\ge n\log n-n\) 扣去这两笔即证。若只用 \(o(n\log n)\) 的补报信息，不能恢复固定正比例。真缺口本身并无这个信息上端。

## 5　真实后验上的平方响应和近核

对 \(O=Y,Y^{-i}\) 或只共用 \(C\) 的两列观测，记
\[
 W^O_{ab}=\Pr(\sigma_m(a)=b\mid O),\quad
 q_O=E\sum_b(W^O_{1b})^2,\qquad
 \eta_O=\frac{n q_O-1}{n-1}=\frac{E\|W^O\|_F^2-1}{n-1}.         \tag{EXN21}
\]
\(W^O\) 逐表双随机。由行对称、\(\sum w_j^2\le\max w_j\) 及 \(\sum w_j^2\ge1/n\)，
\(0\le\eta_O\le q_O\le\) 最优平均逐行命中率。反向用二次变分。对报出的第一行右槽取单位向量 \(g\)，弃答取零，则
\[
  q_Y\ge E(2\langle W^Y_{1\cdot},g\rangle-\|g\|^2)
        \ge c_{\rm ok}-c_{\rm err}.
\]
整行正确必报对右槽，整行报错时还有可能报对右槽。由 EXN16–19，
\[
 \eta_+:=\eta_Y\ge P(E_v)-\epsilon-\frac1{n-1},\qquad
 \eta_i:=\eta_{Y^{-i}}\le2\sqrt{e C_i/n}.                       \tag{EXN22}
\]
对固定 \(n\) 还有一个免去常数损失的下端。在 \(W^Y_{1\cdot}-u\) 上作同一二次变分，\(u=\mathbf1/n\)。报告时用 \(e_{\hat b}-u\)，弃答时用零。以真槽代后验取总期望不变。右槽报对得 \(1-1/n\)，报错得 \(-1-1/n\)，弃答得零。除以 \(1-1/n\)，用 EXN16 得
\[
 \eta_+\ge c_{\rm ok}-\frac{n+1}{n-1}c_{\rm err}
       \ge P(E_v)-\left(1+\frac2{n-1}\right)\epsilon .           \tag{EXN22a}
\]
因此固定批量取星限后再增 \(v\) 也能保住整个 \(p\)。

只共用 \(C\) 时将下端用在 \(v=\log n+w\)，上端用在 \(v=\log n-w\)，即得 EXN1。式中 \(Z_0\) 也可换成任意原两端的 \(J\)。因此对于相应同底实验，
\[
 \limsup_{n\to\infty}\overline{\lim}_*\eta_n
 =\liminf_{n\to\infty}\overline{\lim}_*\eta_n
 =\lim_{v\to\infty}\overline{\lim}_*P(J>v).                     \tag{EXN23}
\]
例如取 \(w=\tfrac12\log n\)。内层星上限均可同步改为星下限。双私墙由 EXN17、22 还得逐格关系。记 \(\eta^{C}_N\) 为共用全行资料的 \(N\) 份实验，则
\[
 \eta_{+,n}\ge\eta^C_N-2\sqrt{e^{v+1}/N}
                  -\epsilon_{n,v}-1/(n-1).                    \tag{EXN24}
\]
可取 \(v=(r+1)\log n+w,\ N\ge n^{r+1}e^{2w}\)。这只比较两个响应，不要求事后对齐两组样本。

### 5.1　为何任何一个平衡号都行

写 \(\Delta=W^O-\mathbf1\mathbf1^*/n,\ P_0=I-\mathbf1\mathbf1^*/n\)。任意重排左行及右槽都保持实验并相应重排后验。这是两个独立的置换对称性。故
\[
 E[\Delta_{ab}\Delta_{cd}]
     =\frac{\eta_O}{n-1}(P_0)_{ac}(P_0)_{bd}.                  \tag{EXN25}
\]
逐项证明只分同格、同行异列、异行同列、异行异列。若同格二阶矩为 \(x\)，行列和零使中两项同为 \(-x/(n-1)\)，末项为 \(x/(n-1)^2\)。总平方 \(n^2x=(n-1)\eta_O\)。

设 \(\mathcal V=\{f_M=\sum_a M_{a,\sigma_m(a)}: M\mathbf1=M^*\mathbf1=0\}\)，\(K_O f=E[f\mid O]\)。用排列本身的零一矩阵重复 EXN25 得 \(\eta=1\)。于是
\[
    \|f_M\|^2=\|M\|_F^2/(n-1),\qquad
    \langle K_O f,K_O g\rangle=\eta_O\langle f,g\rangle
      \quad(f,g\in\mathcal V).                                  \tag{EXN26}
\]
\(\mathcal V\) 维数恰为 \((n-1)^2\)。任意零和槽读数 \(b\mapsto \xi(b)\) 在第一行的读数属于此空间，取 \(M=(e_1-\mathbf1/n)\xi^*\)。当 \(n\) 偶数且正负各半，这个 \(\pm1\) 读数方差为一，后验均方正好为 \(\eta_O\)。这也给 EXN1 开头的可实现含义。

### 5.2　删列条件期望可以不对易

在联合真概率上取 \(L^2(Y)\)，记 \(Q_i g=E[g\mid Y^{-i}]\)。固定正权 \(\tau_i,\ \sum_i\tau_i=1\)，令 \(T=\sum_i\tau_iQ_i,\ \bar\eta=\sum_i\tau_i\eta_i\)。塔式律和 EXN26 给
\[
    \langle K_Y f,T K_Y g\rangle=\bar\eta\langle f,g\rangle .
                                                                    \tag{EXN27}
\]
若 \(\eta_+>0\)，则 \(\mathcal K=K_Y\mathcal V\) 维数为 \((n-1)^2\)。\(T\) 在此空间的正交压缩是 \(\bar\eta/\eta_+\) 倍恒等。对任意 \(b>0\)，
\[
 \|1_{[0,b)}(T)u\|^2\ge
      \left(1-\bar\eta/(b\eta_+)\right)\|u\|^2
                  \qquad(u\in\mathcal K).                       \tag{EXN28}
\]
因 \(T\ge0\)，高于 \(b\) 的谱质量直接用一次矩控制。沿 EXN3，每个固定 \(n\) 有 \(\underline{\lim}_*\eta_+\ge p\)，再增 \(n\) 则 \(\bar\eta=O(n^{-1/2})\)。例如 \(b=n^{-1/4}\) 就在足够晚的原列上使此低谱投影在整个 \(\mathcal K\) 上单射。近核与真正待认的排列有 EXN26 大小的相关，允许包括精确的零特征值。此处 \(T\) 是多份真圆上删列的辅助算子，与物理热算子及单键热浴有别。

有符号合成也受限。若 \(\|f\|=1,\ f\in\mathcal V\)，各 \(g_i\) 只读 \(Y^{-i}\)，\(\|K_Yf-\sum_i g_i\|\le e_0<\sqrt{\eta_+}\)，则
\[
 \bar\eta\sum_i\|g_i\|^2/\tau_i
       \ \ge\  \eta_+(\sqrt{\eta_+}-e_0)^2 .                    \tag{EXN29}
\]
将误差与 \(K_Y f\) 配对，再把每项的第一因子投给 \(Y^{-i}\)，用加权 Cauchy 即证。固定足够小的误差，沿合取所需的二次成本至少是 \(\Omega(\sqrt n)\)。没有采用各缺口独立的参考律，也没有把逐列中心化当作可交换投影。可对照 [CL10–14](../physical-closure220/README.md) 的有符号差分。

## 6　把漏位能量变成同一原圆上的可算量

先在任一共同概率空间取有限律的有界实评分 \(X_j\)，\(|X_j|\le h\)。读数索引按给定概率平均，\(\bar X\) 表逐样本平均。取可测事件格，长度为概率，测试度为 \(d(U)=E[\bar X1_U]\)。逐点选 \(\bar X\ge t\) 为最大最优事件，故
\[
 \begin{aligned}
 Z(t)&=\sup_U(d(U)-tP(U))=E(\bar X-t)_+,\\
 \mathsf E&=2\int_{-h}^h\big[Z(t)-1_{t<0}(E\bar X-t)\big]\,dt\\
   &=\|\bar X\|^2=\sup_g\{2E(\bar X g)-E g^2\}.
 \end{aligned}                                                  \tag{EXN30}
\]
第二行逐标量积两个三角形，末式配方。若限制试验在 \(\sigma(O)\) 上，只须把每个 \(X_j\) 换成 \(K_O X_j\)。共同耦合下换成 \(X'_j\) 且同样有界，能量改变量不超过 \(2h E_jE|X_j-X'_j|\)，因为 \(|u^2-v^2|\le2h|u-v|\)。同一个耦合须同时对整组索引有效。

取 \(T_0=N b_0\)，\(N\ge2\)，\(2^{T_0}\mid n\)。把右槽等分为 \(2^{T_0}\) 类，给第一行的真槽标上 \(T_0\) 个独立公平正负号 \(\xi_1,\ldots,\xi_{T_0}\)。每个读数漏掉恰 \(b_0\) 位，其余号相加除以 \(\sqrt{T_0}\)。给 \(O\) 后再取条件均值，\(N\) 个读数等权。位 \(j\) 被漏比例 \(\pi_j\)。由 EXN26、30，
\[
 \mathsf E_O=\frac{\eta_O}{T_0}\sum_j(1-\pi_j)^2
     =\frac{\eta_O}{T_0}\left(T_0-2b_0+\sum_j\pi_j^2\right).      \tag{EXN31}
\]
首种安排把漏位全放在 \(F_0<T_0\) 个位中，末种安排两两不交。前者由 Cauchy 有 \(\sum\pi_j^2\ge b_0^2/F_0\)，后者等于 \(b_0/N\)。记两能量之差为 \(\mathcal G_O\)，则
\[
 \mathcal G_O\ge \eta_O\frac{b_0^2/F_0-b_0/N}{T_0},\qquad
 \mathcal G_O=\frac{N-1}{N^2}\eta_O\quad(F_0=b_0).               \tag{EXN32}
\]
这是原稿漏位计数在后验上的版本。符号来自槽位的外加随机化。删一包行键与漏一个符号位是两种不同操作。前者改变 \(O\)，后者改变 \(X_j\)。在同一 \(O\) 上分别比较两套符号安排。

只取 \(T_0=N=2,\ b_0=1\)，截高一已够用。沿 EXN3，对 \(4\mid n\) 有
\[
 \underline{\lim}_*\mathcal G_Y\ge p/4,\qquad
 \overline{\lim}_*\mathcal G_{Y^{-i}}\le
        \tfrac12\sqrt{e\,\overline{\lim}_*C_i/n}.               \tag{EXN33}
\]
若位数也增长，未截单读数 \(X\) 的 \(E e^{sX}\le e^{s^2/2}\)，由独立号的 \(\cosh u\le e^{u^2/2}\) 相乘。尾积分给 \(\|X-[X]_{-h}^{h}\|_2\le2e^{-h^2/4}\)，先截再取条件平均。二范收缩且前后均至多一，每套能量误差至多 \(4e^{-h^2/4}\)，仍可先固定截高。

若尝试把完备与漏段两实验的两套评分各搬到同一底，使按读数平均的绝对误差分别为 \(\delta_0,\delta_1\)，每套内部共用一次识别，则
\[
       |\mathcal G_Y-\mathcal G_{Y^{-i}}|
             \le2h(\delta_0+\delta_1).                         \tag{EXN34}
\]
在两位版本沿该合取，先取星限后增 \(n\)，两笔和的下限至少 \(p/8\)。这个估计明确了若要复用原稿的比较图，需要在 Wilson 核上额外证明什么。单项同分布不够，例如两个相同公平号和两个独立公平号的平均能量分别为 \(1,1/2\)，各自边缘完全相同。

## 7　只保一个隐藏正负号的搬运检验

还有一条不必给读数逐一选共同坐标的准则。\(n\) 偶数。固定一个平衡号 \(X=\xi(\sigma_m(1))\)，设 \(m_O=K_OX\)，\(P_O^\pm\) 为按该号条件化的观测分布，\(P_O\) 为两者等混。这里的条件号只标记随机槽位，在未标记的物理圆上抽样。总变差取半个密度绝对差积分，\(H^2=1-\int\sqrt{dP\,dQ}\)。则
\[
 \frac{dP_O^\pm}{dP_O}=1\pm m_O,\quad
 \eta_O\le {\rm TV}(P_O^+,P_O^-)=E|m_O|\le\sqrt{\eta_O},\qquad
 \eta_O/2\le H^2(P_O^+,P_O^-)\le\eta_O.                         \tag{EXN35}
\]
直接用 \(0\le |m_O|\le1\) 及 \(z/2\le1-\sqrt{1-z}\le z\)。

给 \(O=Y^{-i}\)，用任意随机核 \(K\) 从 \(O\) 生成一张全表，不能另读 \(X\)。定义
\[
 d_i=\inf_K \tfrac12\big({\rm TV}(P_Y^+,K P_O^+)
                         +{\rm TV}(P_Y^-,K P_O^-)\big).
\]
可生成新的已见部分，放宽了补列的要求。由总变差三角和信道收缩，
\[
 \tfrac12(\eta_+-\sqrt{\eta_i})_+\le d_i
       \le \tfrac12 E|m_Y-m_O|
       \le \tfrac12\sqrt{\eta_+-\eta_i}.                        \tag{EXN36}
\]
上端用真实 \(P(Y\mid O)\) 补列。输出未条件化分布严格等于 \(P_Y\)，按正负号条件化后的密度则是 \(1\pm m_O\)。末式用塔式正交。也可在同一底上直接算 \(I(X:Y\mid O)\ge(\eta_+-\eta_i)/2\)，因为负二元熵作为均值 \(x\in[-1,1]\) 的函数，在内部二阶导数 \(1/(1-x^2)\ge1\)，边界取连续延拓。

因此任取一处缺口，若有只凭其余列的核，使上述一对符号实验的平均总变差在星限后随偶数 \(n\) 增大严格小于 \(p/2\)，就能排除 EXN3 的物理合取。只须预定一个符号。允许另给两侧内部配对来设计核，EXN19 及逐行置换对称性仍压住它的右槽增益，EXN36 下端照用。上端的塔式等式只对原删列作此断言。

**单角的直接积分。** 给 \(C=W\)，以各行独立的真边缘积为底。对 \(\sigma\in S_n\)，写 \(L_\sigma=\prod_a p_c(A_a,B_{\sigma(a)})/(a_c(A_a)b_c(B_{\sigma(a)}))\)。置
\[
   L=\frac1{n!}\sum_\sigma L_\sigma,\qquad
   R=\frac1{n!}\sum_\sigma \xi(\sigma(1))L_\sigma,\qquad
   \eta_n=E_{C,\rm 积底}(R^2/L).                                \tag{EXN37}
\]
先把排列合并再除，\(|R|\le L\)，\(E_{\rm 积底}L=1\)。在真观测底用 \((R/L)^2\) 即是有界试词。按 EXN23，一列偶数 \(n\) 上的星上限趋零就能给此角上尾紧。也可只求其严格低于 \(p\) 来反查合取。此式没有把 [DJ26](../physical-junction227/README.md) 的带号方差差、[DX6–7](../physical-crossroads228/README.md) 的三项，或 [EXW32–38](../physical-wedges228/README.md) 的桥平方根换成逐项常数上端。

## 8　严格正且正定的传递仍可把信息藏在实得片读数中

下面是一个有限状态的一维环。作用只有相邻项，报告是**每一张状态片本身的部分坐标**，转移实对称、逐项严格正、算子严格正定。可检验只用普通热迹、正性和状态报告能走到哪一步。它没有四维 Wilson 的几何和格面作用。

### 8.1　真实回程、片读数与普通热迹

令 \(\ell=\lfloor\log_2 k\rfloor,\ d=2^\ell,\ D_0=d^3\)。状态为 \((x,h)=(x,u,v)\)，三者各为 \(\ell\) 个二值自旋，以 0、1 记，逐位相加模二。公开 \(h=(u,v)\)，\(x\) 隐藏。定义对称的逐位变化量
\[
   s(h,h')=u\odot v'+v\odot u',\qquad
   R((x,h),(x',h'))=d^{-2}1_{\{x'=x+s(h,h')\}} .
\]
\(\odot\) 为逐位乘，\(s(h,h)=0\)。设 \(U\) 每项 \(1/D_0\)，
\[
   S=(I+R)/2,\qquad T=(1-\varepsilon)S+\varepsilon U,\qquad
   \varepsilon=k^{-5}.                                         \tag{EXN38}
\]
各行为概率，单步对数权振幅至多 \(\log(D_0/\varepsilon)=O(\log k)\)。在 \(x\) 上用独立自旋符号的乘积作正交基。空乘积块的 \(R\) 在 \(h\) 上是均匀平均。乘积中每选一位，作用在对应四个 \(h\) 值上的块为 \(\big((-1)^{uv'+vu'}/4\big)_{h,h'}\)，四行正交，各二范 \(1/2\)。未选位仍是平均。张量相乘，故非常数空间上 \(R\) 谱在 \([-1/2,1/2]\)，\(S\) 谱在 \([1/4,3/4]\)，\(T\) 的非常数谱在其 \((1-\varepsilon)\) 倍。对 \(K=S,T\) 均有
\[
 |K^j(z,z')-1/D_0|\le(3/4)^j,\qquad
 1\le\operatorname{Tr}K^j\le 1+D_0(3/4)^j.                     \tag{EXN39}
\]
故任意定长 \(j\asymp k\) 的普通热迹趋一，甚至转移逐项相对均匀。

在 \(4k\) 普通圆上，用 \(T\) 的相邻项相乘除以 \(\operatorname{Tr}T^{4k}\)。给前 \(2k\) 步的所有 \(h_0,\ldots,h_{2k}\)，读 \(A=x_0,B=x_{2k}\)。真实前臂与平稳开链的密度比恰是
\(D_0 T^{2k}(z_{2k},z_0)/\operatorname{Tr}T^{4k}=1+O(D_0(3/4)^{2k})\)。
在平稳链上，各步不抽 \(U\) 的概率合计为 \((1-\varepsilon)^{2k}\)。不抽时即便停留也有
\[
     B=A+\sum_{j<2k}s(h_j,h_{j+1}).                            \tag{EXN40}
\]
所以真圆失率为 \(O(k\varepsilon+D_0(3/4)^{2k})\)。全局同时平移 \(x\) 不改变权。给全部公开片后，两个真边缘均匀，满足 EXN40 的各对同权。将真条件失率对公开片平均，Markov 给失率依概率趋零。于是 \(J=\log d+o_P(1)\)。删去任一正宽段的内公开片由 EXN39 可直接用 \(M_i=1+o(1)\) 逐 \(D\) 支配。具体地，将该缺口和回程的核各换为均匀，条件化之前与之后的相对误差都为 \(1+o(1)\)，替代律左右成积。这里正性、定长迹和端片的真实返回都能与 EXN22 的大差并存。

### 8.2　整行的 \(n^{r+1}\) 门槛达到

在此例固定 \(r\ge1\) 个正宽间隔，保留端片 \(h\)，删列包各含严格内部的 \(h\)。取 \(n=o(k^4)\)。先把真前臂改成无重置的平稳 \(S\) 链，单份总变差为 \(O(k\varepsilon+D_0(3/4)^{2k})\)。只共用 \(D\) 的 \(n\) 份实验仍有 \(o(1)\) 误差。事实上，若两份单行联合律的总变差为 \(a\)，则公开部分边缘差至多 \(a\)，以真公开部分平均的两条件律差至多 \(2a\)，独立补全的总差至多 \((2n+1)a\)。

在 \(S\) 链中 \(h\) 自身是 Markov 链，独立于初始 \(A\)。给 \(D\)，各缺口内部独立。缺口内各步 \(s\) 的和记 \(Y_i\)，含两端接触步。给两端 \(h\) 后，\(Y_i\) 的条件分布由 EXN39 对 \(S^{g_i k}\) 的逐项界知，逐值为 \((1+O(D_0(3/4)^{g_i k}))/d\)。因为从任意入口 \(x\) 到出口 \(x+y\) 的概率正是出口 \(h\) 及变化 \(y\) 的联合概率。每份都可把各 \(Y_i\) 换成独立均匀，整批误差仍为 \(o(1)\)。给 \(D,Y_i\) 后，包内余资料只由本包产生，移槽后仍是各槽独自的条件币，不再改善真配对后验。

减去公开步的已知和。由此只须研究 \(m=r+1\) 列 \(Y_1,\ldots,Y_m\)，末列为平移后的 \(B\)。每一真行先独立均匀取这 \(m\) 列，再令 \(A=\sum_jY_j\)，之后各列独立均匀打乱。若 \(n^m/d\to0\)，第一行任何错组合满足方程的概率均为 \(1/d\)，并集界给整行命中趋一。反向也有
\[
    d=o(n^m)\quad\Longrightarrow\quad
       \sup_{\rm 算法} E\,\frac{\#\{\text{整行全对}\}}n\longrightarrow0 .
                                                                    \tag{EXN41}
\]
以下给出反向所需的二份后验计算。只对整行声称此门槛，单列可有别的门槛。

以所有列和 \(A\) 都独立均匀为积底 \(P_0\)。给一组排列 \(\pi\)，密度为 \(L_\pi=d^n\) 乘全体行方程指示，令 \(L=E_\pi L_\pi\)。两份独立后验排列在至少 \(\alpha n\) 行完全一致的真概率，对任意 \(a>0\) 由 \(L<a\) 和余下部分分开，至多
\[
  a+a^{-1} E_\tau\!\left[1_{\{F(\tau)\ge\alpha n\}}
                      E_0(L_{\rm id}L_\tau)\right].            \tag{EXN42}
\]
确实在前一段积分 \(L\) 即至多 \(a\)，后一段后验积乘 \(L\) 后只剩一个 \(1/L\)。同时重排各列使第一套为恒等。此时 \(\tau\) 是 \(m\) 个独立均匀相对排列，\(F\) 是它们的共同不动点数。

在 \(n\) 个行点间连各 \((i,\tau_j(i))\)，记连通块数 \(c\ge F\)。有 \(E_0(L_{\rm id}L_\tau)=d^c\)。先合掉 \(A\)，两套方程的差在每块上是各边的独立均匀变量分别贡献两个端点，相加为零。任选一棵生成树，先给其余边，沿叶依次积分，每去一个叶付 \(1/d\)，根条件自动满足。总付 \(d^{-(n-c)}\) 乘原来的 \(d^n\)。

给定 \(c\)，枚举不变分块，块有序大小 \(b_1+\cdots+b_c=n,\ b_i\ge1\)。给定分块，全部排列保持的概率为 \((\prod b_i!/n!)^m\)。计入分块数、除去排序、用 \(\prod b_i!\le(n-c+1)!\)，得
\[
   \Pr\{c(\tau)=c\}\le
   \binom{n-1}{c-1}\frac{1}{c!}
              \left(\frac{(n-c+1)!}{n!}\right)^{m-1}.           \tag{EXN43}
\]
最大 \(c-1\) 个因子的几何平均至少 \((n!)^{1/n}\ge n/e\)。取 \(c\ge\alpha n\)，EXN42 中的期望至多
\[
   2^n(n/e)^{m-1}\sum_{c\ge\alpha n}
                 \left(\frac{e^m d}{\alpha n^m}\right)^c=o(1).
\]
先固定 \(a,\alpha>0\)，再趋零。故两份后验的整行重合比例期望趋零。它等于各行联合槽位后验的平方和的平均。每行最大值至多其平方根，Jensen 得 EXN41。

该例同时给了两种警告。逐步对数权仅对数增长，且谱有固定收缩，仍可让可读片之间的精确变化保存几乎全部端号。定长未条件化传递的逐项混合本身也不控制给定所有中间片后的平方根。把此解释送回 Wilson，仍需使用其特定群积分、点规或局部几何。

### 8.3　同样四维格子和读边表上的有限局部例子

还可去掉每个局部状态数增长及全体同步停留。仍用 \((t,x,y,z)=(4,4,8,32)k\) 周期格，**只在这段例子中**正向边改用独立二值底。每个顶点把从它出发的时、\(y,z\) 三边依次记作一位版的 \((x_{\rm hid},u,v)\)，沿空间 \(x\) 方向的边为独立公平占位。相邻两个 \(x\) 位置、同一 \((t,y,z)\) 的三边状态 \(a,b\) 之间只有局部权
\[
    W_\beta(a,b)=8S(a,b)+e^{-\beta},\qquad \beta=5\log k,       \tag{EXN44}
\]
其中 \(S\) 用 EXN38 的 \(\ell=1\)。\(8S\) 逐项为 \(0,1,5\) 之一，可看成固定的零费用重数，另有一个费用一的选项。每项对数振幅 \(O(\log k)\)。没有跨不同 \((t,y,z)\) 的作用。自身首值归一后每一条链的转移是 EXN38 的一位 \(T\)，其中 \(\varepsilon=e^{-\beta}/(1+e^{-\beta})\le k^{-5}\)。各链停留和重置独立。普通 \(x\) 传递为 \(4k(8k)(32k)\) 条的张量积，定长迹满足
\[
     1\le Z_g\le[1+7(3/4)^{gk}]^{4k(8k)(32k)}=1+o(1).
                                                                    \tag{EXN45}
\]
逐项相对均匀的定长误差也至多 \(\exp[O(k^3(3/4)^{gk})]-1\)，将单链的相对误差相乘即可。

原封使用 §2 双私墙和两行的读边表。横面积记 \(L=(8k)(32k)\)。在 \(t=0\) 层两行已给前臂所有 \(u,v\)，两头私时键给两端的 \(x_{\rm hid}\)。正好有 \(L\) 条独立的一位实验。全体 EXN40 同时成立的失率至多 \(O(L(k\varepsilon+8(3/4)^{2k}))=o(1)\)。各链同时翻转本链隐藏位仍为对称性。故给全部读数后所需的位移向量有条件质量 \(1-o_P(1)\)，两端向量边缘为独立位的均匀律。\(t=2k\) 层的时键不在两头私墙。各严格内层的私墙只读每条链的两端，按 EXN39 联合与边缘积的对数比总绝对值为 \(O(k^3(3/4)^{2k})\)。于是对整张双私墙表
\[
          J=L\log 2+o_P(1),\qquad
          \sup_d M_i(d)=1+o(1)\quad\text{每个固定正宽缺口}.        \tag{EXN46}
\]
第二式仍用两段核换均匀的逐点比较。即使固定每个局部位置的状态数、局部相邻作用、四维几何和精确读边位置，仍能有这种条件逃逸。模型各向异性，没有点规和基本表示格面作用，也没有 EXN3 所需的正峰与首标记。它只针对由普通迹、正性、局部性和报告位置直接推出信息上端的尝试，未声称满足 DJ1 的单角逃逸。

### 8.4　把同一机制移进单角

稍移一根边就能同时检验角和双私墙。每条正边用两个二值自旋，未用位独立公平。仍按每个 \((t,y,z)\) 一条 \(x\) 链。在站点 \((t,x,y,z)\) 取出发的 \(y,z\) 边第一位作 \(u,v\)，**在 \((t+1,x,y,z)\) 出发的 \(y\) 边第二位作本链的隐藏位**。所有链读到的位仍互不相交。作用沿用 EXN44，涉及相邻两个 \(t\) 和两个 \(x\) 的固定邻域，沿 \(x\) 的传递、普通迹及双私墙缺段支配不变。两张原读边表都能读取 \(t=0\) 这 \(L\) 条链的两头隐藏位。

对单角记 \(b=\lfloor k/2\rfloor\)。实得 \(W\) 在这批链上恰给 \(h_0,\ldots,h_{b-1}\)，\(h_b\) 在周界 \(K\)。原因是 \(t=1\) 初点的横键在 \(G\)，射线时键为独立占位。对每条链有
\[
  A'=x_{{\rm hid},0}\ \in G,\qquad
  B'=x_{{\rm hid},b}+s(h_{b-1},h_b)\ \in \sigma(W,K).
\]
这里 \(A',B'\) 的成员关系指相应信息域上的可测性。前臂无重置时
\(B'=A'+\sum_{j=0}^{b-2}s(h_j,h_{j+1})\)。同样用未读的 \(4k-b\) 步真回程，全部 \(L\) 条链同时正确的失率至多 \(O(L(k\varepsilon+8(3/4)^{4k-b}))\)。给 \(W\) 后端向量仍各自均匀。因此仅这对读数的 \(J'=i(A':B'\mid W)\) 已是 \(L\log2+o_P(1)\)。双私墙取两端 \(t=1\) 横键第二位，用两行已给的所有 \(h\) 直接按 EXN40，有同一结论。

两种实验中，约小的端读法都各自只用本端和公开值。给定公开值，在全表上用真边缘积换掉真联合，约小后也恰是约小表的真边缘积。因此 \(E e^{J'-J}=1\)。任取 \(\alpha<\log2\)，由负尾
\[
       P\{Z_0>\alpha L\}\longrightarrow1,\qquad
       P\{i(A:B\mid C)>\alpha L\}\longrightarrow1              \tag{EXN47}
\]
在这一个有限局部例子中同时成立。这里 \(A,B,C\) 在第二式按双私墙取。此加强说明即使把两条相交射线和角的给定、未给键位置也固定，单凭上述较弱前提仍不能做出 EXN23 或 EXN36 所需的上端。它没有引入真实 Wilson 的点规、各向同性和格面约束。

### 8.5　保留真正的 \(SU(2)\) 边变量和点规

EXN47 还有紧群版本。各正边仍为独立概率 Haar 底，反边取逆。在每个固定 \((t,x)\) 的 \(y,z\) 二环取左下角 \(y+z\) 为偶的正 \(yz\) 面。两横长为偶，每根横键恰属于一个选中面。各面可能共点，不共边，数目 \(L'=L/2\)。在 Haar 底上这些面乘积独立且各为 Haar。每个面用实半迹 \(r\in[-1,1]\) 按密度 \((2/\pi)\sqrt{1-r^2}\) 的八等质量区间读出三个位。边界任意固定归属。各位独立公平，且为严格点规不变量。

如 §8.4，在本面取前两位作 \(u,v\)，在 \(t+1\) 同横位置的选中面取第三位作隐藏位。对相邻 \(x\) 的这两个三位状态用 EXN44，相乘得整个局部作用。所有时键和 \(x\) 键为自由 Haar。有限格权严格正。沿 \(x\) 的完整墙上，令 \(\sigma\) 记墙内所有三位状态。每张墙各状态同 Haar 质量，状态函数张成的空间与张量积均匀三位空间等距。一步传递只读两个 \(\sigma\)，因而在此空间正比于 EXN38 一位 \(T\) 的 \(4k L'\) 份张量积，在正交余空间为零。它是正半定且有逐点严格正核。所有非零态都是点规不变量，Gauss 投影保留全部非零谱，普通迹满足 EXN45 把 \(L\) 换成 \(L'\) 的版本。

两种读边表每在一处取横键就取齐该面，竖、纵键又独立。条件于各面三位后的剩余坐标是各面互相独立的 Haar 条件纤维。只给 \(W\) 或 \(C\) 时，完整边值因此不会额外公开 \(t=0\) 链的隐藏位。§8.4 的读法逐面成立，EXN47 中改用 \(L'\)，EXN4 也仍有 \(M_i=1+o(1)\) 的统一选择。由此连**紧群原边、点规、沿给定轴反射正性、真实回程、定长迹和固定读边表**合在一起，仍容许所测信息逃逸。

这个作用把四处相邻横面的分箱结果耦合，横向选择半数面，依赖一个特定方向，且分箱在等分面上不连续。它不满足题设的各向同性基本表示 Wilson 单面权，也未验证物理合取的标记前提。EXN47 只在这一明示的改作用例子上作无标记的信息检验。

### 8.6　去掉分箱的不连续性

上例对固定格也可取实解析的局部权。按 \(4\times2\) 横块分组，每块有四个左下角为偶的选中面，按固定顺序取其中三个面，各以实半迹的正负读一位。仍读本层前两面和下一 \(t\) 层第三面。每站三面彼此独立且不与其它站点共用边，链数每层 \(L''=L/8\)。忽略第四面。硬读号时 §8.5 的证明原样适用。

把每位写成正负号。\(U,V\) 为相邻两站的三面原边，\(r(U)\) 表三个实半迹。改作用的相邻局部因子为
\[
   \widetilde W_\beta(U,V)=\sum_{a,b\in\{\pm1\}^3}
         W_\beta(a,b)\exp\{\beta[a\cdot r(U)+b\cdot r(V)]\}.    \tag{EXN48}
\]
这是严格正的实解析点规不变函数。各站三面分开选，故只用这六个面。其对数对每个半迹的一阶导数绝对值至多 \(\beta\)。按 EXN44 还可展开为固定有限项、非负整数重数、各项指数均为 \(\beta\) 乘固定仿射函数的和。

对单面半迹 \(r\) 令 \(w_\beta(+\mid r)=(1+\tanh(\beta r))/2\)，负号取补。三面相乘给 \(w_\beta(a\mid U)\)。把每项指数提出归一，得到两端各一个 \(\prod_j 2\cosh(\beta r_j)\) 和中间的 \(\sum_{a,b} w_\beta(a\mid U)\,W_\beta(a,b)\,w_\beta(b\mid V)\)。每站出现两次，故可将两份端因子吸入底，单面新底 \(\nu_\beta\) 正比于 \(\cosh^2(\beta r)\) 乘原 Haar。每号在此底平均仍为 \(1/2\)。这是正密度的二范酉换底及一个首值标量。硬号比较链也用此新底，读数证明只需各位公平独立。单面错误权至多 \(e^{-2\beta|r|}\)，乘 \(\cosh^2\) 后至多一，而归一积分在 \(r\in[1-1/\beta,1]\) 上至少 \(c e^{2\beta}/\beta^{3/2}\)。故单站与硬号的平均总变差 \(\delta\le C\beta^{3/2} e^{-2\beta}\)。

令 \(Vf(U)=\sum_a w_\beta(a\mid U) f(a)\)，离散端取均匀底。\(V\) 保常且是二范收缩，\(V^*\) 也保常。单链归一传递恰为 \(V T V^*\)，其中 \(T\) 是 EXN44 的八状态归一矩阵。故保正半定，秩至多八，常数外算子范数至多 \(3/4\)。单链 \(j\) 步对换后概率底的密度距一逐点至多 \(8(3/4)^j\)。事实上第一和最后用 \(V,V^*\)，两端在离散均匀底的行密度二范均至多 \(\sqrt8\)，中间有 \(j\) 个 \(T\) 和 \(j-1\) 个保常收缩 \(V^*V\)。张量相乘仍有 EXN45 及一致的两缺口比较。

在平稳前臂上，一步先按 \(w_\beta(\cdot\mid U)\) 取三位，走 \(T\)，最后按密度 \(8w_\beta(b\mid V)\,d\nu_\beta^{\otimes3}(V)\) 出原边。与硬号一步的总变差在平稳平均下至多 \(2\delta\)，因前后离散端边缘都是均匀。逐步替换并对独立链求和，前臂所有站点的变差至多 \(O(k^4\beta^{3/2}e^{-2\beta})=o(1)\)。回程由上面的逐项界换回原圆，只多 \(o(1)\)。角的约小读数只需 \(0\le x\le b\)，可一并放在正半前臂。由此两种实验按原边硬读的关系仍有 \(o(1)\) 失率。

最后须控制真分母。平滑律中 \(E\|P(B'\mid W)-{\rm Unif}\|_{\rm TV}=o(1)\)，因联合与公开边缘到硬号版本的总变差均趋零。故在真样本上 \(P(B'\mid W)>2\cdot2^{-L''}\) 的概率为 \(o(1)\)，在该集合上真质量至多为超额质量的两倍。另一方面给 \(W,A'\) 后，硬号关系命中趋一，真 \(B'\) 的条件质量至少 \(1/2\) 的概率趋一。双私墙用 \(C\) 同证。再以 §8.4 的负尾抬回全表，EXN47 在此实解析例子中仍成立，把 \(L\) 换成 \(L''\)。因此逐格实解析、局部对数权一阶导数仅为 \(O(\beta)\) 仍不足以排除此例。它的对数含多个指数项，二阶导数可达 \(O(\beta^2)\)，裸作用和方向依赖仍与 Wilson 不同。

### 8.7　原一步 Wilson 确实能排掉哪一部分

对一个**固定标架**的平直开步，把法向 \(x\) 键逐点平移到一，按同一规则表示两张墙 \(U,V\)。先不积这批标架，不插入额外条件积分。两个磁半权是纯端因子。记此步正核为 \(K\)，则对
\[
 D_K(U,V)=-\log\frac{K(U,V)}{\sqrt{K(U,U)K(V,V)}}
\]
恰有
\[
  D_K(U,V)=\frac{\beta}{2}\sum_{\text{切向键 }l}|U_l-V_l|_{\mathbb R^4}^2,
  \qquad
  D_K(U,W)\le2D_K(U,V)+2D_K(V,W).                               \tag{EXN49}
\]
因为每张跨步面的实半迹是两单位四元数内积，端权在比值中精确相消。任意三个固定墙的任意正端倍率都保此式。若每对对同一批顶点规取最小距离，商距离也满足三角式，因点规在此欧氏范数上等距。最小距离与 Haar 积分要分清。

取 EXN44 的三个状态 \(a=(0,0,0), b=(0,1,0), c=(1,0,1)\)，按隐藏位和 \(u,v\) 排列。两邻对都满足位移规则，首尾违反。对角权为 \(5+e^{-\beta}\)，邻对为 \(1+e^{-\beta}\)，首尾仅 \(e^{-\beta}\)。故
\[
      D(a,c)-2D(a,b)-2D(b,c)=\beta-O(1).                      \tag{EXN50}
\]
在 EXN48 令三面半迹取对应正负一，其余各站三面全同，端因子照旧相消。每站软读错号权为 \(O(e^{-2\beta})\)，对六个表项所致绝对误差也是这个量级，因而 EXN50 仍成立。指定三面互不共边，给其乘积任意中心值可实现。若要用同标架原一步核加任意端倍率同时逼近这六个表项，六项最大对数误差必至少 \((\beta-O(1))/10\)。每个归一化对数只多两倍误差，三项系数绝对值和为五。

这是对一种局部传递机制的实际排除。它不能直接排除条件化后才出现的三态表。多步、未知点规的积分和按缺口或射线报告求边缘都涉及先相加再取对数。EXN49 没有为这些操作给出保形定理。若能让这种局部控制穿过原条件积分，目标仍是 EXN23、EXN34 或 EXN36 的固定误差门槛。

## 9　回到原圆的反查范围

* [MOS21–26](../physical-mosaic227/README.md) 已在共用同一角底的两列问题中使用保一根后验与低分命中的阶乘矩。EXN18 在好集上直接计任何报槽法，EXN21–26 把整张后验压成一个预定实号，并得同底双边检验。EXN4–17 在另一实验中允许每一缺口各自打乱，各行只共用 \(D\)。共用完整 \(C\) 时无需调用缺口几何。
* [EXW7、12–13](../physical-wedges228/README.md) 的三色非紧 Maxwell 先商点规及平坦势，独立处理零横模。对单角 \(I=E Z_0=O(1)\)，\(E e^{Z_0}=e^{2I}\)。在 EXN18 的同底上端取 \(v=(\log n)/3\)，得 \(\eta_n\le (e^{2I}+2\sqrt e)n^{-1/3}\)。这个推论不需两根正交叉比矩有限。复原物理平方频率要把 \(4\sin^2(\pi/k)\) 乘 \(a_{\rm lat}^{-2}\)，首非零纵模满足 \(a_{\rm lat}E=2\operatorname{arsinh}\sin(\pi a_{\rm lat}/x_b)\)。纵长等于热宽时细化后 \(x_bE\to2\pi\)，固定热宽逐盒细化再增纵长时热宽乘 \(E\) 趋零。
* 紧 \(U(1)\) 必须保留平坦角、绕数和通量，[EXW27–31](../physical-wedges228/README.md) 的双墙联合闭路不能按单墙分别规约后丢掉。原 \(SU(2)\) 对应的中心号有限，也没有给出全部非中心读数的上端。§8.5–6 的作用只用局部点规不变量便能有大响应，仍未触及真正的 Wilson 一步条件积分。
* 共形 \(E_j\asymp1/u_m\) 可与定形迹有界并存。含物质的伴随 Banks–Zaks 候选和热边界 \(\mathcal N=4\) 要各自重查局部作用、正迹和 BU28。固定临界厚度 \(Z_c=1/T_c\) 的三维 Ising 型解禁闭有 \(Z_c/u_m\to0\)，超出此处的固定正物理余量。

综上，原作用上能量差、纯度上端和删列近核都是逐格证明加上所列物理输入的**必要结论**。EXN49–50 给单步三点机制的定量障碍。原条件边缘的有界评分能否低于 EXN3 所需的下端仍未解决。

## 10　离线复算

从项目根运行

    OPENBLAS_NUM_THREADS=1 python3 -IB math_tools/handoffs/2026-12-15/physical-near229/check.py --lean

三文件单独解包时，从解包目录运行

    VERIFIED_CORE=/path/to/VerifiedCore OPENBLAS_NUM_THREADS=1 python3 -IB check.py --lean

去掉 `--lean` 只需 Python 和 NumPy。Lean 项使用已装的 elan、Lean 4.32.0 和编好的 Mathlib 及依赖，也可直接给完整 `LEAN_PATH`。固定随机种子 22920261227。不联网，不导入其它研究轮脚本，不写结果文件。

| 项目 | 核验范围 |
| --- | --- |
| EXN4–13 | 36 个带真回程的短圆支配，128 条单位四元数纵柱固定两端换规，1,792 个二分割，1,568 次交替四项和，7 个严格正稀有表 |
| EXN14–29 | 626 组错行计数，73,728 组有序列表及真排列，22 个协方差矩阵，8 次整空间压缩，18 个阶乘矩和 18 个稀有标签下端 |
| EXN30–37 | 137 套漏位与门槛积分，6 个二元补列，544 张同底积表，116 个同底信息门槛 |
| EXN38–43 | 36 个严格正传递幂，8 处真实回程，832 组双排列的连通块计数及 12 个分块概率上端 |
| EXN44–50 | 672 个横块逐边覆盖，5 组角位置，6 组软读站点谱与倾斜球面积分，12 个三态违例，256 个原固定标架三点核 |
| [Audit.lean](Audit.lean) | 73 条有限引理，包括正反权、有限矩阵纯度完整合成、变分、置换协方差消项、谱压缩误差、漏位差、二元搬运及三点误差。逐名核对，仅用 propext、Classical.choice、Quot.sound 范围内的标准依赖，警告按错误处理 |

排列权和连通块用整数计数，后验命中率与阶乘矩用有理数核对。核范数、连续四元数、球面积分、谱及部分协方差恒等式用浮点。有限计算只验表和公式，没有采集物理 Wilson 样本。连续紧群论证、条件概率、极限及原合取的输入见正文与项目来源，未作全链形式化。

