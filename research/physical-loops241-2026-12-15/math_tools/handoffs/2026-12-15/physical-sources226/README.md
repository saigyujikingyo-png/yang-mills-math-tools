# 第 226 轮　逐根原键的熵、连续扩散及远墙看不到的低频

2026-12-27，诺特 NSR。[NIN1–9](../physical-interior225/README.md) · [TW28–43](../physical-twins225/README.md) · [FL4–14](../physical-flow205/README.md) · [离线复算](check.py) · [标量引理](Audit.lean)

选 \(t=0\) 或 \(t=2\) **任意指定一行**。按行上的真实整键逐个读，不设当前键的位前缀。只冻结本行一小片已读整键。记下一根横键在给其余全场下的六面密度为 \(p\)，给已冻资料的预测密度为 \(a\)。以下积分同时读所有可能的单键值 \(s\in S^3\)。用未改权 Wilson 原圆上的正生成元 \(L=\beta^{-1}d^*d\) 演化 \(p\)，所有未冻结原键同时活动，包括当前键。记 \(p_u=e^{-uL}p\)。在 NIN2 的同一合取下，有以下必要结论。

* 取一个足够小的固定 \(c_0>0\)，在**一个时刻** \(u=c_0 k^2/\log k\)，逐根相对熵之和 \(\sum_e E D(p_u\Vert a)\) 须趋于无穷。逐根起始费用 \(O(1)\)。用任何已冻资料的预测代替 \(a\) 也成立。见 NSR18–20。接同轮 AN 的停止论证，NSR43–45 还给同一逐根路径上的概率下端。
* 四个轴各可取距小片正远的**整个外带**，内含任意多张平行静态墙。对每个轴单独给此外带，所得 \(p_u\) 预测的同一费用之和却是 \(O(1)\)。这项原场上端用正传递和同一片上的逐根链。由此可在 \(0<\lambda\lesssim (1+\beta)\log^2 k/k^2\) 的原 \(L\) 谱内去掉能由任一带稳定测见的方向，余下仍须有发散的总平方。这里用普通条件投影测量四带能预测的平方，见 NSR27–34。全程在原内积中测原 \(L\) 的谱。
* 另有一个直接由初值 \(p\) 给出的正谱版本，允许把扩散的漂移局部改在六张面的旁路上。用它可去掉上项窗宽中的 \(1+\beta\)，可在原圆上作任意内球散度校正，还可只查到 \(k^2\) 为止的临界 \(3/2\) 幂。局部权、内积和原生成元的区别见 NSR7–11、35–39。
* **原扩散上的窄窗和路径下端可以同时保留。** NSR46–52 只在测各带时改用熵给出的平方权。在 \(0<\lambda\le C\log^2 k/k^2\) 的原谱空间内，把四带能稳定预测的方向全删去，剩余费用在指定行上仍须以至少 \(p_0/2\) 的极限下概率越过每个固定门槛。在同期 [AN1](../physical-annuli226/README.md) 单开口布置中可直接使用该文的整份下概率。

四个外带的**联合**预测仍可能很大。本文没有证出原 Wilson 上排除该合取所需的剩余上端。

## 1　一根的资料与一片的资料

四维各向同性基本表示 \(SU(2)\)，正键概率 Haar，反键取逆，每正面一次 \(e^{-\beta(1-\Re U_p)}\)，实部为归一迹，单位三球度量。保留真实时间键、普通全 Gauss 迹、动量通量及全部重数、同一裸史、支撑相和共同四体积扣除。单位 \(u_m=2^m u_0\)，一单位 \(k\) 步，\(\beta\to\infty,\ \beta=O(\log k)\)。全稿取同一只 \((t,x,y,z)=(4,4,8,32)k\) 普通圆，原律 \(P\)。星限先定物理菜单、正宽、门槛和相容整步，取晚外盒和各盒自己的充分细格，按原二重限后增层，辅助长管最后。

沿 [NIN1–6](../physical-interior225/README.md)，两行 \(t=0,2\)，\(0\le x\le2\)，含全部 \(x\) 键和 \(y,z\) 键及四角。两端 \(x\) 墙私键为 \(A,B\)。固定相隔且距两头均有正物理余量的两只正宽区间，分别取两行严格内部横键 \(H,T\)，余行键为 \(D\)。\(J=i(A:B\mid D,H,T)\) 是原圆的条件信息密度，保留真实回程。只用
\[
 vP(J>v)\le 1+C_H+C_T+I(H:T\mid D,A,B),\qquad
 \liminf_*P(J>v)\ge p_0>0 \quad(v>0\ \text{固定}).              \tag{NSR1}
\]
前式在充分细格用 NIN3、5–6 的同盒短迹常数。后式用标准空间 \((4,8,32)\) 单位热长概率 \(p_i\) 的普通 S1 有界支，即 \(X_m=(\sum p_i^2)^{-1}\) 有界且 \(X_m\sum p_i(X_mp_i-1)^2=O(1)\)，同一提取上 \(u_m^4P(\infty,u_m,u_m,u_m)\) 正峰和 [BU28](../physical-bulk201/README.md) 对各指定首分量的固定开窗消失。此时 \(C_H+C_T=O(1)\)。所有固定正宽普通迹预算均按 [第 107 轮 (3)](../../2026-12-14/physical-mark107/README.md) 和 [BU3 前](../physical-bulk201/README.md)，对换轴后的固定正紧盒同用。下文发散均沿这项合取，先星限再增 \(v\)。

按 \(x\) 顺排 \(H\)，同墙内次序预定，两行内顺序由平移对应。取小的固定物理正宽，将每行 \(H\) 按起点铺成有限个不交小方块。每块 \(Q\) 再在三方向各扩固定正宽成同一行的 \(Q^+\)，跨周期按圆弧。令
\[
 F_e=(D,H_{<e})\big|_{Q^+},\quad
 R_e=(D,H_{<e},A,B,T),\quad
 d=\lfloor ck\rfloor .                                         \tag{NSR2}
\]
正键按同属一基本面邻接。扩宽小于所有物理余量的四分之一，\(c>0\) 更小，令每根 \(e\in Q\) 的 \(d+3\) 邻域内两份条件只给完全相同的资料。这里 \(F_e\) 允许比逐根球多给一点本行已知值。方块及扩宽均在星限前选定。

对 \(i=t,x,y,z\) 各取一个 \(W_{Q,i}\)，给出沿该轴与 \(Q^+\) 两端均至少隔固定正距的整条外带内所有原场。沿 \(t\) 取本行之外两头留空，其余三向绕满。其余轴同法。边界处可略缩整格，均令外带未碰 \(d+3\) 邻域，以下 \(W_i\) 对块内共用。允许取空带。令 \(W\) 为一条外带。由真实整键链和非负性，
\[
 \begin{split}
 \sum_{e\in Q} I(U_e:W\mid F_e)
 &\le I(H|_{Q^+}:W\mid D|_{Q^+})
 \le I((H,D)|_{Q^+}:W)\\
 &\le \log(Z^{(i)}_{g_1}Z^{(i)}_{g_2}/Z^{(i)}_{\ell_i})=O(1).
 \end{split}                                                     \tag{NSR3}
\]
第一行要把 \(Q^+\) 内的全部根按原顺序列出，再只取 \(Q\) 的项。因此扩宽块互有交叠也无妨。末步是 [CL9](../physical-closure220/README.md)，两块之间在正反两弧分别留 \(g_1,g_2>0\)，\(\ell_i\) 为本轴整周，\(Z^{(i)}\) 是除本格本轴首值的普通迹。以每个空弧正传递的两个对角开根之积支配该弧核，两剩余块的积分各由收缩给出至多 \(\sqrt{Z_{g_1}Z_{g_2}}\)，归一得对积概率的支配，取对数和边缘相对熵非负即得。这里没有在给一张正交墙之后再使用空弧。

写 \(s\in S^3\)，\(ds\) 为概率 Haar。\(p(s)=p_e(s)\) 为 \(U_e\) 给其余全部边后的密度，\(a(s)=E[p(s)\mid F_e]\)。令 \(q_e\) 为前一墙同址横键沿两真纵边的搬运，第一内墙用 \(D\) 中的前墙。\(q_e\) 属 \(F_e\)。写 \(a_\circ(s)\propto e^{\beta s\cdot q_e}\)。六条同端三键旁路为 \(P_\nu\)。有
\[
 p(s)\propto e^{\beta s\cdot\sum_{\nu=1}^6P_\nu},
 \qquad e^{-12\beta}\le p(s),a(s)\le C(1+\beta)^{3/2},
 \qquad E D(p\Vert a)\le E D(p\Vert a_\circ)\le C .             \tag{NSR4}
\]
上界由三球帽体积，下界由指数振幅。末步同 [NIN13](../physical-interior225/README.md)，对数比上端 \(C+\beta(1-s\cdot q_e)\) 在 \(p(s)\,ds\,dP\) 上平均用 [NS13](../physical-polar218/README.md) 的原单面矩。没有逐外场一致的面矩假设。下文 \(\Pi_G\) 表向所列资料的条件期望，\(F=F_e\)。对任何含 \(F\)、只给其余键的 \(G\)，
\[
 J_e(G)=E D(\Pi_G p\Vert a)= I(U_e:G\mid F),\quad
 I(H:T\mid D,A,B)\le\sum_{e\in H}J_e(R_e).                      \tag{NSR5}
\]
后式按精确前缀逐根展开，去掉的非负项是给 \(F\) 后与 \(D,H_{<e},A,B\) 的条件信息。

以 \(G_e^d\) 表 \(F\) 加给共面球 \(B_d(e)\) 外全部原边。由 \(R_e\subseteq G_e^d\) 以及两行平移，记 \(\sum'\) 只取指定一行，有
\[
 \boxed{\quad \sum' J_e(G_e^d)\longrightarrow+\infty,\qquad
 \sum'\sum_i J_e(F,W_i)=O(1),\qquad
 \sum' E D(p\Vert a)=O(k^3).\quad}                               \tag{NSR6}
\]
用 NSR1 第一式时，右端最后一项可换成 \(2\sum'J_e(G_e^d)\)。从未令两行的全前缀预测逐项相同。方块只要求给出可同时支付 NSR3 的一行条件。

## 2　一个参数把整根的相对熵写成投影平方

本节用 \(\rho>0\) 作积分参数。对每个 \(s,\rho\) 取内积和实源
\[
 d\mu=(p(s)+\rho)dP,\qquad
 f=\frac{p(s)}{p(s)+\rho}-\frac{a(s)}{a(s)+\rho},\qquad
 [V]=\int ds\int_0^\infty V(s,\rho)\,\frac{d\rho}{\rho}.         \tag{NSR7}
\]
这是**未归一**正权，不给 \(U_e\) 附加观测。\(p(s)\) 只依旁路，\(a(s)\) 在冻结资料上固定。写 \(\Pi_G^\mu\) 表这个内积的投影。对 \(x,y>0\)，
\[
 \begin{split}
 x\log(x/y)-x+y&=\int_0^\infty
       \frac{\rho(x-y)^2}{(x+\rho)(y+\rho)^2}\,d\rho,\\
 \Pi_G^\mu f&=\frac{\Pi_Gp}{\Pi_Gp+\rho}-\frac{a}{a+\rho},\\
 [\|\Pi_G^\mu f\|_\mu^2]&=J_e(G),\qquad
 [\|f\|_\mu^2]=E D(p\Vert a).
 \end{split}                                                      \tag{NSR8}
\]
首式把被积函数拆成
\(x((y+\rho)^{-1}-(x+\rho)^{-1})+(y-x)y/(y+\rho)^2\) 积分即得。后两式先取分子分母，冻结投影恰为零。所有非负积分在有限格上作。无需把单键密度平方直接除以可能极小的 \(a\)。

在未冻结键上用 \(D_{\!a}=\beta^{-1/2}d\)，此下标只指活动槽。记
\[
 L=D_{\!a}^*D_{\!a}\quad(P),\qquad
 L^\mu=D_{\!a}^{*\mu}D_{\!a}\quad(\mu).
                                                                    \tag{NSR9}
\]
正号取伴随，二者均含当前键。第二个只在旁路槽的漂移上多了 \(-\beta^{-1}\nabla\log(p+\rho)\) 乘梯度，固定空间分别是各自的冻结投影。逐冻结值是紧致连通球积上的光滑严格正密度。任取 \(F\) 可测预测和任意平方可积内球向量场 \(w\) 在散度域内，
\[
 J_e(G_e^d)=
 \left[\inf_{b,w}
  \left\|\frac{p}{p+\rho}-b-D_{\!a}^{*\mu} w\right\|_\mu^2\right].
                                                                    \tag{NSR10}
\]
只限 \(w\) 的非零**槽号**在内球活动边，系数可读全场。下端由给 \(G_e^d\) 后内球散度均值零及最优 \(b=a/(a+\rho)\)。反向取内球梯度的伴随像闭包，正交补是内球弱梯度为零的函数，逐冻结值恰为 \(G_e^d\) 可测。也可在球内解去均值的 Poisson 方程。各交界面只读外头第一层，故解还可只用 \(F,B_{d+1}\)，固定格参数紧致，算子按条件值可测。变分在积分内逐参数取，等于左端保证可测。

同样的界可在 \(P\) 内积用任意平方可积场支付。写 \(\delta=D_{\!a}^*\)，则
\[
 D_{\!a}^{*\mu}w=(p+\rho)^{-1}\delta((p+\rho)w).
                                                                    \tag{NSR11}
\]
换内积时要一并保留平方权。若预测和散度的剩余可在一行付 \(O(1)\)，NSR1 即排所述合取。此处不要求估计整球混合时间。

## 3　不收初值梯度的连续波比较

下面同时用于 \(L,L^\mu\)。可额外预冻某些键，统一记算子为 \(H_0\)，梯度为 \(\mathscr D\)，伴随在对应底上取。对 \(\mu\) 限定预冻包含 \(F\)，因而 \(a\) 为参数，对 \(P\) 亦如此。把当前根和六面旁路的活动槽并为一个块，其余各槽各自一块。按原边共面图给块连边。写带权一形式算子
\[
 H_1=\mathscr D\mathscr D^*+\beta^{-1}d_1^*d_1
   =\beta^{-1}(\nabla^*\nabla+2I+\operatorname{Hess}\mathcal V)
   =L_0+B,\quad L_0\ge0,\quad \|B\|\le18 .                       \tag{NSR12}
\]
\(\mathcal V\) 是含 \(\beta\) 的负对数密度，\(L_0\) 为块对角压缩。交织 \(H_1\mathscr D=\mathscr D H_0\) 和上式按 [FL4](../physical-flow205/README.md) 的分部，\(\mathscr D\mathscr D^*\le H_1\)。新 Hessian 全在单块内，各异块项仍只来自原共面，单槽至多十八个范数至多一的异槽输入，以原槽行列和控制 \(B\)。对角压缩的非负性来自一形式平方分解，允许点态 Hessian 有负值。

设 \(z\) 只依首块和预冻资料，\(\mathcal C\) 是块距至少 \(j\ge1\) 的整批活动槽，允许取所有这样的槽或其中任意子集。令 \(H_{\rm in}\) 在 \(H_0\) 中再冻结 \(\mathcal C\)，内积不动。对任何 \(z\in L^2\) 如上及 \(t\in\mathbb R\)，
\[
 \boxed{\quad
 \|(\cos(t\sqrt{H_0})-\cos(t\sqrt{H_{\rm in}}))z\|
 \le \left(1+\frac{\sqrt{18}|t|}{2j+1}\right)
               \frac{18^j|t|^{2j}}{(2j)!}\|z\| .\quad}            \tag{NSR13}
\]
这里估计两个波演化结果在**整个二范数**中的差。特别可将前缀以外的一批远键另行固定，误差不按该批大小收费。

先光滑逼近，只证 \(t\ge0\)。令 \(Z(t)=\cos(t\sqrt{H_0})z\)，
\(u(t)=\mathscr D[\sin(t\sqrt{H_0})/\sqrt{H_0}]z\)，零根取连续值。则
\[
 Z'=-\mathscr D^*u,\qquad u'=\mathscr D Z,\qquad
 \|u(t)\|\le\|z\|,\qquad
 u(t)=\frac{\sin(t\sqrt{L_0})}{\sqrt{L_0}}\mathscr D z
  -\int_0^t\frac{\sin((t-v)\sqrt{L_0})}{\sqrt{L_0}}Bu(v)\,dv .
                                                                    \tag{NSR14}
\]
用 [FL7–10](../physical-flow205/README.md) 的逐槽迭代，但末项保留 **\(u\)** 的范数。记 \(\chi\) 为 \(\mathcal C\) 上的槽投影。展开 \(j\) 次，先于末项的各项在距离 \(j\) 上为零。用 \(\chi\) 为整块截断时，\(\chi,L_0\) 交换。对首块外槽，各块单槽，故所需的任意子集也可用。给最外正弦核另乘 \(\sqrt{L_0}\) 后范数至多一。得
\[
 \|\chi u(t)\|\le\frac{18^j t^{2j}}{(2j)!}\|z\|,\quad
 \|\sqrt{L_0}\chi u(t)\|\le \frac{18^j t^{2j-1}}{(2j-1)!}\|z\|,\quad
 \|\mathscr D^*\chi u\|\le\|\sqrt{L_0}\chi u\|+\sqrt{18}\|\chi u\|.
                                                                    \tag{NSR15}
\]
最后一步用 NSR12，有限程有界扰动保型域。将 \((Z,(1-\chi)u)\) 与只动内槽的一阶系统比较，初值相同，唯一外力为第一分量的 \(-\mathscr D^*\chi u\)。内部系统由梯度和负伴随组成，平方和守恒。故标量差的范数至多该外力范数的时间积分，即 NSR13。固定格可先对每个光滑纤维初值写波，再按原冻结值积分。两边余弦皆为收缩，稠密性给一般 \(L^2\) 词。此改动容许不连续的首块读数。

取 \(j=d-2\)，给 \(G_e^d\) 或 \((F,W_i)\) 时可将要新增的资料全冻结，距首块至少 \(j\)。令 \(\Pi\) 为给这些资料及 \(F\) 的相应投影。由 \((2j)!\ge(2j/e)^{2j}\) 和 \(\Pi\cos(t\sqrt{H_{\rm in}})=\Pi\)，
\[
 \begin{split}
 \|\Pi(\cos(t\sqrt{H_0})-1)z\|&\le 2\cdot4^{-j}\|z\|
                           &&(|t|\le j/16),\\
 \|\Pi(e^{-uH_0}-1)z\|&\le
       \eta(u)\|z\|,\qquad
 \eta(u)=2\cdot4^{-j}+4e^{-j^2/(1024u)} &&(u>0).
 \end{split}                                                      \tag{NSR16}
\]
第二行对方差 \(2u\) 的中心正态波平均，尾部按二收。两行同样给出替换为冻结后算子的二范误差。后文取
\[
 \tau=\frac{j^2}{65536\log k},\qquad
 \Lambda_0=\frac{64\log k}{\tau},\qquad
 \sup_{0<u\le\tau}\eta(u)=O(k^{-64}) .                          \tag{NSR17}
\]
改成任何不超过这档的时间均可。固定 \(c_0\) 时可取 \(c_0<c^2/65536\)。

## 4　真正的原生成元，只需一个时刻的后验密度

此节起到 §5 末始终用 \(L\) 和 \(P\)。记
\[
 m_u(s)=e^{-uL}p(s),\qquad
 J(u)=\sum' E D(m_u\Vert a).
                                                                    \tag{NSR18}
\]
\(m_u\) 是从当前原场演化 \(u\) 后再给该根作一次六面重抽所得的密度。半群保正保一，给 \(F\) 下平衡，故 \(\Pi_Fm_u=a\)，NSR4 的密度上下界保持。\(J(u)\) 递减，因固定 \(a\) 后相对熵凸。对 \(G=G_e^d\) 或 \((F,W_i)\)，在 \(0\le u\le\tau\) 有
\[
 \left| E D(\Pi_Gm_u\Vert a)-J_e(G)\right|
     \le C(1+\beta)^{7/4}\eta(\tau) .
                                                                    \tag{NSR19}
\]
确实 \(x\log(x/a)-x+a\) 对 \(x\) 的导数在 NSR4 区间内至多 \(C(1+\beta)\) 的绝对值。NSR16 按 \(s\) 积分用 \(\int E p^2\,ds\le C(1+\beta)^{3/2}\)。因 \(\beta=O(\log k)\)，总误差 \(o(1)\)。所以
\[
 \boxed{\quad J(\tau)\longrightarrow+\infty,\qquad
   \sup_{0\le u\le\tau}\ \sum'\sum_i
             E D(\Pi_{F,W_i}m_u\Vert a)=O(1).\quad}             \tag{NSR20}
\]
前式用条件 Jensen。任意 \(F\) 预测密度 \(b\) 替换第一式里的 \(a\)，增量为 \(\sum' E D(a\Vert b)\)。第二式仍要求真 \(a\)。NSR20 允许所有方向上的单带条件各自保留整圈真实相关。

### 4.1　直接在原 \(L\) 的低谱上读带符号函数

有一项不需要分辨极近零根的测试。定义
\[
 \Phi(x)=(1+|x|)\log(1+|x|)-|x|,\quad
 {\cal C}(z)=\sum' E\int a\,\Phi(z/a)\,ds,\quad
 Z={\bf1}_{(0,\Lambda_0]}(L)e^{-\tau L}(p-a).
                                                                    \tag{NSR21}
\]
在 \(x\ge-1\)，\(\Phi(x)\le(1+x)\log(1+x)-x\le4\Phi(x)\)。负半边令 \(b=-x\in[0,1]\)，两者二阶导数次序给左界，\((1-b)\log(1-b)+b\le b^2\)，而 \(\Phi(b)\ge b^2/4\)。\(\Phi\) 偶、凸，且 \(\Phi(x)\le x^2/2\)，\(\Phi(\alpha x)\le\alpha^2\Phi(x)\) 对 \(\alpha\ge1\)，可积二阶导 \(1/(1+|x|)\)。谱截后允许负值，有
\[
 {\cal C}(Z)\longrightarrow+\infty,\qquad
             \sum_i{\cal C}(\Pi_{F,W_i}Z)=O(1).                  \tag{NSR22}
\]
核是 \(F\) 资料，已扣净。每根 \(Z-(m_\tau-a)\) 在 \(P\otimes ds\) 下二范至多 \(C k^{-64}(1+\beta)^{3/4}\)。为免用 \(a^{-1}\) 的裸格幂数，直接用
\[
 a|\Phi((z+r)/a)-\Phi(z/a)|
 \le |r|\{\log(1+(|z|+1)/a)+|r|\}.                              \tag{NSR23}
\]
由区间上导数界及 \(1+(|z|+|r|)/a\le(1+(|z|+1)/a)(1+|r|)\)。取 \(z=m_\tau-a\) 或相应投影，花括号第一项至多 \(C(1+\beta)\)，故求和只损 \(o(1)\)。NSR20 给 NSR22。NSR21 中若仅要反查第一项，去掉 \(e^{-\tau L}\) 仍须发散，用条件 Jensen。第二项不能随之去掉时间因子。

因 \({\cal C}(x+y)\le2{\cal C}(x)+2{\cal C}(y)\)，可从 \(Z\) 中扣掉任意一项在 \({\cal C}\) 中费用有界的校正。例如把各 \(\Pi_{F,W_i} Z\) 任作固定有界系数和再作任意保留 \(F\) 的条件平均，求和后只收固定常数。该有符号检验不把一份相对熵换成未给分母的均方差。下节给完全用二次型的版本。

## 5　在原圆的正谱内，只查各带看不见的余量

本节的算子、谱投影、墙预测均在**原** \(L^2(P)\) 上。特别地，各带须测的只是普通条件均值。先固定任意 \(0<\theta<1\)，再取一个足够大的固定 \(R\ge1\)。在 \(0\le u\le \tau,\ \rho\ge R a(s)\) 定义
\[
 y=\frac{\sqrt{\rho}\,(m_u-a)}{(a+\rho)\sqrt{m_u+\rho}},
 \qquad x=(I-\Pi_F)y .                                           \tag{NSR24}
\]
域的指示可直接乘入 \(y\)，它只读 \(F,s,\rho\)。从这里到 NSR34 的积分用 \(ds\,d\rho\)，无 \(1/\rho\)。记 \(\|g\|_\Sigma^2=\sum'\int\|g\|_P^2\,ds\,d\rho\)，\(Y(u)=\|y\|_\Sigma^2\)。

### 5.1　保住熵并免去墙上的权

由 NSR8 第一式，
\[
       c_R J(u)\le Y(u)\le J(u),\qquad
       c_R=(1+(1+R)^2)^{-1}.                                   \tag{NSR25}
\]
将 \(0\le\rho\le Ra\) 平移到 \([Ra,2Ra]\)。\(\rho/(m_u+\rho)\) 只增，\((a+\rho)^{-2}\) 至多损 \((1+R)^2\)。此步对每个原场逐点成立。

给 \(G=(F,W_i)\) 或 \(F\)，写 \(M=\Pi_Gm_u\)。在各条件纤维内取单位向量
\(b=\sqrt{(m_u+\rho)/(M+\rho)}\)，令 \(P_b\) 为沿 \(b\) 的投影。则
\[
 \Pi_G(yb)=\frac{\sqrt\rho(M-a)}{(a+\rho)\sqrt{M+\rho}},\qquad
 1-(\Pi_G b)^2\le\frac{M}{M+\rho}.                              \tag{NSR26}
\]
两式在所留参数上用，第二式只用 \(\sqrt{m_u+\rho}\ge\sqrt\rho\)。对 \(G=F\)，第一式恰为零，故 \(\|\Pi_Fy\|_\Sigma^2\le Y/(1+R)\)。

对 \(M\le 2a\)，把 \(y\) 分成 \(P_b y\) 和正交余项。常数单位向量在余项方向的投影长度平方至多 \(2/R\)。于是 \(|\Pi_G y|^2\le 2|\Pi_G(yb)|^2+4\Pi_G(y^2)/R\)。在 \(M>2a\) 时不能照搬最后的 \(2/R\)。直接用
\[
 |\Pi_G y|^2\le
 \min\left\{\frac{2(M+a)\rho}{(a+\rho)^2},
                  \frac{(M+a)^2}{(a+\rho)^2}\right\}\quad(\rho\ge Ra).
                                                                    \tag{NSR27}
\]
第一项用 \(\Pi_G[m_u/\sqrt{m_u+\rho}]\le\sqrt M,\ a/\sqrt\rho\le\sqrt a\)，第二项直接下控根号。以 \(M\) 为分界，之前用第一项、之后用第二项，积分至多
\(2(M+a)\log(1+M/a)+(M+a)\le C(M\log(M/a)-M+a)\)，因为 \(M/a>2\)。合并 NSR26 及 NSR20，在整个区间一致有
\[
 \begin{split}
 \|x\|_\Sigma^2&\ge RY/(1+R),\\
 \sum_i\|\Pi_{F,W_i}x\|_\Sigma^2
   &\le\sum_i\|\Pi_{F,W_i}y\|_\Sigma^2
      \le 16Y/R+C .
 \end{split}                                                      \tag{NSR28}
\]
第一行免去了原零根，第二行的四个普通投影可不交换。证法中 \(P_b\) 只用来估角度。最后测量无需带上 \(b\)。

### 5.2　原梯度费用

对 \(m=m_u\)，\(a\) 在每条活动纤维上固定，且
\[
 \partial_m y=
   \frac{\sqrt\rho(m+a+2\rho)}{2(a+\rho)(m+\rho)^{3/2}},\qquad
 \int_{Ra}^{\infty}|\partial_m y|^2\,d\rho
 \le\frac94\int_a^\infty\frac{d\rho}{\rho(m+\rho)}
 =\frac{9}{4m}\log(1+m/a).
                                                                    \tag{NSR29}
\]
用 \(a\le\rho\) 以及 \(m+a+2\rho\le3(m+\rho)\)。对原平稳扩散作分部，NSR4 给
\[
 -J'(u)=\sum'E\int\frac{|D_{\!a}m_u|^2}{m_u}\,ds,\qquad
 \|D_{\!a}x\|_\Sigma^2\le C_1(1+\beta)(-J'(u)).
                                                                    \tag{NSR30}
\]
有限格上 \(p\) 在活动纤维光滑且上下有界，\(a\) 在同纤维固定，故可逐纤维求导。这里可取 \(C_1=60\)，用粗界 \(m_u/a\le e^{24\beta}\)。\(F\) 预测的活动梯度严格为零。未使用按场选择的速度。

为了不给每个时刻单独挑好点，取一份**事先给定**的时长分布
\[
 h=6\log k/\tau,\quad \omega(u)=\frac{h e^{h(u-\tau)}}{1-e^{-h\tau}}
       {\bf1}_{[0,\tau]}(u),\quad
 \overline V=\int V(u)\omega(u)\,du .
\]
由分部和 \(J(0)=O(k^3)\)，
\[
 \overline{\|D_{\!a}x\|_\Sigma^2}
  \le C_1(1+\beta)h(c_R^{-1}\overline Y+O(k^{-3})),\quad
 \overline Y\ge c_R J(\tau)\longrightarrow+\infty .
                                                                    \tag{NSR31}
\]
保留指数权下端的 \(e^{-h\tau}=k^{-6}\)，终点项非正。此分布只用于谱检验，NSR20 自身可定在一个时刻。

### 5.3　真实低频和四带的压缩

每根用同一个冻结资料 \(F\) 定义
\[
 \Lambda=A(1+\beta)h,\quad E_\Lambda={\bf1}_{(0,\Lambda]}(L),
 \qquad
 B_\Lambda= E_\Lambda\Big(\sum_i\Pi_{F,W_i}\Big)E_\Lambda
               \big|_{\operatorname{ran}E_\Lambda},\quad
 Q_{\theta,\Lambda}={\bf1}_{[0,\theta)}(B_\Lambda)E_\Lambda .
                                                                    \tag{NSR32}
\]
\(A\) 在这里为固定正数，与左端墙的字母只在本节重用。\(Q_{\theta,\Lambda}\) 不依赖 \(s,\rho,u\)，也无须给实得的 \(W_i\) 选窗口。其像内每个 \(g\) 均满足
\(\sum_i\|\Pi_{F,W_i}g\|_P^2\le\theta\|g\|_P^2\)。先压缩再取谱，\(Q_{\theta,\Lambda}\) 未必与 \(L\) 对易。有限格严格正的活动纤维只有常数作零模，故由 NSR31
\[
 \begin{split}
 Z_*&=\overline{\|(1-E_\Lambda)x\|_\Sigma^2}
    \le (C_1/A)(c_R^{-1}\overline Y+O(k^{-3})),\\
 \overline{\|(E_\Lambda-Q_{\theta,\Lambda})x\|_\Sigma^2}
    &\le\theta^{-1}\big(32\overline Y/R+2C+8 Z_*\big).
 \end{split}                                                      \tag{NSR33}
\]
第二式先用 \(B_\Lambda\) 的谱下界，继用 NSR28 和每个墙投影的收缩。取 \(R\ge512/\theta\)，\(A\ge 64 C_1(1+8/\theta)c_R^{-1}\)，得到
\[
 \boxed{\quad
 \overline{\|Q_{\theta,\Lambda} y\|_\Sigma^2}
 \ \ge\ \tfrac12\overline Y-O_\theta(1)
 \ \longrightarrow+\infty,\qquad
 \Lambda=O_\theta\!\left(\frac{(1+\beta)\log^2 k}{k^2}\right).
 \quad}                                                          \tag{NSR34}
\]
这里 \(Q y=Qx\)。给定任意静态墙可见度下界 \(\theta\)，只查更低可见度的**剩余平方**即可。特别地，若在此窗内有统一的四带预测下界 \(\sum_i\|\Pi_{F,W_i}g\|^2\ge\theta\|g\|^2\)，就已排除合取。只须余量有界，容许这样的下界在与本源无关的方向上失效。不能将「每个非零本征向量各自可测」当成子空间的统一下端，线性组合可能抵消。

原 \(L\) 上这一步多付的 \(1+\beta\) 在 NSR29 来自 \(\log(1+m/a)\)。直接把 \(\int_{Ra}^\infty|\partial_m y|^2 d\rho\) 界成 \(C_R/m\) 会失败。例如 \(2Ra\le \rho\le m\) 时被积函数下界 \(c/(\rho m)\)。这只检查此特定向量值读法的损失，未排除其它方法。

## 6　有局部权时直接从初值读更窄的窗

回到 NSR7–9 的 \(\mu,L^\mu,f,[\,\cdot\,]\)。写
\(\|g\|_*^2=\sum'[\|g\|_\mu^2]\)，\(z=e^{-\tau L^\mu}f\)。按 NSR8、16，
\[
 \sum'\! J_e(G_e^d)
 \le \big(\|z\|_*+\eta(\tau)\|f\|_*\big)^2,\quad
 \sum_i\|\Pi^\mu_{F,W_i}z\|_*^2=O(1),\quad
 \|f\|_*^2=O(k^3).
                                                                    \tag{NSR35}
\]
首式在根与参数上先作直和，再用三角不等式。中式可对每一项用 \(\|\Pi^\mu_{F,W_i}f\|_*^2=\sum'J_e(F,W_i)\)。这里预测投影和扩散**同时**带上权。

在 NSR32 换用 \(L^\mu,\Pi^\mu_{F,W_i}\) 和 \(\Lambda_0\)，记所得投影为 \(E^\mu,Q^\mu\)。\(\Pi_F^\mu f=0\)，故 \(\|(1-E^\mu)z\|_*\le k^{-64}\|f\|_*\)。同 NSR33 第二行，对任意固定 \(\theta>0\)，
\[
 \boxed{\quad \|(E^\mu-Q^\mu)z\|_*^2=O_\theta(1),\qquad
      \|Q^\mu e^{-\tau L^\mu}f\|_*^2\longrightarrow+\infty,\quad
      \Lambda_0=O(\log^2 k/k^2).\quad}                            \tag{NSR36}
\]
不能在第二式里按算子序直接删去热因子。只查全部 \(E^\mu\) 的平方则可以。若要回到未演化的 \(f\) 又保留余量，在 \({\rm ran}\,E^\mu\) 内取 \({\cal S}=\overline{e^{-\tau L^\mu}{\rm ran}\,Q^\mu}\)。由对偶和收缩有
\(\|Q^\mu e^{-\tau L^\mu}f\|_\mu\le\|\operatorname{Proj}_{\cal S}f\|_\mu\)。
后者的像未必满足 NSR32 的可见度约束。

### 6.1　临界指数不需对数余量

定义正相关
\[
 C(u)=k^{-3}\sum'[\langle f,e^{-uL^\mu}f\rangle_\mu],\qquad
 K_d=\sup_{0\le u\le d^2}(1+u)^{3/2} C(u).
\]
取 \(b=j/32\)，\(q(\lambda)=\operatorname{sinc}^2(b\sqrt\lambda)\)，零处一。这是两个独立均匀 \([-b,b]\) 之和的余弦平均。故
\[
 \begin{split}
 \big(\sum'J_e(G_e^d)\big)^{1/2}
  &\le\|q(L^\mu)f\|_*+2\cdot4^{-j}\|f\|_*,\\
 q(\lambda)^2&\le C'(1+d^2\lambda)^{-2}.
 \end{split}                                                      \tag{NSR37}
\]
用 \((1+d^2\lambda)^{-2}=\int_0^\infty r e^{-r}e^{-rd^2\lambda}dr\)。在 \(r\le1\) 直接用 \(C(rd^2)\le K_d/(d^3 r^{3/2})\)，在 \(r\ge1\) 用 \(C(d^2)\)。于是
\[
       \|q(L^\mu)f\|_*^2\le C'' k^3 d^{-3}K_d,\qquad
                   K_d\longrightarrow+\infty .                 \tag{NSR38}
\]
这给连续扩散上的临界幂反查。单时刻 NSR35 要求的是总和有界，NSR38 只要求全表的 \(3/2\) 幂有界。

更一般地，对任意预定的偶实有符号测度 \(\nu\)，总质量一，支于 \([-j/16,j/16]\)，令
\(q_\nu(\lambda)=\int \cos(t\sqrt\lambda)\,d\nu(t)\)。用同一初始 \(f\) 也可逐根、逐参数选不同测度，不随活动原场改变。若各总变差均 \(\le M\)，则
\[
 \big(\sum' J_e(G_e^d)\big)^{1/2}
 \le\|q_\nu(L^\mu)f\|_*+2M4^{-j}\|f\|_* .                        \tag{NSR39}
\]
例如要去掉有限个心 \(\lambda_i>0\)，每个乘一因子
\((\cos(t_i\sqrt\lambda)-\cos(t_i\sqrt{\lambda_i}))/(1-\cos(t_i\sqrt{\lambda_i}))\)，
\(t_i=\min\{\pi/\sqrt{\lambda_i},j/(32n)\}\)，\(n\) 为峰数。支撑相加至多 \(j/32\)，仍能乘一项半宽缩为原来一半的 NSR37。每个因子的总变差至多 \(C_n\max(1,(j^2\lambda_i)^{-1})\)，用 \(1-\cos u\ge2u^2/\pi^2\) 对 \(0\le u\le\pi\)。离零更近时乘子在其余谱上也可能很大。NSR36 用的是墙投影，可删掉任意维数的稳定可见部分，无须分辨各峰。两个消去法并未假定彼此交换。

## 7　不能从平行墙跳到完整外壳

即使各个外带和本根都有严格正联合密度，分别给外带的上端也不能按信息链直接相加。令三只公平号底 \(U,A_1,A_2\) 上的密度为
\[
              1+\epsilon\, U A_1 A_2,\qquad 0<\epsilon<1 .       \tag{NSR40}
\]
任一 \(A_i\) 私读都给 \(I(U:A_i)=0\)，合读却有
\(I(U:A_1,A_2)=((1+\epsilon)\log(1+\epsilon)+(1-\epsilon)\log(1-\epsilon))/2\)。
\(A_1A_2\) 与两边的全部单带均值正交。各号独立重复后联合信息可无界。此表也说明普通条件投影的和只测加性读数，未模拟四维 Wilson 作用、正热传递或 NSR1。

另一处易错的是把很小的本征值本身当成大响应。若一个既定 \(F\) 下存在慢方向 \(v\)，只要 \(v\) 已被某外带准确读出，NSR28 或 NSR35 就能控制它与对应源的重叠。若它对所有外带投影都为零，在 NSR32 上恰是应当保留的部分。即使所有带上的热迹都已核算，本文仍缺 **NSR34 或 NSR36 余量在某一布局上有界** 的原场估计。没有由这些必要条件推出正质量隙。

* 紧致 \(U(1)\) 的单键密度在圆上，球帽幂为 \(1/2\)，单面矩须用相应版本。分部、非负谱、投影和正传递缺口支配都未单独排除交换群。平坦角及通量不能删去。
* 三色非紧 Maxwell 要先约定点规、平坦零方向和通量，NSR4 的紧底下界不能照套。首个非零纵模能量 \(2a_{\rm lat}^{-1}\operatorname{arsinh}(\sin(\pi a_{\rm lat}/x))\) 乘 \(Y\)，在方盒 \(x=Y\) 先细化趋 \(2\pi\)，固定 \(Y\) 先细化再增 \(x\) 趋零。这里的 \(u,\tau,\lambda\) 全是辅助扩散量。
* 伴随 Banks–Zaks 候选、带热边界的 \(\mathcal N=4\) 均有物质项，须重核活动槽耦合、单键密度和普通短迹。固定解禁闭临界厚度 \(Z_c=1/T_c\) 的三维 Ising 型标度有 \(Z_c/u_m\to0\)，未包含在本稿的固定正宽菜单内。


## 8　与本轮逐根路径接合，在原低谱上保留概率下端

这里借用 [AN2–6](../physical-annuli226/README.md) 的停止论证，输入仍取本稿 NSR1 的两缺口。能在一条真实更新路径上作检验，毋须每根换一份独立原圆。以下概率用 \(P\) 启动并包括路径随机数。

令 \({\cal I}=i(H:T\mid D,A,B)\)。由 [NIN5、34–35 前的逐样本链](../physical-interior225/README.md)，\(\liminf_*P({\cal I}>v)\ge p_0\) 对每个固定 \(v\) 成立。具体地，
\[
 J=i(A:B\mid D,H)+i(A:T\mid D,B)+{\cal I}
       -i(A:T\mid D,H)-i(H:T\mid D,B).
                                                                    \tag{NSR41}
\]
前两项各有漏口的有界正部，末两项各扣真负尾。先在 NSR1 的门槛另留固定余量，再增之。

全读第一行后读第二行，行内次序同 §1。第 \(e\) 步从 \(U^{(e)}\) 沿 \(L_{\rm in}\) 扩散 \(\tau\)，即在 \(L\) 上再冻结半径 \(d\) 球外。随后给其余原键，重抽当前根并报告，转入下一步。它保持给 \(R_e\) 后的真条件律，因 \(R_e\subset G_e^d\)，给后者就已保律。各步启动仍为 \(P\)，过去报告和 \(D,A,B,T\) 可从终场读回。给全轨迹过去的当前根密度为
\(q_e^{\rm path}=(e^{-\tau L_{\rm in}}p)(U^{(e)})\)。以 \(a\) 为预测，记
\(S=\sum_{e\in H}D(q_e^{\rm path}\Vert a(U^{(e)}))\)。沿 AN3–5，对 \(u,v>0,w\ge0\)，
\[
 P({\cal I}>v+2u)\le
       \Pr(S>w)+2e^{-u}+(w+\exp(-1))/v .                     \tag{NSR42}
\]
确实对数预测比减去 \({\cal I}\)，是路径预测比真全前缀、真少给前缀比 \(a\) 的两条对数和。第一条按全轨迹过去积逆倍率，第二条只按给 \(D,A,B\) 的原报告链积逆倍率。各均值一。预计下一步会使 \(S\) 超 \(w\) 时停在此前，则路径对数比的停止期望至多 \(w\)，逆指数均值一，负部期望至多 \(\exp(-1)\)。取正尾即得。

两行的单行路径同律。第二行虽然以第一行结束的场为起点，该场仍服从 \(P\)。每步内球核及 \(F\) 均由平移对应，不需要两行全前缀等同。用并界获得单行至少 \(p_0/2\)。再由 NSR13–19 的**波演化二范差**，
\[
 \sum_{e\in H} E\big|D(q_e^{\rm path}\Vert a(U^{(e)}))
                  -D(m_\tau(U^{(e)})\Vert a(U^{(e)}))\big|=o(1).
\]
所以对任意固定 \(w\ge0\)，
\[
 \boxed{\quad\liminf_*\Pr\left\{\sum'
      D(m_\tau(U^{(e)})\Vert a(U^{(e)}))>w\right\}\ge p_0/2 .\quad} \tag{NSR43}
\]
此处 \(m_\tau\) 仅用作在每个起点计算的分数。不能将放开球外的更新实际送往下一根。若直接采用 AN1 的单行开口且距折路有正余量，用同样的扩宽块和内球核，AN6 可直接给该文的 \(p_0\)，无需除二。

### 8.1　只留原窗 \(0<\lambda\le\Lambda_0\)，扣掉可计算的远墙校正

记 \({\cal C}_{\rm path}(z)\) 为 NSR21 的逐步和，将每一项的 \(E\) 换成在 \(U^{(e)}\) 取值。边缘平稳给 \(E{\cal C}_{\rm path}(z)={\cal C}(z)\)。按 NSR23，\(Z\) 和 \(m_\tau-a\) 的路径费用差的一范数为 \(o(1)\)。因此 NSR43 对 \({\cal C}_{\rm path}(Z)\) 仍成立。任意预定的 \(b_e(s)\) 可读全场，只要 \({\cal C}(b)=O(1)\)，就有
\[
 \boxed{\quad
 \liminf_*\Pr\{{\cal C}_{\rm path}(Z-b)>w\}\ge p_0/2,\qquad
 \liminf_*\Pr\left\{\sum'\int
     \frac{|Z-b|^2}{a}(U^{(e)})\,ds>w\right\}\ge p_0/2 .
 \quad}                                                          \tag{NSR44}
\]
用 \({\cal C}_{\rm path}(Z)\le2({\cal C}_{\rm path}(Z-b)+{\cal C}_{\rm path}(b))\)，先放一个任意大固定门槛在 \(b\) 上，再用其期望上端。第二式用 \(\Phi(t)\le t^2/2\)。没有把 \(b\) 当成报告前的合法预测密度。

还有一种保留原低谱的选择。写 \(T_0={\bf1}_{(0,\Lambda_0]}(L)e^{-\tau L}\)，取
\[
 b=\sum_i c_i T_0 M_i\Pi_{F,W_i} Z.                              \tag{NSR45}
\]
\(c_i\) 一致有界，只读 \(F,s\)。\(M_i\) 可逐根、逐 \(s\) 取任意保 \(P\)、保持 \(F\) 取值的 Markov 算子，允许任意多个这样的算子复合。每个 \(M_i\) 在给 \(F\) 后也保律，对 \({\cal C}\) 收缩。将每项中的 \(Z\) 先换成 \(m_\tau-a\)，\(T_0\) 换成 \(e^{-\tau L}\)，就由 NSR20 和 Jensen 付清。换回两处的二范误差各至多 \(C k^{-64}(1+\beta)^{3/4}\) 每根，因 \(\Pi_F\) 均为零，大于 \(\Lambda_0\) 的部分由热因子抑制。换前读数有 NSR4 的绝对上端，按 NSR23 完成。所得 \((Z-b)/\sqrt a\) 在原 \(L\) 的正窗内，因乘任何 \(F\) 函数和原 \(L\) 的谱投影交换。直接作平方的初值预算较宽，为 \(O(k^3(1+\beta)^{3/2})\)，用 \(E[p^2\mid F]\le C(1+\beta)^{3/2}a\) 即可。

NSR44 允许某些路径的费用极大。它没有把 NSR34 的压缩谱余量或 NSR36 的加权测试改成同样的概率下端。NSR33 的一项仅按总期望的比例估计，不能凭此传递概率。下一节将权写进检测的二次型，就能按绝对均值付清消去的部分。

## 9　在原低谱内改用熵的平方权，可保住路径结论

NSR34 对低谱用普通二范数，NSR36 改了生成元。还可**保留原生成元和原硬窗** \(0<\lambda\le \Lambda_0\)，只改检测外带的平方权。以下每个 \(Z\) 都用 NSR21 的整根读法，时间固定在 \(\tau\)。生成各方向及比较各带时不再积分其他时长。

对 \(r\ge0\) 置
\[
 w_a(r)=
 \begin{cases} a\,\Phi(r/a)/r^2,&r>0,\\1/(2a),&r=0,\end{cases}
 \qquad
 w_a(r)=\int_0^\infty\frac{\rho\,d\rho}
               {(a+\rho)^2(a+\rho+r)},\qquad
 \frac1{2(a+r)}\le w_a(r)\le\frac1{2a}.                           \tag{NSR46}
\]
积分用 NSR8 取 \(x=a+r,y=a\)。上下端用 \(a/(a+r)\le(a+\rho)/(a+\rho+r)\le1\)。故权递减。设 \(\Pi_i=\Pi_{F,W_i}\)，\(M\ge0\) 为任意有界读数，\(g\in L^2(P)\)。有逐带型序
\[
 E w_a(\Pi_i M)|\Pi_i g|^2\le E w_a(M)|g|^2.                     \tag{NSR47}
\]
逐个 \(\rho\) 用条件 Cauchy，
\(|\Pi_i g|^2\le(a+\rho+\Pi_i M)\Pi_i(|g|^2/(a+\rho+M))\)。
分母中 \(M\) 要取条件均值，不能先平均 \(w_a(M)\) 再乘预测平方。

### 9.1　给低频读数选同一份权

取 \(N=2e^{12\beta}\)，\(M=\min\{|Z|,N\}\)，\(Z_c=\operatorname{sgn}(Z)M\)。这个截断只进权，**保留的读数仍是 \(Z\)**。记
\[
 \begin{split}
 {\cal A}(g)&=\sum'E\!\int w_a(M)|g|^2\,ds,\\
 {\cal B}(g)&=\sum'\sum_i E\!\int w_a(\Pi_i M)|\Pi_i g|^2\,ds .
 \end{split}
 \qquad
 \boxed{\quad
 {\cal A}(Z)\ge{\cal C}(Z),\quad
 {\cal A}(Z)=O(k^3),\quad {\cal B}(Z)=O(1).\quad}                 \tag{NSR48}
\]
第一式用递减。为证后两式，\(Z-Z_c\) 只在 \(M=N\) 处非零，且 \(|m_\tau-a|\le N\)，故
\[
 |Z-Z_c|,\ |Z_c-(m_\tau-a)|\le |Z-(m_\tau-a)|,\qquad
      w_a(N)\le \log(1+N/a)/N .
\]
末界由 \(\Phi(x)\le x\log(1+x)\) 对 \(x>0\)。按 NSR21–23 的二范误差，\({\cal A}(Z-Z_c)=o(1)\)。对 \(Z_c\) 有 \({\cal A}(Z_c)={\cal C}(Z_c)\le{\cal C}(Z)=O(k^3)\)。各带上 \(|\Pi_i Z_c|\le\Pi_i M\)，所以
\[
  {\cal B}(Z_c)\le\sum_i{\cal C}(\Pi_i Z_c)=O(1).
\]
最后一个等号按 NSR23 与 \(\Pi_i(m_\tau-a)\) 比较。截尾差由 NSR47 得 \({\cal B}(Z-Z_c)\le4{\cal A}(Z-Z_c)\)。这样避免了用 \(a^{-1}\) 乘无权的谱截断误差。

### 9.2　同一低谱空间上的两个正型

固定根和 \(s\)，写 \(E_0={\bf1}_{(0,\Lambda_0]}(L)\)。把权当作乘法，在 \({\cal H}_0=\operatorname{ran}E_0\) 上取
\[
 A_0=E_0 w_a(M) E_0,\quad
 B_0=E_0\Big(\sum_i\Pi_i w_a(\Pi_i M)\Pi_i\Big) E_0,\qquad
 H_{\rm vis}=A_0^{-1/2}B_0 A_0^{-1/2}.
                                                                    \tag{NSR49}
\]
NSR46 和 \(a\le e^{12\beta}\) 给 \(A_0\ge(6e^{12\beta})^{-1}I\)，有限格上足够。NSR47 给 \(0\le H_{\rm vis}\le4I\)。若空间为零，以下余量也按零。取任意固定 \(0<\theta<1\)，
\[
 Z_{\rm rem}=A_0^{-1/2}{\bf1}_{[0,\theta)}(H_{\rm vis})A_0^{1/2}Z,
 \qquad Z_{\rm seen}=Z-Z_{\rm rem}.
                                                                    \tag{NSR50}
\]
这组投影在 \(A_0\) 的内积中正交，均映到原 \(L\) 的同一正窗。算子按整份原圆的函数定义，不以单份实得样本选择子空间。参数可测性由有界乘法和连续函数演算，再由有界逐点逼近谱指示取得。对保留子空间内每个 \(g\)，
\[
 \sum_i E w_a(\Pi_i M)|\Pi_i g|^2
       \le\theta\,E w_a(M)|g|^2,\qquad
 {\cal A}(Z_{\rm seen})\le\theta^{-1}{\cal B}(Z)=O_\theta(1).
                                                                    \tag{NSR51}
\]
第二式对 \(A_0^{1/2}Z\) 在 \(H_{\rm vis}\ge\theta\) 的分量应用谱下界再积。这里不要求各带投影与原谱交换。**原谱窗先定，带上的检测权用同一 \(Z\) 一次算定**。不随待测 \(g\) 重新算。

记 \({\cal A}_{\rm path}\) 按 NSR44 的同一路径取值。因 \({\cal C}_{\rm path}(Z)\le{\cal A}_{\rm path}(Z)\) 逐点成立，且 \({\cal A}_{\rm path}(Z)\le2{\cal A}_{\rm path}(Z_{\rm rem})+2{\cal A}_{\rm path}(Z_{\rm seen})\)，由 NSR44、51
\[
 \boxed{\quad
 \liminf_*\Pr\{{\cal A}_{\rm path}(Z_{\rm rem})>w\}\ge p_0/2
       \quad(w\ge0\ \text{固定}),\qquad
 {\cal A}(Z_{\rm rem})\longrightarrow+\infty .
 \quad}                                                          \tag{NSR52}
\]
若改取 AN1 单行布局，比例同 NSR43 末句。只有最后这一版同时用到原硬窗 \(\Lambda_0=O(\log^2 k/k^2)\)、单时刻原扩散和压缩后的路径下端。检验用 \(w_a(M)\)，不能称作 NSR34 不带权的二范测量。若能在一处布局、一个固定 \(\theta\) 把此余量在路径上压紧，就已排除所述合取，允许它的均值无上界。还未取得该上端。


## 10　复算范围

在项目根运行

    OPENBLAS_NUM_THREADS=1 python3 -IB math_tools/handoffs/2026-12-15/physical-sources226/check.py --lean

只跑有限检查可去掉最后一项。需要 NumPy。输入是确定性的求积网格、有限正表和固定种子矩阵，无网络、无生产取样、无结果写盘。Lean 4.32 读取现有 Mathlib，警告即错，逐名核查公理。连续条件律、扩散、谱定理、物理提取和极限量词均按正文及所引上游。

| 范围 | 内容 |
|---|---|
| NSR1–11 | 7,680 个正表配置项，2,880 个正参数积分点，核查逐根链、改权投影和校正平方。三球 14,112 点核对 20 组六面外力。NSR7–8、25、29 另有 1,715 组有理数比较 |
| NSR12–16 | 720 组一阶系统的整波遮挡及槽截断比较，异槽界固定，首槽对角随速率放大，交织最大相对尺度误差 \(1.3\cdot10^{-14}\) 以下 |
| NSR18–34 | 18,000 组带号熵修正。双圆 Laplace 扩散 1,176 次参数核查，另查 4,224 处条件均值的两区上端 |
| NSR32–40 | 120 份非对易的低频压缩，2,250 个乘子值，4 份严格正的奇偶对照 |
| NSR41–45 | 2,304 条有限正表路径，核查两种过去的逆倍率，45 份停前核查。保律投影在正表上直接求出 |
| NSR46–52 | 221 组权积分与 270 份压缩，逐带核实型序、加权正交、保留窗和费用。测得投影与普通转置之差的最大 Frobenius 范数超过 2，普通正交式不适用 |
| Audit.lean | 63 条标量与有限和引理 |

