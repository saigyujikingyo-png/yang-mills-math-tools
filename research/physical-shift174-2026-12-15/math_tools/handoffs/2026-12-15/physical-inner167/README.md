# 第 167 轮　内圈精确梯度、一次条件重抽与指定热时

2026-12-17，式号 IR。接 [RI1–13](../physical-rings166/README.md)、[RD1–44](../physical-rings166/DISTANCE.md)、[PF3、5–7、12](../physical-force163/README.md) 和 [SU29–39](../physical-screen165/README.md)。

有四项不同的结论。

* **允许在 CF33 最后一道平台之前作一次换形时，单一指定时间的结论已到任意预定幂次。** IR52–53、71–76 保留原硬号、CF2–3 全宽度条件熵和原扩散。对任意固定阈值，内半径可取 \(c\beta^{1/4}\)，邻域半径可取 \(\exp(c'\sqrt\beta)\)，平方质量至多 \(C\exp(-c''\beta^{3/2}/T)\)。在 \(T=c_t\beta^{3/2}/\log\beta\) 上按预定幂次缩小固定 \(c_t\) 即可。IR78–79 还给真片失配时窗与精确方向的维数。该构造不声称任意给定表在换形前就有同样上端。

* 在同一张标签表上，先把几何级数个辅助时刻的**标量**等权平均，再求精确梯度。只要内盒半径 \(r=o(\beta^{1/4}/\sqrt{\log\beta})\)，整表在其坏邻域的平方质量为 \(o(1/\beta)\)。检测半径和统计梯度的邻域半径可以大不相同。IR4 给出任意实权的界。
* 对原定时刻本身，每个大盒的归一化费用改由其中能检测出缺陷的小盒支付。因而 RD2 中 \(R^2/T\) 可以去掉，适用的 \(R\) 包含所有固定多项式。这里仍有 \(1/\beta\) 项。对最内圈的一张固定大价面，尚未从此项推出原定时刻的绝对质量为 \(o(1/\beta)\)。
* 原定时刻的精确梯度在**一份**局部负方向上有指数尾。结合上一项，能在 \(\beta\) 倍费用中去掉高作用处的配置导数平方、完整作用 Hessian 的像及其与梯度的配对。此结论也适用半径 \(c\beta^{1/4}\)、此时 RD2 只给 \(O(\log\beta/\beta)\) 的情形。完整 Hessian 中不同面的相消仍须保留。

## 1　原输入与结论

四维等长 \(L\) 的周期格，基本 \(SU(2)\) 各向同性单面 Wilson，正边乘积概率 Haar、反边取逆、单位三球度量、速度 \(v_eU_e\)。面只计一次，\(P_p\) 的实部为半迹。用
\[
 \begin{aligned}
 &k_p=1-\operatorname{Re}P_p,\quad S=\sum_p k_p,\quad
 \rho=Z^{-1}e^{-\beta S}\,dU,\quad B=\nabla^2 S,\qquad
 {\cal D}=\beta^{-1/2}d,\quad H_0={\cal D}_\rho^*{\cal D},\\
 &H_1=\beta^{-1}(\nabla_\rho^*\nabla+2)+B,\quad
 f_z=e^{-zH_0}f,\quad b_z={\cal D}f_z=e^{-zH_1}b_0,\quad
 b^{[k]}_t=t^k H_1^k b_t .
 \end{aligned}                                                     \tag{IR1}
\]
\(H_1\) 是原加权 Hodge 算子，\(\mathfrak h\) 为其二次型。配置微分用 \(\nabla,d\)，边或格点之间用最大周期距离。正边 \(e\) 起点为 \(x_e\)。\(D_\ell(x)\) 取两端均在半径 \(\ell\) 闭盒内的正边，\(P_D\) 是给 \(D^c\) 原边的真条件期望，\(Q_D=I-P_D\)。积分范数对原律、全格和全部实列取总平方，允许任意有限列数。假设 RI2，
\[
 \log L\asymp\beta,\qquad
 \sup_U|f(U)|^2\le e^{C_*\beta},\qquad
 \|b_0\|^2\le C,\qquad
 \|Q_{D_\ell(x)}f\|^2\le C\ell^6/L^4,\quad 1\le\ell\le L/16 .
 \tag{IR2}
\]
物理应用取 [CF1–2](../physical-clock160/README.md) 的 \(g=(\sqrt{w_j})_{j\ge1}\)，\(f=\sqrt X Lg\)，见 [SV2](../physical-survival164/README.md)。只在普通 S1 的无界支使用这些上游前提。沿[同一原提取](../../2026-12-12/physical-rg83/INPUT.md)，指定支撑相、共同四体积减法、完整 Gauss 热迹、中心电通量、平移标记、首根一份、全部重数及真实整数步都保留。\(u=2^n u_0\)，在 \(u(4,8,32)\) 取 \(X=K_n(1)^2/K_n(2)\to\infty\)，工作圆四边 \(La=16u\)。先定有限个物理层、布局和误差，在充分晚的参考外盒各取充分细的相容格并作共同提取，最后增长物理层。所有辅助热时间都在该有限格上使用。

写 \(E_\ell(z)\) 为基点距 \(z\) 至多 \(\ell\) 的面价和。给任意固定 \(a_0>0\)，沿 RD1 记
\(\mathcal B_R(r)=\{e:\exists z,\ d(x_e,z)\le R,\ E_{4r}(z)\ge a_0\}\)，以 \(\mathsf P\) 表示其逐场逐根乘法投影。半径向上取整。任一固定几何倍数和有限格步裕量仅改变常数。以下 \(c,C\) 只随 IR2 常数、固定阈值与几何选择改变。

**一个时刻。** 存在足够小的固定 \(c_r,c_t,\gamma>0\)。若
\[
  1\le r\le c_r\beta^{1/4},\qquad
  \beta\le T\le c_t\beta^{3/2}/\log\beta,\qquad
  Q=1+r+\sqrt{T/\beta},\qquad 1\le R\le \exp(\gamma\beta/Q^2),
\]
则每个固定非负整数 \(k\) 有
\[
 \boxed{\quad
 E_\rho\sum_{e\in\mathcal B_R(r)}
       \sup_{T/2\le t\le 3T/2}|b^{[k]}_{t,e}|^2
 \le C_k Q^2/T .
 \quad}                                                         \tag{IR3}
\]
特别可在任意固定幂的邻域读数。固定 \(r\) 时，取 \(T=\beta\) 也给 \(C/\beta\)。

**同表的不同热时。** 取一固定的足够大二次幂 \(M\)，沿用 RD17 的选择。令 \(q_1\) 为不小于 \(\max(16,8r)\) 的最小二次幂，\(q_i=M^{i-1}q_1\)，取 \(m\ge1\) 使
\[
 q_m\le \sqrt{T/\beta}<Mq_m,\qquad t_i=(q_i/q_m)^2T,\quad
 \beta q_i^2\le t_i<M^2\beta q_i^2.
\]
这里的 \(T\) 和 \(R\) 仍在 IR3 范围内，\(q_1>\sqrt{T/\beta}\) 时只用 IR3。任一固定 \(k\) 以及任意实系数 \(\lambda_i\) 有
\[
 \boxed{\quad
 \Big\|\mathsf P\sum_{i=1}^m\lambda_i b^{[k]}_{t_i}\Big\|^2
     \le \frac{C_k}{\beta}\sum_{i=1}^m|\lambda_i|^2 .
 \quad}                                                         \tag{IR4}
\]
可用不同的有界阶 \(k_i\)，常数只用阶数上端。取 \(T=c_t\beta^{3/2}/\log\beta\)，若 \(r=o(\sqrt{T/\beta})\)，则 \(m\to\infty\)。记
\[
 \bar f=m^{-1}\sum_i f_{t_i},\qquad
 \bar b={\cal D}\bar f,\qquad
 \boxed{\quad\beta\|\mathsf P\bar b\|^2\le C/m=o(1).\quad}         \tag{IR5}
\]
固定 \(r\) 或 \(r\le \beta^{1/4-\sigma}\) 时，\(m\asymp_\sigma\log\beta\)。先平均再平方是必要的。IR4 本身并未把单个 \(b_T\) 的界改成小量。

**一个负方向和定点的有符号费用。** 写
\(a_1(K)=(-\lambda_{\min}(B[K]))_+\)，主块只限速度，触及它的全部面都计入。对 \(K_R(e)\) 取起点距 \(x_e\) 至多 \(R\) 的正边。存在绝对 \(C_0,c>0\) 和固定幂 \(C\)，使 \(C_0\beta^{-1/5}\le s\le1,\ T\ge1,\ 1\le R\le L/100\) 时
\[
 \boxed{\quad
 E_\rho\sum_e {\bf1}_{a_1(K_R(e))\ge s}
     \sup_{T/2\le t\le3T/2}|b^{[k]}_{t,e}|^2
 \le C_k(1+R+\beta+T)^C
       \left(e^{-c\sqrt{\beta s^3}}+e^{-csT}\right).
 \quad}                                                         \tag{IR6}
\]
该式只需 IR2 的初始能量和盒方差条件，且需要 \(C s^{-1/2}\ll L\)。在 IR3 最大时间 \(T=c_t\beta^{3/2}/\log\beta\) 以及该式允许的 \(r,R\) 上，必要时预先再缩小固定常数，有
\[
 \boxed{\quad
 E_\rho\sum_{e\in\mathcal B_R(r)}
  \sup_{T/2\le t\le3T/2}
   \left(|\nabla b^{[k]}_{t,e}|^2+\beta|(B b^{[k]}_t)_e|^2\right)
       \le C_k\beta^{-1/5}\log\beta .
 \quad}                                                         \tag{IR7}
\]
因此同一坏根上的 \(\beta\sum_e |b_e|\,|(Bb)_e|\) 积分为 \(O(\beta^{-1/10}\log\beta)\)，包括时间最大值。这里先在一个输出边内作完整的 Hessian 行和。若将 \(B\) 的每一张面拆开取绝对值，IR7 不给这个结论。对 IR5 的平均表，任何固定邻域的大面价项则可逐面取绝对值，见 §7。

## 2　保留盒外梯度方差

取若干个固定的大盒 \(D=D_{6R'}(x)\)，各轴分块长度在 \([R',2R']\)，以整数中心使每块距中心至多 \(R'\)。故有界次重叠，每盒外部共面边集合 \(\partial D\) 至多 \(C(R')^3\) 条，重叠亦有界。取只读 \(D\) 的 Lipschitz 权 \(\delta\le h_D\le1\)。置
\[
 \begin{gathered}
 Z_D=P_D h_D,\qquad m_D^h v=P_D(h_D v)/Z_D,\qquad
 L_D^h v=h_D(v-m_D^h v),\\
 V_h(v)=\sum_D E_\rho h_D|v-m_D^h v|^2,\\
 {\cal A}_h(u)=\sum_D E_\rho h_D\bigl(|u_D|^2+
             |u_{D^c}-m_D^h u_{D^c}|^2\bigr),\qquad
 Y_h(u)=\sum_D E_\rho h_D|u_D|^2 .
 \end{gathered}                                                 \tag{IR8}
\]
\(u\) 是一形式表，外部向量按右架取均值。\(V_h\) 和 \({\cal A}_h\) 的极化记两个参数。外部方差是对每一根外部边的最小二乘，故 \(h'\ge h\) 逐盒逐场时
\[
 V_{h'}\ge V_h,\qquad {\cal A}_{h'}-{\cal A}_h
                \succeq Y_{h'}-Y_h\succeq0 .                    \tag{IR9}
\]
保留这个正序才能合并不同时刻。只对同一时刻舍弃外部方差，不能对不同时刻也直接舍弃。

设 \(\sup_D P_Dh_D^2/Z_D\le C\delta\)。按 RI10–12，任意实标量 \(v,w\) 给
\[
 \begin{aligned}
 V_h(H_0 v,w)
 &= {\cal A}_h({\cal D}v,{\cal D}w)
   +\sum_D E_\rho
       \langle({\cal D}v)_D,({\cal D}h_D)(w-m_D^h w)\rangle
   +{\cal R}_h(v,w),\\
 |{\cal R}_h(v,w)|
 &\le C\sqrt{\beta (R')^3\delta}\,\|{\cal D}v\|\sqrt{V_h(w)} .
 \end{aligned}                                                 \tag{IR10}
\]
确实左端为 \(\sum_D\langle{\cal D}v,{\cal D}L_D^h w\rangle\)。在 \(D^c\) 求导均值会多出
\(-\sqrt\beta\,m_D^h[(w-m_D^h w)d_{D^c}S]\)，只在 \(\partial D\) 有贡献。原条件 Cauchy 给 \(Z_D|m_D^h({\cal D}v)_{\partial D}|^2\le C\delta P_D|({\cal D}v)_{\partial D}|^2\)。其余因子用逐边力上端六和一次 Cauchy 即得余项。复数版本在内积的第二变量取共轭，余项不变。

以下有时先要一个很粗的界。取 \(h_D=1,\delta=1\)，沿 \(z=t e^{i\theta}\)，\(|\theta|\le\pi/3\)，用 \(V_1'=-2\operatorname{Re}(e^{i\theta}V_1(H_0 f_z,f_z))\)，再用 IR10、\(\|b_z\|\le C\) 和 IR2，得
\[
 \Big(\sum_D\|Q_D f_z\|^2\Big)^{1/2}
       \le C\{R'+|z|\sqrt{\beta(R')^3}\}.
 \tag{IR11}
\]
初时共有 \(O((L/R')^4)\) 盒。此后由 \(\sqrt{V_1+\varepsilon}\) 的微分积分再取限。若 \(f\) 只在型域，先从正时间起算，再由有限格强连续性取限。这里和以后只要 \(6R'\le L/16\) 即可使用盒方差。

## 3　在大盒上把标量的稀有部分转给小盒

### 3.1　几何与读数

以下统一处理单档和多档。单档取 \(q_1\) 为不小于 \(\max(16,8r,\sqrt{T/\beta})\) 的最小二次幂且 \(t_1=T\)。多档取 IR4 的 \(q_i,t_i\)。两种都用 \(q_{\max}=q_m\)，单档 \(m=1\)。设
\[
 \widehat q_i=M q_i,\qquad
 N=\beta/q_{\max}^2,\qquad
 R'=\lceil A(R+\beta^2)\rceil,\qquad
 \delta=e^{-d_*N}.
 \tag{IR12}
\]
\(A\) 是固定大数。\(q_{\max}\asymp Q\)，常数可依赖 \(M\)。总有 \(N\gtrsim\sqrt\beta\)，\(\beta\le t_i\le\beta\widehat q_i^2\)。下文只在 \(t_i\) 的固定倍邻域工作。每当用到 \(e^{-cN}\)，可先让 \(d_*>0\) 充分小，最后让 IR3 的 \(\gamma>0\) 更小。具体地，以下误差在代入 \(R'\) 前均是
\[
 C (1+\beta+R')^{C_1}
        (e^{-cN}+e^{-c\beta}+\delta^{1/2})                   \tag{IR13}
\]
或其固定正次幂，\(c,C_1>0\) 不依赖 \(\gamma,d_*\)。条件二阶矩还要求 \((1+R')^{C_1}e^{-c\beta}\le\delta^2\)。按上述顺序取常数使这些误差不超过 \(e^{-c'N}\)，并使 \(6R'<L/16\)。各处固定幂可以统一取上端。仅需多项式 \(R\) 时这一步不涉及半径常数。

用 RD3–17 的同一组固定常数和读数。为明确要调用的局部事实，\(\tau_{y,l}\) 是 \(Q_{8l}(y)\) 上的协变 Dirichlet 逆作用于 \(d_U\nabla S\)，再除以 \((1+|\nabla S|^2_{\Lambda})^{1/2}\) 后的空间四范数。这里 \(\Lambda\) 是基点在 \(Q_{8l+4}(y)\) 的正边。取 \(l=16,32,\dots,\widehat q_{\max}\)，\(s_l=\epsilon/l\)。记
\[
 d_{y,l}=\operatorname{dist}
       (U,\{V:E_{2l}(y;V)\le\eta\}),\qquad
 \text{满分指 }d_{y,l}\ge c_d l .
\]
这是在相关正边的配置积度量取距离。取 \(a\le a_0\)，再取 \(\epsilon,\eta,c_d\) 和二次幂 \(M\)。在所需读数均小于 \(s_l\) 时，RD17 给
\[
 \begin{aligned}
 E_l(y)\ge a &\ \Longrightarrow\
   \text{距 }y\text{ 至多 }64l\text{ 有尺度 }\le l\text{ 的满分点},\\
 d_{y,l}>0 &\ \Longrightarrow\
   \text{距 }y\text{ 至多 }C_1l\text{ 有尺度 }\le Ml\text{ 的满分点}.
 \end{aligned}                                                   \tag{IR14}
\]
第二行会用到 \(\widehat q_i\)。这里 \(C_1=64M\)，与 IR13 中表示固定幂的常数分开。

在每个 \(i\) 另用一次 RD30–40a 的小盒估计。其参数为 \(r'=\widehat q_i/8,\ R_{\rm small}=\widehat q_i,\ T'=t_i\)，故首档二次幂为 \(\widehat q_i\)。令 \(q_*\) 为这 \(m\) 份估计中用到的最大二次幂，包含最外档。RD30 给
\[
 q_*\le C\max(q_{\max},\sqrt{(\log\beta)T/\beta})
              \le c_*\beta^{1/4}
\]
只需一开始按各固定常数缩小 \(c_r,c_t\)。按 RD20–26 取固定 \(K,H\)，其中 \(K\) 可先加大到使
\[
 {\cal K}=\{\exists y:E_{2Hq_*}(y)>K\},\qquad
 \rho({\cal K})\,L^4 e^{C_*\beta}\le e^{-c\beta}.
 \tag{IR15}
\]
这用 IR2 的 \(\log L/\beta\) 上端，之后再取 \(H\) 和缩小 \(c_*\)。对每个大盒 \(D\) 称下列并事件为 \({\cal F}_D\)
\[
 {\cal K}\ \ \text{或}\ \
 \exists\,y,\ d(y,x)\le5R',\ l\le\widehat q_{\max},
                  \quad \tau_{y,l}\ge s_l .                     \tag{IR16}
\]
所有本地读数连同求导所用的边都在 \(D\) 内。好盒指 \({\cal F}_D^c\)。全场例外只用于证明，不参与条件重抽。

### 3.2　标量也能舍去坏读数

在 \(t_i/3\le|z|\le 2t_i,\ |\arg z|\le\pi/6\)，有
\[
 \boxed{\quad
  \sum_D E_\rho {\bf1}_{{\cal F}_D}
    \bigl(|Q_D f_z|^2+|(b_z)_D|^2\bigr)
                \le e^{-cN} .
 \quad}                                                        \tag{IR17}
\]
先看 \({\cal K}\)。实时间上用 IR15 及 \(\|f_t\|_\infty\le\|f\|_\infty\) 处理标量。对一形式用 [PF36](../physical-force163/README.md) 的一步热上端，\(t\ge1\)。两式延到复时间须分别处理。对标量，把 \(({\bf1}_{\cal K}Q_D f_z)_D/(1+z)\) 作为一个解析向量，在两边为 \(0,\pi/3\) 的扇形中按 \(z=e^w\) 用三线引理。实轴上指数小，另一边 IR11 给 \(C(R'+\sqrt{\beta(R')^3})\)，固定 \(\gamma\) 足够小即得。下方扇形相同。一形式按 RD40b 先平移实部一，再用三线引理，\(|z|\ge4\) 已足够。

对本地读数的梯度部分，在 \(\Pi_1={\bf1}_{[0,1]}(H_1)\) 内用 RD9，阈值减半亦可。对每个根先枚举距它 \(12R'\) 内中心和全部二进尺度，至多 \(C(1+\beta+R')^C\) 种，指数 \(\beta s_l^2\ge cN\)。带外只用 \(\|(1-\Pi_1)b_z\|\le C e^{-\operatorname{Re}z}\)，每盒重叠有界。故梯度部分在阈值减半后也成立。

对标量不能直接用整格 \(\|f_z\|\)。在一份 \(\tau=\tau_{y,l}\) 上，RD6–8 的向量场支撑在 \(\Lambda\subset D\)。对支撑于 \(\tau\ge s_l/2\) 的标量 \(u\)，其分部证明给
\[
 c\beta s_l^2\|u\|^2\le \|{\cal D}_\Lambda u\|^2 .
 \tag{IR18}
\]
确实 RD8 只用了沿该向量场的导数，余项 \(C(1+l^2+l^6/\beta)\) 在 \(l\le c_*\beta^{1/4}\) 时可吸收。取 \(\chi\) 从 \(a'\) 到 \(a'+\Delta\) 线性升至一，其前后恒定，\(a'\ge s_l/2\)。代入 \(u=\chi(\tau)Q_D f_z\)，因 \({\cal D}_\Lambda Q_D f_z=(b_z)_\Lambda\) 和 \(|\nabla\tau|\le C\)，
\[
 \begin{aligned}
 E_\rho{\bf1}_{\tau\ge a'+\Delta}|Q_D f_z|^2
 &\le {C\over\beta s_l^2}E_\rho{\bf1}_{\tau\ge a'}|(b_z)_\Lambda|^2
       + {C\over\beta^2s_l^2\Delta^2}
                   E_\rho{\bf1}_{\tau\ge a'}|Q_D f_z|^2 .
 \end{aligned}                                                    \tag{IR19}
\]
取 \(\Delta=C'/(\beta s_l)\)，第二个系数至多 \(1/2\)。从 \(s_l/2\) 迭代 \(\lfloor s_l/(2\Delta)\rfloor\) 步。首项按上段的梯度界，末尾用 IR11。若对 \(D,y,l\) 全部求和，重复数仍为 \(C(1+\beta+R')^C\)，无 \(L^4\) 因子。由 IR13 得 IR17。对固定阶 \(t_i^k H_0^k f_{t_i}\) 及相应的 \(b^{[k]}_{t_i}\)，在上述区域内取半径 \(t_i/8\) 的圆作 Cauchy 积分也有 IR17。

### 3.3　同一组大盒上的递增权

在以 \(x\) 为心的大盒中，第一档内半径 \(u_1=2R'\)，过渡宽 \(v_i=A_1 q_i\)，下一档取 \(u_{i+1}=u_i+v_i+C_1q_i\)。固定 \(A_1>8C_1\)。几何级数给 \(u_i+v_i\le 3R'\)。设
\[
 \begin{gathered}
 \pi_{i,x}(y)=\min(1,(d(y,x)-u_i)_+/v_i),\qquad
 \theta_{i,l}=2C_1 l/v_i,\qquad
 a^{\rm cap}_{i,y}=\psi(E_{2Hq_i}(y)),\\
 A_{i,D}=\max_{\substack{d(y,x)\le u_i+v_i\\ 16\le l\le q_i}}
 \Big[a^{\rm cap}_{i,y}\,p_{i,l}\big(d_{y,l}/(c_d l)\big)
                  -\pi_{i,x}(y)\Big]_+,\\
 h_{i,D}=\delta+(1-\delta)\max_{h\le i}A_{h,D}^2,\qquad
 \Sigma_{i,D}=\{0<A_{i,D}<1\}\cap{\cal F}_D^c .
 \end{gathered}                                                  \tag{IR20}
\]
\(l\) 只取二次幂。截断 \(\psi\) 在 \(K\) 以下为一、\(2K\) 以上为零。\(p_{i,l}\) 线性连接 \((0,0),(1/2,1-\theta_{i,l}),(1,1)\)，以后为一。所有 \(h_{i,D}\) 只读 \(D\)。按 RD24–26，若某项为正，则 \(E_{2q_i}(y)>\eta,\ E_{2Hq_i}(y)<2K\)，可条件到外壁更近的 \(D_{Hq_i}(y)\)。逐点估计后按中心与尺度取并，
\[
 P_D{\bf1}_{h_{i,D}>\delta}\le C(1+\beta+R')^C e^{-c\beta}
  \le\delta^2,\qquad P_D h_{i,D}^2\le 2\delta^2 .
 \tag{IR21}
\]
这一步必须用 RD24 的任意外壁版本。

好盒上若 \(A_{i,D}>0\)，IR14 第二行给距某个正项中心至多 \(C_1q_i\) 的满分点，尺度至多 \(M q_i=q_{i+1}\)。因此 \(A_{i+1,D}=1\)，该点已经在下一档内半径以内。若块内根 \(e\in\mathcal B_R(r)\)，IR14 第一行保证 \(A_{1,D}=1\)。由 RD27–28 同样的最大项比较，
\[
 \begin{aligned}
 &\Sigma_{i,D}\text{ 对固定 }D\text{ 两两不交},\qquad
  \Sigma_{i,D}\ \Longrightarrow\
        h_{i-1,D}=\delta,\quad h_{i+1,D}=1,\\
 &{|\nabla h_{i,D}|^2\over h_{i,D}}
     \le C q_i^{-2}{\bf1}_{\Sigma_{i,D}}+
           C{\bf1}_{{\cal F}_D} .                               
 \end{aligned}                                                   \tag{IR22}
\]
第一行约定 \(h_{0,D}=\delta\)，后继仅在 \(i<m\) 使用。具体而言，若活跃项有 \(Ml>q_i\)，直接用 \(2/(c_dl)\)。否则它距本档满分点至多 \(C_1l\)，与之比较得 \(1-p_{i,l}\le C_1l/v_i\)，只可能落在末段，导数至多 \(4C_1/(c_d v_i)\)。所有帽在好盒局部常值。任意场上 \(|\nabla A_{i,D}|\le C\) 用截断区 \(|d E_{2Hq_i}|^2\le C E_{2Hq_i}\)。有限最大值与截断用弱导数，同值集上导数几乎处处相同，零与一的水平集上导数几乎处处为零。先取累计最大值的作用是保证在例外场上也有 IR9 的逐场单调性。

### 3.4　小盒的条件均值与大盒的条件均值

记 \(V_i=V_{h_i}\)，\({\cal A}_i={\cal A}_{h_i}\)，\(Y_i=Y_{h_i}\)。这是大盒上的量。关键是下式没有大盒半径因子。对 IR17 的复时间范围，
\[
 \boxed{\quad
 V_i(f_z)\le\sum_D E_\rho h_{i,D}|Q_D f_z|^2\le C q_i^2,\qquad
 \sum_D E_\rho{\bf1}_{h_{i,D}>\delta}|Q_D f_z|^2\le C q_i^2 .
 \quad}                                                        \tag{IR23}
\]
第一步只需以 \(P_D f_z\) 作外部候选。基值费用由 \(\delta\) 乘 IR11 的平方支付，坏盒用 IR17。对余下配置，\(h_{i,D}>\delta\) 必有 \(A_{i,D}>0\)。取 §3.1 那一次 RD 估计中的首档小盒 \(d\)，其格块含任一正项的中心 \(y\)。因为 \(d\) 半径为固定倍的 \(\widehat q_i\)，有 \(d\subset D\)。按 IR14 第二行，存在尺度至多 \(\widehat q_i\) 的满分点，距 \(y\) 至多 \(C_1 q_i\)。它在小盒的满分内区，小盒帽由 IR15 保证为一。记这份小盒分数为 \(A_d\)，就有 \(A_d=1\)。所需读数的中心仍在大盒的 \(5R'\) 以内。无需假定整份小盒上所有更外档读数都好。

用 RD31 首档在射线参数 \(|z|\) 下的权 \(h_d^0\) 和相应均值 \(m_d^0\)。由 RD32–40a 的方差微分和积分，沿 \(|\arg z|\le\pi/6,\ |z|\le 2t_i\) 有
\[
 \sum_d E_\rho h_d^0|f_z-m_d^0 f_z|^2\le C q_i^2,\qquad
 P_d{\bf1}_{A_d=1}\le e^{-c\beta},\qquad
 {P_d[(h_d^0)^2]\over (P_d h_d^0)^2}\le2 .                       \tag{IR24}
\]
第一式只用首档，权重为一。RD38 沿射线保留 \(V'+Y/5\)，对 \(\sqrt{V+\varepsilon}\) 积分给 \(\sup V\le C R_0^2=O(q_i^2)\)，所以无需从梯度的时间积分反推方差。

对固定的一对 \(d\subset D\) 作分解，
\[
 \begin{aligned}
 E_\rho{\bf1}_{A_d=1}|Q_D f_z|^2
 &\le 2 E_\rho h_d^0|f_z-m_d^0 f_z|^2
       +2 E_\rho {\bf1}_{A_d=1}|m_d^0 f_z-P_D f_z|^2\\
 &\le 2 E_\rho h_d^0|f_z-m_d^0 f_z|^2
       +4 e^{-c\beta}\|Q_D f_z\|^2 .                             
 \end{aligned}                                                  \tag{IR25}
\]
第二行因两份条件均值的差只读 \(d^c\)，且差等于 \(m_d^0 Q_D f_z\)，可用 IR24 的条件二阶矩。对所有可能配对求和。一个小盒只落入有界个大盒，首项用 IR24。一个大盒虽有至多 \(C(1+R')^4\) 个小盒，第二项还带 \(e^{-c\beta}\)，由 IR11、13 足够支付。故 IR23 成立。这一步只用小盒覆盖大盒中**发生事件的地方**，并未把大盒方差直接换成许多小盒方差之和。

取 \(F_i=t_i^k H_0^k f_{t_i},\ b_i={\cal D}F_i\)，本节以后 \(b_i\) 的整数下标表示所选时刻的列。Cauchy 积分、IR17、23 及最小二乘给
\[
 \begin{aligned}
 &V_i(F_i)+t_i^2 V_i(H_0 F_i)
    +\sum_D E_\rho{\bf1}_{h_{i,D}>\delta}|F_i-m_D^{h_i}F_i|^2
       \le C_k q_i^2 ,\\
 &\|b_i\|\le C_k,\qquad
  \sum_D E_\rho{\bf1}_{{\cal F}_D}|(b_i)_D|^2\le e^{-cN}.
 \end{aligned}                                                  \tag{IR26}
\]
第三项可先把均值取成 \(P_D F_i\)。再用 \(m_D^{h_i}F_i-P_D F_i=m_D^{h_i}Q_D F_i\) 和 IR21 的稀有性，均值差成本为 IR11 平方乘 \(O(\delta^2)\) 及固定阶 Cauchy 常数。所有模长平方估计均对真实的整列成立。

## 4　定点界与不同辅助时刻的交叉

### 4.1　定点

IR10 取 \(v=w=F_i\)。主项用 IR26，余项用 IR13。内盒导数交叉项用两种估计。好盒上由 Cauchy、IR22、26 得
\[
 \begin{aligned}
 &\left|\sum_D E_\rho{\bf1}_{{\cal F}_D^c}
    \langle (b_i)_D,({\cal D}h_{i,D})(F_i-m_D^{h_i}F_i)\rangle\right|\\
 &\qquad\le C\sqrt{Y_i(b_i)}
       \left(\sum_D E_\rho
          {{\bf1}_{\Sigma_{i,D}}\over\beta q_i^2}
                        |F_i-m_D^{h_i}F_i|^2\right)^{1/2}
       \le C_k\sqrt{Y_i(b_i)/\beta}.
 \end{aligned}                                                   \tag{IR27}
\]
坏盒上把 \(h_{i,D}^{1/2}\) 放到标量一侧，另一侧用 IR22 及 IR26 第二行，仍为指数小。于是
\[
 {\cal A}_i(b_i)\le C_k q_i^2/t_i+C_k\sqrt{{\cal A}_i(b_i)/\beta}
                         +e^{-cN},\qquad
 {\cal A}_i(b_i)\le C_k(q_i^2/t_i+\beta^{-1}).
 \tag{IR28}
\]
对单档 \(m=1\)，块内坏根在好盒上有 \(h_{1,D}=1\)。在 \(T/2\le t\le3T/2\) 用同一份 \(h_{1,D}\)，由半径 \(t/8\) 的圆都在 IR17 的范围内，IR26–28 对 \(t^kH_0^k f_t\) 也成立。逐场逐根用一维区间估计
\(\sup|v|^2\le C T^{-1}\int(|v|^2+T^2|v'|^2)\)，并用
\(t\partial_t b_t^{[k]}=k b_t^{[k]}-b_t^{[k+1]}\)。得到 IR3。

### 4.2　先累加后续时刻，再支付过渡区

现在用多档，允许每档各取一个预定的 \(k_i\) 且 \(k_i\le k\)。置 \({\cal A}_0=0,\ h_{0,D}^{\rm base}=\delta\)。记
\[
 u_i=\lambda_i b_i,\qquad S_i=\sum_{j=i}^m u_j,\qquad S_{m+1}=0,\qquad
 {\cal X}=\sum_{i=1}^m({\cal A}_i-{\cal A}_{i-1})(S_i).
\]
由 IR9，每个增量非负，首项为 \({\cal A}_1(S_1)\)。精确展开得到
\[
 \begin{aligned}
 {\cal A}_1(S_1)\le {\cal X}
  &=\sum_i{\cal A}_i(u_i)+2\sum_{i<m}{\cal A}_i(u_i,S_{i+1}).
 \end{aligned}                                                    \tag{IR29}
\]
这相当于在每个 \(i,j\) 配对上使用较早档的二次型。每个二次型都包含盒外方差。

对后一个和式按 IR10 取 \(w=F_i,\ v=\sum_{j>i}\lambda_j F_j\)，并乘 \(\lambda_i\)。用 \(V_i\le V_j\) 和 IR26，有
\[
 \sum_{i<j}|\lambda_i\lambda_j|\,|V_i(H_0F_j,F_i)|
   \le C_k\sum_{i<j}|\lambda_i\lambda_j|q_i q_j/t_j
   \le {C_k\over\beta}\sum_i|\lambda_i|^2 .
 \tag{IR30}
\]
末步用 \(q_i/q_j=M^{i-j}\)。余项和例外项的上端是
\(C_k e^{-cN}(\sum_i|\lambda_i|)^2\)，因 \(m=O(\log\beta)\) 可忽略。对好盒的交叉项，这次把 \(h_{i,D}^{1/2}\) 放到 \(F_i-m_D^{h_i}F_i\) 一侧。IR22、26 给所有项绝对值和的上端
\[
 {C_k\over\sqrt\beta}\sum_{i<m}|\lambda_i|\sqrt{J_i},\qquad
 J_i=\sum_D E_\rho{\bf1}_{\Sigma_{i,D}}|(S_{i+1})_D|^2 .
 \tag{IR31}
\]

以下求和避免损失 \(\sqrt m\)。在 \(\Sigma_{i,D}\) 上，令 \(d_i=h_{i,D}-h_{i-1,D}\)，这里 \(h_{0,D}=\delta\)。有 \(d_i+d_{i+1}=1-\delta\ge1/2\)。由 \(S_{i+1}=S_i-u_i\)，逐场有
\[
 {\bf1}_{\Sigma_{i,D}}|(S_{i+1})_D|^2
 \le 4 d_i\bigl(|(S_i)_D|^2+|(u_i)_D|^2\bigr)
       +2d_{i+1}|(S_{i+1})_D|^2 .
 \tag{IR32}
\]
右侧在其余场也非负。IR9 给 \(d_i\) 乘盒内平方和由相应二次型增量支付，第一档直接用 \(d_1\le h_{1,D}\)。故
\[
 \sum_{i<m}J_i\le C\left({\cal X}+\sum_i{\cal A}_i(u_i)\right),
 \qquad
 \sum_i{\cal A}_i(u_i)\le C_k\beta^{-1}\sum_i|\lambda_i|^2 .
 \tag{IR33}
\]
第二式由 IR28。将 IR30–33 代回 IR29，用一次 Cauchy 和 Young，得
\[
 {\cal X}\le C_k\beta^{-1}\sum_i|\lambda_i|^2.
 \tag{IR34}
\]
首档覆盖 \(\mathsf P\)，未覆盖的坏盒上由 IR26 第二行及 Cauchy 合并，证明 IR4。权重可在知道热时与阈值后选取，仍须是实数，不能逐场逐根改变。IR9、29、32 三处缺少任一项都不能由各单时刻的上端直接得出 IR34。

## 5　标量局部化排除一份负方向

本节独立于 IR3–5。用 [PF5–7](../physical-force163/README.md) 的负根和配置分割。允许许多互不相同的确定边集 \(K\)，每个 \(K\) 的一格邻域都在相应的 \(D\) 内。先对一对 \(K,D\) 在给定 \(D^c\) 的条件律下工作。令 \(a=a_1(K)\)，在右架记主块最低根的负部，故 \(|\nabla a|\le C\)。若 \(|B_1(K)|\le C_2 s^{-2}\)，\(s\ge C_0\beta^{-1/5}\)，则支撑于 \(a\ge s/4\) 的标量 \(v\) 满足
\[
 P_D|{\cal D}_D v|^2\ \ge\ c s\, P_D|v|^2 .
 \tag{IR35}
\]
这里 \(C_0\) 按 \(C_2\) 取大。证明在每个三球上取直径 \(c' s\) 的平方和分割，乘起来后逐片冻结最低负方向 \(w\)。固定右架单位方向的 Haar 散度为零，沿该方向是测地线。由 PF7 的标量式
\[
 \beta^{-1} P_D|(X_w-\beta X_w S)v|^2
     = \beta^{-1}P_D|X_w v|^2+ P_D[B(w,w)|v|^2] .
\]
分割片的右架 Hessian 误差至多 \(C c's\)，另一项是分割导数的 \(C|B_1(K)|/(\beta(c's)^2)\)。依次取 \(c'\) 小、\(C_0\) 大，两项和低于 \(s/8\)。每条求导只需在 \(D\) 内积分，这也证明条件版本。与 PF10 的一形式不同，这里没有额外的 \(B\) 作用在标量值上，因而一份负方向已足够。

取 \(\chi\) 是 \(a\) 从 \(b\) 到 \(b+\Delta_0\) 的线性坡，前后分别为零和一。用 \(v=\chi\)，\(b\ge s/4\)，且 \(\Delta_0=C'/\sqrt{\beta s}\)，则
\[
 P_D{\bf1}_{a\ge b+\Delta_0}
    \le {C\over\beta s\Delta_0^2}\,P_D{\bf1}_{a\ge b}
    \le \tfrac12 P_D{\bf1}_{a\ge b}.
\]
在 \([s/4,s/2]\) 内迭代得
\[
 P_D{\bf1}_{a\ge s/2}\le C e^{-c N_s},\qquad N_s=\sqrt{\beta s^3}.
 \tag{IR36}
\]
此处的条件小量对每份外壁成立。只把它与 \(\|b_t\|\) 相乘不能排除负根。

### 5.1　带权方差的递推

先固定一个整格相对偏移 \(y\)，\(d(0,y)\le R+C/\sqrt s\)。对每个顶点 \(x\)，令 \(K\) 为以 \(x+y\) 为中心、半径 \(C'/\sqrt s\) 的边球，\(D\) 为以 \(x\) 为中心、半径 \(2R+C''/\sqrt s+10\) 的盒，\(C''\) 充分大。每块 \(K\) 都有 \(|B_1(K)|\le C_2s^{-2}\)。当 \(R\le L/100,\ C''/\sqrt s\ll L\) 时 \(D\) 半径小于 \(L/16\)。现在每个格点都有一盒，重叠至多 \(C(1+R+s^{-1})^4\)。下文 \(\mathcal Q\) 表示 \(C(1+R+\beta+T)^C\)，可逐式放大。IR11 的证明和 IR2 直接给
\[
 \sup_{0\le t\le2T,\ |\theta|\le\pi/6}
       \sum_D\|Q_D f_{t e^{i\theta}}\|^2\le \mathcal Q.
 \tag{IR37}
\]
初始直接按 \(L^4\) 个盒与 IR2 的 \(L^{-4}\) 相消。IR10 的余项只需多付重叠次数平方根。内盒主项和外部方差均按原定义保留，未乘重叠次数。

取 \(\delta_s=e^{-c_3 N_s}\)，由 IR36 选 \(c_3>0\) 充分小使右端不超过 \(\delta_s^2\)。取 \(\Delta=C_4/\sqrt{\beta s}\)，固定 \(C_4\) 充分大，\(J=\lfloor s/(2\Delta)\rfloor\)。对 \(1\le j\le J\) 令 \(\chi_j(a)\) 从 \(s/2+(j-1)\Delta\) 到 \(s/2+j\Delta\) 线性升至一，前后恒定。用
\[
 h_{j,D}=\delta_s+(1-\delta_s)\chi_j(a)^2,\qquad
 V_j=V_{h_j}(f_{te^{i\theta}}),\quad Y_j=Y_{h_j}(b_{te^{i\theta}}).
\]
本节的 \(V_0\) 取 IR37 的无权方差。\(V_j\le V_0\)，\(P_D h_{j,D}^2\le 2\delta_s^2\)。令 \(g_{j,D}=f_{te^{i\theta}}-m_D^{h_j} f_{te^{i\theta}}\)，有
\[
 \sum_D E_\rho{\bf1}_{\chi_j>0}|g_{j,D}|^2
                 \le 2V_{j-1}+\mathcal Q e^{-c N_s}.
 \tag{IR38}
\]
确实 \(\chi_j>0\) 时前一权恒为一。两个均值的差只读盒外，由 IR36–37 和条件二阶矩支付。第一步直接用 \(P_D\) 作前一均值。

在射线上用 IR10，主项带 \(2\cos\theta\)。导数交叉项用
\(|\nabla h_{j,D}|^2/h_{j,D}\le C\Delta^{-2}{\bf1}_{\chi_j>0}\) 及 IR38。另将 IR35 施于 \(\chi_j g_{j,D}\)，内盒导数满足 \({\cal D}_Dg_{j,D}=(b_{te^{i\theta}})_D\)。得
\[
 \begin{aligned}
 V'_j+Y_j &\le {C\over\beta\Delta^2} V_{j-1}
                                +\mathcal Q e^{-c N_s},\\
 c s V_j &\le Y_j+{C\over\beta\Delta^2} V_{j-1}
                                +\mathcal Q e^{-c N_s}.
 \end{aligned}                                                    \tag{IR39}
\]
第二式的基值部分用 \(\delta_s\sum_D\|g_{j,D}\|^2\le C\delta_s\mathcal Q\)。第一式的外壁部分用 IR10、IR37。可见每层右侧紧接前层的系数只有 \(C s/C_4^2\)，不含盒体积或外部求导次数。

选 \(C_4\) 大到可合并成
\[
 V'_j+\lambda s V_j+\tfrac12 Y_j
      \le \tfrac14\lambda s V_{j-1}+\mathcal Q e^{-c N_s}
 \tag{IR40}
\]
其中 \(\lambda>0\) 固定。在 \(0\le t\le 2T\) 上，
\[
 V_j(t)\le C\mathcal Q\bigl(e^{-\lambda st/2}+2^{-j}
                                  +s^{-1} e^{-c N_s}\bigr).
 \tag{IR41}
\]
代入右端可逐层比较。初值和 \(j=0\) 用 IR37，乘 \(e^{\lambda st}\) 即证。代回 IR40 并从 \(T/4\) 积到 \(2T\)，因 \(J\ge cN_s\)，
\[
 \int_{T/4}^{2T}Y_J(t)\,dt\le\mathcal Q
           \left(e^{-c sT}+e^{-c N_s}\right) .                   \tag{IR42}
\]
最后权在 \(a\ge s\) 时为一。以上优先对各盒求和后再作递推，因此 \(\mathcal Q\) 的幂不会随 \(J\) 上升。

按 [RD40c](../physical-rings166/DISTANCE.md)，对 \(u\in[T/2,3T/2]\) 在半径 \(T/8\) 的复圆盘积分，盘在上述扇形和径向区间内。正交的解析幂次给 \(T^k H_1^k\) 的相同事件上端，再逐根用一维区间估计。先得到固定偏移的 IR6。若 \(a_1(K_R(e))\ge s\)，取一次 PF5 的空间平方分割，半径 \(C'/\sqrt s\)，误差至多 \(s/2\)。对支撑在 \(K_R(e)\) 的负方向至少有一个分片的型商不超过 \(-s/2\)，其中心距根至多 \(R+C'/\sqrt s\)。将刚才整个证明的阈值换成 \(s/2\)，预先加大 \(C_0\)，并对至多 \(C(1+R+s^{-1})^4\) 个偏移取并，得 IR6。

## 6　原定时刻的完整 Hessian

证明 IR7。取 IR3 的单档尺度 \(q\asymp Q\)，令 \(R_0=A(R+\beta^2)\)。对每个顶点 \(x\) 用 [RD41](../physical-rings166/DISTANCE.md) 的 \(W_x\)，空间半径为 \(R_0\)，所读二次幂尺度至多 \(q\)，大作用上帽恒取一。即先按 RD25 用距离分数减去从 \(3R_0\) 到 \(4R_0\) 的空间罚项，再与每个读数 \(\vartheta(\tau_{y,l}/s_l)\) 减去同一罚项取正部最大值。函数 \(\vartheta\) 从 \(1/2\) 到一平滑升到一。因此每个场上
\[
 \begin{aligned}
 &e\in\mathcal B_R(r)\ \Longrightarrow\
      W_{x_g}=1\quad(d(x_g,x_e)\le 3),\\
 &|W_x-W_{x'}|\le C/R_0\quad(d(x,x')\le2),\\
 &|\nabla W_x|^2\le C/q^2+Cq^2{\bf1}_{\mathcal F_x^0}.
 \end{aligned}                                                    \tag{IR43}
\]
\(\mathcal F_x^0\) 表示 \(6R_0\) 内有相应读数达到 \(s_l/2\)。第一行对读数好时用 IR14，读数不合格时用 \(\vartheta\)。第二行只比较罚项，第三行沿用 IR22 的最大项比较。若 \(W_x>0\)，则 \(\mathcal F_x^0\) 发生或 \(6R_0\) 内有一份 \(E_{2q}>\eta\)。故可对后一事件再用一次 IR3，阈值 \(\eta\)、内半径 \(\lceil q/2\rceil\)、外半径 \(6R_0\)。该次调用只用 §2–4，预先缩小两套常数中的 \(c_r,c_t,\gamma\) 即可。前一事件用 RD9、谱带外衰减，仍有 IR13 的余量。对 \(u=b^{[k]}_t,\ T/2\le t\le3T/2\) 于是有
\[
 \|Wu\|^2\le C_k Q^2/T,\qquad
 \beta\mathfrak h(Wu)
 \le C_k\{\beta/T+q^{-2}+\beta/R_0^2\}+e^{-cN}
 \le C_k\beta/T .                                               \tag{IR44}
\]
第二式用 PF12 的精确乘积式，\(\|H_1u\|\le C_k/T\)，\(B\) 仅有有界个共面异边块。读数尾对固定阶热导数可直接由谱定理在带内和带外分别估计。

取 \(s=C_0\beta^{-1/5},\ \ell=\lceil C'/\sqrt s\rceil,\ m_e=a_1(K_\ell(e))\)。用 PF5 在 \(M_0=B+\operatorname{diag}(m_e I)\) 上有 \(-C s I\preceq M_0\preceq48 I\)。故逐场
\[
 |Bv|^2\le C\langle v,Bv\rangle+C s|v|^2+
                            C\sum_e m_e|v_e|^2 .
 \tag{IR45}
\]
用 \(x^2\le48x+C s\) 于该谱段，另用 \(0\le m_e\le24\)。标量积 \(\langle v,Bv\rangle\) 也有下端 \(-C s|v|^2-\sum_e m_e|v_e|^2\)。在 \(v=Wu\) 上，\(\{m_e\ge s\}\) 由 IR6 支付，余者用 \(s\|v\|^2\)。结合 IR1 和 IR44，
\[
 \|\nabla(Wu)\|^2+\beta\|B(Wu)\|^2
  \le C_k\{\beta/T+\beta s Q^2/T\}+O(\beta^{-10}) .
 \tag{IR46}
\]
当 \(T=c_t\beta^{3/2}/\log\beta\)，\(Q^2\le C\sqrt\beta\)，即有 IR7 的阶。在 \(\mathcal B_R(r)\) 上，IR43 保证 \(B(Wu)_e=(Bu)_e\)，且 \(W_{x_e}=1\) 的水平集上弱导数几乎处处为零。对 \(k,k+1\) 使用相同乘子和一维区间估计即得 IR7。这个证明没有对 \(W\) 求配置二阶导数，也没有在坏根上假定 \(B\) 逐场非负。

若只有 IR3 的 \(O(1/\beta)\) 界且没有 IR6，IR45 中的 \(m_e\) 项乘 \(\beta\) 仍可能有常数大小。这里的改进去掉了这笔费用。剩下的情形容许稳定作用 Hessian 存在局部近核。由 \(Bu\) 小反推 \(u\) 小还需要对这些向量的额外控制。

## 7　平均后仍为一张标量表

对 IR5 的时间列，任一固定 \(0<\sigma<1/4\) 时可以把 \(q_1\) 再提高到至少 \(\beta^\sigma\) 的最小二次幂，只要仍有 \(q_1=o(\sqrt{T/\beta})\)。相应重取 \(m\)。用原列无负权的平均，
\[
 \begin{gathered}
 \bar g=m^{-1}\sum_i e^{-t_iH_0}g,\qquad
 \tilde g_j=\phi(\bar g_j),\qquad Z_*=XL^2,\\
 \|\bar f-f\|^2\le C T,\quad \|\bar b\|^2\le C,\quad
 \sqrt{\beta\mathfrak h(\bar b)}
             \le C\sqrt\beta\,m^{-1}\sum_i t_i^{-1/2}
             \le {C\over m q_1},\\
 \|H_1\bar b\|\le C/(m t_1).
 \end{gathered}                                                  \tag{IR47}
\]
\(\phi\) 沿 SU34，在 \([0,3/4]\) 取零，在 \([7/8,1]\) 取一，光滑单增。正 Markov 平均保证 \(\bar g_j\ge0,\ \sum_j\bar g_j^2\le1\)。因此 \(\tilde g_j\) 闭支撑互斥。取平移多数的 CF2 版本时，沿 SU29、34 的原硬片号 \(A\) 得
\[
 \|\bar g-g\|^2\le C T/Z_*,\qquad
 1-\sum_j\|\tilde g_j\|^2\le C/X,\qquad
 \rho(\tilde g_{A(U)}(U)\ne1)\le C/X .
 \tag{IR48}
\]
这用 \(T=o(L^2)\) 及 CF2 原有的错读上端。若对中心和点群再作有限对称，只能使用相应的原号及其错读条件。

**逐面费用。** 固定任意 \(a>0\) 和有限格步 \(h\)。令 \(\Pi_a(e)\) 表示距 \(x_e\) 至多 \(h\) 有一张 \(k_p\ge a\) 的事件。IR5 取 \(a_0=a\)，\(R\ge h+4\)，得
\[
 \beta E_\rho\sum_{p:k_p\ge a}\sum_{e\in p}|\bar b_e|^2
 + E_\rho\sum_e{\bf1}_{\Pi_a(e)}|\nabla\bar b_e|^2\le C_a/m+o(1).
 \tag{IR49}
\]
第一项按有界面度。第二项取 §6 的 \(W\)，改成最小固定尺度 \(q\ge16\) 并把 \(R_0\) 取到 \(A\beta^2\)，内区覆盖 \(\Pi_a\)。其正支撑被另一固定阈值和固定小盒的 \(A'\beta^2\) 邻域及读数尾覆盖，故 \(\beta\|W\bar b\|^2\le C_a/m\)。若为两套阈值需要更大首档或更大的 \(M\)，一开始就取共同上端。用 PF12 及 \(\|H_1\bar b\|\le C/(m t_1)\)，得
\[
 \beta\mathfrak h(W\bar b)
       \le C\{\beta/(m t_1)+\|{\bf1}_{W>0}\bar b\|^2
                   +\beta/R_0^2\}+o(1).
\]
这里用固定 \(q\) 时读数枝和距离枝都有绝对 Lipschitz 上端，零水平集导数为零。再用 \(B\succeq-24 I\) 就得 IR49。因而在 [WF21–22](../physical-forms162/README.md) 的原精确梯度恒等式中，高作用面上的有向括号、负半迹项及线性化曲率平方都可分别按绝对值丢去。每项只涉及同面四边的有界双线性型，故由 IR49 第一项支付。没有将这个逐面结论移回 IR7 的单一时刻。

对热平滑后再取 \(\phi\) 的表，链式法则给
\[
 {1\over\beta}E_\rho\sum_j|d\tilde g_j|^2\le C/Z_*,
 \qquad
 {1\over\beta}E_\rho\sum_j
        |{\mathsf P}d\tilde g_j|^2\le {C\over Z_*\beta m}.
 \tag{IR50}
\]
保留格协变项时，IR3 在每一档 \(t_i\) 对
\(r'=\lfloor c'\beta^{1/4}\rfloor\) 和小固定阈值给
\(I_{r'}(t_i)\le C\sqrt\beta/t_i\le C/\sqrt\beta\)。由 RI24–25 和凸性，\(\|D_U\bar b\|^2\le C/\sqrt\beta\)，这里 \(D_U\) 表示格协变差分。因 \(\phi'\) 对同列所有格点相同，IR50 第二式的 \({\mathsf P}\) 平方可换成 \(A_U=D_U^*D_U\) 的型，右侧相应换成 \(C/(Z_*\sqrt\beta)\)。例如满足 [RI30–31](../physical-rings166/README.md) 平衡、速度和重复核条件的运动，其水平协方差若乘 \(\beta\) 后至多
\[
 c_s I+d_s A_U+e_s\mathsf P,\qquad c_s,d_s,e_s\ge0,
\]
可取
\[
 \omega^2=\left(\int_0^{t_{\rm run}}
          \sqrt{c_s+d_s/\sqrt\beta+e_s/(\beta m)}\,ds\right)^2 .
\]
原首末号相合率若 \(\le X^{-\tau}\) 且 \(\omega^2\le c Z_*\)，则同一可逆整步的重复次数满足 \(k_{\rm run}\omega^2\ge c_\tau Z_*\log X\)。这是使用实际原片读数的必要条件。没有从局部速度上端证明相合率小。

**失配有正下端的支。** 在 SU29 的 \(X-O(1)\) 个归一原号上，令 \(H\) 为等距的标量源，\(D_0={\cal D}H,\ \bar D=m^{-1}\sum_i{\cal D}e^{-t_iH_0}H\)，沿 SU29 取 \(P_s=\Pr(A(U_0)\ne A(U_s))\)。由列缩放和 IR5，
\[
 L^2\operatorname{tr}(\bar D^*\mathsf P\bar D)\le C/(\beta m),
 \qquad L^2\operatorname{tr}(D_0^*D_0)\le C .
\]
若 \(q\) 是 \(\bar D^*\bar D\) 小于 \(\eta'/Z_*\) 的根数，则在这个低根空间内
\(\|{\cal D}e^{-T H_0}Hz\|\le\|\bar D z\|\)，因为非负谱乘子平均不小于 \(e^{-T\lambda}\)。故 [SU31–33](../physical-screen165/README.md) 直接给
\[
 P_s\le {5\over4M_A}\big\{M_A-q+
        2q(CT/L^2+s\eta'/Z_*)+C\big\},\qquad M_A=X+O(1).
\]
从余下空间再删 \(\bar D^*\mathsf P\bar D>\eta'\xi/(\beta Z_*)\) 和 \(D_0^*D_0>1/(\omega' Z_*)\) 的根，至多删 \(CX(1/(m\eta'\xi)+\omega')\) 个。于是存在同一精确梯度空间 \(\mathcal L\) 使
\[
 \begin{aligned}
 {\dim\mathcal L\over X}
 &\ge {4\over5}P_s
  -C\left(X^{-1}+T/L^2+s\eta'/Z_*+{1\over m\eta'\xi}+\omega'\right),\\
 v\in\mathcal L,\quad\|v\|=1
 &\ \Longrightarrow\
   \beta\|\mathsf P v\|^2\le\xi,\qquad
   \beta\mathfrak h(v)\le C/(\eta'\omega' m^2 q_1^2).
 \end{aligned}                                                  \tag{IR51}
\]
最后一项按 IR47 证明，初始列范数与留存梯度范数之比至多 \(1/\sqrt{\eta'\omega'}\)。取 \(\eta'=\xi=\omega'=m^{-1/3}\)。若某个 \(s=O(Z_*)\) 有 \(P_s\) 正下端，则至少 \(\Omega(X)\) 维在所有单位方向上一致有 \(\beta\|\mathsf P v\|^2=o(1)\)，同时保留精确性、水平性及 \(\beta\mathfrak h(v)=o(1)\)。IR49 的逐面项也能在这些方向上一致去掉。这里没有把整表估计直接除以任一可能极小的列范数。


## 8　对同一原号先作一次条件重抽

以下给能把单一指定时间的高作用费用降到任意次幂的**换形版**。只改待扩散的标量表。原 Wilson 律、原边、硬号、已选物理层及扩散算子均不改。先给有限格的一般构造，再在 §10 证明它可放进 CF2–3 的选表步骤。特别地，无须丢掉任一种整数盒宽的条件 KL。

**单时刻结论。** 固定 \(a_0>0\)。存在 \(b,c_q,c,C>0\) 和同一个正 Markov 算子 \(\mathsf K\)，与平移和规变交换。可让它还与中心及点群交换。对 IR2 的 \(f\) 有
\[
 \begin{aligned}
 &\|\mathsf K f-f\|^2\le C q^2,\qquad
  \|{\cal D}\mathsf K f\|\le\|{\cal D} f\|+Cq/\sqrt\beta,
       \qquad q=2^{\lfloor\log_2(c_q\beta^{1/4})\rfloor},\\
 &\sum_x\|Q_{D_\ell(x)}\mathsf K f\|^2\le C\ell^6,
                     \qquad 1\le\ell\le L/16 .
 \end{aligned}                                                   \tag{IR52}
\]
特别是平移不变输入保留 IR2 的逐盒方差。令 \(F=\mathsf K f\)，也允许在其后作任意一致 Lipschitz、在零点取零的光滑逐列函数。可按列缩放自变量再逆向缩放函数值，所需的只是合成函数的统一 Lipschitz 常数。设
\[
 u_s={\cal D}e^{-sH_0}F,\qquad u_s^{[k]}=s^kH_1^k u_s .
\]
对 \(1\le r\le q/8,\ 1\le R\le\exp(b\sqrt\beta/3)\) 以及 \(\beta\le T\le\beta^{3/2}\) 有
\[
 \boxed{\qquad
 E_\rho\sum_{e\in\mathcal B_R(r)}\sup_{T/2\le s\le3T/2}
     |u_{s,e}^{[k]}|^2\le C_k\exp(-c\beta^{3/2}/T).
 \qquad}                                                        \tag{IR53}
\]
固定 \(N\) 后在 \(T=c_t\beta^{3/2}/\log\beta\) 取 \(c_t<c/(N+1)\)，右侧为 \(o(\beta^{-N})\)。若 \(T=o(\beta^{3/2}/\log\beta)\) 且 \(T\ge\beta\)，同一张表给所有固定幂的结论。选表不读 \(T,k,r,R\)。当 \(T\) 到达固定正倍的 \(\beta^{3/2}\) 时 IR53 只给常数界。

### 8.1　隔开各块的外壁

取 \(q\ge16\) 如 IR52。沿 IR14 取读数、满分和阈值，必要时缩小 \(\eta\)。选固定 \(K\) 足够大，再选 \(J'>10,\ J>2J'+10,\ H>100J\)，最后取 \(c_q\) 足够小。要求 IR15 对 \(q_*=q\) 成立，并要求每一 \(y\) 有
\[
 \mathcal C_y=\{E_{4q}(y)\ge\eta/4,\ E_{Jq}(y)\le4K\},
 \quad d_y=D_{J'q}(y),\qquad
 P_{d_y}{\bf1}_{\mathcal C_y}\le e^{-c_1\beta}.                 \tag{IR54}
\]
这只用 RD21–24。具体在 \(20q\) 到 \(J'q-2\) 找壁，按 \(4K\) 选 \(J'\) 足以使重填价至多 \(\eta/8\)。分子事件的降作用量至少 \(\eta/8\)，且所有触及 \(d_y\) 的面价总和至多 \(4K\)。分母照用 RD22。这里 \(d_y\) 小于读帽的盒，帽本身无需对 \(d_y\) 可测。

每轴把圆分成整数长度在 \([B_0,2B_0]\) 的段，
\[
 B_0=\lceil e^{b\sqrt\beta}\rceil,\qquad
 R_0=\lceil e^{b\sqrt\beta/2}\rceil,\qquad
 \delta=e^{-d_*\beta},\quad 0<d_*<c_1/4 .                     \tag{IR55}
\]
下文选 \(b>0\) 足够小。各乘积块削去十层格点，剩余长方体内两端均在的正边组成 \(D\)。不同 \(D\) 没有共同作用面，外部共面边界也互不相交。按确定的平移 \(\tau\) 处理一份分块，最后再平均。每个 \(D\) 内、距分块缝至少 \(10Hq\) 的点上取极大 \(q\) 分离网 \(\mathcal Z_D\)，覆盖这片深部至距离 \(q\)，所有网和块随分块一起移。可对整套几何另取有限点群平均。若反向引起面基点移动，至多差两步，下面把半径 \(3q\) 的平台增到 \(3q+3\)，外缘仍为 \(4q\)，帽内缘同样留三步即可。下文对几何变换的单份论证可用其自身坐标。

对网心定义两只加权面价 \(A_y=\sum_p\gamma_{yp} k_p,\ C_y=\sum_p\zeta_{yp} k_p\)。权重取值在 \([0,1]\)，只依赖基点，在 \(3q+3\) 及 \(Jq+3\) 内各为一，分别在 \(4q\) 及 \(2Jq\) 外为零，中间线性下降，空间 Lipschitz 常数至多 \(C/q\)。取光滑单调函数 \(0\le\alpha,\psi\le1\)，前者在 \(\eta/2\) 以下为零、\(\eta\) 以上为一，后者在 \(2K\) 以下为一、\(4K\) 以上为零。置
\[
 a_y=\alpha(A_y)^2\psi(C_y)^2,\qquad
 h_D=1-(1-\delta)\prod_{y\in\mathcal Z_D}(1-a_y),\qquad
 {\cal U}_D=\{h_D>\delta\}.                                   \tag{IR56}
\]
全部只读 \(D\)，且 \(a_y>0\) 蕴涵 \(\mathcal C_y\)。有
\[
 \begin{aligned}
 &P_D{\bf1}_{{\cal U}_D}\le C B_0^4e^{-c_1\beta}\le\delta^2,
       \qquad P_D h_D^2\le 2\delta^2,\\
 &|d h_D|^2\le C{\bf1}_{{\cal U}_D}.
 \end{aligned}                                                 \tag{IR57}
\]
第一行用 \(d_y\subset D\) 和条件塔。第二行按有界面度有 \(|d A_y|^2\le C A_y\)，对 \(C_y\) 同样。又 \(A_y\le C_y\)，因而 \(|d a_y|^2\le C a_y\)。同一条边只涉及有界多个网心，最后用 \(\sum_y a_y\prod_{z\ne y}(1-a_z)^2\le1\)，可按独立 Bernoulli 恰有一次成功来读。

沿 IR8 写 \(m_D=m_D^{h_D},\ V_D(f)=E_\rho h_D|f-m_D f|^2\)。定义
\[
 K_D f=f-L_D^{h_D}f=(1-h_D)f+h_Dm_D f,\qquad
 K^\tau=\prod_D K_D,\qquad \mathsf K=E_\tau K^\tau .
 \tag{IR58}
\]
这里 \(E_\tau\) 含所选的有限对称平均。每个 \(K_D\) 是保持原律的可逆 Markov 核。由 \(0\le V_D(f)\le\|Q_Df\|^2\) 得 \(0\preceq K_D\preceq I\)。同份分块各核交换，因条件密度只另读一层外壁。有限格上分母严格为正，光滑输入仍光滑。点规和中心变换保持面价、积 Haar 及每个条件核。

### 8.2　换形的价格与梯度

令 \(G_D=D_{100 B_0}(x_D)\)，其中 \(x_D\) 取块中点。若 \(\widetilde D=D,G_D\)，则
\[
 E_\rho{\bf1}_{\mathcal C_y}|f-P_{\widetilde D} f|^2
 \le 2\|Q_{d_y} f\|^2+2 e^{-c_1\beta}\|Q_{\widetilde D}f\|^2 .   \tag{IR59}
\]
这是先减去 \(P_{d_y}f\)，再把第二项条件到 \(d_y^c\)。全网心数至多 \(C L^4/q^4\)。由 IR2、IR57 和 IR59，
\[
 \begin{aligned}
 &\sum_D\|Q_{G_D} f\|^2\le C B_0^2,\qquad
 \sum_{D,y\in\mathcal Z_D} E_\rho{\bf1}_{\mathcal C_y}
                      |f-P_{\widetilde D}f|^2\le C q^2,\\
 &\sum_D\{V_D(f)+E_\rho{\bf1}_{{\cal U}_D}|f-m_D f|^2\}
                  \le C q^2,\qquad
 \|K^\tau f-f\|^2\le\sum_D V_D(f).
 \end{aligned}                                                   \tag{IR60}
\]
确实 \(P_D h_D^2/(P_D h_D)^2\le2\)，故
\(\|m_D f-P_Df\|^2\le2\|Q_D f\|^2\)。此差乘 \({\bf1}_{{\cal U}_D}\) 后积分又得 \(\delta^2\)。\(V_D\) 可直接试 \(P_D f\) 再加 \(\delta\|Q_Df\|^2\)。末式在联合谱上用 \((1-\prod t_i)^2\le\sum(1-t_i)\) 于 \([0,1]\)。

对 \(K_D\) 求导，在内边和外边分别得
\[
 \begin{aligned}
 ({\cal D}K_D f)_D
    &=(1-h_D)(b_0)_D-({\cal D}h_D)(f-m_D f),\\
 ({\cal D}K_D f)_e
    &=K_D (b_0)_e-\sqrt\beta\,h_D\,m_D[(f-m_D f)d_eS],
                                      \qquad e\notin D .
 \end{aligned}                                                   \tag{IR61}
\]
第二行的附加项只在外部共面边界出现。因 \(P_Dh_D^2/P_D h_D\le2\delta\)，逐边力至多六，故该项平方积分至多 \(C\beta\delta V_D(f)\)。一根边最多只收到一块的内边或边界附加项，其他核可交换到求导之后作收缩。主项平方和至多 \(\|b_0\|^2\)，附加项的平方和由 IR57、IR60 给
\[
       C(\beta^{-1}+\beta B_0^3\delta)q^2 .
\]
于是得到 IR52 第一行，且每个 \(K^\tau\) 均有此界。若 \(e\in D\) 且有 \(a_y=1\)，则 \(h_D=1,\ d h_D=0\)。其他核不读 \(e\) 也不改变该事件。因此在这个事件上 \(({\cal D}K^\tau f)_e=0\)。以上对型域输入可按固定格上的光滑逼近取限。

### 8.3　小盒方差不丢幂次

先固定一份分块，记 \(d=D_\ell(x)\)。只取与 \(d\) 相交或共面的块构成近块。其余核与 \(P_d\) 交换，可用收缩略去。若 \(\ell\ge B_0\)，直接用
\[
  \|Q_d K^\tau f\|^2\le
       2\|Q_d f\|^2+2\sum_{D\ {\rm 近}}V_D(f).
\]
每块至多给 \(C\ell^4\) 个 \(x\) 使用。按 IR60 求和即得 \(C\ell^6\)。

现设 \(\ell<B_0\)，近块数有绝对上端。逐个作近块核，某一步输入记 \(g\)，它是 \(f\) 经其余若干近块核的像。此步 \(G=G_D\) 含 \(d\) 和所有近块，与 \(x\) 无关。于是 \(P_G g=P_G f\)，\(\|Q_G g\|\le\|Q_G f\|\)。对给 \(d^c\) 后条件独立同律的两场 \(U,V\)，差记 \(\Delta g=g(U)-g(V)\)。写 \(h=h_D,\ P=P_G f\)，有恒等式
\[
 \begin{split}
 \Delta(K_Dg)={}&(1-h(U))\Delta g
      +(h(V)-h(U))(g(V)-P)\\
    &+h(U)(m_Dg(U)-P)-h(V)(m_Dg(V)-P).
 \end{split}                                                     \tag{IR62}
\]
首项平方积分至多 \(2\|Q_dg\|^2\)。末行平方积分至多 \(C\delta^2\|Q_G f\|^2\)，因为 \(m_D g-P\) 只读 \(D^c\) 且 IR57 控制二阶矩。对 \(x,D\) 求和，末项合计至多 \(C\delta^2 B_0^6\)。中间项若需对调 \(U,V\)，可另付一次 \(C\|Q_dg\|^2\)。

取足够小的固定 \(c_0>0\)。若 \(c_0q\le\ell<B_0\)，仅当某个读到 \(d\) 的 \(a_y\) 在一场上非零，才可能有 \(\Delta h\ne0\)。把中间项中 \(g\) 的取值移到这同一场，再用
\[
 E_\rho{\bf1}_{\mathcal C_y}|g-P|^2
          \le E_\rho{\bf1}_{\mathcal C_y}|f-P|^2 .
\]
此处 \(\mathcal C_y\) 及 \(P\) 均由前面的核固定。每个网心只给 \(C(\ell+Jq)^4\le C\ell^4\) 个 \(x\) 使用。IR60 给 \(C\ell^4 q^2\le C'\ell^6\)。

若 \(1\le\ell<c_0q\)，有变化的 \(a_y\) 离块缝足够远，故只可能有一个近块，此时 \(g=f\)。若没有变化，中间项为零即可。令 \(S_d\) 为所有触及 \(d\) 的面价和，\(t=(\ell/q)^2\)，\(S_{\min}\) 为给定 \(d^c\) 后的最小值。任意外部都有
\[
 \begin{split}
 P_d\{S_d-S_{\min}\ge t,\ S_d\le K\}
 &\le\exp\!\left[-\beta t/2+
 C_K\ell^4(1+\log(q/\ell))+C\ell^3\log\beta\right]\\
 &\le e^{-\beta t/4}\le e^{-c_2\sqrt\beta}.
 \end{split}                                                     \tag{IR63}
\]
第一行以 \(m=2\ell+1,\ \lambda=t/[2(K+t)]\) 代 RD22–23，保留 \(c_{\lambda\beta}\le C(\lambda\beta)^{-3/2}\)，因 \(\lambda\beta\gtrsim\sqrt\beta\)。除以 \(\beta t\)，两个正误差分别至多
\(C_K(q^4/\beta)(\ell/q)^2(1+\log(q/\ell))\) 和 \(C q^3\log\beta/\beta\)。前者可预先缩小 \(c_q\)，后者趋零。这里若保留整个体积乘 \(\log\beta\) 的代价，就不能取当前的 \(q\)。

两场有一场落在 \({\cal K}\) 时，用 IR2、IR15 的上端，总计 \(O(e^{-c\beta})\)。余下两场的 \(S_d\) 均至多 \(K\)，涉及的 \(\psi\) 都为一。若 \(|\Delta S_d|\ge t\)，较大者满足 IR63 的事件。在 \(g(V)-P=f(V)-P\) 中加减 \(P_d f\)，条件到 \(d^c\)，中间项平方积分至多
\[
 C\|Q_d f\|^2+C e^{-c_2\sqrt\beta}\|Q_G f\|^2 .
\]
后项对 \(x,D\) 求和至多 \(C e^{-c_2\sqrt\beta}B_0^6\)，令 \(6b<c_2\)。

余下情形 \(|\Delta S_d|<t\)。把较大者放在 \(U\)，中间项中的 \(f\) 也移到 \(U\)。对读到 \(d\) 的各 \(A_y\)，用面权在所有触及 \(d\) 的面上相差至多 \(C\ell/q\)，
\[
 \begin{aligned}
 |\Delta A_y|&\le |\Delta S_d|+
               C(\ell/q)(S_d(U)+S_d(V))\le\eta/4,\\
 |\Delta A_y|^2&\le C_K t S_d(U),\qquad
 |\Delta h|^2\le C_K t S_d(U)
       \sum_{y:\ d\ {\rm 触及读区}}{\bf1}_{\mathcal C_y(U)} .
 \end{aligned}                                                   \tag{IR64}
\]
第一行按 \(K,\eta\) 缩小 \(c_0\)，第二行用 \(|\Delta S_d|^2\le t S_d(U)\)。若 \(a_y\) 变化，则 \(A_y\) 至少在一场上大于 \(\eta/2\)，故 \(U\) 场必有 \(E_{4q}(y)\ge\eta/4\)。网心读区以外的帽变化已排除，当前有界个读区的乘积差用 Lipschitz 界即可。固定 \(y\) 后，所有相关 \(x\) 的 \(S_{D_\ell(x)}(U)\) 之和至多 \(C\ell^4 E_{3Jq}(y;U)\le CK\ell^4\)，这是逐面数实际出现次数。再用 IR60，IR64 贡献至多 \(C t\ell^4 q^2=C\ell^6\)。

由 IR62 迭代有界次，再对 \(x\) 求和，得到 IR52 第二行。每个出现的 \(\|Q_d g\|^2\) 都可回代前一步，至多产生固定倍数。最后用 Jensen 对 \(\tau\) 平均，平移不变时再除以 \(L^4\)。


## 9　从零梯度区域到指定时间

### 9.1　根的分数

对每个根的起点 \(x\) 定义同一分数 \(W_x\)，不依赖所抽分块。用 RD25 的原式，在 IR20 的符号中取 \(u_i=3R_0,\ v_i=R_0,\ q_i=q\)，保留从 \(K\) 到 \(2K\) 的作用帽，取 \(W_x=A_{i,D}\)。记 \({\cal F}_x\) 为 \({\cal K}\) 或 \(5R_0\) 内某个 \(16\le l\le q\) 的二进读数达到 \(s_l\)。IR14 和 RD27–28 给
\[
 \begin{aligned}
 &0\le W_x\le1,\quad |W_x-W_{x'}|\le C/R_0\quad(d(x,x')\le2),\\
 &|dW_x|\le C,\qquad |dW_x|\le C/q\quad\text{于 }{\cal F}_x^c,\\
 &e\in\mathcal B_R(r),\ {\cal F}_{x_e}^c
      \ \Longrightarrow\ W_{x_e}=1,\\
 &W_x>0\ \Longrightarrow\
     \exists y,\ d(x,y)\le4R_0,\quad E_{2q}(y)>\eta,\
                                    E_{2Hq}(y)<2K .
 \end{aligned}                                                   \tag{IR65}
\]
空间差只来自罚项，约束半径以外正部自动为零。第三行的满分点在 \(R+64q<3R_0\) 内。最后一行适用于所有场，包括读数例外。

固定 \(e\) 与 \(U\) 使 \(W_{x_e}>0\)。若 \(x_e\) 离所抽分块的缝超过 \(8R_0\)，则最后一行的见证点有同块网心 \(z\) 距它至多 \(q\)。故 \(A_z>\eta,\ C_z<2K,\ a_z=1\)。有限点群像的坐标裕量已在 §8.1 留出。由 IR61 得这份分块的梯度根为零。每个固定根靠缝的平移比例至多 \(CR_0/B_0\)。对平均核逐场逐根用 Cauchy，再用 IR52 的单份能量上端，得到
\[
 \boxed{\quad
 E_\rho\sum_e{\bf1}_{W_{x_e}>0}|u_{0,e}|^2
             \le C R_0/B_0\le C e^{-c_3\sqrt\beta}.
 \quad}                                                        \tag{IR66}
\]
逐列 Lipschitz 后处理只增加固定因子。这里要先平均标量再平方，不能预设每份分块在自身缝附近的梯度也等分。

对任意 \(s\ge0\)，另有
\[
 E_\rho\sum_e{\bf1}_{{\cal F}_{x_e}}|u_{s,e}|^2
      \le C(e^{-c_4\sqrt\beta}+e^{-c_4 s}) .                     \tag{IR67}
\]
对 \({\cal K}\)，在 \(s\ge1\) 用 PF36 的一步上端 \(\sup|u_s|\le C\sup|F|\) 和 IR15，向量值时对每列用同一个正 Markov 方差式再求和。对读数，先投到 \([0,1]\) 谱带，每个根至多有 \(C R_0^4(1+\log q)\) 个相对偏移及尺度。RD9 的指数至少 \(c\beta/q^2\)，预先缩小 \(b\) 即可。带外用 \(e^{-s}\) 的算子范数，不再计相对偏移。小于一的时间只需范数上端。

### 9.2　两段时间上的指数乘子

给 \(0<p\le R_0\)，令 \(m_e=\exp[-p(1-W_{x_e})]\)，\(Y(s)=\|m u_s\|^2\)。由 IR66，
\(Y(0)\le C(e^{-2p}+e^{-c_3\sqrt\beta})\)。对 \(s>0\) 用 PF12 和 \(\mathfrak h(m u_s)\ge0\)，得到两条同时有效的估计
\[
 \begin{aligned}
 Y'(s)&\le C p^2(\beta^{-1}+R_0^{-2})Y(s),\\
 Y'(s)&\le C p^2((\beta q^2)^{-1}+R_0^{-2})Y(s)
      +{C p^2\over\beta}(e^{-c_4\sqrt\beta}+e^{-c_4 s}).
 \end{aligned}                                                   \tag{IR68}
\]
确实 \(|d m_e|^2=p^2m_e^2|dW_{x_e}|^2\)，共面异边有
\((m_e-m_g)^2\le Cp^2 R_0^{-2}m_e m_g\)。第一行在所有场上直接用 IR65。第二行只对例外场用粗导数界及 \(m\le1\)，再用 IR67。初时取极限用强连续性。没有给 \(B\) 逐行另加一个常数下端，否则会引入随总时间指数增长的损失。

取固定小数 \(a_*>0\)，
\[
        p=a_*\,\beta^{3/2}/T,\qquad s_0=C_5 p .                   \tag{IR69}
\]
若 \(p\le1\)，调整常数由谱定理即可。设 \(p>1\)，则 \(p\le a_*\sqrt\beta,\ s_0<T/4\) 在充分大 \(\beta\) 成立。先令 \(c_4 C_5\ge 5\)，再取 \(a_*\) 足够小。在 \([0,s_0]\) 积 IR68 第一行，指数代价至多 \(C C_5 a_*^2 p\le p/4\)。在 \([s_0,2T]\) 积第二行，指数代价至多 \(C c_q^{-2} a_* p+o(1)\le p/4\)。附加项在乘增长因子之前的积分至多
\[
 C(p^2/\beta)(T e^{-c_4\sqrt\beta}+e^{-c_4 s_0})
               \le C'e^{-3p} .
\]
这里预先让 \(3a_*<\min(c_3,c_4)\)。故 \(Y(s)\le C e^{-p}\) 于 \([T/4,2T]\)。由 IR65 和 IR67，
\[
          \sup_{T/4\le s\le2T}\|\mathsf P u_s\|^2
                      \le C e^{-p}.                            \tag{IR70}
\]

为保留每一根上的时间上确界，先延拓热导数。函数
\(\mathsf P e^{-zH_1}u_0\) 在右半平面解析且有界。任取 \(s\in[T/2,3T/2]\)，在 \(w=4(z-s)/T\) 的上半单位圆盘中，直径上有 IR70，弧上只有常数界。以 \(\log((1+w)/(1-w))\) 化成水平条带，用三线引理。若 \(|w|\le1/8\)，则所取辐角不超过 \(\pi/4\)，故直径上端的权重至少一半。下半圆盘同理。取半径 \(T/32\) 的 Cauchy 圆，得到每个固定 \(k\) 的 \(\|\mathsf P u_s^{[k]}\|^2\le C_k e^{-p/2}\)。最后由 \(s\partial_s u_s^{[k]}=k u_s^{[k]}-u_s^{[k+1]}\) 及逐根的一维区间平方范数估计即得 IR53。

**连同配置导数。** 若一开始按阈值 \(a_0/2\) 及外半径多三步做上述构造，则在原阈值上还有
\[
 E_\rho\sum_{e\in\mathcal B_R(r)}\sup_{T/2\le s\le3T/2}
    |\nabla u_{s,e}^{[k]}|^2
       \le C_k\beta\exp(-c'\beta^{3/2}/T).                       \tag{IR71}
\]
为避免外半径上端的舍入，IR65 中可直接多留这三步。取乘子
\(J_e=\max_{d(x_e,z)\le R}\chi(E_{4r}(z))\)，其中 \(\chi\) 在 \(a_0/2\) 以下为零、\(a_0\) 以上为一，光滑单增。则 \(|d J_e|\le C_{a_0}\)，且 \(J_e\) 及其弱导数的支撑连同共面邻边都在放宽后的坏根集。令 \(v=u_s^{[k]}\)。PF12 中 \(\langle J^2 v,H_1v\rangle\) 用 \(\|Jv\|\|H_1v\|\) 与 \(\|H_1v\|\le C_k/T\)，其余两项按放宽集的平方质量。用 \(B\succeq-24I\)，IR53 给 \(\|\nabla(Jv)\|^2\le C_k\beta e^{-c'\beta^{3/2}/T}\)。在 \(J_e=1\) 上弱导数几乎处处为零，最后对 \(k,k+1\) 再用一维估计。由此 IR49 的逐面结论对换形后的单个指定时刻也成立，右端改为 \(C\beta e^{-c'\beta^{3/2}/T}\)。


## 10　放回 CF2–3，并保留失配的长时间检验

### 10.1　一次选定的表

现在 \(w,g_j=\sqrt{w_j}\ (j\ge1),\epsilon,I\) 沿 [CF1–3、27、35–37](../physical-clock160/README.md)。选同一版本的对称群。无需假定 \(\epsilon\) 有任何正下端。存在一张换形后的表 \(w^\sharp\)，满足 CF2、CF3 的全部结论，右端仍可用原来的 \(\epsilon\)。其正号平方根 \(\widehat g\) 满足
\[
 F=\sqrt{Z_*}\,\widehat g,\quad Z_*=XL^2,\qquad
 \text{IR2、IR53、IR71 同时成立。}                              \tag{IR72}
\]
IR71 如前从一开始将构造阈值减半。以下所有依赖 \(\log X/\beta\) 上端的条件都按原限序实现，每个固定物理前缀上可要求 \(\log X\le\beta\)。

若 \(X\epsilon<e^{-\beta}\)，直接取 \(w^\sharp=w\)。此时 \(\|{\cal D}F\|^2\le C X\epsilon\)，全格质量已够用。IR71 可由 \(B\succeq-24I\)、全格谱定理和时间区间估计直接得到。否则先在 CF33 平台之前留一点余量。写 \(\kappa=1/64,\ a_0^{\rm CF}=1-\kappa/4,\ a_1^{\rm CF}=1-\kappa/8\)，\(s_j\) 是 CF33 的原输入。取固定光滑单增函数 \(\varrho\)，在 \(1-\kappa/3\) 以下为零、\(1-\kappa/16\) 以上为一，在 \([a_0^{\rm CF},a_1^{\rm CF}]\) 上等于 \(1-(1-s)/\kappa\)。这样的延拓可在两段余隙里先光滑截断常导数，再加非负光滑凸起配平积分。取 \(z_j=\varrho(s_j)\)，并定义 \(\phi\) 使
\[
 \phi(z)=\sqrt{\ell_{\rm CF}(1-\kappa+\kappa z)},\qquad
 g_j=\phi(z_j),\qquad \sum_{j\ge1} z_j^2\le1 .
\]
这里 \(\ell_{\rm CF}\) 为 CF33 的原台阶。确实 \(\phi\) 在 \(3/4\) 以下为零，\(7/8\) 以上为一。若两号 \(s_i,s_j\) 同时不低于 \(1-\kappa/3\)，CF32–33 的交集比较会给 \((1-2\eta_0)\kappa\le2\kappa/3\)，与 \(\eta_0=\kappa/100\) 矛盾。CF34 的好场在 \(I_j=0\) 时有 \(s_j\le1-\kappa+\kappa^2/100\)，在 \(I_j=1\) 时有 \(s_j\ge1-\kappa/50\)，同样对整条允许纤维成立。因此 CF35–36 的支撑、可变纤维、振幅、方差和梯度界均适用于 \(z_j\)，且保留原来的 \(e_j\)。置
\[
 \epsilon_j=e_j+\epsilon/X,\quad
 \sum_{j\ge1}\epsilon_j\le C\epsilon,\quad
 f_j^\circ=L z_j/\sqrt{\epsilon_j},\qquad
 \widehat g_j=\phi(\mathsf K z_j),\quad
 w^\sharp_j=\widehat g_j^2,\qquad
 w^\sharp_0=1-\sum_{j\ge1} w^\sharp_j .                           \tag{IR73}
\]
\(e_j\) 用 CF27，\(M=X+O(1)\)。\(\phi\) 为上式的固定平台函数。它及 \(1-\phi^2\) 的各固定正次幂都光滑且 Lipschitz。由 \(\sum_j|\mathsf K z_j|^2\le1\)，正号闭支撑互斥，补号和每个固定正次幂光滑。IR52 的选参对所有列只做一次。确实由 CF36 和
\(\epsilon_j\ge e^{-\beta}/X^2\)，每个 \(f_j^\circ\) 都满足统一的 IR2，连同上端 \(L/\sqrt{\epsilon_j}\le LX e^{\beta/2}\)。整表 \(f=\sqrt{Z_*}\,z\) 也满足 IR2。故 IR53、IR71 可直接用于 \(\sqrt{Z_*}\,\widehat g\)。逐列 IR52 给
\[
 \begin{aligned}
 &\|\mathsf K z_j-z_j\|^2+\|\widehat g_j-g_j\|^2\le C\epsilon_j q^2/L^2,\\
 &\|{\cal D}\widehat g_j\|^2\le C\epsilon_j/L^2,\qquad
 \|Q_{D_\ell(x)}\mathsf K z_j\|^2\le C\epsilon_j(\ell/L)^6,\\
 &\rho(S_j^\sharp\triangle\{I=j\})+
               \rho(I=j,\ w_j^\sharp<1)\le C\epsilon_j .
 \end{aligned}                                                   \tag{IR74}
\]
最后一行从 CF35 及第一行按固定间距作 Markov 估计。\(S_j^\sharp\) 是正号新闭支撑。前两行和 Lipschitz 性也给 IR72 中的 IR2。

### 10.2　条件 KL 的零端

仅有 IR74 第二行还不能直接用于 KL。对 \(d=D_\ell(x),\ \ell\le L/32\)，取 \(G=D_{\ell+10B_0}(x)\)。在一份分块里，把所有不触及也不共面于 \(d\) 的核称作远核。它们对给定 \(d^c\) 的不同输入可用同一份重抽，因为每个核的所有参数都只读 \(d^c\)，抽中或不抽也可共用。剩余近核只改 \(G\) 内的边。先作远核，后作近核，故对 \(d\) 纤维的振幅有
\[
 E_\rho(\operatorname{osc}_d \mathsf K z_j)^8
 \le E_\tau E_\rho(\operatorname{osc}_G z_j)^8
 \le C e_j\big((\ell+10 B_0)/L\big)^8
 \le C e_j(\ell/L)^6 .                                          \tag{IR75}
\]
第一式用远核保持 \(\rho\) 及 Jensen，具体可固定外部后任选一个内部输入生成远核输出，任一另一输入在相同远核抽样后给出相同的 \(G^c\)，故取振幅先于对远核取期望。第二式用 CF35–36，第三式用 \(B_0^8=o(L^2)\)。

对 \(w_j^\sharp\) 的平方根和八次方根，上述界按有界 Lipschitz 常数保留。补号的次幂可逐点写为
\(1+\sum_j[(1-w_j^\sharp)^a-1]\)。两场之差只涉及至多两个正号，所以补号振幅的八次方至多 \(C\sum_j(\operatorname{osc}_d\mathsf K z_j)^8\)，方差用同样的两场论证。由 [FO17](../physical-fisher159/README.md) 的纤维熵界
\(\operatorname{Ent}(v)\le C\operatorname{Var}(\sqrt v)+C(\operatorname{osc}v^{1/8})^8\)，IR74–75 给
\[
 d_d(w^\sharp_j)\le C\epsilon_j(\ell/L)^6,\qquad
 d_d(w^\sharp_0)\le C\epsilon(\ell/L)^6 .                         \tag{IR76}
\]

若 \(L/32<\ell\le L/16\)，原 \(z_j\) 在纤维上非常值或恒为非端点的概率至多 \(C e_j\)，由 CF35 即得。这些纤维上的熵至多常数。在其余纤维上，原 \(z_j\) 恒为零或一，新 \(w_j^\sharp\) 改动这个常值只可能有 \(|\mathsf K z_j-z_j|\ge1/8\)，总概率 \(p_j'\le C\epsilon_j q^2/L^2\)。对原值为零的纤维，记其条件改动概率为 \(p\)，则熵至多 \(-\mu\log\mu\le p\log(e/p)\)，其中 \(\mu\le p\) 是新值的条件均值。原值为一时熵至多 \(1-\mu\le p\)。由 Jensen 后两种纤维合计至多
\(C p_j'\log(e/p_j')\le C\epsilon_j\)，因为 \(\log(1/\epsilon_j)\le\beta+2\log X\) 且 \(q^2\beta=o(L^2)\)。对补号排除所有正号的非常值及非端点纤维，再用改动概率的并集 \(C\epsilon q^2/L^2\)。由此 IR76 覆盖全部宽度。任意子集按条件熵的单调性继承。

补号的 Fisher 项逐场至多一个正号贡献，按 IR74 的 \(\mathsf K z_j\) 梯度和平台函数上端控制。每边取 \(\ell=1\) 再求和。由 IR74 的支撑与错号估计，\(\max_y E_\rho w_y^\sharp\le C/X\)，每场最多两个输出号非零，故互信息至少 \(\log X-O(1)\)。在质量至少 \(c/X\) 的正号中按 \(\epsilon_j\le C'/X^2\) 一次筛选，仍有至少 \(c'X\) 个，平移多数版本可并入 \(A=j\) 的错号费用。逐号除以质量，密度由质量下端控制，KL 下端由支撑上端控制，得到 CF3。这里没有在宽度、位置或梯度方向上再弃号。

### 10.3　真片失配与留存的精确方向

只取平移多数版本。按 IR74、CF1，\(\sum_j\|\widehat g_j-{\bf1}_{A=j}\|^2\le C/X\)，故只有 \(O(1)\) 个号不能满足 \(\alpha^\sharp_j=E_\rho w_j^\sharp\asymp1/X\)。在其余号上令 \(H\) 的列为 \(\widehat g_j/\sqrt{\alpha^\sharp_j}\)。于是 \(H\) 等距且沿用 SU29，
\(\|H-H_A'\|_{\rm HS}^2\le C\)。置
\[
 D_s={\cal D}e^{-sH_0}H,\qquad
 {\cal R}=\beta^{3/2}/T,\qquad
 {\cal J}=T/\beta,\qquad
 P_s=\Pr_\rho(A(U_0)\ne A(U_s)).
\]
这里 \(P_s\) 只用于首末事件，\(D_s\) 在本节指列算子。由 IR53、IR71 及初始能量，
\[
 \begin{aligned}
 &L^2\|D_0\|_{\rm HS}^2\le C,\qquad
 L^2\big(\|\mathsf P D_T\|_{\rm HS}^2+
         \beta^{-1}\|\mathsf P\nabla D_T\|_{\rm HS}^2\big)
                                         \le C e^{-c{\cal R}},\\
 &L^2\|\mathbf1_{\beta H_1>\theta}\,\beta H_1 D_T\|_{\rm HS}^2
                                         \le C e^{-\theta{\cal J}},
                    \quad 0<\theta\le1 .
 \end{aligned}                                                   \tag{IR77}
\]
\(\mathsf P\nabla\) 只限制输出根。末式用
\((\beta\lambda)^2 e^{-2T\lambda}\le C e^{-T\lambda}\) 于 \(T\ge\beta\)。这比在每个小奇异值方向上直接除以整个初始能量更合适。

给 \(0<\eta',\xi,\theta\le1\)。先取 \(D_T^*D_T\ge\eta'/Z_*\) 的谱空间。由 SU31–33，舍去的低根按同一真片失配计数。再与以下非负型不超过 \(\eta'\xi/Z_*\) 的谱空间相交，
\[
  \beta D_T^*\mathsf P D_T+
  (\nabla D_T)^*\mathsf P(\nabla D_T)+
  D_T^*(\beta H_1)^2{\bf1}_{\beta H_1>\theta}D_T .
\]
按 IR77 的迹计损失，不要求型交换。在这个交空间取 \(D_T\) 的像为 \(\mathcal L\)，由第一步像不降维。于是
\[
 \boxed{\begin{aligned}
 {\dim\mathcal L\over X}
 &\ge {4\over5}P_s-C\left\{
  X^{-1}+{T\over L^2}+{s\eta'\over Z_*}
  +{\beta e^{-c{\cal R}}+e^{-\theta{\cal J}}\over\eta'\xi}\right\},\\
 v\in\mathcal L,\quad \|v\|=1\quad &\Longrightarrow\quad
 \beta\|\mathsf P v\|^2+\|\mathsf P\nabla v\|^2\le\xi,\qquad
 \|\beta H_1v\|^2\le\theta^2+\xi .
 \end{aligned}}                                                  \tag{IR78}
\]
特别有 \(\beta\mathfrak h(v)\le\sqrt{\theta^2+\xi}\)。方向保持精确性、水平性和平移不变性。所有 \(s\) 用同一空间，只有第一行的下端随读数改变。

取 \(T=\beta^{5/4}\)，使 \({\cal R}={\cal J}=\beta^{1/4}\)。任给 \(A_\beta\to\infty,\ A_\beta=o(\beta^{1/4})\)，取
\[
 \eta'=e^{-2A_\beta},\qquad \xi=e^{-A_\beta},\qquad
 \theta=5 A_\beta/\beta^{1/4},\qquad s\le Z_* e^{A_\beta}.
\]
于是整段时间都有
\[
 \frac{\dim\mathcal L}{X}\ge
      \frac45\sup_{0\le s\le Z_*e^{A_\beta}} P_s-o(1),
 \qquad
 \sup_{v\in\mathcal L,\ \|v\|=1}
  \big\{\beta\|\mathsf P v\|^2+\|\mathsf P\nabla v\|^2+
                                   \|\beta H_1v\|^2\big\}=o(1) .
 \tag{IR79}
\]
空空间时末式理解为逐单位方向的空断言。因而只要在该时窗内有正比例的真实首末错号，就给 \(\Omega(X)\) 维同一个单时刻的精确方向。若不出现这种空间，整个时窗的错号都须趋零。这个结论还允许先给一有限组阈值再取最小值，逐面绝对费用按 IR49 的有界面度支付。没有从 IR79 推出失配率自身有正下端。


### 10.4　换形前后的距离

对原 CF33 表及 IR73 的对应表，记 \(b_T,u_T\) 各为相同归一和热时的精确梯度。由 IR74 求和及 \(X\epsilon\le C\)，
\[
 Z_*\|\widehat g-g\|^2\le Cq^2,\qquad
 \|u_T-b_T\|^2\le C q^2/T,\qquad
 \|H_1(u_T-b_T)\|^2\le C q^2/T^3 .                               \tag{IR80}
\]
后两式在标量谱上用 \(\lambda e^{-2T\lambda}\) 及 \(\lambda^3 e^{-2T\lambda}\) 的上端。令 \(v=u_T-b_T\)，在 IR45 和其后的下端取 \(s=C_0\beta^{-1/5}\)，用 IR6 处理 \(m_e\ge s\) 的项，得到
\[
 \|\nabla v\|^2+\beta\|Bv\|^2\le
 C(\beta q^2/T^2+\beta^{4/5}q^2/T)+O(\beta^{-10}).
 \tag{IR81}
\]
故在 \(T=c_t\beta^{3/2}/\log\beta\) 上两项均趋零。IR80 在这个时间只把梯度平方差压到 \(O(\log\beta/\beta)\)，仍不能把 IR53 的绝对质量上端移回未换形的原表。
## 11　反查与范围

* IR4 管的是时间组合。抽象正交向量 \(v_i=e_i/\sqrt\beta\) 具有同样的平方和上端，每一个单时刻仍满足 \(\beta\|v_i\|^2=1\)。这只说明该推理的界线，并非 Wilson 反例。IR6 只控制给定源的平滑梯度，未声称 PF4 中任意带内形式都有同样的单负方向尾。IR3 保留了最大时间上的 \(\log\beta\) 损失。
* 紧致 \(U(1)\) 的伴随搬运没有转色，原迹仍须保留通量与谐和扇区。三份独立 Maxwell 的色括号也为零。对无谐和自由纵波在每个固定物理盒先加细，\(YE=2\pi Y/x\)。方盒 \(x=Y\) 给 \(2\pi\)，固定 \(Y\) 后只拉长 \(x\) 则趋零。不能从方盒的梯度读数推出定 \(Y\) 的纵长门槛。
* 含物质的四维共形窗口或带相应热边界的超对称对照没有这里的原单面 Haar 律。即使另有同样的局部估计，仍需原热表或真实首末失配的独立输入。固定一条横向热边 \(Z=1/T_c\) 的解禁闭点允许三维 Ising 临界长关联，以上没有假设它附近一致混合，也没有把该几何换成同比增长的方盒。
* 未得到原四维热表的全尾上端、单尺度 32 判据或指定相的共同正隙。辅助扩散的时间与物理传递时间始终分开。

**离线复算。** 在本目录运行 `python3 -I -B check.py`。只用 Python 3 与 NumPy，不读样本或外部数据，不联网，不写盘。核对条件二阶矩和内外方差、条件均值求导、递增二次型与过渡区、时间交叉求和、单负方向的标量分部和递推、带符号 Hessian 估算、重抽乘积核、指数乘子及归一后的失配计数。有限核对检验代数、指标和参数选择，统一常数与极限由正文证明。

