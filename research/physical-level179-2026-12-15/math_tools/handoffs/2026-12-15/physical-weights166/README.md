# 第 166 轮　未截梯度的局部 Hessian 与三色体积

2026-12-17，式号 WT。接 [BA1–34、BA48–58](../physical-balance165/README.md)、[SU1–25、SU40–48](../physical-screen165/README.md)、[SV1–15](../physical-survival164/README.md) 和 [PF3、13、38、54](../physical-force163/README.md)。下文只用有限原格分部、空间差分和原史已有的条件输入。

## 1　范围、结论及对第 165 轮的复核

保留四维各向同性基本表示 \(SU(2)\) 单面 Wilson、正边概率 Haar、指定支撑相、共同四体积减法、全部 Gauss 热迹和电通量、平移标记、原重数与首根一份。沿用 [原史提取](../../2026-12-12/physical-rg83/INPUT.md)、[普通 S1 无界支](../physical-spectra116/RECORDS.md) 及 SU1、SV2 的上游假设。先固定有限物理前缀、形状、整数步逼近及精度，在同一提取的充分晚外盒内取各自充分细的相容格，最后增长物理层。令 \(u=2^nu_0\)，原空间 \(u(4,8,32)\) 的 \(X=K_n(1)^2/K_n(2)\to\infty\)，工作圆四边 \(La=16u\)，\(\log(XL)=O(\beta),\ \beta=O(\log L)\)。辅助扩散时间与物理时间分开。

**主要结果。** §2 重选 SU15 的共同时间窗，仍只选一次时间。取 SU21 的**未截**梯度表 \(D_t\)。既可在留下的每个单位实方向上读，也可对任一事先选定的标准正交列族同时按总质量抽取列、场和顶点，后者只要求 \(L^2\|D_tP\|_{\rm HS}^2\) 有正下端。对所抽到的四根出边记其归一矩阵为 \(v\in\mathbb R^{4\times3}\)。置
\[
 \nu_*=\frac14,\qquad
 h_*^2=\nu_*\frac{\log\beta}{\beta},\qquad
 a_G=\frac1{8\pi^2},\qquad Q_j(v)=\wedge^j v .
 \tag{WT1}
\]
则 [BA50](../physical-balance165/README.md)、[SU47–48](../physical-screen165/README.md) 中原来的 \(\sqrt{\log\beta/\beta}/100\) 可换为 \(h_*=\tfrac12\sqrt{\log\beta/\beta}\)。增益来自 BA49 的 \(N=\lfloor\beta^\nu\rfloor,\ 0<\nu<1/4\)，不需要预设全 Hessian 有界。第一层加权估计单独给 \(0<\nu<1/6\)。这两个指数都指测试核的时间参数，其有效空间半径是 \(\sqrt N\)。更具体地，对固定 \(s\ge0\)，
\[
\boxed{\begin{aligned}
 \limsup \max\{\Pr(\sigma_3(v)\le s h_*),
               \sup_{|\lambda|=1}\Pr(|\lambda^\top v|\le s h_*)\}
        &\le 1-e^{-s^2/a_G},\\
 \limsup\Pr\bigl(|Q_2(v)|^2\le a_G s h_*^2\bigr)
        &\le 1-e^{-s/2}(1+s/2+s^2/8),\\
 \limsup\Pr\bigl(|Q_3(v)|\le a_G s h_*^2\bigr)
        &\le 1-(1+s)e^{-s}.
\end{aligned}}                                                    \tag{WT2}
\]
矩阵范数是 Hilbert–Schmidt 范数。\(\lambda\in\mathbb R^4\) 在抽根前选定。最小颜色方向可以依场选择。第二、三式同时量度真正的非阿贝尔量，因 \([p,q]=2p\times q\)。特别有
\[
\boxed{\begin{aligned}
 \liminf h_*^{-2}\,E\sum_{i<j}|[v_i,v_j]|^2 &\ge24a_G,\\
 \liminf h_*^{-4}\,E\sum_{i<j<k}|v_i\cdot[v_j,v_k]|^2&\ge24a_G^2 .
\end{aligned}}                                                    \tag{WT3}
\]
若 SU20a 起初的固定作用阈值充分小，§8.5 保留 SU15、SU19 的旧时刻与 SU25 留存方向，给出同一批未截梯度上的 \(h_{\rm old}=\sqrt{\log\beta/(8\beta)}\) 版本。WT41a 还给出第二、第三奇异值的联合分布下端。WT30、43a 直接到最低格动量 \(2\pi/L\)，四轴合计保留 \(5(\log\beta)/L^2\) 的相位交换子平方下端。这些必要条件没有排除慢标量支或证明普通 S1。

| 量 | WT4 的共同档 | §8.5 的原档 |
|---|---:|---:|
| BA49 测试参数 \(N=\lfloor\beta^\nu\rfloor\) | \(\nu<1/4\) | \(\nu<1/8\) |
| 小球尺度平方除以 \(\log\beta/\beta\) | \(1/4\) | \(1/8\) |
| WT28 半径 | \(\beta^{1/8}\) | \(\beta^{1/16}\) |
| WT28 加权平方和除以 \(\log\beta\) 的下端 | \(5/(4\pi^2)\) | \(5/(8\pi^2)\) |
| 最低格动量四轴平方和乘 \(L^2/\log\beta\) 的下端 | \(5\) | \(5/2\) |

表中的小球与平方和常数均为先固定严格较小的指数，再取格极限，最后逼近端点得到。

**独立复核。** BA54–58 的双指标估计及 SU40–48 的整表步骤可沿用。具体核查了以下容易多付费用的位置。

* BA55 是先将整列除以 \(\sqrt q\) 使用 BA7，再还原，再由小作用盒上四维 Sobolev 吸收。对 BA57 固定输入时，只需找到任一活跃输出根。其小作用盒覆盖以该输入为中心、半径 \(2R'+O(1)\) 的全部活动求和球。固定输出时用自身的盒。支撑用于 \(W\)，平滑后的 \(\bar W\) 仅在配置分部和换回 \(W\) 时使用。邻权差的环带损失由 \(\mathcal T\) 支付。\(3/16,7/4,1/20\) 给 BA58 首项和第三项指数 \(-5/64,-17/320\)。
* SU41 的每个负谱投影单独选一次。用其正交基同时读列，若负部迹不消失，SU42 给总质量下端。SU44 的 BA23 第一式中，系数上的导数由 BA8 及按列总平方给 \(O_{U,V}(\beta^{-1/2}(1+\|\nabla v\|))\)。第二式相应为 \(O_U(\|C(v)\|(1+\|\nabla v\|))\)。此处反例子列保证 \(\sqrt\beta\|C(v)\|=O(1)\)，两项均为 \(O(\beta^{-3/16})\)。导数打在 \(C\) 上只读固定偏移，先用 BA32 的绝对误差换回，再平坦化测试。无需将发散的全 Hessian 乘小面上端。所有配对均对列作一次 Cauchy，不增加列数因子。
* SU47 的概率转移还需四条出边截断乘子的差为 \(o(h_\beta)\)。单靠两份根律的总变差小不能比较缩小中的奇异值事件。下文直接在未截梯度上微分，抽根时只乘四行共有的标量。

## 2　同一批未截梯度和一个较宽的小作用盒

沿用 BA1–5 记号，\(H_1=\beta^{-1}(\nabla_\rho^*\nabla+2)+B,\ B=\nabla^2 S\)，\(F_{ij}=\operatorname{Im}P_{ij}\)，\(Z_S=\nabla S\) 为边力。\(D,\delta,D^*D=A_U\) 是空间算子，\(\nabla\) 是配置联络，\(d_0=-D\) 作用于顶点规参数。范数默认按原律、全部自由标号和全部实列总平方。以下 \(C\) 可随估计改变，写 \(u_\beta\lesssim_* \beta^c\) 表示对每个固定 \(\xi>0\) 有 \(u_\beta\le C_\xi\beta^{c+\xi}\)。这种记号只用在最终保留严格幂余量的位置。

取
\[
\begin{gathered}
 b=\sqrt{\log\beta},\qquad m=\lfloor b/\log16\rfloor,\quad
 \ell=\lceil\log_4 m\rceil,\quad
 T_i=\beta e^{2b}16^i,\quad R_i=\lfloor\sqrt{T_{i-\ell}}\rfloor,\quad m\le i\le2m,\\
 r=\lfloor\beta^{1/4}e^{-2b}\rfloor,\qquad
 a_0=m^{-1/4},\qquad s_0=\beta^{-1/2}\log\beta,\qquad
 \varepsilon_m=(1+\log m)m^{-3/8}.
 \end{gathered}                                                \tag{WT4}
\]
这里的 \(b\) 是实数，以下原梯度改记 \(w\)。只用充分大的 \(m\)。以 \(r,a_0,s_0\) 实现 SU9–13 的一套锚，增加 §3.2 给出的局部力事件。它们只读原格。暂按 WT10d 的原根指数尾选档，§3.2 从 PF3、WT4 单独证明该尾，不依赖本节的选档结论。以 \(e_x=(x,1)\) 的乘子给全顶点共用的 \(\zeta_x=1-\bar W(e_x)\)，再记 \(\chi_x=\zeta_x^2\)。有一档 \(t=T_i,\ R=R_i\) 可同时给出
\[
\begin{gathered}
 L^2\operatorname{tr}D_t^*(1-\zeta)D_t\le C\varepsilon_m,\qquad
 |\zeta_x-\zeta_{x+j}|\le C/R,\qquad
 |\nabla\zeta_x|^2\le e^{-7b}+C\beta^{C}\mathbf1_{\mathcal F_x},\\
 \zeta_x>0 \quad\Longrightarrow\quad
 \sum_{|y-x|_\infty\le r,\,i<j}(1-c_{ij}(y))\le2a_0,\qquad
 \max_{g:\,d(g,x)\le r}|(Z_S)_g|\le2s_0 .
 \end{gathered}                                                \tag{WT5}
\]
\(\mathcal F_x\) 表示 \(12R\) 内存在力至少为 \(s_0\) 的边，或有一份 WT10a 的三色读数模至少为 \(s_0\)。在 SU11 的补积里，把后者按中心点归入大盒，各添一份 \(\vartheta(|Y|/s_0)\)。WT5 最后一行还要求距 \(x\) 在 \(r\) 内的所有这类读数模至多 \(2s_0\)。用平移平均，保持正轴基点约定。裕量允许在最后一行加固定格步。支撑只需某个布局幸存，最近的锚内窗已覆盖所需盒。该处配置导数的上端也可直接从 SU10 读出，锚的导数平方系数至多
\(C a_0^{-2}(r^4s_0^2+a_0/r^2)\le e^{-7b}\)。大力项另计。新增读数个数与导数均至多多项式，其阈值事件有 WT10d 的尾。换用全顶点共同乘子，迹估计只多 \(C/R\)。

说明为什么可复用原有选档。SU14 及 WT10d 对 \(12R\) 仍有效，因 \(R\le\sqrt\beta e^{2b}\le\beta^{2/3}\)。每根新增至多 \(C(1+R)^4r\) 个读数，环带仍按中心点归属，指数尾可支付任意固定多项式。SU16 取 \(k=\lceil C_0/a_0\rceil\) 个环。逐个枚举相对锚、取相隔四档的无交叠子组、指定包含面的一根时间轴，PF38 的并集上端为
\[
 C L^4\exp(-c\beta k a_0+Ck r^4\log\beta+Ck\log\beta).
\]
这也验证了 \(k\) 缓慢增长时的常数。\(kr^4\log\beta=o(\beta)\)，故 \(C_0\) 取大后，乘 SV2、PF36 给的 \(CXL^2\) 仍指数小。SV12–13 给 SU17 的总和上端 \(Ck(1+\log m)^2\)。SU18–19 中来自配置乘子的误差至多 \(CR\beta^{-1/2}e^{-7b/2}=O(e^{-3b/2})\)，另两项 \(R/\sqrt t\le C/m\)、平均热差平方 \(C\ell/m\)。这就给出 WT5 的共同档。若按 SV10 写 \(s'=T_{i-\ell}\)，取整只需 \(s'\le4R^2\)。

所用的 \(w=e^{-tH_1}w_0\) 都是原点规不变标量的精确梯度，按以下任一方式归一为 \(\|w\|=1\)。

1. \(P\) 是任一标准正交列族，\(P^\top P=I\)，\(w=LD_tP/\|LD_tP\|\)，要求分母沿所看子列有正下端。可用整表或随格变化的投影，列族在抽场前确定。\(w_0\) 用同一分母和 \(D_0\)。
2. 取 \(\eta=\gamma=\varepsilon_m^{1/3},\ \omega=\varepsilon_m,\ Z_*=XL^2\)。在 SU21 的系数空间，留 \(D_t^*D_t\ge\eta/Z_*,\ D_0^*D_0\le1/(\omega Z_*),\ D_t^*(1-\zeta)D_t\le\eta\gamma/Z_*\) 三个谱空间的交，取任一非零向量的 \(D_t\) 像归一。SU21 的第一项和 WT5 给维数下端 \(X-O(1)-n_0(\eta)-CX(\omega+\varepsilon_m/(\eta\gamma))\)，其中 \(n_0\) 如 SU2。第一道删根只用 \(U_t^*U_t\succeq I/2\)。按 SU29–33，还可用任意固定 \(c>0\) 的 \(\frac45 P_{c Z_*}X-o(X)\) 作下端。此处 \(P_s\) 是真片标签首末失配率。以上两种计数分别沿用平移多数的版本。

两种都有
\[
 \|w_0\|\lesssim_*1,\quad
 \|\chi w\|^2=1-o(1),\quad
 \|H_1 w\|\lesssim_*\beta^{-1},\quad
 \|\nabla H_1 w\|\lesssim_*\beta^{-1/2},\quad
 \|H\|\le C\sqrt\beta,\qquad H=\nabla w=H^\top .
 \tag{WT6}
\]
确实 \(1-\zeta^4\le4(1-\zeta)\)。其余由谱乘子和 \(\|\nabla u\|^2\le\beta(\mathfrak h(u)+24\|u\|^2)\) 得到。记 \(\mathscr L=\beta^{-1}\nabla_\rho^*\nabla\) 作用于双指标矩阵。直接对未截梯度使用 BA16 的微分计算，有
\[
 \mathscr L H+BH+HB+\mathcal B(w)=E_w,\qquad
 \|E_w\|\lesssim_*\beta^{-1/2},\qquad
 H d_0 z=-\tfrac12\big(\operatorname{ad}_{w_i(x)}(z_x+T_i z(x))\big)_{x,i}.
 \tag{WT7}
\]
\(\mathcal B(w)a=(\nabla_a B)w\)。曲率余项由 \(C\beta^{-1}\|H\|\) 和 BA8 的同边力乘 \(w\) 支付。后一精确式连同对称性同时控制两个空间散度。没有对截断函数取配置二阶导数。

## 3　小作用窗的点值和原 Hessian 的局部上端

### 3.1　将力保留在散度内

给定半径 \(r\) 盒内的 WT5 最后一行，内半盒满足
\[
 \max_{y,i<j}|1-P_{ij}(y)|
 \le C(r^{-2}+s_0^{2/3})
 \le C\beta^{-1/3}(\log\beta)^{2/3}=:\epsilon_0.
 \tag{WT8}
\]
以下证明也适用于充分小的固定作用阈值和充分小的力。记 \(q(x)=\sum_{i<j}|F_{ij}(x)|^2\)，\(A_0\) 是无连接的正格 Laplace。在一只子盒和有限层邻居内设 \(\sqrt q\le 4M\)。SU6 写成
\(A_U F=d_U^*(d_UF)+d_U Z_S+\mathcal R_2 F\)，其中 \(|d_U F|+|\mathcal R_2 F|\le CM^2\)。后一项由两步交换子的面乘积得到。精确地
\[
 A_0 q=2\langle F,A_U F\rangle-\sum_{i,\pm}|D_{\pm i}F|^2
 \le \sum_i \Delta_i^* J_i+C(M^3+M^4+s_0^2),\qquad
 |J_i|\le CM(M^2+s_0).
 \tag{WT9}
\]
这里 \(\Delta_i\) 是普通前差。把 \(F\cdot D_i^\ast Y\) 写为 \(\Delta_i^\ast(F\cdot Y)\) 加沿该步的 \(F\) 差乘 \(Y\)，前向式相同，只需移一格并换符号。差乘 \(Y\) 的项用负平方吸收。该式避免对力再付一次逐点导数。

为说明所用格 Green 估计，记 \(G\) 是符号 \(\varrho(k)^{-1}\) 的无限格核，\(\varrho=\sum_i(2-2\cos k_i)\)。它非负，可用 \(16^{-1}\sum_{j\ge0}(1-\varrho/16)^j\) 的懒随机游走级数。对 \(l=0,1,2\)，\(|\Delta^l G(z)|\le C(1+|z|)^{-2-l}\)。确实原点半径 \(\theta=2^{-j}\) 的光滑频带在 \(l\) 次差后，按体积和分部给 \(C_A\theta^{2+l}(1+\theta |z|)^{-A}\)。这是因为带上 \(p\) 次频率导数至多 \(C_p\theta^{-2+l-p}\)。求和即得，离原点部分直接分部。用半径 \(R'\) 的非负光滑截断乘 \(G\)，内半球不动。所得核 \(g\) 满足
\(A_0 g=\delta_0+O((R')^{-4})\mathbf1_{\rm 环带},\
 \sum g\le C(R')^2,\ \sum|\Delta g|\le CR'\)。
若中心处 \(\sqrt q=M\)，在 WT9 测试得
\[
 M^2\le C a_0(R')^{-4}
       +C(R')^2(M^3+M^4+s_0^2)+CR' M(M^2+s_0).
 \tag{WT10}
\]

在原盒上极大化 \(d(x)^2\sqrt{q(x)}\)，\(d\) 是距盒外的格距。在极大点取值 \(M=\sqrt q\)，其 \(d/2\) 邻域的 \(\sqrt q\le4M\)。若内半盒有值超过 \(K(r^{-2}+s_0^{2/3})\)，则 \(d^2 M\ge cK,\ M\ge cK s_0^{2/3}\)。取 \(R'=\lfloor c_1 M^{-1/2}\rfloor\)，\(c_1\) 固定充分小，\(K\) 充分大，邻域留出有限格步。因 \(M\le 2\sqrt{a_0}\to0\)，除以 \(M^2\) 后 WT10 右侧至多
\(C a_0 c_1^{-4}+C c_1^2(1+M+K^{-3})+C c_1(M^{1/2}+K^{-3/2})<1\)。
故有矛盾。小作用保证半迹为正，弦长与虚部可比，证明 WT8。

### 3.2　用协变 Green 函数读出更小的力

下面把 WT8 中的 \(s_0^{2/3}\) 改成 \(s_0\)。只在原根律下增加可支付的坏事件，不把一般场的最大力等同于其空间平均。

**读数。** 对每个中心 \(x\)、整数 \(8\le l\le r\)、一个正正面方向 \(i<j\) 和一根单位基色 \(c\)，在 \(Q_{2l}(x)\) 上取零外延的协变 Dirichlet 解
\[
 A_U g=\delta_x c,\qquad \eta_l(y)=\eta((y-x)/l),\qquad
 X=d_U^*(\eta_l g\, e_{ij}),\qquad
 Y_c=\frac{\langle X,Z_S\rangle_x}{(1+|Z_S|_{\Lambda}^2)^{1/2}} .
 \tag{WT10a}
\]
这里 \(A_U\) 作用于顶点颜色，\(e_{ij}\) 是单一外积基，\(d_U\) 为 SU6 的空间外微分。光滑 \(\eta\) 在半盒上为一，单位盒外为零。\(\Lambda\) 是 \(Q_{3l+4}(x)\) 内的正边，足够包含 \(X\) 全部输出。内积下标 \(x\) 在此指空间求和，未作概率积分。本小节 \(X\) 仅指该配置向量场，与原史热秩按上下文区分。以三根基色的 \(Y_c\) 为 \(Y\)，其模严格点规不变，由格算子的协变性直接得到。

**均匀导数。** 在每个配置，邻接算子的路径展开给 \(|g(y)|\le G(y-x)\)，因每条路径只插入范数一的伴随。有限 Dirichlet 盒的无连接邻接谱半径严格小于八，故逆存在且光滑。由 \( \|Dg\|_2^2=\langle g(x),c\rangle\) 和 WT10 前的核界，
\[
 \|g\|_\infty+\|Dg\|_2\le C,\quad \|g\|_2^2\le C\log(2l),\quad
 \|g\|_{2,{\rm 环带}}\le C,\quad
 \|Dg\|_{2,{\rm 环带}}\le C/l .
\]
环带包含截断过渡区及一层邻居，可用 \(l/4\le |y-x|_\infty\le 3l/2\)。最后一式以避开源点、覆盖环带且差分 \(O(1/l)\) 的截断平方乘 \(g\) 测试，精确乘积式给出。对固定的小 \(l\) 扩大常数即可。

对配置速度 \(a\)，写 \(\dot D\) 为沿 \(a\) 求导。任一零延拓的 \(v\) 有 \(\|v\|_\infty\le C\|Dv\|_2\)，由 PF54 作用于模长。微分 \(D^*Dg=\delta_x c\) 后对 \(v\) 配对有
\[
 |\langle D\dot g,Dv\rangle|
 \le \|\dot Dg\|_2\|Dv\|_2+|\langle Dg,\dot Dv\rangle|
 \le C\|a\|_2\|Dv\|_2 .
\]
所以 \(\|D\dot g\|_2\le C\|a\|_2\)。若 \(a\) 只在一条边 \(e\) 上为单位色，上端还可用 \(C(|g(y_e)|+|Dg(e)|)\) 代替，\(y_e\) 为该边终点，盒外取零。乘 \(\eta_l\) 时额外的 \(l^{-1}\|\dot g\|_2\) 由盒上 PF54 和 Hölder 控制在 \(C\|D\dot g\|_2\) 内。直接导 \(d_U^*\) 时每边也只出现相邻的有限个 \(g\)，右架联络为同边有界矩阵乘 \(X_e\)。由逐边平方和
\[
 |X|\le C,\quad \|\nabla X\|_{\rm op}\le C,\quad
 \|\nabla X\|_{\rm HS}^2\le C\log(2l),\quad
 |\operatorname{div}_{\rm Haar}X|\le C l^2\sqrt{\log(2l)}.
 \tag{WT10b}
\]
各范数在固定配置作空间计数。末式只求 \(X\) 非零输出的迹。

**投影力的尾。** 令 \(\widehat X=X/(1+|Z_S|_\Lambda^2)^{1/2}\)，故 \(Y_c=\langle\widehat X,Z_S\rangle_x\)。因 \(\|B\|_{\rm op}\le24\)，映射 \(z\mapsto z/\sqrt{1+|z|^2}\) 的范数和 Lipschitz 常数至多一，WT10b 给 \(|\nabla Y_c|\le C\)。同样 \(|\operatorname{div}_{\rm Haar}\widehat X|\le C(1+r^2\sqrt{\log(2r)})\le C\sqrt\beta\)。对任一配置一形式 \(v\) 在原律分部，
\[
 \beta\|Y_c v\|^2
 =E_\rho\!\left[(\widehat X Y_c+Y_c\operatorname{div}_{\rm Haar}\widehat X)|v|^2
             +2Y_c\langle v,\nabla_{\widehat X}v\rangle\right]
 \le \tfrac{\beta}{2}\|Y_c v\|^2+C\|v\|^2+C\beta^{-1}\|\nabla v\|^2 .
\]
三色相加并用 PF3，得
\[
 \mathfrak h(v)\ge(c\beta s^2-C)\|v\|^2\qquad
 \text{当 }v\text{ 支撑于 }|Y|\ge s/2 .
 \tag{WT10c}
\]
固定 \(l,i,j\) 和中心相对根的偏移 \(z\)，同时平移所有中心。对 \(\Pi_1\) 谱带使用 PF12 的权 \(e^{-\omega d(x_e,x)}\)，\(\omega\) 为小固定数。为明确这一步，令 \(G(t')\) 为所有单位带内形式的 \(\sum_x\|\mathbf1_{|Y(x+z)|\ge t'} e^{-\omega d(x_e,x)}v\|^2\) 的上确界。对 \(t'\ge s/2\) 取从 \(t'\) 至 \(t'+\delta\) 的线性坡，权的共面损失至多 \(C\omega^2 G(t')\)，配置导数损失至多 \(C G(t')/(\beta\delta^2)\)。与 \(H_1v\) 配对用同一谱带的 Cauchy，至多 \(G(t')\)。由 WT10c，\(\beta s^2\ge C_1\) 时取 \(\delta=C_2/(\beta s)\)，\(C_2\) 固定大、再令 \(C_1\) 足够大，即有 \(G(t'+\delta)\le G(t')/2\)。而 \(G(0)\le C_\omega\)，故对任意边根及其预定偏移 \(z\) 有
\[
 E_\rho\sum_e |v_e|^2\mathbf1_{\{|Y(x_e+z)|\ge s\}}
 \le C e^{-c\beta s^2}\|v\|^2,\qquad v\in{\rm ran}\Pi_1 .
 \tag{WT10d}
\]
权中取 \(x=x_e\) 即可。此式独立于所选 \(t\)，是 WT5 允许加这些事件的依据。

**逐面改进。** 对 \(\zeta_x>0\)，在 \(Q_r(x)\) 中如 WT10 极大化 \(d^2\sqrt q\)。设极大点为 \(y\)，其值对应 \(M=\sqrt{q(y)}\)。对 \(8\le l\le \min(r,d/8)\)，以 \(y\) 为 WT10a 的中心，将 \(F\) 的一色一面分量与 \(\delta_y c\) 配对，得
\[
 \langle F_{ij}(y),c\rangle
 =\langle (A_U F)_{ij},\eta_l g\rangle
       -\langle F_{ij},[A_U,\eta_l]g\rangle .
\]
截断交换子在环带的二范至多 \(C/l^2\)，因为逐步乘积式给 \((A_0\eta_l)g\) 和 \(\Delta\eta_l\) 乘协变差。故末项至多 \(C\sqrt{a_0}/l^2\)。对第一项用 SU6。\(d_U^*d_U F\) 的配对由 \(|d_UF|\le CM^2\) 及 \(\|D(\eta_l g)\|_2\le C\) 给 \(CM^2 l^2\)。交换子乘曲率也至多 \(CM^2\sum|\eta_lg|\le CM^2 l^2\)。最后 \(d_U Z_S\) 的配对恰是 WT10a 的分子。此处 \(d\ge8l\ge64\)，故 \(\Lambda\) 及其所读各面都在原小作用盒内。由 \(Z_S=d_U^*F\) 和有界重叠直接得到 \(|Z_S|_\Lambda\le C\sqrt{a_0}\)，分母有界，配对至多 \(C s_0\)。总得
\[
 M\le C(\sqrt{a_0}l^{-2}+M^2l^2+s_0).
\]
若 \(d^2M\) 超过充分大的固定数，因 \(r^2s_0=o(1)\) 而 \(d\le r+1\)，有 \(s_0/M=o(1)\)。照 WT10 取 \(l=\lfloor c_1 M^{-1/2}\rfloor\)，先定小 \(c_1\) 再取足够小的作用阈值，除以 \(M\) 得矛盾。故 \(d^2M\le C_1\)。现在取 \(l=\lfloor c_2 d\rfloor\) 且 \(c_2\le 1/8\) 足够小，\(CM^2l^2\le M/2\)。若 \(l<8\)，直接用 \(M\le2\sqrt{a_0}\) 与 \(d\le C(c_2)\)。两种情形合起来给 \(d^2 M\le C(\sqrt{a_0}+r^2s_0)\)。于是
\[
 \boxed{\quad\max_{Q_{r/2}(x),\,i<j}|1-P_{ij}|
            \le C(\sqrt{a_0}\,r^{-2}+s_0)\le C'/r^2=:\epsilon .
 \quad}                                                         \tag{WT10e}
\]
这里的确定性推论只用小作用盒和 WT10a 的投影读数上端。逐边力上端在 WT5 仍有独立用途，例如控制原锚的配置导数。
本式的关键是测试向量沿配置变化时同时控制其算子范数、迹和归一化读数的梯度。只用逐边力的上端得到的是 WT8。

### 3.3　乘子导数的两种费用

令 \(\mathcal G_x\) 表示 \(\zeta_x>0\)，\(\mathcal G_x^+\) 表示 \(x\) 的固定十格内有这样的顶点。若需更多固定邻居，可把十换成更大固定数。令 \(H_x\) 包含以 \(x\) 为输出的整行，\(D w(x)\) 含所有轴。所需粗估为
\[
\boxed{\begin{aligned}
 &E_\rho\sum_x \mathbf1_{\mathcal F_x}
      \big(|w(x)|^2+|H_x|^2+|\nabla H_x|^2\big)
                      =O_A(\beta^{-A})\quad(A<\infty),\\
 &E_\rho\sum_x\mathbf1_{\mathcal G_x^+}
        \big(|D w(x)|^2+\beta^{-1}|H_x|^2\big)
                         \le C/r^2 .
\end{aligned}}                                                     \tag{WT11}
\]
第一行的 \(w\) 来自 PF13、WT10d、WT6 和谱带外 \(e^{-t}\) 尾。可把 \(s_0\) 减至 \(s_0/4\) 并将邻域常数加大。对 \(H\)，取光滑 \(\psi_x\) 在 \(\mathcal F_x\) 上为一，只在同一盒中有边力或 WT10a 的读数模超过 \(s_0/2\) 时非零，导数至多多项式。可用上述局部事件软指示的补积。以 \(\psi_x^2 w(x)\) 乘 \(H_1w\) 的对应行并分部，得
\[
 \beta^{-1}\|\psi H\|^2\le
 C\|\psi w\|(\|H_1 w\|+C\|w\|)+C\beta^{-1}\|\,|\nabla\psi|w\|^2 .
\]
在减半阈值时重复同一估计。再用 WT7 的 \(\mathscr L H\) 以 \(\psi_x^2 H_x\) 测试，右侧总范数至多多项式。分部同样给第一行最后一项。没有在全格上对普通概率作力的并集。

对第二行构造只读面价的 \(\xi_x\in[0,1]\)。用间距约 \(r/100\) 的格网和非负分片单位 \(\theta_z(x)\)，每片支撑在距 \(z\) 不超过 \(r/16\)，重叠有界、格差 \(O(1/r)\)。可用各轴分段线性帽函数的积。对锚 \(z\) 取 \(A'_z\) 为距其 \(r/2\) 内全部面价之和。取 \(\xi_x=\sum_z\theta_z(x)\psi(A'_z/a_0)\)，光滑 \(\psi\) 在 \([0,2]\) 上为一、\([4,\infty)\) 上为零。则在 \(\mathcal G_x^+\) 及所需邻点 \(\xi=1\)，且
\[
 |\Delta \xi|\le C/r,\qquad |\nabla\xi|^2\le C/a_0,\qquad
 \xi_x>0\ \Longrightarrow\ \sum_{|y-x|_\infty\le r/4,p\text{ 起于 }y} (1-c_p)\le4a_0 .
\]
导数界用每边的面数有界和 \(\sum |d A'_z|^2\le C A'_z\)，这里求和只计该锚的配置方向。将 SV7 用于 \(\xi w\)，得 \(\mathfrak h(\xi w)\le C/r^2\)，因 \(1/(\beta a_0)+\|H_1 w\|\ll r^{-2}\)。又 \(\delta w=0\) 给 \(\|\delta(\xi w)\|\le C/r\)。在 \(\xi w\) 支撑附近用 BA57 的算子恒等式
\[
                         B=A_U-D\delta+\mathcal R,\qquad
 |\mathcal R_{eg}|\le C\sum_{p\ {\rm 邻近}\ e,g}|F_p|
 \quad\text{在固定带宽内}.
 \tag{WT12}
\]
按 BA55 分盒，对 \(|\xi w|\) 用四维盒内 Sobolev 和 \(2,4,4\) Hölder，余项二次型的绝对值至多
\(C\sqrt{a_0}(\|D(\xi w)\|^2+r^{-2})\)。
吸收后 \(\|D(\xi w)\|^2+\beta^{-1}\|\nabla(\xi w)\|^2\le C/r^2\)，即得 WT11。导数在 \(\xi=1\) 处为零。特别地，局部 Hessian 的总平方仍允许增长到 \(\beta^{1/2+o(1)}\)。

## 4　直接使用无限格核，第一层估计

### 4.1　近邻移动只扫过一条窄带

矩阵输出边在 \(x\)，输入边在 \(y=x+z\)，\(d=|z|\) 用最短欧氏距离，\(h=1+d\)。对矩阵取 \(D_x,D_y\) 分别表示输出的协变差和转置后按输入指标作的协变差。两套搬运对易。记 \(A_x,A_y,\delta_x,\delta_y\) 同理。写 \(\|M_z\|^2=E_\rho\sum_x |M(x,x+z)|^2\)，仍总计轴、色和列。以 \(H^0(z;v)\) 表示 BA32 在起点坐标的无限格核，\(\widehat H^0(k)=\sum_z H^0(z)e^{ik\cdot z}\)。定义
\[
 T(x,y)=\mathbf1_{d\le r/4}\,H^0(z;w(x))\,\tau_{x\leftarrow y},
 \qquad W=H-T,\qquad e=BT+TB+\mathcal B(w).
 \tag{WT13}
\]
\(\tau\) 是按轴 \(1,2,3,4\) 固定顺序走最短坐标路的伴随搬运。以后只在 \(d\le r/16\) 及一层邻居用核方程，外层硬截口不会进入。由 BA20 和 WT10 前的频带证明，
\[
 |H^0(z;v)|\le C h^{-3}|v|,\qquad
 \|T\|\le C,\qquad
 \|\zeta\nabla T\|^2+\|\,|\nabla\zeta|W\|^2\lesssim_*\beta^{1/2}.
 \tag{WT14}
\]
符号在零点附近的 \(p\) 次导数至多 \(C_p|k|^{-1-p}\)。路径求导即使用 \(Ch\) 的粗界也只多 \(\sum_{d\le r}h^{-4}=O(\log r)\)，其余用 WT5、11。这里及下文 \(W\) 的第一指标是输出。

需要的系数上端，对每个固定的相对偏移 \(q'\) 在 \(|q'|\le r/8\) **一致**，有
\[
 E_\rho\sum_x\mathbf1_{\mathcal G_x^+}|w(x)|^2
                      |F_{ij}(x+q')|^2
   \le C\epsilon\sqrt{a_0}/r^2\lesssim_*\beta^{-1}.
 \tag{WT15}
\]
用 WT10e 拿掉一份 \(|F|\)，再以 \(|\xi w|^2\) 放大其余权。将格分成边长介于 \(r/100,r/50\) 的盒。每个活跃盒有一处 \(\xi>0\)，故平移后的整盒都在其 \(r/4\) 小作用窗内。按 WT12 后同样的 \(2,4,4\) 估计即得。取邻近的有限步平移可缩短预留的 \(r/8\) 界，或直接用同一覆盖。

对 \(d\le r/16\) 有逐偏移上端
\[
 \|\zeta e_z\|+\|\zeta(\delta_x W)_z\|+\|\zeta(\delta_y W)_z\|
   \le C h^{-3}\big(r^{-1}+h\sqrt\epsilon/r\big).
 \tag{WT16}
\]
两份散度把 \(\zeta\) 放在所得的输出基点。证明分三处。

1. 平坦场、常 \(w(x)\) 时，BA18–20 的恒等式 \(K\mathcal H+\mathcal H K=-\dot K,\ \mathcal H s=t\) 与 \(\mathcal H=\mathcal H^*\) 给三项严格相消。对 \(H\) 的两份散度用 WT7 及 \(H=H^\top\)，右端只在共端点的位置出现。遇到邻点的 \(w\) 用 WT11，费用为 \(C/r\)。在 \(\mathcal B(w)\) 的有限支撑内，局部三阶系数换成平坦值也只需 WT15 和 WT11。确实可在固定小盒做树规，局部光滑系数偏差由有限个面弦长控制。
2. 当 \(B\) 或散度把输入或输出端移动一个固定步时，比较前后两条坐标路，只需把新增的步沿其余轴回移。两路差由至多 \(Ch\) 张近路小面的弦长之和控制。若同轴步反向，先回移再约去逆对。改变输出端时，先沿新增步将 \(w\) 换到原点，费用为 \(C/r\)。余下的路差乘原点 \(w\)，用 WT15，按三角不等式至多 \(Ch\sqrt\epsilon/r\)。\(B\) 自身的有限路系数同理。核的每个邻偏移仍有 \(C h^{-3}\) 上端。
3. 输出散度直接算相邻输出根的 \(T\)，不把整条长路反过来。输入散度直接算相邻输入端。因而不需估计面积为 \(d^2\) 的两条反序路之间的误差。所有估计均保持总平方归一。

由 \(\sum_{d\le r}h^{-4}\le C\log r\)，WT16 的三项在该区域的总平方为 \(O(r^{-2})\)。对 \(\mu=\zeta,\chi\)，换成 \(\delta_x(\mu W),\delta_y(\mu W)\) 时至多多付 \(CR^{-2}\|\mathbf1_{\mathcal G^+}W\|^2\lesssim_*\beta^{-1/2}\)。

### 4.2　双指标能量和截断交换子

记 \(J=\lfloor r/64\rfloor\)。对 \(\mu=\zeta,\chi\) 同时有
\[
\boxed{\quad
 \sum_{d\le J}\left[
      h^{-4}\|(\mu W)_z\|^2+
      h^{-2}\Big(\|(D_x,D_y)(\mu W)_z\|^2
                  +\beta^{-1}\|(\mu\nabla H)_z\|^2\Big)\right]
                 \lesssim_*\beta^{-1/2} .
 \quad}                                                         \tag{WT17}
\]
这里 \(D\) 先作用于矩阵再取偏移，每个 \(z\) 只计一次。证明先固定 \(1<\alpha<2\)。如 BA56，用 \(H_c=(C_\alpha^2+d^2)^{1/2}\) 和 \(f=H_c^{-\alpha}\psi(z/J)^2\)，\(\psi\) 在单位球为一、二倍球外为零。以下 \(\mathcal E_\alpha(M)\) 为 BA57 的正部，即内球的 \(H_c^{-\alpha-2}|M|^2\) 与两指标的相邻平均权差平方之和，\(\mathcal T_\alpha=J^{-\alpha-2}\|\mathbf1_{\mathcal G^+} W\|^2\)。WT11、14 给
\[
 \mathcal T_\alpha\lesssim_* \beta^{-1/2+(2-\alpha)/4}.
 \tag{WT18}
\]
对 \(M=\mu W\) 用 BA57 的乘积恒等式，得
\[
 \langle fM,BM+MB\rangle\ge
 c_\alpha\mathcal E_\alpha(M)-C_\alpha\mathcal T_\alpha
 -C_\alpha\!\sum_{a=x,y}\|\mathbf1_{d\le 3J}\delta_a M\|^2 .
 \tag{WT19}
\]
为明确所需假设，两个指标的 \(A_U\) 项各给相邻平均权差平方和一半 \(A_0 f\) 的乘法项。散度分部时落在 \(f\) 的差用 \(|\Delta f|\le C_\alpha h^{-1-\alpha}\)，吸收任意小倍正部。余项 WT12 中用 \(f(z')\le2 f(z)+C_\alpha h^{-2-\alpha}\) 处理邻块，再把 \(\sqrt f\,|M|\) 沿一个指标延零，按 PF54 使用 \(2,4,4\)。固定输入也只需任一活跃输出的盒覆盖半径 \(2J+O(1)\) 的球。由 \(|\Delta\sqrt f|\le C_\alpha h^{-1-\alpha/2}\)，余项至多 \(C_\alpha\sqrt{a_0}(\mathcal E_\alpha+\mathcal T_\alpha)\)，对每个固定 \(\alpha<2\) 最终可吸收。

用 WT7 与 \(f\mu^2 W\) 配对。空间作用项由 WT19 控制，须补一个交换子。记 \(a,b'\) 为相邻的矩阵位置，含两份空间指标。对称化后权差因子为
\[
             \tfrac12(\mu_a-\mu_{b'})(f_a\mu_a-f_{b'}\mu_{b'}).
\]
只在输出移动时非零。第一份差至多 \(C/R\)。第二份差展开，\(f\) 的差出现时用 Young，连同相邻 \(\mu\) 差的 \(C/R\) 界，合计绝对值至多
\[
 \delta\,\mathcal E_\alpha(M)+C_{\delta,\alpha}\mathcal T_\alpha
       + C_{\delta,\alpha}R^{-2}\|\mathbf1_{\mathcal G^+}W\|^2.
\]
这里还用 \(\mu_a\le\mu_{b'}+C/R\) 使每份被吸收的 \(W\) 都带自身的乘子。配置项分部后由完成平方给
\[
 \langle f\mu^2 W,\mathscr L H\rangle\ge
 c\beta^{-1}\|\sqrt f\,\mu\nabla H\|^2
 -C\beta^{-1}\big(\|\mu\nabla T\|^2+\|\,|\nabla\mu| W\|^2\big).
\]
最后 \(E_w-e\) 的配对由 \(\|fM\|\le C_\alpha J^{(2-\alpha)/2}
(\mathcal E_\alpha+\mathcal T_\alpha)^{1/2}\) 和 WT7、16 付款。取 \(\delta\) 充分小，即得所有正项至多 \(C_\alpha\beta^{-1/2+(2-\alpha)/4+o(1)}\)。内球将权减至 \(h^{-4},h^{-2}\)，再按所需的每个固定幂余量取 \(\alpha\) 足够接近二，得到 WT17。没有在临界指数二直接使用 BA56。

**第一层推论。** 对任意固定 \(0<\tau<1/12\)，
\[
 \sum_{d\le\beta^\tau} h^2\|(\chi W)_z\|^2=o(1).
 \tag{WT20}
\]
确实 WT17 右端只多 \(\beta^{6\tau}\)。特别是 BA47 的多项式截断数 \(p\) 可直接取 \(\lfloor\beta^{1/10}\rfloor\) 来近似同一内窗的 Hessian。将 WT13 中 \(\mathcal H\) 换成 \(\mathcal H_p\) 时，未加权核差平方和至多 \(C/p\)，而带 \(h^2\) 的内窗只多 \(C\beta^{2\tau}/p\)。例如取 \(\tau=1/24\) 此项趋零。真正用于下面读数的是无限格核，因而没有这项额外限制。

## 5　只读奇偏移的第二层估计

令 \(\widetilde H_z(x)=H(x,x+z)\tau_{x+z\leftarrow x}\)，输入色沿 WT13 原路逆搬。波浪号在其它矩阵上含义相同。写 \(M_z^{\rm o}=(M_z-M_{-z})/2\)，反向时轴编号保持不变。要证
\[
 \boxed{\quad
  \sum_{d\le\beta^\tau} h^2
      \big\|\chi\big(\widetilde H^{\rm o}_z-(H^0)^{\rm o}(z;w(x))\big)\big\|^2
                =o(1),\qquad 0<\tau<1/8 .
 \quad}                                                         \tag{WT21}
\]
第一层已经给出 \(\tau<1/12\) 时包含偶部的结论。推进奇部时，要先去掉随 \(z\) 集中在原点附近的源项。直接再差分 WT16 会让这一项支配整个估计。

### 5.1　把局部源分开

令 \(D'=\lfloor r e^{-b}\rfloor=\beta^{1/4-o(1)}\)，故 \(10D'<J\)，\((D')^2\epsilon=o(1)\)。设
\[
 P_0=A_x+A_y+\mathscr L,\qquad M=\chi W.
\]
在 \(d\le8D'\) 由 WT7、12–13 逐项展开
\[
\begin{aligned}
 P_0 M &= S_0+R_0,\\
 S_0 &=\chi(E_w-e)+\sum_{a=x,y}D_a(\chi\delta_a W)
       +\beta^{-1}\nabla_\rho^*((\nabla\chi)W-\chi\nabla T),\\
 R_0 &=-\chi(\mathcal R_x+\mathcal R_y)W
       +[A_x,\chi]W-[D_x,\chi]\delta_x W
       -\beta^{-1}\langle\nabla\chi,\nabla H\rangle_{\rm 配置}.
\end{aligned}                                                     \tag{WT22}
\]
\(\mathcal R_y\) 是输入指标的 WT12 余项。特别是最后一项合并了 \(\nabla W\) 与 \(\nabla T\)。公式按弱形式理解。支持相邻 \(x\) 的 \(\mathcal R_x\) 只须在乘 \(\chi_x\) 处取小面上端。

在矩阵配置 \(H^1\) 中取闭子空间，要求 \(d>8D'\) 或 \(\zeta_x=0\) 时矩阵几乎处处为零。以
\[
 \mathcal D(V)=\|(D_x,D_y)V\|^2+\beta^{-1}\|\nabla V\|^2
\]
为平方范数。空间内有
\[
 \Big(\sum_z\|V_z\|^4\Big)^{1/4}\le C\|D_y V\|,\qquad
 \|V\|\le CD'\|D_yV\|.
\]
第一式对 \(z\mapsto\|V_z\|\) 零延拓用 PF54，因为相邻范数差至多对应的协变差范数。于是该范数完备。取 \(V\) 为 \(S_0\) 在该内积的 Riesz 代表，即 \(P_0V=S_0\) 对上述子空间的测试成立。则
\[
                   \mathcal D(V)\lesssim_*\beta^{-1/2}.
 \tag{WT23}
\]
逐项验证如下。对 \(d\le8D'\)，WT16 给 \(\|\chi e_z\|\le C h^{-3}/r\)，因 \(D'\sqrt\epsilon\le C\)。故 \((\sum_z\|\chi e_z\|^{4/3})^{3/4}\le C r^{-1}(1+\log D')^{3/4}\)，求和只在该球。对 \(E_w\) 用 \(CD'\|E_w\|\lesssim_*\beta^{-1/4}\)。两份散度按一次分部用 WT16，输入、输出各留一层邻居。配置项同理用 WT14，\(\beta^{-1/2}\big(\|\,|\nabla\chi|W\|+\|\chi\nabla T\|\big)\lesssim_*\beta^{-1/4}\)。故全部源对任一测试的上端为 \(\beta^{-1/4+o(1)}\) 乘测试范数。

对剩下的源有
\[
                 \sum_{d\le 6D'} h^{-2}\|(R_0)_z\|^2
                               \lesssim_*\beta^{-1}.
 \tag{WT24}
\]
第一项的系数由 WT10e 至多 \(C\epsilon\)。把邻近的 \(\chi_x W(x',y)\) 换成 \(\chi_{x'}W(x',y)\) 另付 \(C R^{-2}\|\mathbf1_{\mathcal G^+}W\|^2\) 在乘 \(\epsilon^2\) 之前。故 WT17 给上端 \(C\epsilon^2 ((D')^2\beta^{-1/2+o(1)}+\beta^{-1/2+o(1)})\)。第二、三项有个细节。单用 \(CR^{-1}\mathbf1_{\mathcal G^+}|W|\) 会不够。这里用
\[
 |\chi_x-\chi_{x'}|\le C R^{-1}\zeta_{x'}+C R^{-2}\mathbf1_{\mathcal G_x^+}
 \qquad(x,x'\text{ 邻近}).
\]
在同一个有限带宽内还可再移动 \(x'\) 有限步。因此这两项总费用至多
\(C R^{-2}(D')^2\beta^{-1/2+o(1)}+C R^{-4}\|\mathbf1_{\mathcal G^+}W\|^2\)。
末项用 \(\nabla\chi=2\zeta\nabla\zeta\)。在 \(\mathcal F_x\) 外用 WT17 对 \(\zeta\nabla H\) 的上端，多一份 \(\beta^{-1}\)。在内用 WT11 的 \(\nabla H\) 尾。以上各项均满足 WT24。

### 5.2　再作一次输入差分

记 \(U=M-V\)（本节的 \(U\) 是矩阵余项），\(Z_i=D_{y,i}U\)。对 \(d\le 6D'\)，由 WT17、23，
\[
 \sum_{d\le6D'}\left(h^{-4}\|U_z\|^2+
          h^{-2}\big(\|Z_z\|^2+\beta^{-1}\|(\nabla U)_z\|^2\big)\right)
                          \lesssim_*\beta^{-1/2}.
 \tag{WT25}
\]
对 \(V\) 的第一项用 \(\sum h^{-8}<\infty\) 和上面的四范数。对 \(\nabla M\) 用 WT14、17。下面有
\[
 \boxed{\qquad
           \sum_{d\le D'}h^{-4}\|Z_z\|^2
                                \lesssim_*\beta^{-1}.
 \qquad}                                                        \tag{WT26}
\]
证明仍取固定 \(1<\alpha<2\)，WT19 的 \(f\) 改为半径 \(D'\)。分别以 \(D_{y,i}^*(f Z_i)\) 测试 \(P_0U=R_0\)。这些测试全部属于 WT23 的子空间。确实 \(D_{y,i}\) 不移动 \(x\)，也不移动配置，故保持 \(\zeta_x=0\) 上的消失。若把子空间的支撑同时限制在输入根上，这一步便不再直接成立。有限格上空间差和搬运系数的配置导数有界，故测试在配置 \(H^1\) 中。按弱形式，所读方程为
\[
 P_0 Z_i=D_{y,i}R_0+[A_y,D_{y,i}]U+[\mathscr L,D_{y,i}]U .
\]
左侧用 BA56 的乘积恒等式，给
\[
 c_\alpha\mathcal E_\alpha(Z)+\beta^{-1}\|\sqrt f\,\nabla Z\|^2
       -C_\alpha\mathcal T_Z,\qquad
 \mathcal T_Z=(D')^{-\alpha-2}\sum_{d\le4D'}\|Z_z\|^2
             \lesssim_*\beta^{-1+(2-\alpha)/4}.
\]
最后用 WT25。此处 \(\mathcal E_\alpha\) 的球半径也是 \(D'\)。以下记 \(I_\alpha=\mathcal E_\alpha(Z)+\mathcal T_Z\)，加权源范数 \(\|Q\|_\alpha^2=\sum_{d\le4D'}h^{-\alpha}\|Q_z\|^2\)，所用固定邻居均在 \(6D'\) 内。

* 对 \(D_{y,i} R_0\) 分部。因 \(|\Delta f|\le C_\alpha h^{-1-\alpha}\) 及相邻平均权，
\(\|h^{\alpha/2}D_{y,i}^*(fZ_i)\|\le C_\alpha\sqrt{I_\alpha}\)。故只需 WT24 乘 \((D')^{2-\alpha}\) 作平方费用。
* 令 \(D_j=D_{y,j}\)。有
\[
 [A_y,D_i]U=\sum_j D_j^*[D_j,D_i]U+[D_j^*,D_i]D_j U .
\]
第一项按刚才的分部，所需费用至多 \(C\epsilon^2\|U\|_\alpha^2\)，由 WT25 至多 \(C\epsilon^2(D')^{4-\alpha}\beta^{-1/2+o(1)}\)。第二项的配对绝对值至多 \(C_\alpha\epsilon (D')^2 I_\alpha\)，可吸收。因为 \(U\) 在 \(\zeta_x=0\) 处消失，两步交换子都可在 WT10e 的盒内估计。
* 对配置交换子，令 \(D_i\) 在带配置导数的张量上只搬动原输入指标。则 \([\nabla,D_i]\) 和 \([\nabla,D_i^*]\) 都是有限步有界块。每个搬运只读一条边，连同输入指标上的联络，只需有界个配置色分量。精确的弱配对为
\[
 \beta\langle[\mathscr L,D_i]U,f Z_i\rangle
   =\langle[\nabla,D_i]U,f\nabla Z_i\rangle
     -\langle\nabla U,[\nabla,D_i^*]\,(f Z_i)\rangle .
\]
将任意小固定倍的正部移到左边，余下费用至多
\(C_\alpha\beta^{-1}\|U\|_\alpha^2+
  C_\alpha\beta^{-2}(D')^2\|\nabla U\|_\alpha^2\)。
由 WT25，二者均至多
\(C_\alpha\beta^{-3/2+o(1)}(D')^{4-\alpha}\)。

因此内球的 \(h^{-4}\|Z_z\|^2\) 总和至多 \(C_\alpha\beta^{-1+(2-\alpha)/4+o(1)}\)，按 WT17 同样的固定幂余量约定得 WT26。

### 5.3　回到两条反向路

对 \(\widetilde U_z\) 作普通 \(z\) 差，除 \(Z\) 外还要比较端点相邻的两条坐标路。由 WT10e 及 WT16 的窄带比较，费用至多
\(C\epsilon^2\sum_{d\le D'}h^{-2}\|U_z\|^2\lesssim_*\beta^{-1}\)
在 \(h^{-4}\) 权下成立。于是 WT26 同样控制 \(\Delta\widetilde U\) 的内半球。取 \(l=\lfloor\beta^\tau\rfloor\)，在对称盒 \([-l,l]^4\) 内减均值用普通 Poincaré。因均值在奇部消去，
\[
 \sum_{d\le l} h^2\|(\widetilde U_z)^{\rm o}\|^2
   \le C l^4\!\sum_{|z|_\infty\le l,i}\|(\Delta_i\widetilde U)_z\|^2
                \lesssim_* l^8\beta^{-1}.
\]
而 \(V\) 直接用 WT23 之前的四范数，
\(\sum_{d\le l}h^2\|\widetilde V_z\|^2\lesssim_*l^4\beta^{-1/2}\)。
当 \(\tau<1/8\) 两项趋零，证明 WT21。每项都是先取矩阵范数平方再对场、根、列求和，未先作空间弱极限。

## 6　随格增长的 Hessian 对数下端

WT21 已给出不经配置分部的一个结果。在 WT6 的全体方向或整表中，对 \(0<\tau<1/8,\ l=\lfloor\beta^\tau\rfloor\)，有
\[
 \frac1{\log l}\sum_{d\le l} d^2\|(\chi\widetilde H_z)^{\rm o}\|^2
                    \ \longrightarrow\ \frac{10}{\pi^2}.
 \tag{WT27}
\]
若只计第 \(i\) 个输出方向，右侧改成 \(\frac2{\pi^2}(1+\|w_i\|^2)+o(1)\) 的逐格表达。去掉 \(\chi\) 和奇部，原矩阵的相同平方和至少有这笔量。特别地
\[
 \liminf\frac1{\log\beta}\sum_{d\le\beta^{1/8}}d^2\|H_z\|^2
                 \ge\frac5{4\pi^2}.
 \tag{WT28}
\]
证明先算核。记 \(B_i=\operatorname{ad}_{v_i}\)，与作用 Hessian 的记号按下标区分。由 BA42，按 WT13 的 Fourier 约定，
\[
 H^0_{ij}(z;v)=-\frac{z_i B_j+z_j B_i-\delta_{ij}\sum_k z_k B_k}
                         {2\pi^2 |z|^4}+O(|v|\,|z|^{-4}),\qquad d\ge1.
 \tag{WT29}
\]
主项为 \((4\pi^2|z|^2)^{-1}\) 的偏导。其 Fourier 来源可将 \(|k|^{-2}\) 写成 \(\int_0^\infty e^{-t|k|^2}dt\)，作高斯反变换得到。去掉零点附近的光滑截断以外部分在 \(d\ge1\) 反复分部，取五阶或更高导数即在无穷远可积。原点余项的 \(p\) 阶导数至多 \(C_p|v||k|^{-p}\)，用 WT10 前的频带法得余量。主项为奇函数。令 \(n=z/d\)，每行的分子除 \(d\) 后平方和的角均值为
\(\tfrac12(\sum_j\|B_j\|_{\rm HS}^2+\|B_i\|_{\rm HS}^2)\)，用 \(E n_i n_j=\delta_{ij}/4\)。乘三球面积 \(2\pi^2\) 及 \((2\pi^2)^{-2}\)，再用 \(\|\operatorname{ad}_p\|_{\rm HS}^2=8|p|^2\)，得到上述行系数。单位立方与积分的误差由 \(O(d^{-5})\) 控制，故总误差为 \(O(|v|^2)\)。由 WT21 和三角不等式即得 WT27。WT28 对每个固定 \(\tau\) 先取下极限再令 \(\tau\uparrow1/8\)。

**一项有限距离复核。** 只留 \(B_1\)，第 \(11\) 块的标量乘子为 \(-\mathrm i\sin k_1/\varrho\)。在 \(z=d e_1,\ d\ge1\) 上先积 \(k_1\)，标量核精确为
\[
  -\frac12\int_{[-\pi,\pi]^3}\exp(-d\lambda(q))\,\frac{d^3q}{(2\pi)^3},
 \qquad \lambda(q)=2\operatorname{arsinh}\frac{\sqrt{\sum_j(2-2\cos q_j)}}2 .
\]
这是因为一维有质量格 Green 核为 \(e^{-d\lambda}/(2\sinh\lambda)\)，取中心差即可。令 \(R=|q|,\ n=q/R\)，有 \(\lambda=R-(1+\sum_j n_j^4)R^3/24+O(R^5)\)。用二球均值 \(E\sum n_j^4=3/5\)，在零点附近令 \(R=z'/d\) 积分，余项由指数尾乘多项式控制，得到标量核与 \(-1/(2\pi^2d^3)\) 的比为 \(1+4/d^2+O(d^{-4})\)。次项系数是 \((1+3/5)5!/(24\cdot 2!)\)。在 \(d=8\) 时全比约 \(1.07030\)，直接将主项视为精确核会明显偏小。

### 6.1　包括最低格动量的相位差

对任意 \(p=p_\beta>0,\ p\to0\) 以及预定单位轴 \(n\in\mathbb R^4\)，记
\[
 \mathfrak l(p)=\min\{\log(1/p),\tfrac18\log\beta\},\qquad
 I(p,n)=\sum_z |e^{\mathrm i p n\cdot z}-1|^2\|H_z\|^2 .
\]
当 \(pn\) 是对偶格点时，\(I(p,n)\) 正是 \(H\) 与顶点相位乘子交换子的平方范数，最短位移的取法不影响结果。任意其它 \(p,n\) 按所选位移读。则
\[
 \boxed{\begin{aligned}
 \frac{I(p,n)}{p^2\mathfrak l(p)}
    &\ge \frac{7+2\|n^\top w\|^2}{3\pi^2}-o(1),\\
 \liminf \frac{\sum_{j=1}^4 I(p,e_j)}{p^2\mathfrak l(p)}
    &\ge\frac{10}{\pi^2},\\
 \liminf\frac{L^2}{\log\beta}\sum_{j=1}^4 I(2\pi/L,e_j)&\ge 5 .
 \end{aligned}}                                                  \tag{WT30}
\]
第一式对 \(n\) 一致。令 \(0<c<1,\ 0<\tau<1/8\) 固定，将半径限制为 \(l=\lfloor\min(c/p,\beta^\tau)\rfloor\)。其内相位权至少为 \((1-Cc^2)p^2 (n\cdot z)^2\)。该权对反向偏移为偶，故可仅留 WT21 的奇部。用 WT29 计算带 \((n\cdot z)^2\) 的对数系数，记 \(\omega=z/d\)。对全部行平方和，三球平均的分子为
\[
 E_\omega (n\cdot\omega)^2
      \left(2\sum_i\|B_i\|_{\rm HS}^2+
                       2\|\textstyle\sum_i\omega_i B_i\|_{\rm HS}^2\right)
       =\frac{7\sum_i\|B_i\|_{\rm HS}^2+
                        2\|\sum_i n_i B_i\|_{\rm HS}^2}{12}.
\]
乘 \(1/(2\pi^2)\)，用 WT6 去掉 \(\chi^2\) 的质量误差，给第一行的系数。因为 \(\log l\ge(8\tau-o(1))\mathfrak l(p)\)，先取格极限，再令 \(\tau\uparrow1/8,\ c\downarrow0\) 即可。四轴之和由 \(\sum_j\|w_j\|^2=1\) 得到。最后用 \(\beta=O(\log L)\)，在最低格动量处 \(\mathfrak l=(\log\beta)/8\)。当 \(\limsup\log(1/p)/\log\beta<1/8\) 时保留完整的 BA34 对数。在 \(2\pi/L\) 处尚未得到 \(\log L\) 的系数。

## 7　增长的力读数

取 \(N=\lfloor\beta^\nu\rfloor\)，\(0<\nu<1/4\)，固定 \(\nu/2<\tau<1/8\)，\(l=\lfloor\beta^\tau\rfloor\)。若只用 WT20，限制为 \(\nu<1/6,\ \tau<1/12\)。以下 \(\widehat z\) 是实边试验的普通起点 Fourier 变换，空间变量改记 \(q'\)。取四十八个
\[
 \widehat z(k)=\frac{\mathrm i\sin k_j\,G_N(\varrho)^2}{\sqrt{\log N}} e_{i,c},
 \quad 1\le j,i\le4,\quad 1\le c\le3,\qquad
 G_N(\varrho)=\frac {1-(1-\varrho/16)^N}{\varrho}.
 \tag{WT31}
\]
在空间将它们截到 \(|q'|\le l\)，仍记 \(z\)。它们为奇函数，特别在原点为零。下列一致上端使 WT21 可以直接配对，
\[
 \begin{gathered}
 |z(q')|\le\frac{C_A}{(1+|q'|)\sqrt{\log N}}
            (1+|q'|/\sqrt N)^{-A},\\
 \|z\|_1\le C N^{3/2},\quad \|z\|_2\le C\sqrt N,\quad
 \|h^{-1} z\|_2+\|\Delta z\|_2\le C .
 \end{gathered}                                                \tag{WT32}
\]
第一式也在截前成立。按 WT10 前的分带法，尺度 \(\theta\ge N^{-1/2}\) 的 \(p\) 次频导至多 \(C_p\theta^{-3-p}/\sqrt{\log N}\)，由几何级数闭式得出。最内球用有限和及 \(|k|\le C/\sqrt N\) 也有同一界。每带反变换至多 \(C_A\theta(1+\theta |q'|)^{-A}/\sqrt{\log N}\)。求和得到第一式。空间差平方另用 \(\int\varrho|\widehat z|^2\le C\)。因 \(l/\sqrt N\) 是正幂，截尾在任何固定多项式权下均小于任意负幂。允许以 WT31 的原乘子计算极限。

按 \(E_\rho\sum_{x,j'}\chi_x^2|w_{j'}(x)|^2/\|\chi w\|^2\) 抽场、顶点和列 \(j'\)。在该根记 \(u_\chi=\chi_x |w_{j'}(x)|,\ v=w_{j'}(x)/|w_{j'}(x)|\)。所有零点按零权处理。沿 WT13 的逆路把 \(z(q')\) 搬到 \(x+q'\) 读右架方向 \(X_z\)，记 \(G_z=\sqrt\beta\langle Z_S,X_z\rangle\)。箭头下标的 \(X\) 与热秩 \(X\) 分开。由 WT21、32，
\[
 \big\|X_z v-P_v^\perp H^0(v)z\big\|_{L^2({\rm 根})}=o(1).
 \tag{WT33}
\]
这里投影在十二维单位球的切空间，\(H^0(v)z\) 只输出根的四行。普通右架导数与联络的同边差在 \(z(0)=0\) 时严格消失。除以 \(|w_{j'}(x)|\) 的平方由密度消去，余下正是 WT21 乘 \(\|h^{-1}z\|_2^2\)。故不需对 \(X_z\chi\) 作除法。

为核对增长测试的分部，预先把根置于树规，每条起点的色架按同一批路取。在 \(\zeta_x>0\) 时 WT10e 给每条被用的树规边伴随距一至多 \(C l\epsilon\)。若 \(z,z'\) 是任意两条测试，\(K\) 为 BA18 的平坦作用 Hessian，则
\[
\begin{aligned}
 |\beta^{-1/2}X_zG_{z'}-\langle z,Kz'\rangle|
 &\le C\big(\epsilon N+l\epsilon\sqrt N+
               l^2\epsilon^2 N+s_0 (1+\log l) N^{3/2}\big)=o(1),\\
 \beta^{-1/2}|\operatorname{div}_{\rm Haar}X_z|
 &\le C\beta^{-1/2} N^{3/2}=o(1),\\
 \beta^{-1/2}\|X_z u_\chi\|
 &\lesssim_* \beta^{-1/4}\sqrt N=o(1).
\end{aligned}                                                     \tag{WT34}
\]
最后一行左侧按原律和根、列求和，未再乘根密度。第一行中，WT12 或 BA11 给 \(B-\partial_U^*\partial_U=O_{\rm op}(\epsilon)\) 在该球的二次型估计。树规下 \(\|\partial_U z-\partial_0 z\|\le C l\epsilon\sqrt N\)，而 \(\|\partial_0 z\|\le C\)。导数落在搬运路及同边标架时有一份力，沿每条坐标路求速度的模之和至多 \(C(1+\log l)\)，因按步数 \(j\) 走到的顶点距离至少为 \(j/2\)，用 WT32，对另一测试求 \(\ell^1\) 即得。Haar 散度只需逐边求导，所导的同一根边在每条简单路上至多出现一次。最后一式由 WT11、14 及 \(\|\nabla(\chi w)\|\lesssim_*\beta^{1/4}\)。各幂次即便以 \(\tau=1/8,\nu=1/4\) 代入 WT34 仍为负。以 \(G_z\) 自身测试给 \(E_{\rm 根}G_z^2\le C+o(1)\|G_z\|_{L^2({\rm 根})}\)，故力有一致二矩。

将 \(Z=(Z_{ji})\) 写成四乘四的颜色方阵，表示 WT31 的实线性组合。由 BA42、49 的积分及 WT33–34，
\[
 \begin{split}
 (\log N)^{-1/2}X_z v&=\kappa P_v^\perp\mathscr M_v(Z)+o_{L^2({\rm 根})}(1),\\
 \mathscr M_v(Z)_i&=\sum_j[v_j,Z_{ij}-Z_{ji}]+[v_i,\operatorname{tr}Z],\\
 (\Sigma Z)_{ji}&=\tfrac{\kappa}{6}
         (5Z_{ji}-Z_{ij}-\delta_{ij}\operatorname{tr}Z),
 \qquad \kappa=\tfrac1{64\pi^2}.
 \end{split}                                                     \tag{WT35}
\]
\(\Sigma\) 是 \(\langle z,K z'\rangle\) 的极限矩阵。系数来自 \((2\pi^2/(2\pi)^4)(\tfrac12\log N)/\log N\) 乘三球平均。响应使用 \(E n_i n_j=\delta_{ij}/4\)，协方差用 \(E n_i n_j n_k n_l=(\delta_{ij}\delta_{kl}+\delta_{ik}\delta_{jl}+\delta_{il}\delta_{jk})/24\)。\(\varrho G_N\) 换成径向下截 \(N^{-1/2}\)，内侧用 \(N\varrho/16\)，外侧用指数尾，归一化前只差 \(O(1)\)。起点相位和格色散的有界余项也只付 \(O(1)\)。

## 8　非阿贝尔小球与未截整表

### 8.1　平移后仍有一份固定高斯

先用 \(h_N=\sqrt{\log N/\beta}\) 代替 \(h_*\)。四十八个力合记 \(G\)。WT34–35 允许 BA51–52 的联合分部。为核对在整表和缩小事件上的用法，考虑紧标记 \(V'\) 和读数 \(Y\) 的有限极限部分。若 \(\beta^{-1/2}X_z V'\to0\) 于根律 \(L^1\)，而 \(\beta^{-1/2}X_zY=\kappa D(V') Z+o_{L^1}(1)\) 在有限读数的紧支撑测试下成立，且 \(D\) 为紧标记的连续函数、只作用于轴反对称部分，则条件于 \(V'\) 有
\[
          G\sim N(0,\Sigma),\qquad
          Y=D G+Y_0,\qquad Y_0\text{ 与 }G\text{ 条件独立}.
 \tag{WT36}
\]
的确，先对 \(Y\) 作一点紧化，测试在有限部分有紧支撑。根律分部中求导 \(u_\chi^2\) 的项用 WT34 第三行和 Cauchy，力的二矩使撤下测试截断合法。对归一矩阵在零点可先避开 \(|w_{j'}|\le\delta\)，固定有限格上以密度所含的平方和一阶导数可积性令 \(\delta\downarrow0\)。在有限部分按标记条件化，特征函数满足
\(\nabla_t\phi=-(\Sigma t+\kappa D^\top\theta)\phi\)。
由 \(\Sigma D^\top=\kappa D^\top\)，在联合特征函数中以 \(t-D^\top\theta\) 代 \(t\)，即得 WT36。若有限部分质量小于一，先在该部分归一，最后乘回原质量。

预定单位轴 \(\lambda\) 可取逐格收敛子列。对 \(Y=\lambda^\top v/h_N,\ V'=v\)，有限部分有 \(\lambda^\top v=0\)。此时 \(D Z=\lambda^\top\mathscr M_v(Z)\) 只读反对称部分，\(\kappa DD^\top=a_G(I_3-v^\top v)\)。这来自 \(\operatorname{ad}_c\operatorname{ad}_c^\top=4(|c|^2I-cc^\top)\) 及两份反向输入。最大两特征值至少 \(a_G/2\)，迹为 \(2a_G\)。投影到前两方向并拆出各向同性部分，平移后的圆盘概率至多 \(1-e^{-s^2/a_G}\)。若有限部分有全质量，由条件高斯独立性和二矩下半连续给 \(h_N^{-2}E|\lambda^\top v|^2\) 的下极限至少 \(2a_G\)。若有质量逃到无穷，该下极限为无穷。

### 8.2　两个低阶奇异值同时小时的体积

令 \(Y_2=Q_2(v)/h_N\)。在 \(Y_2\) 有限部分，\(v=\xi\otimes c\) 秩一，\(|\xi|=|c|=1\)。标记仍为 \(v\)。导数 \(D=dQ_2(v)P_v^\perp\mathscr M_v\) 消去纯迹。取 \(\xi=e_1\)，活跃的三个行方向为 \(i=2,3,4\)，各读 \(c\wedge[c,Z_{i1}-Z_{1i}]\)。因此在
\((\xi\wedge\xi^\perp)\otimes(c\wedge c^\perp)\cong\mathbb R^{3\times2}\)
上，\(\kappa DD^\top=a_G I_6\)。更具体地，给定平移后
\[
       Y_2\ \simeq\ Y=M_0+\sqrt{a_G}\,\mathcal N_{3\times2}.
 \tag{WT37}
\]
\(\mathcal N\) 的六个条目独立标准正态。由奇异值分解，\(\sigma_1(v)\to1\)，\(Y_2\) 的三个奇异值为 \(\sigma_1\sigma_2/h_N,\sigma_1\sigma_3/h_N,\sigma_2\sigma_3/h_N\)。最后一项消失，故三项读数同时满足
\[
  \left(\frac{\sigma_3(v)}{h_N},
        \frac{|Q_2(v)|^2}{h_N^2},\frac{|Q_3(v)|}{h_N^2}\right)
        \ \longrightarrow\
  \left(s_{\min}(Y),\ |Y|^2,\ \sqrt{\det(Y^\top Y)}\right)
 \tag{WT38}
\]
在该部分的联合极限意义下成立。取有限紧集再增长，故无需对逃逸部分假定紧性。

第一项沿用 BA53 的精确维数。简述其证明，三乘二矩阵的体积在 \(Y=Q\sqrt J,\ J=Y^\top Y\) 下正比于 \(dJ\,dQ\)。两列写为 \(r u,t u+h z\) 时体积权 \(r^2h\) 恰好被 \(J\) 的 Jacobian \(4r^2h\) 消去。矩阵 \(J\) 的高斯密度含 \(e^{-{\rm tr}J/(2a_G)}\) 及标架积分 \(\int e^{\langle M_0\sqrt J,Q\rangle/a_G}dQ\)。平移 \(J\mapsto J+s^2 I\) 时，\(M_0 J M_0^\top\) 半正定增加。由左右正交不变和独立翻列，积分为两个奇异值分别进入两个 \(\cosh\) 因子的乘积平均，故不减。移整个正定锥得
\(\Pr(s_{\min}(Y)>s)\ge e^{-s^2/a_G}\)。

后两项有联合下端。设 \(R_3,R_2,R_1\) 相互独立，分别是三、二、一维标准高斯的模。对任一非负有界连续、逐坐标非减的 \(\Phi\)，
\[
 E\Phi\left(\frac{|Y|^2}{a_G},
          \frac{\sqrt{\det(Y^\top Y)}}{a_G}\right)
 \ge E\Phi\left(R_3^2+R_2^2+R_1^2,\ R_3R_2\right).
 \tag{WT39}
\]
给定第一列，将第二列正交分解为沿第一列和垂直两份，条件下为独立的平移高斯。平移后任一中心球的概率不增，由径向递减的密度按球分层即见。故第二列的两个模可同时换成 \(\sqrt{a_G}R_1,\sqrt{a_G}R_2\) 作下界。两读数剩下都对第一列的模单调，再用同一事实即可。特别地
\[
 \Pr(R_3 R_2>s)
   =\sqrt{2/\pi}\int_0^\infty r^2 e^{-(r^2+s^2/r^2)/2}\,dr
   =(1+s)e^{-s}.
 \tag{WT40}
\]
确实把 \(r^2\) 前的系数改为 \(u>0\)，不带积分外 \(r^2\) 的积分等于 \(\sqrt{\pi/(2u)}e^{-s\sqrt u}\)。对 \(s>0\) 微分并代换 \(r\mapsto s/(\sqrt u\,r)\) 得一阶方程，零点值直接可积。再对 \(u\) 微分得到 WT40。另一变量为六自由度卡方。

**两个奇异值也能同时比较。** 令 \(T_0,D_0'\) 独立，密度分别为 \(e^{-t}\) 和 \(d\,e^{-d/2}/4\)（正半轴）。在 WT37 中，对每个非负有界连续、逐坐标非减的 \(\Phi\) 有
\[
 E\Phi\left(\frac{s_{\max}(Y)^2}{a_G},\frac{s_{\min}(Y)^2}{a_G}\right)
           \ge E\Phi(T_0+D_0',T_0).
 \tag{WT40a}
\]
写 \(J/a_G=R\operatorname{diag}(t+d,t)R^\top,\ t,d>0\)。在二维对称阵坐标中，迹和无迹两分量是线性的，后两分量作极坐标，半径正比于 \(d\)，所以体积权正比于 \(d\,dt\,dd\,dR\)。中心高斯时 \((t,d)\) 正好有上述独立律。任意平移只把密度乘上正的标架积分再归一。固定 \(R\)，增加 \(t\) 或 \(d\) 都使 \(M_0 J M_0^\top\) 半正定增加，故如 WT38 后的双 \(\cosh\) 论证，该乘子对两坐标非减。平均 \(R\) 不破坏单调性。独立律下两坐标非减函数正关联，可先条件于一个坐标，再在另一个坐标用独立副本的差乘积非负。应用于该乘子和 \(\Phi(t+d,t)\) 即证 WT40a。这个比较对每个平移一致，因而适用于 WT36 的条件剩余量。

### 8.3　二阶子式逃逸、回到真实根律

若 \(|Y_2|=\infty\)，只在 \(Y_3=Q_3(v)/(h_N |Q_2(v)|)\) 有限时需再读。用同一分母取标记 \(U'=Q_2(v)/|Q_2(v)|\)，两处在 \(|Q_2|\le2h_N\) 做 BA45 的光滑正截断。先在测试中乘 \(\psi(|Y_2|/R')\)，\(\psi\) 在一以下为零、二以上为一。对 \(Y_3\) 保持紧支撑，WT33、35 使截断、\(U'\)、\(Y_3\) 分母的缩放导数在根律 \(L^1\) 中均为 \(O(1/R')\)。先取格极限再增 \(R'\)。在该部分 \(\sigma_2/h_N\to\infty,\ \sigma_3/\sigma_2\to0\)，因
\(\sigma_3/\sqrt3\le |Q_3|/|Q_2|\le\sigma_3\)。
保留 \(U'\) 就保留前两主轴和前两主色的定向平面，且 \(|Y_3|=(1+o(1))\sigma_3/h_N\)。

WT36 的 \(D\) 由 \(U'\) 与 \(P_v^\perp\mathscr M_v\) 作三阶余子式配对。取主轴与主色作基，仅读 \(i=3,4\) 两行的第三色，
\[
 \left\langle c_3,\sum_{j=1,2}\sigma_j[c_j,Z_{ij}-Z_{ji}]\right\rangle .
\]
因 \(\sigma_1^2+\sigma_2^2=1\) 于极限成立，条件协方差是 \(a_G I_2\)，纯迹被消去。圆盘小球至多 \(1-e^{-s^2/(2a_G)}\)。该部分上 \(|Y_3|=0\) 无质量。若 \(|Q_3|/h_N^2\) 有限而 \(|Y_2|=\infty\)，必有 \(|Y_3|=0\)，故其质量为零。于是两份子式读数在逃逸部分都趋向无穷，在有限部分有 WT39。两种情形可同时带上所看闭小球的指示量取联合子列极限，规定指示量为一的收敛序列必满足上述极限约束。由此得 WT2 的 \(h_N\) 版本。

WT6 保证有权根律和未截 \(w\) 根律的总变差为 \(o(1)\)，两者读的是同一 \(v\)。上面的分布下端因而对原根成立。对轴二矩，直接用 \(\|\lambda^\top w\|^2\ge\|\lambda^\top\chi w\|^2\)。对其余二矩，用固定截断再单调增加，或对补事件使用 Fatou。对每个固定 \(\nu<1/4\) 先取格极限，最后令 \(\nu\uparrow1/4\)，用阈值连续性。得到 WT1–3，且
\[
 \liminf h_*^{-2} E\sigma_3(v)^2\ge a_G,\qquad
 \liminf h_*^{-2}\inf_{|\lambda|=1}\|\lambda^\top w\|^2\ge2a_G .
 \tag{WT41}
\]
这里 \(E\) 均按未截根。WT3 的两项使用 \(E(R_3^2+R_2^2+R_1^2)=E(R_3^2R_2^2)=6\)。展开到 \(\log\beta/\beta\) 及其平方的系数分别为 \(3/(4\pi^2)\) 与 \(3/(128\pi^4)\)。

WT40a 还能跨越两种部分。在 \(|Y_2|\) 逃逸时第二奇异值除以 \(h_N\) 发散，第三奇异值若有限，其平方除以 \(a_G h_N^2\) 按圆盘界随机大于等于二自由度卡方，后者又随机大于等于 \(T_0\)。两者都发散时对任一有界逐坐标非减读数直接取其上确界。故对扩展正半轴平方上有界连续、逐坐标非减的 \(\Phi\)，
\[
 \liminf E\Phi\left(\frac{\sigma_2(v)^2}{a_G h_*^2},
                     \frac{\sigma_3(v)^2}{a_G h_*^2}\right)
             \ge E\Phi(T_0+D_0',T_0).
 \tag{WT41a}
\]
这里同样先对 \(h_N\) 证明，再令 \(\nu\uparrow1/4\)。用 \(T_0+D_0'\) 的尾 \(s e^{-s/2}+e^{-s}\)，得到
\[
 \boxed{\qquad\limsup\Pr(\sigma_2(v)^2\le s a_G h_*^2)
          \le1-s e^{-s/2}-e^{-s},\qquad
      \liminf h_*^{-2}E\sigma_2(v)^2\ge5a_G .\qquad}
 \tag{WT41b}
\]
特别是允许任取随场变化的一维颜色子空间时，四行到该直线的最小平方距离和为 \(\sigma_2^2+\sigma_3^2\)，在 \(a_G h_*^2\) 尺度上有 \(2T_0+D_0'\) 即六自由度卡方的联合下端。未在两个奇异值均发散的部分对其差作断言。

### 8.4　一次支付所有系数投影

记 \(G=D_t^*D_t,\ K_\lambda[z]=\|\lambda^\top D_t z\|^2,\ K_{\rm far}[z]=\sum_{|q'|\le\beta^{1/8}} |q'|^2\|(\nabla D_t z)_{q'}\|^2\)。\(A_-\) 表示自伴矩阵的非负负部。则
\[
 \boxed{\begin{aligned}
 \sup_{|\lambda|=1}L^2\operatorname{tr}
       \left(\frac{\beta}{\log\beta}K_\lambda
                          -\frac1{16\pi^2}G\right)_-&=o(1),\\
 L^2\operatorname{tr}\left((\log\beta)^{-1}K_{\rm far}
                          -\frac5{4\pi^2}G\right)_-&=o(1).
 \end{aligned}}                                                  \tag{WT42}
\]
若任一式不成立，取其负谱空间的正交基 \(P\)，有 \(\|LD_tP\|^2\) 正下端且由 SU21 有界。使用 WT6 的第一种整表归一，WT41 或 WT28 给矛盾。同边在第二式中的权恰为零。这里的球和带 \(d^2\) 权，不能据此将无权总平方的下端改成对数发散。

用 SU45 首式的证明，WT4 的 \(t=o(L^2)\) 保持 \(L^2\operatorname{tr}G\ge4P_{c Z_*}/(5c)-o(1)\)。故 WT42 分别给出
\[
 \inf_{|\lambda|=1}\frac{\beta L^2}{\log\beta}\operatorname{tr}K_\lambda
 \ge\frac{P_{c Z_*}}{20\pi^2 c}-o(1),\qquad
 \frac{L^2}{\log\beta}\operatorname{tr}K_{\rm far}
 \ge\frac{P_{c Z_*}}{\pi^2 c}-o(1).
 \tag{WT43}
\]
这些是原标签同一时刻的必要费用，即使留存的方向空间为空也成立。子式结论按列根解释，未把非线性子式写成系数二次型。WT4 是重新选择的一次共同时间，不声称 WT42 在 SU15 的任一旧时刻成立。

**最低格动量的整表读法。** 令 \(\Gamma_j\) 在起点 \(x\) 的所有边上乘 \(e^{2\pi\mathrm i x_j/L}\)，定义 \(K_{{\rm wave},j}[z]=\|[\Gamma_j,\nabla(D_t z)]\|^2\)，\(K_{\rm wave}=\sum_j K_{{\rm wave},j}\)。与 WT42 相同的负谱投影论证用 WT30 得
\[
 \boxed{\begin{aligned}
 L^2\operatorname{tr}
 \left(\frac{L^2}{\log\beta}K_{{\rm wave},j}
                        -\frac76 G-\frac13 K_{e_j}\right)_-&=o(1),\\
 L^2\operatorname{tr}
 \left(\frac{L^2}{\log\beta}K_{\rm wave}-5G\right)_-&=o(1),\\
 \frac{L^4}{\log\beta}\operatorname{tr}K_{\rm wave}
                      &\ge \frac4c P_{cZ_*}-o(1).
 \end{aligned}}                                                 \tag{WT43a}
\]
这里 \(K_{e_j}\) 是取预定轴 \(e_j\) 的 WT42 前的 \(K_\lambda\)。用到了 \(K_{e_j}\preceq G\) 和 \(\sum_jK_{e_j}=G\)。交换子本身对原 Hessian 的全部偏移取和，不要求另行选定一份长路截断。

### 8.5　保留第 165 轮已经选定的时刻

若 SU20a 起初已选充分小的固定 \(a_+\)，则在 SU15、SU19 **原先选出的时刻**可保留原 \(r_+=\lceil\beta^{3/16}\rceil\)、原布局平均和原 SU25 的 \(\eta=\gamma=\epsilon_m^{1/3},\ \omega=\epsilon_m\) 版本。不改变任何梯度。对这些方向的原像归一，或对 SU42 任意总质量有下端的标准正交列族归一，WT2–3、WT41–41b 均成立，只需把 \(h_*\) 换为
\[
 \boxed{\qquad h_{\rm old}^2=\frac18\,\frac{\log\beta}{\beta} .\qquad}
 \tag{WT44}
\]
WT42 的第一行常数改为 \(1/(32\pi^2)\)，第二行的上限半径改为 \(\beta^{1/16}\)，常数改为 \(5/(8\pi^2)\)。WT43a 中 \(7/6,1/3,5,4/c\) 四个下端常数也相应减半。这一版仍在同一 \(t\) 上与 SU41、45 同时成立。WT44 是旧时刻的加强，不要求旧的每个截后向量恰是标量梯度。

证明如下。在 \(\zeta_x^{(0)}=1-\bar W(e_x)\) 上另乘一个只用于测试的 \(\kappa_x\)。对每个中心 \(y\) 将距其 \(R/4\) 内、\(8\le l\le r_+\) 的全部 WT10a 读数作补积 \(\prod(1-\vartheta(|Y|/s_0))\)，再按距 \(x\) 至多 \(R/16\) 的 \(y\) 取均匀平均得到 \(\kappa_x\)。相邻平均集的对称差给 \(|\Delta\kappa|\le C/R\)。其导数只在投影力事件上出现，至多多项式。由 WT10d 和 SU25 的谱尾，\(\|(1-\kappa)w\|\) 比任何固定负幂都小。原 \(\zeta^{(0)}\) 按 SU13、21、25 可由第一出边换给整个顶点，故 \(\zeta=\kappa\zeta^{(0)},\ \chi=\zeta^2\) 仍满足 WT6。WT10e 用 \(r=r_+\) 和固定 \(a_0=a_+\) 成立。WT11 只需起初的固定作用常数足够小，导数在大力事件外采用 SU12、20a 的有界上端。

此处 WT19 不能要求同一固定 \(a_+\) 随 \(\alpha\) 变小。改用 \(J=\lfloor r e^{-b}\rfloor,\ D'=\lfloor r e^{-2b}\rfloor,\ b=\sqrt{\log\beta}\)。WT10e 给 \(J^2\epsilon=o(1)\)，故 WT19 中有限带宽余项的绝对值直接不超过
\(C_\alpha\epsilon J^2(\mathcal E_\alpha+\mathcal T_\alpha)\)，对每个固定 \(\alpha<2\) 都能吸收。以下列出重新核算的平方指数。写 \(\rho=3/16\)，在每个幂上允许任意小固定正余量，
\[
\begin{array}{c|c|c}
\text{量}&\text{指数上端}&\rho=3/16\\ \hline
\|\mathbf1_{\mathcal G^+}H\|^2 &1-2\rho&5/8\\
\text{WT16 的总平方}&-2\rho&-3/8\\
\text{WT17 及 WT25 左侧}&1-6\rho&-1/8\\
\mathcal D(V)&-2\rho&-3/8\\
\text{WT24 及 WT26 左侧}&1-8\rho&-1/2
\end{array}                                                       \tag{WT45}
\]
WT17 的环带为 \(J^{-4}\beta^{1-2\rho}\)，配置项和空间乘子项分别至多 \(\beta^{-2\rho+o(1)}\) 和 \(R^{-2}\beta^{1-2\rho+o(1)}\)，这里 \(R\ge\sqrt\beta\)。WT23 的 \(D'\|E_w\|\) 平方为 \(\beta^{2\rho-1+o(1)}\)。WT24、26 的主要损失是前一层乘 \(\epsilon^2(D')^2\) 或 \((D')^{-2}\)，各给 \(-2\rho\)。配置交换子至多多付 \(\beta^{-1}(D')^2\)，同样够用。于是 \(l^8\beta^{-1/2+o(1)}+l^4\beta^{-3/8+o(1)}=o(1)\) 对 \(l=\lfloor\beta^\tau\rfloor,\tau<1/16\) 成立。WT34 的末行改为 \(\beta^{-3/16+o(1)}\sqrt N\)，其余用 \(\epsilon\le C/r^2\)，故可取每个 \(\nu<1/8\)。沿用 WT35–42 得证。原先的起始作用阈值若未满足这里的固定小量要求，应使用 WT4 的独立选档结论。

### 8.6　新时刻也保留三项无权下端

在 WT4 的新时刻，SU41、45 对同一张 \(D_t\) 表保留。给出核对，避免把旧时刻结论直接挪用。对 WT6 的任一归一列族，令 \(b'=\chi w\)。在两种归一中实际有 \(\|w_0\|\le C m^C\)，而 \(t\ge c\beta e^{3b},\ R\ge c\sqrt\beta e^{3b/2}/m\)。由 SV7、WT5、11 和 \(\delta w=0\)，
\[
\begin{aligned}
 \beta\mathfrak h(b')+\beta\|\delta b'\|^2
   &\le C\big(\beta m^C/t+e^{-7b}+\beta/R^2\big)+o(1)=o(1),\\
 \|\nabla b'-\chi H\|
    +\sqrt\beta\big(\|D b'-\chi D w\|+\|C(b')-\chi C(w)\|\big)&=o(1).
\end{aligned}                                                     \tag{WT46}
\]
同面乘子取正正面首点值。对配置项只求导一次，误差为 \(\|\,|\nabla\chi| w\|\)。WT10e 保证 BA4 的逐面支撑，故 BA6 直接给 SU41 前两项反例所需的下端。第三项若有反例，负谱空间的总质量有正下端，且 \(\sqrt\beta\|C(w)\|\) 有界。WT20、46 给每个固定偏移上 \(\nabla b'\) 对 \(H^0(z;b'(x))\) 的绝对误差趋零。又 \(\|\nabla b'\|\lesssim_*\beta^{1/4},\ \|D b'\|\le C/r+C/R\)。重作 BA23 对 \(C\) 的两式，测试导数的误差为 \(\beta^{-1/4+o(1)}\)，其余固定偏移项直接代入。按 BA24、26 得
\(\beta\|C(b')\|^2\ge(8g_4+2)\|b'\|^2+\|\sum_i b'_i\|^2-o(1)\)。
WT6、46 给矛盾。从而 SU41 成立，再用 WT43 前的共同迹下端即给 SU45。这里未把未截的面半迹一律换成正数。

## 9　原史反查与缺项

* **紧 \(U(1)\)。** 真紧圆群或其三份独立积上，伴随括号消失，WT29、WT35 的颜色响应全为零。给一个轴常速度可得非零周期的一形式，不能计入精确梯度。按 [C36 前的紧圆群原场反查](../physical-cross118/README.md)，每色裸面价系数 \(B_0\log(1/a_{\rm lat})\) 取 \(B_0>8\)。先固定每个物理盒再加细，保留平坦角，则普通表的 \(X\to\infty\)，而 \(v_j=\coth(\pi j/32)\) 给 \(K(2)/\sqrt{K(1)K(3)}\) 的上极限至多 \((2\sqrt{v_1v_3}/(v_1+v_3))^{2c}<1\)，\(c=1,3\)。这一路径已不满足普通 S1。若考察空间 \((x,Y,Z)\)，每只固定物理盒的上述细化先完成，之后才比较方盒 \(x=Y\to\infty\) 且 \(Z\) 固定，或固定 \(Y,Z\) 后只令 \(x\to\infty\)。这两条后续限序都保留紧 Wilson 的原格取限。下面固定耦合自由表的通量渐近不能倒用成紧 Wilson 的逐格等式。
* **三色 Maxwell。** 空间 \((x,Y,Z)\) 先固定再加细。第一非零纵波物理能量 \(2\pi/x\) 乘 \(Y\)，方盒 \(x=Y\) 给 \(2\pi\)，固定 \(Y,Z\) 再令长边 \(x\to\infty\) 给零。去谐和的辅助高斯对根 \(8\sin^2(\pi a_{\rm lat}/x)\) 乘 \((Y/a_{\rm lat})^2\) 对应给 \(8\pi^2\) 和零。按 [C36–38](../physical-cross118/README.md)，固定 \(g,\rho>0\) 并保留电磁整数通量，时长 \(j\rho x\) 时每空间边 \(\ell\) 的因子是 \([\Theta(j\rho g^2\ell^2/(YZ))\Theta(j\rho g^{-2}\ell^2/(YZ))]^3\)，\(\Theta(s)=\sum_{n\in\mathbb Z}e^{-\pi s n^2}\)。方盒 \(x=Y\to\infty\) 而 \(Z\) 固定，短边给 \((x/(j\rho Z))^3\)，热秩 \(X\asymp x^3\)，短边对三迹比的因子趋于 \(64/27\)。固定 \(Y,Z\) 仅拉长 \(x\) 时热秩有界。固定时长时两种几何的 \(\log X\) 分别为 \(x^2,x\) 阶。四边同形同放的自由表又与尺度无关。上述两种伸长都脱离 WT1 的固定形状，三份独立的颜色也不给 WT3 的李括号。
* **四维共形窗口。** 在固定形状共同放大时，若归零极限热迹有限，且同时含真空和正激发，则 \(X\) 有界且 \(\log K\) 严格凸。此情形与普通 S1 的有界支相容。含动力学物质的候选共形模型还须另查原作用、Gauss 律及局部条件律。WT1–46 没有据局部颜色响应排除这类窗口。
* **热临界与三维 Ising。** 若短边固定 \(Z_c=1/T_c\)，则 \(Z_c/u_n\to0\)。[C39](../physical-cross118/README.md) 在 \(2s\times R'\times R'\) 周期盒、\(s\ge6\) 固定、任意固定正有限逆温下，以铁磁链端点正行列式给两对径片联合律与边缘积的亲和度 \(\alpha_{R'}\le e^{-c_{\beta,s}^2(R')^2/72}\)，\(K(1)\ge\alpha_{R'}^{-2/3}\)。这也包括三维临界值。此读数不能识别临界，常数不对 \(s\to\infty\) 一致。

WT17、21 只控制近对角及更远一点的奇部。它们没有给出全 Hessian 的常数上端、低频有符号括号的严格节省或极慢标量空间的维数上端。WT3 约束归一后的平方，单面有向括号的期望符号仍待控制。没有据此证明普通 S1、单尺度 32、指定相共同正隙或其余物理热表分支。

## 10　离线复算

本目录运行

~~~sh
python3 -I -B check.py
~~~

仅用 Python 标准库和 NumPy，固定种子 16620261217。一次复算覆盖 105 组、853729 个标量比较。按机器可有浮点舍入差异。

1. 用有理数核对 BA58、WT4–26、WT27–45 的两套幂次和常数。在四维实际 \(SU(2)\) 随机场上重算 Hodge 交换子、模平方、力的独立方向差分和两端的窄带路径。
2. 在 \(5^4\) 周期格内取 \(3^4\) 个 Dirichlet 内点，显式求协变 Green 解。核对 648 个内边色方向的微分能量，另以配置有限差分验 \(g,X,Y_c\) 的一阶导、规协变、截断交换子及逐点支配。测试截断在 Dirichlet 盒外严格为零。
3. 在有密度的配置圆上用有限 Fourier 模式和两套不对易颜色搬运检查 WT19、22、26 的逐项符号。在另一有限空间显式求一次受限变分解，核对 \(D_y^\ast(fD_yU)\) 的支撑与配对。
4. 对无限格核验反变换、轴向一维精确解、两种三重求积和二阶修正。以周期相位乘子直接核对 WT43a 的交换子平方和，再用 24 个三球节点核对 WT27、35 的角矩、全部 48 维响应与协方差。再验三色子式导数的协方差、Gram 体积元、正锥位移、两个径向分布、两特征值 Jacobian 和 WT41b 尾积分。
5. 用非对易系数表核对整表负谱投影。核对紧圆磁读数、两种自由 Maxwell 伸长、固定形状正热谱以及 2187 条有界场铁磁链。自由表用 \(g=5/4,\rho=1/2,\ Z=1\)，将 \(x\) 从 48 增至 96，方盒 \(Y=x\) 和固定 \(Y=2\) 的热秩倍率分别为 8 和 1 至显示精度。

脚本核对有限恒等式、常数和数值对照。原史上游假设、极限估计与物理结论的逻辑仍由正文承担。
