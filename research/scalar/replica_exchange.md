# 两份真实 Wilson 路径在时间切口的交换代价

在两份独立的四维各向同性周期 Wilson 场上，右端切片来自哪个副本，可以只看规范不变磁面来判别。设各轴周期 \(N_\mu\ge\beta^{1/20}\)，\(G\) 为固定正维紧连通李群，取固定忠实酉表示。若时间间距 \(b\) 满足 \((1+b)^8=o(\beta^{1/100})\)，正确配对与交叉配对的总变差趋于一。该结论包括弱裸耦合下的等边周期格。在长方形格上，若允许一条空间轴足够长，这个结论还能达到任意给定的物理厚度 \(a b\to\ell>0\)。下文给出两种几何的不同体积门槛。

对没有先积分掉切口链接的整段交换，还能算出精确的相对熵，并得到按切口面积衰减的 Hellinger 亲和度。以下记 \(\mathrm{Aff}(P,Q)=\int\sqrt{dP\,dQ}\)，\(\mathrm{TV}(P,Q)=\frac12\int|dP-dQ|\)。两个数量都针对指定的概率分布。原来的转移谱隙取的是带符号的线性算子范数。[完整转移与奇交换扇区](wilson_gain.md) · [实际边缘与开放盒归一](open_transfer.md) · [固定端面的强耦合体积效应](open_volume_obstruction.md)

## 原始链接上的硬交换

时间标签 \(\sigma_t\in\{0,1\}\) 决定是否交换两份副本在第 \(t\) 层的全部空间链接及从该层出发的时间链接。记这一保积 Haar 的对合为 \(S\)，原双副本律为 \(P\)，\(Q=S_*P\)。在时间圆上设 \(h=\#\{t:\sigma_t\ne\sigma_{t+1}\}\)。被改配的面集合 \(\Sigma\) 包含每道切口的全部 \(3V_s\) 个时间面，\(V_s=N_1N_2N_3\)，这里 \(\Sigma\) 只数一遍几何面。在切口上，每个输出面含一个原副本的三条边和另一副本的一条上层空间边。时间段内部的面在双副本作用求和中保持不变。[源码的面乘积](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Faces.lean#L44-L50) · [规范不变性与积 Haar 权](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L45-L59)

写 \(f(g)=\operatorname{ReTr}\rho(g)/D,\ s=1-f,\ \bar f=\int f\,dg\)。任一边的边缘为 Haar，因为可在其一个端点作用任意规范变换。与另一独立副本的三边相乘后，该单个混合面的期望迹即为 \(\bar f\)。代入 Gibbs 密度的对数比，得到

\[
 D(P\Vert Q)=D(Q\Vert P)
  =2\beta\sum_{p\in\Sigma}\big(\mathbb E_\beta f(U_p)-\bar f\big)
  =2\beta|\Sigma|(1-\bar f)+O_G(|\Sigma|).                    \tag{1}
\]

最后一步用各面 \(Y_p=\beta s(U_p)\) 的一致一阶矩，仅在上述大周期弱裸耦合条件下使用。前一个等号对任意正 \(\beta\) 及非退化周期成立。有平凡子表示时 \(\bar f\) 是其维数除以 \(D\)，基本表示 \(SU(2)\) 的 \(\bar f=0\)。[单面作用的精确定义](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/MatrixGroup.lean#L108-L116) · [单面及多面矩界](plaquette_spreading.md)

亲和度可直接估计。在每个切口只取第一空间方向，并在每条周期行上删掉闭圈的最后一条边，于是各上层切片上留下森林。取输出副本使三条下方边始终来自原副本 1、而上层一边来自原副本 2。总共留下 \(m=h(N_1-1)N_2N_3\) 张面。第二副本在这些上层边的联合边缘是**独立 Haar**。各切口时间层的森林之并仍是森林，在每个连通分量选根并递归选取顶点规范变换，可将森林从任一组边值送到任一另一组边值。积 Haar 是这个传递作用的唯一不变概率。第一副本与森林独立，给定第一副本后左右乘法及取逆均保持 Haar，故全部选中面在交换律 \(Q\) 下的 holonomy 仍是独立 Haar。

令 \(H\) 为这些输出面上 \(Y_p\) 的和。固定 \(0<c<1\)，记 \(z(t)=\int e^{-t s(g)}dg\)、\(C_\Lambda(c)=V^{-1}\log[Z((1-c)\beta)/Z(\beta)]\)。在原律下，对各副本分别使用同取向多面矩再相乘。在交换律下使用上述精确独立性，得到

\[
 \mathrm{Aff}(P,Q)
 \le \sqrt{\mathbb E_P e^{cH}\;\mathbb E_Q e^{-cH}}
 \le [\,e^{C_\Lambda(c)}z(c\beta)\,]^{m/2}
 \le [C_{G,c}\beta^{-\dim G/4}]^m .                              \tag{2}
\]

第一步是对插入 \(e^{cH/2}e^{-cH/2}\) 的积分用 Cauchy–Schwarz。\(s\) 的唯一零点是单位元，此处的非退化二次型及 Haar 的局部体积给 \(z(c\beta)=O_{G,c}(\beta^{-\dim G/2})\)。弱耦合区的压力差 \(C_\Lambda(c)=O_{G,c}(1)\) 对所述周期一致。\(SU(2)\) 有 \(z(t)=2e^{-t}I_1(t)/t\sim\sqrt{2/\pi}\,t^{-3/2}\)。直接 Metropolis 交换的平均接受率为 \(1-\mathrm{TV}(P,Q)\le\mathrm{Aff}(P,Q)\)。对有界可测 \(F\)，这个提议对应的平衡 Dirichlet 型至多 \(2\|F\|_\infty^2\mathrm{Aff}(P,Q)\)。[多面矩的不等式 (4)](plaquette_spreading.md) · [紧群弱耦合自由能的原始研究](https://arxiv.org/abs/1602.01222)

即使看过完整样本再随机挑选**非恒定**的交换时间模式，仍有相同的障碍。自适应输出密度不超过所有候选推前密度之和。取平方根时用 \(\sqrt{\sum a_i}\le\sum\sqrt{a_i}\)，并记 \(r=[e^{C_\Lambda(c)}z(c\beta)]^{(N_1-1)N_2N_3/2}\)。有 \(h\) 个切口的模式至多 \(2\binom{N_t}{h}\) 个，周期性使 \(h\) 为偶数。自适应亲和度至多 \(2[(1+r)^{N_t}-1-N_t r]\)。当 \(N_t r\to0\)，它趋于零，包含弱耦合的等边周期格。这个计数适用于上述逐片整体更名方式。

## 在规范不变的两端判别配对

现在只保留时刻 \(0,b\) 的有序两副本切片。以 \(P_{\rm same}\) 表示两份独立真 Wilson 路径诱出的四端点律，以 \(P_{\rm cross}\) 表示仅交换右端两个标签后的端点律。固定 \(u>0\)，取同一空间取向的一张面 \(F_x=\exp(-uY_{p_x})\)。对空间位置 \(x\) 构造可在两端读取的量

\[
 D_x=(F_{1,0,x}-F_{2,0,x})(F_{1,b,x}-F_{2,b,x})\in[-1,1].
\]

交叉配对将每个 \(D_x\) 变号。为定量控制 \(D_x\) 的空间平均，在互不邻接的四维盒中各取一个空间位置，两个时间均在其内区。取 \(R=\lfloor\beta^{1/200}\rfloor\) 为盒半宽，中心时间靠近 \(b/2\)，沿每个空间轴以 \(4R+8\) 格间隔摆放。可选盒数

\[
 M\ \ge c\prod_{j=1}^3N_j/R^3\ \ge c'\beta^{27/200}
\]

对充分大 \(\beta\) 成立。此处 \(b=o(\beta^{1/800})\) 或固定，故两端均能放在同一盒的内半部。

条件化两副本中这些盒内部以外的所有链接，记所得信息为 \(\mathcal E\)。没有基本面同时触及两个盒的内部，因此盒与盒之间在 \(\mathcal E\) 下独立。原有证明事实上给出每盒条件矩的 \(L^1\) 误差。具体地，对 \(H=F_{0,x},F_{b,x},F_{0,x}F_{b,x}\)，有

\[
 \mathbb E\left|\mathbb E[H\mid\text{该盒外全部链接}]-\mathbb E_{\rm M}H\right|
       \le C_{G,u}\beta^{-1/100},                                      \tag{3}
\]

其中 \(\mathrm M\) 表示全格零均值 Maxwell 模型。好壳上，仿射 Gaussian 与真实条件积分的差是绝对误差。移去源均值的绝对代价至多 \(C\sum_p|m(p)|^2\)，因为相应 Gaussian 期望在零均值处的一阶导数为零。内区投影矩阵与全格的差是 \(O(R^{-4})\)。对这些非负误差使用能量预算，并用 \(0\le H\le1\) 控制坏壳，正得到 (3)。换成共同外部 \(\mathcal E\) 可用条件 Jensen。源均值和坏壳的预算只在取外部期望后使用。[内区的绝对比较及源均值预算](equilibrium_curvature.md) · [规范选择和外部信息](shell_equilibrium.md)

令 \(d_b=2\operatorname{Cov}_{\rm M}(F_{0,x},F_{b,x})\)。两副本条件独立，\(\mathbb E[D_x\mid\mathcal E]\) 为两副本的各自二面矩之和减去两个交叉单面矩之积。用 \(|uv-u'v'|\le |u-u'|+|v-v'|\) 于 \([0,1]\) 内得 \(\mathbb E|\mathbb E[D_x\mid\mathcal E]-d_b|\le C\beta^{-1/100}\)。同向 Maxwell 面协方差 \(c(b)>0\) 的动量积分有非负被积函数，且 \(b^4c(b)\to1/\pi^2\)。有界磁面的二点联结至少为 \(g u^2 c(b)^2/[2(1+u/2)^{g+2}]\)，于是 \(d_b\ge c_{G,u}(1+b)^{-8}\)。

令 \(\bar D=M^{-1}\sum_xD_x\)。对 \(\mathcal E\) 上的条件均值误差应用 Markov，再对均值至少 \(d_b/2\) 的外部使用条件 Hoeffding 不等式，得到

\[
 P_{\rm same}(\bar D\le0)
 \le C_{G,u}(1+b)^8\beta^{-1/100}
            +\exp[-c_{G,u}M/(1+b)^{16}]=:\epsilon_{\beta,b}.      \tag{4}
\]

由事件 \(\bar D>0\) 判别配对，
\[
 \mathrm{TV}(P_{\rm same},P_{\rm cross})\ge1-2\epsilon_{\beta,b},
 \qquad
 \mathrm{Aff}(P_{\rm same},P_{\rm cross})\le2\sqrt{\epsilon_{\beta,b}} .
\]
因此整个 \((1+b)^8=o(\beta^{1/100})\) 窗口的判别误差趋零。此结论使用真实两端规范不变量，逐端积分局部规范变量仍成立。固定有限空间与 \(\beta\) 后先让时间圆趋于无穷，所得是紧且改善正性的 Wilson 转移的有限空间真空。在这个次序，(4) 对时间周期一致。可以用两测度的变号结构和连续有界的分类器（取 \(\bar D\in[0,d_b/4]\) 上平滑过渡，常数随之调整），将同一收敛结论传给真空端点。真空中由 \(\langle1,|P_b^{\otimes2}(1-S)/2|_{\rm kernel}1\rangle=\mathrm{TV}(P_{\rm same},P_{\rm cross})\)，整片逐点绝对值核的范数趋于一。[双副本奇核与逐点绝对值](wilson_gain.md) · [Wilson 正转移原文](https://bib-pubdb1.desy.de/record/396349/files/7611148.pdf)

## 固定物理厚度的长方形周期格

沿第一空间轴 \(x\) 取长为 \(L\) 的周期，横截面含 \(N_yN_zN_t\) 个格点。选 \(yz\) 磁面 \(F\)，则时刻 \(0,b\) 的两个探针都只依赖一张 \(x\) 切片。写 \(C_\beta(b)=\mathrm{Cov}(F_0,F_b)\)。前面单面比较在时距一给出与体积无关的常数 \(c_0>0\)，使充分大 \(\beta\) 时 \(C_\beta(1)\ge c_0\)。例如对基本表示 \(SU(2),u=1\)，在 Maxwell 正动量积分中限制 \(\pi/3\le |k_y|,|k_z|\le2\pi/3\)。所占动量体积为 \(1/9\)，分子至少为 2，\(\cosh\omega\le7\)。可取

\[
 c_0=\frac{3}{4(3/2)^5}\left(\frac{7-4\sqrt3}{36\sqrt3}\right)^2
      =1.3094488\ldots\times10^{-7}.
\]

这里保留 Maxwell 严格下界的一半吸收弱耦合误差，所需 \(\beta\) 阈值依赖局部比较常数。任意整数 \(1\le b<N_t\)，中心化自伴探针的真实热跃迁展开 \(C_\beta(b)=\int e^{-bE}d\mu(E)\) 有 \(\mu\ge0\)。对 \(e^{-E}\) 的 \(b\) 次矩用 Jensen，且 \(C_\beta(0)\le1\)，得

\[
 C_\beta(b)\ge C_\beta(1)^b/C_\beta(0)^{b-1}\ge c_0^b .           \tag{5}
\]

热能差允许负值，式 (5) 仍成立。若转移有零本征值，在两条正时间弧上忽略它，对应有限能测度的总质量至多 \(C_\beta(0)\)。[有限圆能差展开](equilibrium_momentum_window.md) · [时间反向项](thermal_transfer.md)

再沿 \(x\) 作一次真正的 Wilson 转移。对两个相邻 \(x\) 切片 \(v,w\)，抽出两端磁乘子 \(M(v)M(w)\) 后，单副本核是对切口顶点规范变量积分的 \(N_e=3N_yN_zN_t\) 个时间型面权的乘积，介于 \(e^{-2\beta N_e}\) 与 1。双副本核的相应下界为 \(\delta=e^{-4\beta N_e}\)。对任意共同正的终端权，归一化一步条件核支配一个与起点无关的概率乘以 \(\delta\)。故它的总变差收缩系数至多 \(\eta=1-\delta\)。这里所用的是横向有限周期，不需要四维无限体积的聚类假设。[逐轴 Gauss 投影与真实正核](plaquette_spreading.md)

在长 \(L\) 的 \(x\) 圆上给定第零片。改变两端相等的桥端点时，先改变左端并固定右端，再反向改变右端并固定左端。由共同终端权的一步收缩，在距离 \(d\in[1,L-1]\) 的条件边缘上，总变差改动至多 \(\eta^d+\eta^{L-d}\)。因 \(D_x\in[-1,1]\)，有 \(|\mathrm{Cov}(D_0,D_d)|\le\eta^d+\eta^{L-d}\)。这使用 \(|\mathrm{Cov}(A,B)|\le\mathrm{osc}(A)\mathrm{osc}(B)/4\)。沿整条 \(x\) 行平均并用 (5) 得

\[
 \mathrm{Var}(\bar D)\le\frac{2}{L\delta},\qquad
 \mathrm{TV}(P_{\rm same},P_{\rm cross})
 \ \ge\ 1-\frac{\exp(4\beta N_e)}{L\,c_0^{2b}}.                  \tag{6}
\]

现在取 \(b=\lfloor\ell/a\rfloor\)，指定 \(N_t>2b\) 及任意满足前述下界的 \(N_y,N_z\)，也可令这三个方向的物理长度趋于无穷。只要 \(L c_0^{2b} e^{-4\beta N_e}\to\infty\)，真实周期热圆上的规范不变两端就能以趋零的错误率区分配对。作用在所有四个方向的耦合相等。这个长轴门槛很大，不能从式 (6) 推出十月构造所用的固定形状盒在同一物理厚度也服从该极限。结果限制需要对所有长方形体积成立的整片重叠判据。它与正的物理质量隙相容。

## 逐步交换所能控制的量

在完整时间切片的对称核 \(K_j\) 上（也可先积分任意两个选定的相邻切片之间的路径），给定两副本在每个保留时间的**无序**切片对 \(\{a_j,b_j\}\)。对各无序对选可测顺序，用 \(\varepsilon_j=\pm1\) 记录实际顺序。写

\[
 W_j^+=K_j(a_j,a_{j+1})K_j(b_j,b_{j+1}),\qquad
 W_j^-=K_j(a_j,b_{j+1})K_j(b_j,a_{j+1}),\qquad
 q_j=\frac{W_j^+-W_j^-}{W_j^++W_j^-}.
\]

条件标签的权为 \(\prod_j[1+q_j\varepsilon_j\varepsilon_{j+1}]\) 乘与标签无关的因子。在周期圆上，任意两时刻 \(i,k\) 的标签相关恰为 \((q_A+q_B)/(1+q_Aq_B)\)，其中 \(q_A,q_B\) 是两弧上各 \(q_j\) 的乘积。展开乘积并对每个独立符号求和，分母只留下空集和整圈，分子只留下两弧。因此对实有界切片探针 \(F,G\)，以两份真实无序切片对的诱导律取期望，有

\[
 \operatorname{Cov}(F(X_i),G(X_k))
 =\tfrac12\mathbb E\!\left[
 (F(a_i)-F(b_i))(G(a_k)-G(b_k))
 \frac{q_A+q_B}{1+q_Aq_B}\right].
\]

该积分在改变任何一处排序时不变。式 (4)、(6) 说明把整片的最终配对仅按重叠率估计时的损失。对一般的强数据处理常数或有符号 Wilson 转移范数还须独立估计，已得到的 TV 下界不能转充为这些范数的下界。

给定一个确定切口，可用正的中间 Gibbs 权 \(p_\theta\propto p^{1-\theta}q^\theta,\ 0\le\theta\le1\) 渐变其混合面作用。令 \(L_0=\log(q/p)\)。对数配分函数的二阶导数为 \(\operatorname{Var}_{p_\theta}L_0\)，而平方根密度的速度是该方差平方根的一半。因此路径总长度满足

\[
 \int_0^1\|\partial_\theta\sqrt{p_\theta}\|_2d\theta
 \le\tfrac12\sqrt{D(P\Vert Q)+D(Q\Vert P)}
 =\sqrt{D(P\Vert Q)/2}.
\]

若按此路径长度等分为 \(m\) 段，各相邻两律的 TV 至多 \(\sqrt{D(P\Vert Q)/2}/m\)，因为 TV 不超过平方根密度间的 \(L^2\) 距离。式 (1) 因而给出 \(O(\sqrt{\beta|\Sigma|}/\epsilon)\) 段使每个相邻 TV 至多 \(\epsilon\) 的存在性。此处评价的是相邻扩展系综的重叠。把这些系综的 Markov 更新或重加权衔接成原 Wilson 时间转移的一致收缩，还需要另外的估计。[Crooks 的热力学长度](https://arxiv.org/abs/0706.0559) · [副本交换中选取中间态的原始研究](https://doi.org/10.1103/PhysRevE.80.046705)

独立脚本穷举 \(2\times2\) 周期 \(\mathbb Z_2\) 格的 65,536 对完整配置。在 \(\beta=1.25\) 得 \(D=9.6105763565\)、亲和度 \(0.1509350619\)、平均交换接受率 \(0.1357358268\)，并核对两森林面在交换律下各四种联合符号的概率恰为 \(1/4\)（浮点误差内）。另对非平凡转移核逐项穷举圆周标签，检查两弧公式。对连续群 \(SU(2)\) 的独立 Haar 求积在 \(t=1024\) 得 \(t^{3/2}z(t)=0.7975922775\)，相应极限是 \(\sqrt{2/\pi}\)。四维动力学估计来自上面的概率不等式。[确定性复算](replica_exchange.py)
