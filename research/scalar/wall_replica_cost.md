# 双墙条件 Hellinger 距离的正积分与空间立方块的远端响应

四维各向同性 \(SU(2)\) Wilson 格中，可以用有界的正积分精确测量两个物理墙块的条件依赖。外层只用原周期场，内层只比较正的未归一化 Wilson 积分。另一个只用独立原场的有限复制版本有显式格点误差。当近端读出多个细格边长可增长的空间立方块时，还可以证明一个弱裸耦合的上界，远端允许读取整片或整条墙，距离可以是固定或增长的物理长度。完整物理块中互相衔接的所有回路仍需要长时动力学估计。[上一阶段的零通量墙检验](neutral_wall_transfer.md) · [原轨迹的面权及归一 Haar 积分](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L24-L74)

## 一份没有逐前缀除法的正积分

记 \(C\) 为已经读取的两侧墙，\(S,T\) 分别是两侧新读的链接，可将整张远墙或远片合为 \(T\)。重复的已知边只放在 \(C\)。取 \(P=P_{CST}\)、\(Q=P_C P_{S|C}P_{T|C}\)，并记
\[
 e=H^2(P,Q),\qquad H^2(P,Q)=\tfrac12\int(\sqrt p-\sqrt q)^2 .
\]
在前缀包含完整旧块的版本也可用同样定义。若在两侧分别把旧图与新图合并后取规范轨道，条件距离保持原值。以下先在积 Haar 坐标证明。任一边组 \(D\) 的 \(W_D\) 指固定其链接、把其余场全部积分的 Wilson 配分函数，\(Z=W_\varnothing\)。这些边缘共用同一个全局归一，\(p_D=W_D/Z\)。在中性扇区的双半圆表示中，积分同时含两个求和的中心接缝标签，所有权仍为正。[固定前缀取轨道](block_uv_disclosure.md#可以实际读取的规范不变量) · [两个正半圆的中心积分](neutral_wall_transfer.md#中性正测度上的半圆比较)

从一份真实周期路径保留 \(c,s\)，另抛一枚公平硬币。当它选择原样时，读取原 \(t\)。当它选择另生成时，用独立均匀数按正权 \(W_{CT}(c,\cdot)\) 生成 \(t\)。具体可给每条未来边取将均匀三维立方变为 Haar 四元数的 Hopf 坐标，依确定次序生成坐标。已经生成 \(t_{<j}\) 后，记 \(D\) 为对余下坐标的未归一积分，\(D(v)\) 为同一积分再限制 \(t_j\le v\)。用二分求满足 \(D(v)\ge u_jD\) 的首个 \(v\)。正连续密度与 Haar 零测的坐标接缝保证此法生成所需概率。每步只比较两个正数，不需要另一个原始样本恰好命中 \(c\)。得到的 \(c,s,t\) 的律是 \(M=(P+Q)/2\)。[Rosenblatt 的逐坐标变换](https://doi.org/10.1214/aoms/1177729394)

在这个取值上计算四份正 Wilson 积分，置
\[
 A=W_C(c)W_{CST}(c,s,t),\quad B=W_{CS}(c,s)W_{CT}(c,t),\quad
 \Delta=\log A-\log B .
\]
取另一个独立的均匀数 \(u\in(0,1)\)，则
\[
 \boxed{\displaystyle
 e=\Pr\{(1-u)^2(A+B)^2>4AB\}
   =\mathbb E_M\!\left[1-\operatorname{sech}(\Delta/2)\right].}        \tag{1}
\]
因为 \(p/q=A/B\)，从 \((p+q)/2\) 积分 \((\sqrt p-\sqrt q)^2/(p+q)\) 恰好为 \(H^2\)。乘去公因子即得事件表示。外层未归一积分只含一份完整原 Wilson 权和独立的均匀辅助变量，总归一为 \(Z\)。这是一项含内层正配分积分的测量。对于真正条件独立的变量有 \(A=B\)，被积量逐点为零，即使某些前缀的密度极小。计算内层积分仍可能需要高相对精度。[条件测量所用的有限域 Wilson 积分](https://arxiv.org/abs/hep-lat/0108014) · [二元概率实验的混合分布及散度表述](https://www.jmlr.org/papers/v12/reid11a.html)

式 (1) 在任意物理时距均有同一量化精度。由 \(\cosh x\ge1+x^2/2\) 和 \(1-\operatorname{sech}x\le x^2/2\)，有
\[
 \tfrac19\,\mathbb E_M\min(1,\Delta^2)\ \le\ e\
 \le\mathbb E_M\min(1,\Delta^2/8)
 \le d^2/8+\Pr_M\{|\Delta|>d\} \quad(d>0).                          \tag{2}
\]
若四个对数积分各自的计算误差至多为 \(\kappa\)，在同一个输入上的评分误差至多为 \(\kappa\)，因为 \(|(1-\operatorname{sech}(x/2))'|\le1/4\)。如果另生成 \(t\) 时所用正权与真实 \(W_{CT}\) 按同一 \(c\) 的比均在某个区间 \([b_c e^{-\kappa},b_c e^\kappa]\)，归一后 TV 至多 \(\tanh(\kappa/2)\)。该界由最大与最小似然之比为 \(e^{2\kappa}\) 的二点极值求得。由于只有一半样本另生成，式 (1) 的总评分误差至多 \(\kappa+\tfrac12\tanh(\kappa/2)\)。这允许消去完全依赖已知前缀的公共尺度。若实际证明尾事件的上界，例如以物理分离 \(r=\sqrt{(t/2)^2+d_{ij}^2}\) 取 \(d=e^{-\mu r}\) 乘时间的固定次幂，并证明尾概率至多为 \(e^{-2\mu r}\) 乘时间的固定次幂，则式 (2) 给零通量墙判据要求的同一指数。\(\Delta\) 的此种上尾在完整物理块上仍待估计。[物理块的空间求和与长时阈值](neutral_wall_transfer.md#两侧都只逐块读取墙)

## 有限复制而无内层积分

把 \(C,S,T\) 各自离散分箱，整个三元组至多有 \(K\) 个联合格。取 \(N\) 份**独立原周期 Wilson 路径**，只记录联合箱的频数。写 \(\widehat P_N\) 为经验概率，\(\widehat e_N\) 为对这个概率直接求得的条件平方 Hellinger 距离。空前缀格的贡献取零。若三元分箱的真实条件距离为 \(e_{\rm bin}\)，则
\[
 \left|\sqrt{e_{\rm bin}}-\mathbb E\sqrt{\widehat e_N}\right|
 \le(1+\sqrt2)\min\!\left\{
 \sqrt{\frac{K-1}{2N}},\
 \sqrt{\frac{\mathbb E V_N}{(1-e^{-1})N}}\right\},                  \tag{3}
\]
其中 \(V_N\) 为实际被占据的联合箱数。两个期望均是只除以 \(Z^N\) 的正 Wilson 积分，被积量只用整数频数。重建条件乘积时，经验概率的每个非空前缀至少含一个样本。

证明令 \(M(P)=P_C P_{S|C}P_{T|C}\)。任意 \(P,P'\) 在同一 \(c\) 的两个条件边缘亲和度为 \(a_c,b_c\)。其乘积的亲和度为 \(a_cb_c\)，由 \(1-a_cb_c\le(1-a_c)+(1-b_c)\) 得
\[
 H^2(M(P),M(P'))\le H^2(P_{CS},P'_{CS})+H^2(P_{CT},P'_{CT})
                    -H^2(P_C,P'_C)\le2H^2(P,P').
\]
于是 \(|\sqrt{e(P)}-\sqrt{e(P')}|\le(1+\sqrt2)H(P,P')\)。对概率为 \(p>0\) 的单格，\(\mathbb E(\sqrt{\hat p}-\sqrt p)^2\le(1-p)/N\)，来自分母 \((\sqrt{\hat p}+\sqrt p)^2\ge p\) 及二项方差。另一上界为 \(2p\)。对各格求和并用 \(1-(1-p)^N\ge(1-e^{-1})\min(1,Np)\)，再用 Jensen 就得到 (3)。若复制的前缀都不同，经验条件距离可能为零，\(V_N/N\) 此时接近一，式 (3) 仍保留相应误差。

这里的分箱损失在真实四维作用上也能核准。若三组图共含 \(m\) 条不同原链接，每个周期至少三格，则对每根边的球面梯度（单位三球）有
\[
 \int|\nabla_e\log p|^2 p\le
 -\mathbb E_\beta\Delta_e\log P_{\rm full}
 =3\beta\sum_{p'\ni e}\mathbb E_\beta[\operatorname{ReTr}U_{p'}/2]
 \le18\beta.                                                         \tag{4}
\]
第一步是对完整密度的 score 作条件期望并用 Jensen，再在紧群上积分分部。一个面读取该边一次，其半迹对这根四元数为线性函数，单位三球上 Laplace 本征值为 \(-3\)。中性正混合的每一个接缝标签有相同上界，未观察标签时再用 Jensen 即可。[原始面乘积](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Faces.lean#L44-L50) · [四维 \(SU(2)\) 单链接 Wilson 热浴](https://doi.org/10.1103/PhysRevD.21.2308)

按最大绝对四元数坐标及其符号，将三球分成八张坐标片，平局是 Haar 零集。每片是 \((\pm1,u)/\sqrt{1+|u|^2}\) 的一个坐标排列，\(u\in[-1,1]^3\)。把每轴分为 \(q\) 格。球面面积密度正比于 \((1+|u|^2)^{-2}\)，最大与最小之比至多 16，坐标映射的微分范数至多 1。每箱以其条件 Haar 作基准的 Poincaré 常数至多 \(16(2/q)^2/\pi^2\)，按独立链接取乘积保持这一常数。在每箱内用 \(\bar p=\mathbb E_{\rm Haar}[p\mid\mathrm{bin}]\) 取代密度，有 \(H^2(p,\bar p)\le\mathbb E_{\rm Haar}\operatorname{Var}(\sqrt p\mid\mathrm{bin})\)。这由 \((\mathbb E\sqrt p)^2\le(\mathbb E\sqrt p)\sqrt{\mathbb E p}\) 直接推出。插入 (4) 及上一段的稳定性得
\[
 \left|\sqrt e-\sqrt{e_{\rm bin}}\right|
 \le (1+\sqrt2)\frac{\sqrt{288\,\beta m}}{\pi q},
 \qquad K\le(8q^3)^m .                                              \tag{5}
\]
各组的箱内 Haar 抽样相互独立，故 \(\bar p\) 的条件距离恰为 \(e_{\rm bin}\)。式 (3)、(5) 给每个物理时距、任意旧墙的纯正权、有限复制近似，不用计算钉边积分。取固定物理 \(P\) 后可让 \(q,N\) 依格距增长以达到所需精度。保证的复制数随链接数很快增长，式 (3) 的实际占据数给出另一个可检验的误差。若希望每次读数的量严格规范不变，可先对各副本独立作顶点 Haar 变换，再对频数评分取平均，保持外层积分原值。

式 (4) 还可直接控制真正进入 Hellinger 距离的两份平方根密度。记 \(m_C\) 为旧边数，\(q_0\) 为条件乘积 \(Q\) 的密度。对 \(e\in C\)，在 \(Q\) 下将 \(\nabla_e\log q_0\) 分成旧边 score 及两个条件 score。后两者在给定 \(C\) 后均值为零且相互独立，所以
\[
 I_e(q_0)=I_e(p_{CS})+I_e(p_{CT})-I_e(p_C)\le36\beta .
\]
对 \(e\in S\) 则有 \(I_e(q_0)=I_e(p_{CS})\le18\beta\)，远端同理。令 \(\Pi_\Lambda\) 投影到总角动量 Casimir \(\sum_e(-\Delta_e)\le\Lambda\)，有
\[
 0\le e-\tfrac12\|\Pi_\Lambda(\sqrt p-\sqrt{q_0})\|_2^2
 \le\frac{9\beta(2m+m_C)}{2\Lambda}.                                  \tag{5a}
\]
每个平方根振幅的 Dirichlet 能为其总 Fisher 信息的四分之一，谱投影后相加剩余平方范数便得。此投影与顶点规范变换对易。积分振幅中每条边的最高权 \(j\) 贡献 \(j(j+2)\)，单边重数为 \((j+1)^2\)。为核对维数，对 \(0<u\le1\) 用 \(\sum_{j\ge0}(j+1)^2e^{-u j(j+2)}\le C u^{-3/2}\)，再取 \(u=\min(1,m/\Lambda)\)，得到该联合投影的秩至多 \([C(1+\Lambda/m)^{3/2}]^m\)。实际只需其中的规范不变部分。在每个固定物理时间上，将总 Casimir 限制到 \(O(\beta m/\eta)\) 即损失至多 \(\eta\) 的平方距离。这是两份真实平方根振幅的平均角动量预算。

## 真实弱耦合格上可控制整份读数的情形

令四维周期各方向的格点数均至少为 \(\beta^{1/20}\)，\(R=\lfloor\beta^{1/200}\rfloor\)。在四维盒 \(B_R\) 的中央放一个空间基本面 \(p\)。以 \({\cal E}_R\) 表示该盒所有已冻结的外部链接。定义 \(Y_p=\beta(1-\operatorname{ReTr}U_p/2)\)，取 \(Z_*\sim N(0,I_3/2)\)，令 \(\nu_\beta\) 为 \(\beta[1-\cos(|Z_*|/\sqrt\beta)]\) 的律。则真实周期平衡律满足
\[
 \mathbb E\,\mathrm{TV}\bigl(P(Y_p\in\cdot\mid{\cal E}_R),\nu_\beta\bigr)
 \le C\epsilon_\beta,\qquad
 \epsilon_\beta=\beta^{-1/80}\sqrt{\log(2+\beta)}.                    \tag{6}
\]
它同时比较所有可测事件。此前的有限个曲率拉普拉斯矩、光滑测试以及整盒 Gaussian 概率比较分别提供输入。将非线性面函数压到一个完整可测读数还须比较其推前密度。[原平衡壳条件、式 (2) 的源均值预算](equilibrium_curvature.md#能量和对远处外部条件均值的限制) · [归一树片积分与全格投影](shell_equilibrium.md) · [Chatterjee 的弱耦合局部坐标及格点自由能研究](https://arxiv.org/abs/1602.01222)

具体地，良好外壳的补概率为 \(O(\beta^{-1/50})\)。按前文固定相对森林及外壳规范后，真实树片律同仿射 Maxwell Gaussian 在公共坐标 \(A_e=\sqrt\beta\log U_e\) 的 TV 差至多 \(O(R^4H^3/\sqrt\beta)\) 加快速小尾，其中 \(H=O(\beta^{1/20})\)。在 Gaussian 中所有相关边的 \(|A_e|\le H\) 也只损失快速小尾。线性面 \(D_p\) 的律为 \(N(m_p,v_R I_3)\)，其中 \(|v_R-1/2|\le CR^{-4}\)，且 \(\mathbb E[\mathbf1_{\rm good}|m_p|^2]\le C\epsilon_\beta\)。这几项的常数与体积无关。树固定可在任一真实样本改变面 holonomy 的基点坐标，同时保持其半迹。

选 \(p\) 一条非树边，固定仿射 Gaussian 的其余边。该边 \(x\in\mathbb R^3\) 的条件律为 \(N(\mu,I_3/d_e)\)，其中 \(1\le d_e\le6\) 是对应二次作用中这条边的面出现数，不对 \(\mu\) 设上界。其余面边取值在截断内时，写 \(c\pm x\) 为线性面。在 \(|x|\le2H\)，面乘积的缩放主对数为
\[
 b(x)=\sqrt\beta\log\big[Q_1\exp(\pm x/\sqrt\beta)Q_2\big],\qquad
 |b(x)-c\mp x|\le CH^2/\sqrt\beta,\quad
 \|\partial_x b\mp I\|\le CH/\sqrt\beta .
\]
这里 \(Q_1,Q_2\) 由余下至多三条面边给出。这两个界是在单位元固定邻域对光滑群乘及主对数分别作二阶和一阶 Taylor 估计，余项在上述紧邻域一致。将 \(\pm(b(x)-c)-x\) 乘一个在 \(|x|\le H\) 为一、\(|x|\ge2H\) 为零的光滑截断，得到全空间扰动 \(v\)。其 sup 范数为 \(O(H^2/\sqrt\beta)\)，导数 sup 范数为 \(O(H/\sqrt\beta)\)。对大 \(\beta\)，\(x+sv(x)\) 在 \(0\le s\le1\) 是 Jacobian 一致有界且可逆的微分同胚。将 Gaussian 密度 \(f\) 沿此插值积分，用 \(\|\nabla f\|_1\le C\sqrt{d_e}\) 及行列式误差，得到 \(f\) 与 \((I+v)_\# f\) 的 TV 至多 \(C(\|v\|_\infty+\|\partial v\|_\infty)\)，与 \(\mu\) 无关。再平均此前固定的变量并加回 Gaussian 小尾，故非线性面向量与 \(D_p\) 的 TV 差至多 \(O(H^2/\sqrt\beta)\) 加小尾。此步给出对任意可测测试的一致性。

把两向量都送到同一函数 \(z\mapsto\beta[1-\cos(|z|/\sqrt\beta)]\)。对于径向观测，\(N(m,v_R I)\) 和 \(N(-m,v_R I)\) 的推前相同。两者密度等权平均后与中心 Gaussian 的 \(L^1\) 差至多 \(C|m|^2\)，因为平移 Taylor 的线性项相消，而方差在 \([1/4,1]\) 时 Gaussian 二阶导的 \(L^1\) 范数一致有界。方差换成 \(1/2\) 的 TV 代价至多 \(C|v_R-1/2|\)。对好外壳取期望后加回坏壳概率，得到 (6)。

给定盒外场，面的四个顶点仍可独立作规范变换。沿前三条树边规范固定后，剩下的轨道只由第四条弦的共轭类决定，而 \(Y_p\) 唯一决定这个共轭类。故将 \(\nu_\beta\) 按各轨道唯一的 Haar 概率抬升便得到四条原链接的固定参考律，(6) 以同一 TV 界成立。若事先已经读了环上任意真子集，它形成森林，在每条轨道上的边缘都是独立 Haar，与面半迹及外场无关。其余边由这份已知森林和共轭信息的共同条件轨道核生成。

更一般地，取 \(k\) 个上述 \(R\) 邻域相互分离的基本磁面。它们可以取自新物理块内部的墙面，令 \({\cal Y}\) 是这些环上的全部新边。任意旧前缀数据 \(C_{\rm out}\) 和任意远墙 \(T\) 可读取所有这些盒外的数据。令 \(C\) 由 \(C_{\rm out}\) 及各环上已经公开的真森林的完整值组成，允许森林为空。按顺序加环，用 (6) 和条件 Jensen，各环的条件律同共同参考核的平均 TV 差至多 \(C\epsilon_\beta\)。取乘积通道加误差，再分别对 \(C,T\) 及 \(C\) 条件应用三角不等式，得
\[
 {\cal D}({\cal Y};T\mid C)\le 2C k\,\epsilon_\beta .                 \tag{7}
\]
这覆盖全部此前公开的其他物理块，只需被选的环在本块内部距那些链接多于 \(R+O(1)\) 格。\(k=o(\beta^{1/80}/\sqrt{\log\beta})\) 可随细化增大。对面距离为任意固定正物理长度、或为 \(C_*\ell\log(1+P/\ell)/2\) 时均可使用。平方 Hellinger 误差来自原格的条件全分布，对检测函数的振荡次数没有限制。

在中性正路径律，将两个中心接缝移出所考察的局部盒。在给出外界与标签以后，盒内仍为同一 Wilson 条件核。式 (6) 左侧被平均的 TV 是只读局部外领的 \([0,1]\) 函数。对该外领用中性半圆 Cauchy–Schwarz 比较，其期望至多为 \(\sqrt{8C\epsilon_\beta}\)。因而式 (7) 也有中性版本 \(O(k\sqrt{\epsilon_\beta})\)，条件可在最后遗忘隐藏的接缝标签。接缝可放在整个近端带和指定小盒之外。此结论允许远端读取任意原链接，比较时只对近盒的局部外领用半圆界。[中性局部正误差比较 (1)](neutral_wall_transfer.md#中性正测度上的半圆比较)

## 相邻回路、相对色与一个可增长的完整空间立方块

将上一结果扩至同一时间片的整个空间立方图 \(G_b\)，三个方向均有 \(b\) 条格边，将它放在 \(B_R\) 的中央，\(1\le b\le R/16\)。\(U_{G_b}\) 记录其**全部**原空间链接。存在只由图形、裸耦合及全格 Maxwell 协方差确定的概率 \(\nu_{\beta,b}\)，使
\[
 \mathbb E\,\mathrm{TV}\big(P(U_{G_b}\in\cdot\mid{\cal E}_R),\nu_{\beta,b}\big)
       \le C b^4\epsilon_\beta .                                      \tag{7a}
\]
因此在格步边长 \(b=\lfloor\beta^\eta\rfloor,\ 0<\eta<1/320\) 时，可一次读取所有相邻回路，包括几个根部 holonomy 的相对色方向。它的物理边长 \(ab\) 仍趋于零。原物理块内部的任何固定形状空间链接图也可作为一个立方体的子图取边缘。

在环境四维盒内先用竖直时间相对森林，将严格内点沿时间路连至顶面，留下所有内区空间边作自由坐标。该森林的路径为 \(O(R)\)，自由弦经冻结外领闭合所需的面积为 \(O(R^2)\)，所以前述 \(H=O(\beta^{1/20})\) 及整盒 TV 比较仍适用。这里选择的内部森林保持外壳规范不动，线性曲率投影及均值也不变。再在被测空间图中另选一棵树，从一角依次走 \(x,y,z\) 到每个点。将每根非树弦 \(e_i\) 闭合为根部环 \(\gamma_i\)，共有 \(r=O(b^3)\) 根。每个环词长度为 \(O(b)\)，其中只有一根非树弦 \(e_i\)。若多出的是 \(x\) 步，将它换过其后的 \(z,y\) 段至同类坐标处，最多扫过 \(2b\) 张面。多出的 \(y\) 步只须换过 \(z\) 段。因此有离散填充 \(\partial S_i=\gamma_i,\ \|S_i\|_1\le2b\)。[真实外壳的竖直相对森林、闭合外路与归一比较](replica_block_transfer.md#平行输运的颜色曲率在介观尺度保留一个非零相关)

在线性 Gaussian 中，根环的线性化是 \(Z_i=\langle S_i,dA\rangle\)，协方差为 \(\Omega_R\otimes I_3\)，\((\Omega_R)_{ij}=\langle S_i,P_R S_j\rangle\)，均值 \(M_i=\langle S_i,m\rangle\)，因填充全部在内区而无裸外部边项。把 \(P_R\) 换成全格 \(P_\infty\) 得 \(\Omega_\infty\)。树片 Gaussian 的精度矩阵为 \(d_{\rm free}^*d_{\rm free}\)，其范数至多 24，每张面至多四边、每边至多六面。根环从自由边读数的矩阵在各 \(e_i\) 列形成单位子阵，故 \(\Omega_R\succeq I_r/24\)。\(\Omega_\infty-\Omega_R\succeq0\)，各内面两点的曲率投影差至多 \(CR^{-4}\)。由 \(\|S_i\|_1\le2b\) 及逐面源预算得
\[
 \operatorname{Tr}(\Omega_\infty-\Omega_R)\le Cr b^2R^{-4},\qquad
 \mathbb E[\mathbf1_{\rm good}|M|^2]\le Cr b^2\epsilon_\beta .         \tag{7b}
\]

用 Gaussian 的实际协方差度量均值，可再省下一幂 \(b\)。令 \(D\) 为从环境树片自由边到 \(r\) 个线性循环的矩阵，记颜色张量积为隐含。约束二次最小化给
\[
 M^\top(\Omega_R\otimes I_3)^{-1}M
   =\min_{DX=M}\|dX\|_2^2,\qquad
 \mathbb E[\mathbf1_{\rm good}\,M^\top(\Omega_R\otimes I_3)^{-1}M]
   \le C b^4\epsilon_\beta .                                         \tag{7b'}
\]
为证后式，以被测空间立方为中心，取边长 \(O(b)\) 且有宽度 \(\asymp b\) 余量的四维立方，整个立方和其一层外领都在 \(B_{R/2}\) 内。源 \(m\) 在这里闭合，因为它在内区是 \(dA\) 的均值，且 \(d^2=0\)。以此四维立方的一角为根，仍用依序坐标路径。对每条边 \(e\) 在树路末端交换一个额外单位步，得填充 \(\|S_e\|_1\le Cb\)。置 \(X_e=\langle S_e,m\rangle\)。为看出 \(dX=m\)，注意任何面的四条有向边填充之和减去该面为闭二链，在立方里可填为三链，配对闭源即为零。逐面源预算给 \(\mathbb E[\mathbf1_{\rm good}|X_e|^2]\le Cb^2\epsilon_\beta\)。用在被测图上为一、近四维立方边界为零、相邻变化至多 \(C/b\) 的函数 \(\chi\) 乘此边势（每条定向正边可取其起点的 \(\chi\)），再零延拓。每个面的 \(|d(\chi X)|\) 至多 \(|m_p|+(C/b)\sum_{e\in\partial p}|X_e|\)，共 \(O(b^4)\) 个面。将势用边界取零的梯度变到原相对树片，旋度与各闭环读数均保持，故它提供式 (7b′) 所需的候选。平方最小化恒等式本身可由 \(\Omega_R=D(d_{\rm free}^*d_{\rm free})^{-1}D^\top\) 直接验证。

给定图中所有树边及环境内其余边，各根弦变量 \(x_i=A_{e_i}\) 联合为三色 Gaussian，条件精度矩阵的范数也至多 24。真实第 \(i\) 个根环只依赖 \(x_i\) 和已固定的树边。在截断内，它的缩放主对数等于 \(x_i+c_i+v_i(x_i)\)，其中 \(|v_i|\le C b^2H^2/\sqrt\beta\)。确实，环中所有未缩放李代数量的长度之和为 \(O(bH/\sqrt\beta)=o(1)\)，逐次群乘的二阶余项由总长度的平方控制。微分只针对该环中唯一一根弦，将它前后的两段分别看成距单位为 \(O(bH/\sqrt\beta)\) 的群元，得 \(\|\partial v_i\|\le C bH/\sqrt\beta\)。同单面证明以半径 \(H\) 做截断，延拓后导数界为 \(C b^2H/\sqrt\beta\)。联合变量换元的 Jacobian 分块对角，因而体积误差为 \(O(rb^2H/\sqrt\beta)\)，因为这个量对 \(b\le R/16\) 趋零。条件 Gaussian 密度的 \(\|\nabla f\|_1\le C\sqrt r\)，整组位移的 sup 范数至多 \(C\sqrt r\,b^2H^2/\sqrt\beta\)。因此前面插值给联合 TV 代价 \(Cr b^2H^2/\sqrt\beta\) 加整体小尾，保留根环之间的全部相关。

把 Gaussian 环向量按 \(z_i\mapsto\exp(z_i/\sqrt\beta)\) 变成真实群元，再取共同根部共轭的轨道。在这个商空间，同时转动所有颜色不改变任何读数。零均值密度 \(f\) 的协方差为 \(\Omega_R\otimes I_3\)，在同一个 \(SO(3)\) 旋转下不变。对随机 Haar 旋转 \(Q\) 有 \(\mathbb E_Q QM_i=0\)。又
\(\|\partial_v^2 f\|_1\le2v^\top(\Omega_R\otimes I_3)^{-1}v\le48|v|^2\)，故将均值 \(M\) 去掉的商空间 TV 代价至多 \(CM^\top(\Omega_R\otimes I_3)^{-1}M\)，常数与 \(r\) 无关。该平均保留三条色向量的有向三重积。若只读不连通的子图，比较仍可使用给全部分量的同一个颜色转动。再加独立中心 Gaussian 噪声将协方差从 \(\Omega_R\) 补到 \(\Omega_\infty\)，用同样二阶 Taylor 界得代价 \(C\operatorname{Tr}(\Omega_\infty-\Omega_R)\)。将所得零均值全格 Gaussian 先指数化、再取根部轨道、最后用轨道 Haar 核抬回图上原链接，即为 \(\nu_{\beta,b}\)。综合 (7b)、(7b′)、归一树片误差与坏壳概率，注意 \(b R^{-4}\le R^{-3}=O(\beta^{-3/200})\le C\epsilon_\beta\)、\(bH^2/\sqrt\beta\le C\epsilon_\beta\) 及 \(r\le Cb^3\)，即得 (7a)。

若 \(k\) 个近端同层的 \(G_b\) 分别位于互相分离且无共同作用面的 \(B_R\) 内，各盒的近邻冻结外领也彼此分开，则结论还允许**之前读过每个图的任意固定子图**。确切地，以 \(C=(C_{\rm out},(U_{H_j})_{j\le k})\) 作旧前缀，其中 \(H_j\subseteq G_{b,j}\)。\(C_{\rm out}\) 和远墙 \(T\) 只读所有这些盒外的链接。记 \({\cal X}\) 为各图剩余的链接，则
\[
 {\cal D}_{\rm per}({\cal X};T\mid C)\le C k b^4\epsilon_\beta,\qquad
 {\cal D}_{\rm neut}({\cal X};T\mid C)\le C\sqrt{k b^4\epsilon_\beta}.
                                                                         \tag{7c}
\]
给定全部盒外原场后，内部条件律为各局部条件核的积。到共同参考 \(\nu_{\beta,b}^{\otimes k}\) 的 TV 至多 \(\min(1,\sum_j D_j)\)，\(D_j\) 是第 \(j\) 个只读冻结外领的 TV 误差。周期律中平均用 (7a)。在中性律，对这个完整的 \([0,1]\) 外领函数只用**一次**半圆比较，所有外领可放在同一半圆，故得上述平方根。于是 \((C_{\rm out},T,U_{G_{b,1}},\ldots,U_{G_{b,k}})\) 的联合律到其外部真边缘乘 \(\nu_{\beta,b}^{\otimes k}\) 的 TV 受控。在后一个概率下，给出各子图与旧外部，新边与远墙条件独立。若两三元律相距 \(\zeta\)，分别改成按其自身前缀的条件乘积后，TV 至多 \(3\zeta\)。证明时先换一边所附的 \((C,{\cal X})\) 边缘，再换 \(T\mid C\)，对后者的平均差用 \(T,C\) 及 \(C\) 两个边缘的 TV 之和。三角不等式和 \(H^2\le\mathrm{TV}\) 遂给 \(4\zeta\)，常数吸入 (7c)。因此两种路径律均可取 \(k b^4=o(1/\epsilon_\beta)\)。同一个局部盒里若有其他已读回路穿过 \(G_b\) 与 \(B_R\) 之间的缓冲区，(7c) 没有涵盖这一条件。

## 直接复制前缀的代价

还有一个短的四复制检查。相对于归一积 Haar 写 \(u=p_Cp_{CST}\)、\(v=p_{CS}p_{CT}\)，则
\[
 U=\tfrac12\int |u-v|
   =\int p_C^2\,\mathrm{TV}(P_{ST|C},P_{S|C}P_{T|C})\,dc,\qquad
 e^2\le U,\qquad e^4\le\tfrac14\int(u-v)^2.                          \tag{8}
\]
第一步用 \(H^2\le\mathrm{TV}\)，对 \(\int p_C\,\mathrm{TV}_c\) 作 Cauchy–Schwarz，并用 \(\int\mathrm{TV}_c\,dc\le1\)。第二步用 \(\int1=1\)。末项展开为三份只除以 \(Z^4\) 的正配分积分，其系数为 \(1,1,-2\)。

这条较短公式会大幅增加静态量的规模。若前缀中含 \(k\) 张无共边的基本磁面的四条原链接，积 Haar 下这 \(k\) 个面 holonomy 独立 Haar。原平衡中 \(\mathbb E[\beta\sum_j s_{p_j}]\le Ck\)，故 \(\mathbb E e^{-\beta\sum_j s_{p_j}/2}\ge e^{-Ck/2}\)。对密度 \(p_C\) 与此测试用 Cauchy–Schwarz，而 Haar 下 \(\int e^{-\beta s_p}=2e^{-\beta}I_1(\beta)/\beta\le C'\beta^{-3/2}\)，得
\[
 \int p_C^2\,dc\ \ge(c\beta^{3/2})^k .
\]
这正是 \(u,v\) 两份未减积分共同的质量。只用它归一会改变前缀的权重。式 (1) 和 (3) 的评分始终有界，避免这个静态量。式 (7c) 已涵盖各个增长立方内部全部相邻回路。若此前的墙穿过立方与其局部盒之间的缓冲区，或同时读取的立方数使 \(k b^4\epsilon_\beta\) 不再趋零，这个上界就不足以控制物理体积中其余的共同信息。证明式 (2) 的全块物理长时尾仍是相应的质量隙输入。[原空间切口的静态关联](gauge_swap_boundary.md) · [真实多面能量与指数矩](plaquette_spreading.md)

独立程序在正二态双链的 \(4,8,12\) 步圆上精确求和，式 (1) 给出的 \(e\) 分别为 \(0.0071071103,0.0005437626,0.0000506828\)。它同时枚举八份独立路径读数的多项分布，检验 (8) 及阈值方向，并对边长 2 和 4 的完整立方逐根验证 28 和 176 条弦的填充，最大面积分别为 4 和 8。另用真实 \(SU(2)\) 单链接条件核核对 (4) 的球面积分分部。实际四维 \(\beta=2.299188\) 时，若共读 12 条原链接、每坐标轴分 2048 格，则 (5) 的确定性平方根距离误差小于 \(0.03345\)。该数只控制离散化部分。[确定性复算](wall_replica_cost.py)
