# ETD33｜真实源正则性、内部切面与有符号谱证书

**完整标识：ETD33-ACTUAL-SOURCE-REGULARITY。2026-12-08。**
本组从 `907ed433` 的实际 word-fiber/source-capacity 结果继续，启动时读取
共同分支 `a2ab6fc7`，研究中接入并保留截至 `78d53ec6` 的并发工作。
另一个并发报告名为 `ETD33-GAUSS-CHARGE-AND-PINNED-PHYSICAL-TRANSFER`；
两者以完整标识区别，不互相覆盖，也不重复计数。

**本轮主要推进：把真实有符号条件算子的完整源问题，接到一个保留原始
实际边缘测度的有限 Gram 矩阵，并支付所有遗漏模式的算子范数误差。**
同时证明实际四环损失在正相对近似下稳定，以及“前段正则化＋后段实际
行损失”如何给出全部归一化 L2 源的一致收缩。

这些是有限数学结论的 **PROVED-DRAFT**。关键有限矩阵在物理尺度是否
真正收缩仍为 **OPEN**；没有宣称四维 Yang–Mills 质量间隙已经证明。

## 1. 最重要的新接口：实际内部切面消息矩阵

### 1.1 直接比较同一个实际 Hilbert 空间中的算子

把原始正共同权重写成 `w(x,y,z)`，其中 z 包含所有被积分的连续变量和
隐藏类别。原始有符号标记为 `s`，`|s|<=1`；实际目标可取 `(-1)^m`。
定义

\[
W(x,y)=\int w(x,y,z)dz,\qquad
W_s(x,y)=\int s(x,y,z)w(x,y,z)dz,
\]
\[
W_X(x)=\int W(x,y)dy,\quad W_Y(y)=\int W(x,y)dx,
\qquad
(T_sf)(x)=\frac1{W_X(x)}\int W_s(x,y)f(y)dy.
\]

两个源空间都使用原始实际共同测度的边缘。精确的半密度变换把算子写成

\[
B_s(x,y)=\frac{W_s(x,y)}{\sqrt{W_X(x)W_Y(y)}}.
\]

现在若对部分正作用因子作有证书的替换，满足

\[
\kappa w\le\widetilde w\le w,\qquad0<\kappa\le1,
\]

记替换后的有符号积分为 Q_s，但**分母仍使用原始 W_X,W_Y**。于是

\[
B_s^\sharp=\frac{Q_s}{\sqrt{W_XW_Y}},\qquad
\boxed{\|T_s-T_s^\sharp\|_{2\to2}\le1-\kappa.}                 \tag{1}
\]

证明的核心只有一个实际正比较：
`|B_s-B_s^sharp| <= (1-kappa) W/sqrt(W_X W_Y)`，右侧的正核是实际条件
期望的酉共轭，范数为 1。由模值支配得到 (1)。因此该误差控制任意
归一化 L2 端点源，不只控制事先选好的有限个观测量。

所有原始类别质量留在积分中；没有除以某个可能很小的类别概率，也没有
把两个类别分别重新归一化。若改用替换后测度的边缘，另有较弱的
`kappa^{-1}-1` 界，完整推导见 [HM3](wilson_high_modes/REPORT.md)。

### 1.2 只替换穿过内部切面的原始面元

将全部未冻结原始链接分成左右两侧，C 为同时接触两侧的全部 Wilson
面元。两侧内部的原始作用、端点权重、连续 Haar 积分都精确保留。
对每个交叉面元沿用 ETD12 已有的正多项式

\[
p_{\beta,J}(t)=e^{-\beta}\sum_{k=0}^{J}
\frac{[\beta(1+t)]^k}{k!},\qquad -1\le t\le1,
\]
\[
r_p=\Pr\{\operatorname{Pois}(2\beta_p)>J_p\},\qquad
\kappa=\prod_{p\in C}(1-r_p),\quad1-\kappa\le\sum_{p\in C}r_p.
\]

正多项式本身是已有结果，本轮不重新计数。新步骤在于替换的位置与
实际归一化：交叉因子有有限的左右分离展开，两侧随后完全积分，得到

\[
Q_s(x,y)=\sum_{\alpha,\gamma}C_{s,\alpha\gamma}
L_\alpha(x)\overline{R_\gamma(y)}.
\]

这里 L、R 是**真实半块积分后的函数**，允许端点依赖是非多项式的。
将 `L_alpha/sqrt(W_X)`、`R_gamma/sqrt(W_Y)` 的实际 Gram 矩阵记为
G_L、G_R，就有

\[
\boxed{
\|T_s\|\le
\underbrace{\|G_L^{1/2}C_sG_R^{1/2}\|}_{q_{\rm msg}}
+\underbrace{(1-\kappa)}_{\varepsilon_{\rm cut}}.}                \tag{2}
\]

零 Gram 方向通过商空间或零特征值处理。若要限制在中心奇或真空正交
子空间，必须对两个算子使用同一个实际投影；误差与有限秩性质继续成立。

这给出了一个明确可复核的目标：在合法物理块尺度上证明

\[
q_{\rm msg}+\varepsilon_{\rm cut}<1
\]

且有对所需外部条件和格距一致的余量。**本轮证明了这一充分判据和尾误差，
尚未证明该不等式在目标四维物理极限中成立。**

跨越切面的非局域源需要自己的有限分离展开或误差预算；保留公共外部
变量时是条件算子族，积分掉该外部变量一般不保持有限秩。完整链接分割、
其他离散标签重数和原始类别标记都必须保留。具体合同见 [HM4](wilson_high_modes/REPORT.md)。

## 2. 从有限源延伸到全部 L2 源的两条证书

### 2.1 两端尾部都必须支付

对实际收缩算子 T，令 P_X、P_Y 为实际正交投影，并令

\[
q=\|P_XTP_Y\|,\quad
\epsilon_X=\|(1-P_X)T\|,\quad
\epsilon_Y=\|T(1-P_Y)\|.
\]

本轮证明

\[
\boxed{\|T\|^2\le\min(1,q^2+\epsilon_X^2+\epsilon_Y^2).}       \tag{3}
\]

输出端没有高频并不足够：一个严格正的连续圆群核，可以把高频输入映射
到低频输出，使有限核心和输出尾同时为零而真实算子范数仍非零。因而
第二个尾不能省略。内部切面构造 (2) 同时给出两端的范围尾不超过
`1-kappa`，不再依赖从有限矩阵“猜测”遗漏源。

### 2.2 正则化可以支付稀有坏行中的源集中

ASR20 已证明实际有符号四环行损失

\[
I-S^*S\succeq M_{\ell},\qquad
\ell=d+\kappa_4/8.
\]

假设在坏集 A 之外 `ell>=lambda`，前一段实际算子 T 满足

\[
\|(1-P)T\|\le\delta,\qquad
\theta=\|1_A P\|^2.
\]

两段必须共享同一个实际界面边缘。若 `delta<sqrt(1-theta)`，定义

\[
c=\sqrt\theta\sqrt{1-\delta^2}+\sqrt{1-\theta}\,\delta.
\]

则新的完整源组合定理为

\[
\boxed{\|ST\|^2\le1-\lambda(1-c^2)<1.}                        \tag{4}
\]

这不需要预设输入源有一致 L-infinity 上界。代价是 theta 必须由实际
坏集上的有限框架 Gram 矩阵控制。坏集概率小本身不够：源可能集中于那里。
例如精确半密度 Haar 框架的坏集 Gram 是 `integral_A psi_i* psi_j dx`，
并不能用小的实际 `pi(A)` 自动替代。

完整证明、严格正有限链证书和稀有高频反例见 [FC1–FC5](fisher_completion/REPORT.md)。

## 3. 四环损失现在可以稳定地通过正近似传递

令 p_+、p_- 为真实归一化的正类别对核，近似核满足
`exp(-epsilon)<=p_tilde_s/p_s<=exp(epsilon)`。所有边缘、两步桥、符号
和四环都用各自的实际共同测度重新计算。记

\[
\gamma_\epsilon=\min\{2,4\tanh(\epsilon/2)+2\tanh(3\epsilon/2)\}.
\]

本轮给出逐行、与状态维数无关的估计

\[
\boxed{|\ell-\widetilde\ell|\le
\min\left\{1,\frac32\gamma_\epsilon+\tanh(3\epsilon/2)
+\frac18\tanh(21\epsilon/2)\right\}.}                           \tag{5}
\]

小误差下右侧为 `(165/16)epsilon+O(epsilon^3)`。若偶共同对核完全不变，
只是局部有符号响应相差不超过 delta，界简化为 `3 delta`。

关键是先控制正密度比的振幅，再条件归一化。条件归一化只给对数密度比
加一个常数，不改变其振幅。因此不需要为很小的两步桥分母再付一个逆概率。
同时将负四环写成
`(product |u_j|-product u_j)/2`，避免直接微分不连续的符号函数。

这个结果能把近似行损失、坏集质量和同一原始函数框架的坏集 Gram 预算
转入 (4)。它仍不产生 Wilson 模型中的实际负四环占有率。证明及 17 组
严格正有理数核的检验见 [R5](root_regularities/REPORT.md)。

## 4. 实际 Wilson 正则性：平均 O(beta) 与完整算子预算须区分

在单位 S3 度量、原始每条链接参与六个面元的四维几何中，对 q 条仍作
Haar 积分且源独立的原始链接，直接分部积分得到

\[
\mathbb E|\nabla_X S|^2=-\mathbb E\Delta_XS\le18\beta q.        \tag{6}
\]

这不使用 ETD11 联合坏面尾界或反射正性。源穿过这些链接时，若其振幅
为 F、实际导数能量为 D_F，则精确恒等式给出

\[
\|\nabla(F e^{S/2}/\sqrt{Z_F})\|_2^2
=D_F-\tfrac12\mathbb E_F\Delta S
-\tfrac14\mathbb E_F|\nabla S|^2\le D_F+9\beta q.
\]

进一步得到真实类别后验的精确分解

\[
\mathbb E|\nabla\log\rho|^2
=I(\pi)+\int\pi\frac{|\nabla b|^2}{1-b^2}
+\mathbb E\operatorname{Var}(\nabla\log\rho\mid s,x).
\]

后验项也等于 `4 integral pi sum_s |grad sqrt(p_s)|^2`，这保留了小类别
的正确加权结构。正的平方根 Peter–Weyl 截断进一步给出
`TV<=sqrt(tau)`，其中 `tau<=9 beta q/[2(D+1)(D+3)]`；源归一化的额外
代价明确为 `M/E G`。

**不能把 (6) 直接升级成完整 L2 算子的 O(beta) 尾界。** 本轮构造了
严格正、光滑的连续核，使平均 Fisher 预算不超过 1，但任意高频上仍有
趋于 1 的奇模特征值。这是推理方法的反例，不是四维 Wilson 反例。
对合规原始端点链接，当前无条件可用的完整 Haar 输出尾为

\[
\|(1-P_\Lambda)\widetilde T\|
\le6\beta\sqrt{q/\Lambda},
\]

来自实际点态分数界与正确半密度变换；若要改进为平均尺度，需要额外的
反向条件预算。详细定义和两次后验抽样的区别保留在 FC 报告中。

辅助观测热流也给出精确信息耗散：`I'_t=-integral pi_t |grad b_t|^2/(1-b_t^2)`。
它可擦除观测对类别的信息，却严格保留 `b_0=Z_+/Z_sum-Z_-/Z_sum`。
这不是物理时间中的质量间隙。

## 5. 哪种接缝锁定确实具有规范协变内容

完整接缝的逐面元集体旋转需要满足

\[
g_z=B_f^{-1}g_yB_f,
\]

所以根部允许的自由度是边界 holonomy 的中心化子。一个修正平坦的
i/j toron 只有离散中心，连续集体左对称消失。这个判断不依赖两个副本
选用了什么原始规范坐标。

允许根部变形在整张横向接缝上松弛时，其真实作用的 Gaussian 切向
限制给出根点容量 `cap=1/G_oo`。该容量一维为 `4/n`，二维约为
`2pi/log n`，三维趋于正常数。因而“扩大三维接缝就必然使根部代价趋零”
缺乏依据。这里没有证明完整非线性 Wilson 积分核的下界，也没有把特定
平坦外部条件当成典型构型。

另一方面，原始长直路径允许沿所有路径链接分配实际变形。即使源穿过
这些链接，也有

\[
\sqrt{I_{\ell,H}}\le\sqrt{B+D}+\sqrt D,
\qquad B=18\beta\sum_e w_e^2,
\]

其中 D 是同一个实际测度下的源导数能量。对增长的四维骨架可得
`B=72 beta N^4/ell^5`、`D<=E_W/ell`，并在明确的源预算下控制联合
Haar 形状。源为粗 holonomy 的高频函数时，D 不会仅因路径变长而自动
变小。完整证明见 [SR1–SR5](seam_response/REPORT.md)。

## 6. 已支付的复杂度与尚未支付的动力学

局部实际 Bessel 尾具有 Casimir 尺度，但相对正多项式证书有必要的
`degree=Omega(beta)` 成本。物理切面通常有 `O(a^-3)` 个相关链接；
在对数耦合路径上，显式消息秩上界仍可能达到
`exp[O(a^-3 log log(1/a))]`。有限维归约没有自动变成可轻松计算的归约。

Wilson 单转子控制还显示：固定误差下，全部函数的必要秩增长与共轭
不变源的必要秩不同。不能将规范坐标的矩阵元重数计为独立物理态。
U(1) 也有高模增长和正则化现象，所以这些结构本身不证明非阿贝尔禁闭。

本组保留并发 ETD31B 已支付的局部 Gram 占有、全四维伴随联络覆盖，
以及并发 Gauss 报告在其实际真空 Doob 空间中支付的非 Gauss 全 L2
补空间。它们各自作用于明确的算子、源和条件化。
全四维伴随二次型下界不是本组条件接缝 Fisher 上界；非物理 Gauss
补空间的抑制也不等于物理 Gauss 块内部的谱隙。

本组新的主攻接口为 **P1-ACTUAL-SIGNED-MESSAGE-GRAM（OPEN）**：

> 在具有合法源、完整几何和真实归一化的物理尺度块上，证明实际消息
> 矩阵具有足够的有符号收缩，或者支付 (4) 的实际行损失、尾部与坏集
> 框架集中度，并将所得算子与完整物理 Gauss/电通量/中性激发谱匹配。

这是此前共同 collective-quotient、phase-cycle 和 word-fiber 路线的
可量化接口，不取代它们。空间延伸、完整物理谱与连续极限保持开放。

## 7. 事件、来源、执行与审阅

本组完成四条相互接合的研究链，每条五个实际返回，共 **20 项**：

| 链 | 五项返回 | 完整证明 |
| --- | --- | --- |
| R | 原始 Ward；后验信息分解；正平方根截断；观测热信息；实际四环稳定性 | [报告](root_regularities/REPORT.md) |
| FC | 有界源尾；平均 Fisher 反例与反向预算；半密度；两端补全；正则化加行损失 | [报告](fisher_completion/REPORT.md) |
| HM | Casimir 尾；相对近似必要次数；实际边缘算子误差；切面消息秩；转子物理重数 | [报告](wilson_high_modes/REPORT.md) |
| SR | holonomy 中心化子；实际接缝变形；根点容量；穿链源 Ward；增长骨架源预算 | [报告](seam_response/REPORT.md) |

逐项触发、所读原始证明、返回和范围见 [事件账本](EVENT-LEDGER.json)。
文献检索、三个实验室公共方法文件刷新、并发成果接收、同团队复核、
程序运行和发布均计零；没有把 20 项称为 20 篇独立新论文或外部审稿。

四个最终程序由主代理重新执行，均退出 0、输出 PASS、stderr 为空，
程序执行前后字节一致。[完整重跑记录](REPLAY.json) 与
[检查说明](CHECK-RECORD.md) 分开列明有理数证书、连续求积、有限差分
及原始四维关联检验。单个循环中的断言数不是独立证明数或 Gibbs 样本数。

主要证据包括 11,009 个根链断言、195 个精确特征标展开、实际消息
Gram 范数比较、严格正有限链的 `<9/40` 范数证书、6,000 个轴向面元
Hessian 及 406,656 次原始 toron 面元求值。全部具体计数可由附带脚本
重新生成。没有进行外部独立模型审稿、Lean 内核验证、区间积分或完整
相互作用四维 Wilson Gibbs 抽样。

来源与同团队审阅见 [SOURCE-INDEX.md](SOURCE-INDEX.md)、
[REVIEW.md](REVIEW.md)，并发适配见 [CONCURRENT-INTEGRATION.md](CONCURRENT-INTEGRATION.md)。
