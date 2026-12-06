# 18:06 / 18:21 更新：正缓冲、词库范围与真实残差

审阅日期：2026-12-03。固定输入：

- `buffered-face`：`e77c47bf5e7ba6c201c962cfaa1e77b648484cbe`，18:06 UTC。
- `buffer-residual`：`38498f08378e394d6977fdf4e2b2ea2caef7c9c8`，18:21 UTC。

## 1. 对上一轮建议的更新

上一轮建议改变条件均值、扩充非线性空间词。本轮把这句话具体化：**非线性次数、空间支撑和正时间缓冲必须一起设计，并保留预测器的原始范数或惩罚预算。** 新原作用工具允许对一类词预先选定有限次数；新的限制表明，无限次数也不能无条件替代空间覆盖。

下述统计数值沿用各自原工作事件，不能相加为一个共同置信结论。本轮没有重新生成上游 Wilson 样本。

## 2. 四边积分提供有限次数的真实原作用控制

`buffered-face/COVERAGE` 考虑同一 y 起点的 n 张 yz 基面，

\[
g=\sum_i d_y h_i(p_i),\quad d_y=(1-\tau_y^2)/2,
\quad B=P^{s/2},\quad s\ge2.
\]

目标与预测列同时作用B。将各单面函数投影到指定单面权下的D次多项式，得到g_D。原Wilson四边条件积分给

\[
\|B(g-g_D)\|\le\delta_D\|g\|,
\quad
\delta_D=\sqrt{8n}\,e^{6\beta}
\sum_{l>D}(l+1)^2
\left[\frac{I_{l+1}(5\beta)}{I_1(5\beta)}\right]^4.
\]

关键是同一张面四条边的条件卷积，不能把不同面当成独立变量。函数乘积跨面时，原文没有给出这一结论。

若原始范数预算

\[
\|g\|/\|Bv\|\le K
\]

已被证明，就可使Kδ_D≤ε，并取

\[
D=O(1+\beta+\log n+\log_+(K/\epsilon)).
\]

这里K是待认证输入，不是从有缓冲的预测成本自动得到。对更短正缓冲有另一公式。原包的D=22或25只是特定短缓冲、预算与精度下的充分次数；相应高次表尚未实测，二次表的残差不能替代它。

### 可接入的有限预算夹逼

令R_D为Bv到有限次空间B M_D的距离除以||Bv||，令E_(∞,K)为任意单面加性预测器、原始范数不超过K||Bv||时的最优相对平方误差。截断引理给

\[
(R_D-K\delta_D)_+^2
\le E_{\infty,K}\le E_{D,K}.
\]

右端是在同源有限表上同时记录原始Gram G_0、缓冲Gram G_s和目标交叉后，带约束求得的可行误差。g_D本身未必保留原始预算；左端使用的是无预算有限表距离R_D，因此不需要假定这一点。

这是原截断引理与标准最小二乘的组合，不是新的Wilson动力学下界。它使“增加任意非线性词”能够在给定预算内变为一个有限可验收任务。

## 3. 二次线取回的量与仍遗漏的量

`buffered-face/BUFFER` 对两盒8960帧作同缓冲回溯。s=d=1时，明确局域二次卷积取回旧残差至少约0.9105%、1.9905%；整条二次线仍遗漏同缓冲目标平方范数至少11.24%、23.00%。这里的局部卷积结论使用[原文第2节](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/e77c47bf5e7ba6c201c962cfaa1e77b648484cbe/research/buffered-face-2026-12-03/math_tools/handoffs/2026-12-03/buffered-face/BUFFER.md)对固定可行预测器的独立下端，并非把整条新空间的最优值直接归给某个局部词。

这些分母不同，不能相加或相减。11.24%/23.00%是相对于同缓冲传播目标的平方残差，既不是物理桥损失，也不是所有次数或所有联合函数的能力上限。两组结果是回溯工作事件，保留冷热诊断、选择与平衡限制。s=d=1是微步布局；固定物理缓冲要求相应格数随细化增长。

## 4. 任意次数的单层结论与窄带结论有不同前提

### 4.1 UNBOUNDED

`buffer-residual/UNBOUNDED` 在上游联合面表的Stieltjes、紧性与前缀下端等假设下，固定源次数，并保留严格正的有限正时间前段。即使预测器在同一y间隙内使用任意复杂的联合函数，经反射偶化再取两格差，仍有共同未解释平方。

这排除了指定空间对目标的完全饱和。它没有排除一个足够大的部分覆盖，也不能自动覆盖把整个目标移到固定正物理缓冲后的情形；后者不再保有原先固定微步前缀。

### 4.2 SLAB

窄带上端直接作用于反射奇、无该轴零频的同一目标。设空间偶周期L、带宽w、K=floor(L/w)≥2，归一一格位移相关为

\[
c=\operatorname{Re}\langle m,U_y m\rangle/\|m\|^2.
\]

任意带上联合预测的解释份额至多

\[
\min\left(1,\frac L K\sqrt{1-\max(0,c)^2}\right).
\]

若物理时间缓冲固定、wa→0，而且实际目标的归一物理动量测度紧，则整条窄带的解释份额趋零，包括任意等时联合非线性词。**该紧性尚未对指定Wilson裸源证明。** 正时间缓冲本身不能未经论证就替代归一动量紧性。

应用于新增残差还要求旧、新空间都可由同一带读取；经过时间传播的旧列或新列一般不自动满足这一条件。

## 5. 新独立样本：二次词取回两步目标的旧残差

新6³×132、β=2.299188样本含32条外链、1792帧。以m=P²p为目标，在法向零频保留旧空间span{p,Pp}，新等时词g取得

\[
\eta>0.001898501049
\quad\text{即}\quad0.1898501049\%.
\]

这里η是**取回旧空间尚未解释的平方的比例**。有符号残差响应为负，合法平方增益为正；同位置、另一旧空间的正号不是同一量变号。新增Pg的两项检验仍含零，不同试词的下端不可累加。

结论来自名义95%工作事件，依赖旧普通纯度、外链平衡及整链Student模型，没有第三方预登记时间戳。本轮独立以原端点和投影费用复算上述比例，未重跑全部新链。

旧空间含Pp，尚未证明它属于中央窄带可测空间，因此不能直接拿上一节SLAB的同带嵌套上界套到这条新数据上。

## 6. 下一项具体测量：固定物理时距的六项Schur表

取物理s>0，令n(a)a→s。统一使用

\[
m=P^{2n}p,\qquad u=P^np,\qquad z=P^ng.
\]

采用 \(C_{ab}(t)=\langle a,P^t b\rangle\)，需要同一空间模式、同一相及归一的六项：

\[
C_{pp}(2n),\ C_{pp}(3n),\ C_{pp}(4n),
\quad C_{gg}(2n),\ C_{pg}(2n),\ C_{gp}(3n).
\]

假定 \(\|u\|>0\)，设Q=I-u(u^*u)⁻¹u*，在两个残差非零时新增份额为

\[
\eta=
\frac{|\langle z,m\rangle-
\langle z,u\rangle\langle u,m\rangle/\|u\|^2|^2}
{(\|z\|^2-|\langle u,z\rangle|^2/\|u\|^2)
 (\|m\|^2-|\langle u,m\rangle|^2/\|u\|^2)}.
\]

保留有符号交叉、原空间全交叉与热圆修正。若还加入未缓冲的p或g，六项不够，须补齐对应完整Gram表。训练选系数与验收总体投影也必须分开。

这比继续外推早时正号更直接地检验物理缓冲下的动力学。下一轮最有价值的输出是：一个可行词、它的原始预算、同源残差增益，以及该增益随物理时距和格距变化的证据。

## 7. 本轮结论与来源

目前的正向进展是：单面加性词有真实原作用的有限次数控制，二次词也确实取回了一个两步目标的旧残差。空间、源阶与原始预算限制仍然重要；未取得无界物理族的共同正余量。

- [buffered-face固定版](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/e77c47bf5e7ba6c201c962cfaa1e77b648484cbe/research/buffered-face-2026-12-03/math_tools/handoffs/2026-12-03/buffered-face/README.md)
- [四边积分](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/e77c47bf5e7ba6c201c962cfaa1e77b648484cbe/research/buffered-face-2026-12-03/math_tools/handoffs/2026-12-03/buffered-face/COVERAGE.md)
- [buffer-residual固定版](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/38498f08378e394d6977fdf4e2b2ea2caef7c9c8/research/buffer-residual-2026-12-03/math_tools/handoffs/2026-12-03/buffer-residual/README.md)
- [任意次数范围](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/38498f08378e394d6977fdf4e2b2ea2caef7c9c8/research/buffer-residual-2026-12-03/math_tools/handoffs/2026-12-03/buffer-residual/UNBOUNDED.md)
- [窄带上端](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/38498f08378e394d6977fdf4e2b2ea2caef7c9c8/research/buffer-residual-2026-12-03/math_tools/handoffs/2026-12-03/buffer-residual/SLAB.md)
- [新数据与六项表](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/38498f08378e394d6977fdf4e2b2ea2caef7c9c8/research/buffer-residual-2026-12-03/math_tools/handoffs/2026-12-03/buffer-residual/DATA.md)
