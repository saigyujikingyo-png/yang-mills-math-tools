# 几何与局部响应新稿审阅

审阅固定到 2026-12-03 的以下四包：

|包|固定提交|
|---|---|
|mirror-aperture|ee94e2c6236ca501992ebb74d415c7a8d84bff7f|
|mirror-cone|a987138da70c029ed7db8e8005ee47fc1e9b5f25|
|angle-buffer|caf5d17d507f807a3867501b3114beefb08c1840|
|angular-residual|d6eeba31d97b184bd2b1e74f45d686400f8f6df2|

本轮全文读取四个 README 及本目录中保存的 16 份核心证明稿。未重新运行四包全部 Lean 或 6144 帧生产数据。文中具体统计结果按原稿工作事件报告，不提升为严格平衡下结论。

## 1. 最值得改变研究安排的更新

### 1.1 全时间方向的共同局部份额过强

`mirror-cone/ALL_TABLES.md` 在固定格距、充分小固定正耦合、上游低带展开和热圆误差成立的范围内，证明每张固定 K 点时间表都有一个不利方向。径向商满足

\[
\xi_K/t_K\le\lambda(t)\le\xi_K/t_1,
\]

其中 \(\xi_K\) 是 \(L_K^{3/2}\) 最小根；允许 K 增大时，固定 \(s\sqrt T\) 空间带的共同份额不能保持一个不依赖 K 的正数。定理先固定 K 取长时，再改变 K。不能直接换成病态增长表的联合极限。

`mirror-cone/ROTATION.md` 和 `mirror-aperture/ROTATED.md` 给可行的不同要求：保留每个母词内部所有角度交叉，对所有母词共用一张半正定时间表 W，检验正权总量 \(\operatorname{tr}(WV)-\eta\operatorname{tr}(WD)\)。若 W 还逐元非负，相消量为 1，允许任意多时间点而不出现最坏方向的 K 损失。它并不推出完整时间矩阵的 Loewner 收缩；这是不同的充分路线。

### 1.2 时间差是谱滤子，也会改变空间诊断

`mirror-aperture/DIFFERENCES.md` 给出：固定步长 h，差分阶 d 满足 \(d=o(\sqrt T)\) 时，沿原旋转提取的空间位移律仍为 \(e^{-\Delta s^2/2}\)。临界 \(d/\sqrt T\to c>0\) 时，无质量自由标量的真实横向差分给

\[
\chi(s)\to3\frac{\sin(2cs)-2cs\cos(2cs)}{(2cs)^3}.
\]

例如 c=s=1 时小于 1，但物理固定延时比仍趋 1。这是对未校准空间读谱的反例，而不是已构造通过所有 Wilson 镜像响应的无隙模型。实际工作应同时记录滤子、相消量及同一滤子下的时间比。

### 1.3 三朝向路线现在有精确的剩余平方

`angular-residual/ANGLE.md` 在原格上给

\[
B_X-C=D_0-\Re\langle m_-,U_Rm_+\rangle-\|h-ZX\|^2.
\]

只有在规定物理提取后，异角项才等于径向延时值。负臂普通成本是同侧平方，不能用反射成本替换而漏掉条件噪声。完整剩余平方分成边界逼近误差和臂内条件方差。增加独立臂只能降低后者。

`angle-buffer/BUFFER.md` 对固定缓冲 r 和 k 份条件独立负臂给

\[
R_k\le\min\left(A,\frac{kAA_r}{A+(k-1)A_r}\right).
\]

原热圆 A_r 可以大于 A；进入连续物理配对后才使用 \(A_r\le e^{-2r\Delta}A\)。一般 k 臂非线性联合观测不在该平均成本上端范围内。

### 1.4 需要扩大空间支持，而非只加时间层

`angular-residual/WIDTH.md` 在两个轴的反射匹配、真实同侧成本等前提下证明：固定横向物理跨度的合法负时间试词，对目标尺度的额外贡献趋零。若朝向负费用本身不是主阶，则任意多负时间层或固定跨度内高阶函数不能挽救。

在全角平均并同步移动场与角标的版本，`TRANSLATE.md` 给出 \(\sqrt T\) 宽度的必要限制；固定倍数宽度仍留下正残差，但取正响应不要求残差为零。固定格距小耦合的 `VOLUME.md` 更给出可达的原链接读取数 \(\Theta(T^{3/2})\)，形状为近片裸面乘高斯导数权。

该正向例需要上游局域低带展开，且再要求 \(18(e^{4\beta}-1)<1\)。没有生产耦合 \(\beta=2.299188\) 的有效起效阈值，更没有去格距一致性。

## 2. 新数据应怎样表述

`angular-residual` 报告普通各向同性 SU(2)，\(\beta=2.299188\)，时间周期 8，\(T=4,R=3\)，空间 \(8^3,12^3\)，每盒 64 条新外链、每链 48 帧。

同一名义联合 95% 工作事件中，\(B-C-9D/32\) 下端为 \(4.52755\times10^{-6}\)、\(6.68454\times10^{-6}\)。这是按逐臂条件平均的读法；未分层净行仍跨零。小盒冷热分组几何差相隔 2.73 个标准误，没有热化系统误差证书。不能据此报告物理质量为 1/4 或已取得统一下界。

`GAIN.md` 对原略负的一条计划行增加确定性斜率余量，利用同一已付事件推出正交新增响应为正。没有追加样本，不能将与固定第一把词的另一种增益再次相加。

## 3. 本轮补充：用源加权预算替代滤子的点态对数导数界

以下是在 `mirror-aperture/DIFFERENCES.md` (16)–(17) 已有旋转微分式上的直接细化，继承其谱、相、共用滤子、原极限次序及匹配前提，并把**滤后能量集中**另列为明确输入。不声称是新的基础分析原理。本补充不从相消量的次指数性单独推出谱集中。

设非负滤子

\[
w_T(E)=\sum_l a_l e^{-\delta_l E}\ge0,\qquad
0\le\delta_l\le(B-1)T,
\]

来自所有母词共同的半正定时间表。记

\[
D_w=\int w_T(E)e^{-(T-2b)E}\,d\mu_q,\quad
\Gamma_T=\frac{\sum_l|a_l|D_q(T+\delta_l)}{D_w}.
\]

要求 \(D_w>0\)，定义滤后正概率律

\[
d\mathbb P_{w,q}(E,p)
=D_w^{-1}w_T(E)e^{-(T-2b)E}\,d\mu_q(E,p).
\]

除 \(|p|\le E\) 及原旋转匹配外，明确保留以下两个独立输入：

1. **同一谱底的一阶集中：**\(\varepsilon_T:=\mathbb E_{w,q}|E-\Delta|\to0\)，其中 \(\Delta\) 是原目标源族的同一谱底，不能重新选择为被滤子保留的某个更高阈值。
2. **原离散旋转误差可忽略：**若其常数为 c>0，则 \(\Gamma_T e^{-cq}/\sqrt T\to0\)。在原 \(T/q=O(1)\) 情形，\(\log\Gamma_T=o(T)\) 是这条误差条件的充分保证；它在本补充中不替代第 1 项。

在这些输入下，可将上游用来控制滤子微分项的点态条件 \(E|w_T'|\le A_Tw_T,\ A_T=o(\sqrt T)\) 弱化为

\[
\boxed{\quad
\Xi_T:=\frac{\int E|w_T'(E)|e^{-(T-2b)E}\,d\mu_q}
{\sqrt T\,D_w}\longrightarrow0.
\quad}
\]

证明：上游微分式中新增项为

\[
-\frac1{\sqrt T D_w}\int w_T'(E)p\sin(s\sqrt T p)
e^{-(T-2b)E}\,d\mu_q(E,p).
\]

利用 \(|p|\le E\) 和 \(|\sin|\le1\)，其绝对值在有界 s 区间一致至多 \(\Xi_T\)。**这是 \(\Xi_T\to0\) 的直接结论。** 再利用另行假定的一阶集中，在 \(|s|\le S\) 上有

\[
|\chi_T'(s)+s\Delta\chi_T(s)|
\le S\varepsilon_T+\Xi_T
+O(\Gamma_Te^{-cq}/\sqrt T).
\]

因 \(\chi_T(0)=1\)，积分因子或常数变易公式才进一步给出
\(\chi_T(s)\to e^{-\Delta s^2/2}\)，在每个有界 s 区间一致。没有第 1 项的同底谱集中，本补充只控制微分式的滤子额外项，不能独立认证原质量读谱。

这个版本允许滤子在高能处有零点，那里点态对数导数无界，但原源对这些能量的实际权重很小。

### 3.1 只用有限时间配对的上证书

取固定 \(\epsilon>0\)，使所有 \(T+\delta_l-\epsilon>2b\)。由

\[
Ee^{-uE}\le\frac{e^{-(u-\epsilon)E}-e^{-uE}}\epsilon
\]

和逐项三角不等式，得到

\[
\boxed{\quad
\Xi_T\le
\frac{\sum_l|a_l|\delta_l
[D_q(T+\delta_l-\epsilon)-D_q(T+\delta_l)]}
{\epsilon\sqrt T D_w}.
\quad}
\]

这是一份同源、有限时间表的上端，不需数值微分谱密度。其统计使用仍需共享分母与联合误差；强相消滤子可能使这个上端太松。它校准空间诊断的合法性，不产生镜像净响应的正下界。

### 3.2 精确无质量对照

取带正时间缓冲的四维无质量自由标量横向单位差：

\[
D(T)=\frac1{(T+1)^2}-\frac1{(T+1)^2+1},\qquad
w(E)=(e^{-E}-1/2)^2.
\]

在 \(E=\log2\) 处点态 \(E|w'|/w\) 无界，但 \(\Gamma_T\to9\)，上证书为 \(O(T^{-3/2})\)。此例的集中条件可以单独验证：固定滤子有
\(D_w(T)=D(T+2)-D(T+1)+D(T)/4\sim T^{-4}/4\)，由这个显式有理函数求导得
\(\mathbb E_w E=-D_w'(T)/D_w(T)\sim4/T\to0\)。因 E≥0，这正是对原谱底 \(\Delta=0\) 的一阶偏差趋零。保留该滤子后，空间 \(x=\sqrt T\) 相关比与固定延时比均趋 1，正确保留零质量。

`filter_budget_check.py` 用 Fraction 对 T=16,64,256,1024,4096 作精确有理核验。在 T=4096，上端为 0.0001834598，乘 \(T^{3/2}\) 约 48.0929；空间比 0.9995131，时间比 0.9990252。这只是上述分析和测量上端的可解对照，不是 Wilson 原场实验。

## 4. 下一项最具体的研究任务

1. 固定同一稠密母词权与原分母；先选共同逐元非负时间表，减少不必要的时间相消。
2. 负臂试词采用多档 \(W=a\sqrt T\) 的空间加权和，保留新字母的正交增量、完整同侧成本及朝向费。
3. 将剩余平方分为边界逼近与条件臂内噪声；先测两者，再决定增加空间词或独立臂。
4. 若用带符号时间滤子，分别认证同一谱底的滤后能量集中、离散旋转误差，以及上述 \(\Xi_T\) 或上游 d 阶微分条件；不把滤子制造的动量尺度当质量。
5. 所有有限热圆、强耦合固定格距、连续晚时的结论分别标注；目前共同动力学下端仍开放。

## 固定链接

- [mirror-aperture 主稿](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/ee94e2c6236ca501992ebb74d415c7a8d84bff7f/research/mirror-aperture-2026-12-03/math_tools/handoffs/2026-12-03/mirror-aperture/README.md)
- [时间滤子及临界反例](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/ee94e2c6236ca501992ebb74d415c7a8d84bff7f/research/mirror-aperture-2026-12-03/math_tools/handoffs/2026-12-03/mirror-aperture/DIFFERENCES.md)
- [mirror-cone 主稿](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/a987138da70c029ed7db8e8005ee47fc1e9b5f25/research/mirror-cone-2026-12-03/math_tools/handoffs/2026-12-03/mirror-cone/README.md)
- [所有时间表的坏方向](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/a987138da70c029ed7db8e8005ee47fc1e9b5f25/research/mirror-cone-2026-12-03/math_tools/handoffs/2026-12-03/mirror-cone/ALL_TABLES.md)
- [angle-buffer 主稿](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/caf5d17d507f807a3867501b3114beefb08c1840/research/angle-buffer-2026-12-03/math_tools/handoffs/2026-12-03/angle-buffer/README.md)
- [独立负臂及缓冲上端](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/caf5d17d507f807a3867501b3114beefb08c1840/research/angle-buffer-2026-12-03/math_tools/handoffs/2026-12-03/angle-buffer/BUFFER.md)
- [angular-residual 主稿](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/d6eeba31d97b184bd2b1e74f45d686400f8f6df2/research/angular-residual-2026-12-03/math_tools/handoffs/2026-12-03/angular-residual/README.md)
- [三朝向精确剩余](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/d6eeba31d97b184bd2b1e74f45d686400f8f6df2/research/angular-residual-2026-12-03/math_tools/handoffs/2026-12-03/angular-residual/ANGLE.md)
- [空间跨度障碍](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/d6eeba31d97b184bd2b1e74f45d686400f8f6df2/research/angular-residual-2026-12-03/math_tools/handoffs/2026-12-03/angular-residual/WIDTH.md)
- [同步平移谱及严格残差](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/d6eeba31d97b184bd2b1e74f45d686400f8f6df2/research/angular-residual-2026-12-03/math_tools/handoffs/2026-12-03/angular-residual/TRANSLATE.md)
- [原边数及小耦合可达性](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/d6eeba31d97b184bd2b1e74f45d686400f8f6df2/research/angular-residual-2026-12-03/math_tools/handoffs/2026-12-03/angular-residual/VOLUME.md)
