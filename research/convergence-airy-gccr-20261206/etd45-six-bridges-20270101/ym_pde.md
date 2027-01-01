# ETD45-PDE · 同一端点律的联合观测与固定窗闭合

**目标**　P1-ACTUAL-COLLECTIVE-CONDITIONAL-VARIANCE → P1-ACTUAL-THERMAL-BOUNDARY-DRESSED-GLUING 的[第 3、4 项](../etd44-nongaussian-long-block-20261209/OPEN-INPUTS.md)。基线为研究分支 539aeb5cf4480bf82a47393fb4cbb0ee3328f478。PDE-A 的推论被反例否定。B、C、DE、F 的算子推导均为 **PROVED-DRAFT**，移用于一致物理收缩为 **CONDITIONAL**，四维质量间隙 **OPEN**。两个外部系列提供方法启发，命题均在下文独立推导。

**最短读法**　先读 A 的高斯反例。真正需要定量控制的是同一源在不同层之间的抵消。F 给原 Wilson 律一个不会随盒长衰减的局部下界。C 说明必须将它与跨层损失比较。DE 给出只用一步传播测量拼接损失的备选通道。

## 1. 两篇原文中具体借用了什么

来源固定在 OpenAI math 的 a2bbc6fd79ca59f967fa6599169d1e688ca75185。以下均按 TeX 标签定位，记录选读的论证与限制。未复核整条 PDE 构造，未重跑其 Lean。

### NS IV · Stability of a self-sustaining cascade

- [th:TR 的定义与证明](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Robust-blowup-in-unforced-3D-Navier-Stokes-IV-Stability-of-a-self-sustaining-cascade-December-28-2026/build/main.tex#L1155-L1285)固定一条解，允许变更比较坐标。每个有限停止位置都要通过，包括同一时刻操作之间。排除某个有限阶段提前停机的下界可以依赖最后阶段，闭合尺度比较的常数不能依赖它。区别在于后者必须在取无穷极限后仍有余量。
- [th:GL](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Robust-blowup-in-unforced-3D-Navier-Stokes-IV-Stability-of-a-self-sustaining-cascade-December-28-2026/build/main.tex#L3118-L3161)要求有限窗中对输入和修正的**任意联合线性组合**，读数至多 $\tau V^{-20}$ 时，敏感输出至多 $n^{-\alpha}$。这依赖论文指定的局部传播、延迟与闭合条件。[lem:GL.observation 的证明](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Robust-blowup-in-unforced-3D-Navier-Stokes-IV-Stability-of-a-self-sustaining-cascade-December-28-2026/build/main.tex#L3566-L3628)在观测图空间逐坐标延拓，再支付延迟尾。原文用加权最大范数。直接照搬到层数增长的 Hilbert 直和可能引入维数损失。B 改用正交左逆。
- [th:CA](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Robust-blowup-in-unforced-3D-Navier-Stokes-IV-Stability-of-a-self-sustaining-cascade-December-28-2026/build/main.tex#L5707-L5740)在指定记录上同时选定观测器。[th:GC](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Robust-blowup-in-unforced-3D-Navier-Stokes-IV-Stability-of-a-self-sustaining-cascade-December-28-2026/build/main.tex#L15469-L15508)重查实际安装后的响应。下文同理固定同一个源分解和实际条件律。不能把每张表的最优观测器拼成一个全局观测器。这里无权给 Wilson 演化安装任何反馈力。

### 真空坍缩 IV · Stabilization by focused gravitational waves

- [主命题](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-IV-Stabilization-by-focused-gravitational-waves-December-30-2026/build/main.tex#L206-L271)与[thm:paired](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-IV-Stabilization-by-focused-gravitational-waves-December-30-2026/build/main.tex#L3716-L3746)有不同精度。内区固定入射轮廓并扣除其重建场，主命题以一次一阶正则性损失写指数衰减，精细定理为至多 0.1 阶。外区固定流入，中心块为 $I+\sigma A$，$\operatorname{Re}\operatorname{spec} A<0$。每个小正 $\sigma$ 的稳定性不能给 $\sigma\downarrow0$ 的一致余量。辅助列参与的校准可解性不能替代撤掉辅助量的传播检验。
- [iv:He2.2](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-IV-Stabilization-by-focused-gravitational-waves-December-30-2026/build/main.tex#L24549-L24565)仅对特定高频传播幂给出 $j\to j-0.01$ 的一次损失。[证明结尾](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-IV-Stabilization-by-focused-gravitational-waves-December-30-2026/build/main.tex#L25244-L25291)对不同频带分别停止，把误差和压到同级范数的 $1/2$ 以下，再求逆。两传播子相乘时只靠特定次序的交叉项回补损失。[iv:Hf3.1–2](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-IV-Stabilization-by-focused-gravitational-waves-December-30-2026/build/main.tex#L25328-L25489)另需紧嵌入、正则化项与分离轮廓。这里没有假设 Wilson 投影自动获得这些性质。DE 用正自伴传播的谱测度单独处理一次能量损失。

## 2. 固定物理律与观察方向

沿用 [PCV 的 Contract 与 R2](../ETD43-PHYSICAL-CONDITIONAL-VARIANCE-AND-COLLECTIVE-OBSTRUCTION.md)。各向同性无钉扎纯 SU(2)，有限空间三环面各周期至少 4，固定允许的静态磁背景，保留所有原始面元。原始时间规范 $A_0=MKM$，$M^2=\exp[-\beta\sum_p(1-W_p)]$，$K$ 的单边因子为 $\exp(\beta x\cdot y)/F_0(\beta)$。正单位 Perron 态 $\Omega$ 与真根 $\lambda_0$ 给出 $\pi=\Omega^2 dU$ 和 $P=\Omega^{-1} A_0\Omega/\lambda_0$。这是原始规范下的平稳可逆正半定压缩，在物理子空间实现完整传播。

固定 $N\ge1$，$Na\to t_*>0$。$X=X_0,Y=X_N$ 属于同一平稳路径。令 $\mathcal H$ 为物理空间去真空，含所有所需电扇区。对任意复源 $f\in\mathcal H$，

$$
L_N(f)=\mathbb E\,\operatorname{Var}(f(X)\mid Y)
=\langle f,(I-P^{2N})f\rangle .
$$

按预先选定的原始空间边次序取前缀过滤 $\mathcal A_i$，首项平凡，末项含全部边。记 $\Delta_i$ 为相邻条件期望之差，$f_i=\Delta_i f$。坐标前缀在规范作用和中心翻转下稳定，$\pi$ 不变，因此投影与两种作用对易。允许分块，但凡使用下文 F 的 $h$ 都按真实边数计。其他扭转或非正插入须另行证成同样的律，不能对有符号扇区核直接条件化。

## 3. 五次受阻与回攻

### PDE-A · 逐层条件方差不能相加（REFUTED）

尝试由每一层 $\mathbb E\operatorname{Var}(f_i\mid Y,\mathcal A_{i-1})\ge c^2\|f_i\|^2$ 推出整体常数。障碍是给定 $Y$ 后原正交性丢失。按 NS IV 的同时观测要求，改用同一高斯集体源对全部前缀作反测。

取独立标准正态坐标 $X_1,\dots,X_n$（仅本反例为坐标编号），$b_i=2^{-i/2}$，$u=b/\|b\|$。令 $S=b^\top X+2^{-n/2}Z$，$Y=uS+(I-uu^\top)Z'$，其中两个新噪声标准且独立于彼此及 $X$。边际均标准高斯，交叉协方差 $\|b\|uu^\top$，故可逆。沿 $u$ 是相关系数 $\|b\|$ 的高斯通道，正交补完全刷新，Hermite 展开给出正半定性。

固定先前坐标，$X_i$ 与 $S$ 的条件相关平方为 $2^{-i}/2^{1-i}=1/2$。标准化后第 $m$ 阶 Hermite 条件期望乘子为 $2^{-m/2}$（将高斯生成函数 $\exp(tx-t^2/2)$ 条件平均再比系数）。所以任意条件中心化的 $f_i$ 至少损失一半方差。但 $f=u^\top X$ 的整体损失只有 $2^{-n}$。该高斯对照演示真实抵消机制，不替换 Wilson 测度。

### PDE-B · 允许一次放大的短反馈逆（PROVED-DRAFT）

令 $W_i$ 为从 $\sigma(Y,\mathcal A_{i-1})$ 到 $\sigma(Y,\mathcal A_i)$ 的条件期望差。定义行算子 $C_{ij}=W_i|_{\Delta_j\mathcal H}$。当 $j<i$ 时，$f_j$ 已在前一层完整读出，故 $C_{ij}=0$。写 $C=D+U$ 为对角和严格上三角。对输入 $x=(f_j)$，

$$
\|Cx\|^2=L_N(f),\qquad
\|D_i f_i\|^2=\mathbb E\operatorname{Var}(f_i\mid Y,\mathcal A_{i-1}).
$$

直接扣 $\|U\|$ 可能耗尽 $c$。借鉴 NS IV 有限次放大后再控制整个返回。若 $D_i^*D_i\ge c^2 I$，取块左逆 $D^\dagger$，置 $R=D^\dagger U$。若对一项预先固定的 $r$ 有 $\|R^r\|\le\theta<1$ 且 $\|R\|\le M_0$，则

$$
 L_N(f)\ \ge\ 
 \left(\frac{c(1-\theta)}{\sum_{j=0}^{r-1}M_0^j}\right)^2\|f\|^2 .
$$

证明：$D^\dagger C=I+R$，左乘 $\sum_{j<r}(-R)^j$ 后余项为 $(-R)^r$。所有乘积使用同一套中间投影。严格三角性仅给随层数增长的幂零阶，不能替代固定 $r$。超对角交替为 $2,1/8$ 的代数对照中，$\|R\|=2$（至少两层），$\|R^2\|\le1/4$，故逆范数至多 4。该矩阵仅检验逆估计。

### PDE-C · 不求对角逆的正弦窗（PROVED-DRAFT）

某些矩阵即使 $I+R$ 条件良好，短幂也未必收缩。只测有限窗口同样不够。$I-\mathbf1\mathbf1^*/n$ 在每个 $h$ 维坐标窗上至少为 $1-h/n$，仍有整体零模。需为远距项付费。

令 $B$ 为 $\mathcal H$ 上的有界自伴型，$b_d(B)=\sup_i\|\Delta_i B\Delta_{i+d}\|$。若对任意至多 $h$ 个连续层的全部源组合有 $\langle g,Bg\rangle\ge\mu_h\|g\|^2$，则

$$
 B\ \succeq\ [\mu_h-\epsilon_h(B)] I,\qquad
 \epsilon_h(B)=2\sum_{d\ge1} b_d(B)\min\{1,d^2(1-\cos(\pi/(h+1)))\}.
$$

取 $\eta_j=\sqrt{2/(h+1)}\sin(\pi j/(h+1))$ 于 $1\le j\le h$，外部补零。取所有整数平移 $J_k=\sum_i\eta_{i-k}\Delta_i$，包括边界截短窗，则 $\sum_kJ_k^2=I$。$\sum_kJ_k B J_k$ 的第 $d$ 条斜带乘以 $\rho_d=\langle\eta,\eta(\cdot-d)\rangle$。相邻递推得 $\rho_1=\cos(\pi/(h+1))$，平移差的三角不等式给 $1-\rho_d\le d^2(1-\rho_1)$，且 $\rho_d\ge0$。每条斜带的算子范数是各站块范数的最大值，因为输入、输出分别正交。相加即证。

取 $B=I-P^{2N}$，若右端一致为 $\eta_*>0$，得到 $\|P^N|_{\mathcal H}\|\le\sqrt{1-\eta_*}$。不可删损失项。开链 $B=(2I-S-S^*)/4$（$S$ 为单向移位）满足 $\mu_h=(1-\cos(\pi/(h+1)))/2=\epsilon_h$，而归一化常数试探向量能量为 $1/(2n)$。这里的层是揭示顺序，不能凭空间局域性断言这些斜带有衰减。

### PDE-DE · 只付一次能量损失，绕开长时斜带（PROVED-DRAFT）

困难有两层。空间过滤 $\Delta_i$ 不保低能谱窗，逐层重投影会丢掉同一源。直接估计 $P^{2N}$ 的二阶交换子还会出现 $O(N^2)$ 个双插入项。合并为一次回攻。借鉴引力坍缩 IV 只向实际输入收取一次正则性代价，改用
$H=(I-P)/a$。这是有界差商，不等于 $-a^{-1}\log P$。

设 $b\ge0$，对 C 中每个窗口的全部 $g$ 能证

$$
 L_N(g)+b\langle g,Hg\rangle\ge\mu_h\|g\|^2.
$$

令 $\phi(x)=1-(1-ax)^{2N}+bx$。它在 $[0,1/a]$ 递增、凹。对单位 $g$ 的谱测度用标量 Jensen 得 $\phi(\langle g,Hg\rangle)\ge\mu_h$。故只要 $0<\mu_h\le\phi(1/a)$，就可以对 **一步** 型 $H$ 用 C，得到

$$
 H\succeq m_* I,\qquad
 m_*=\phi^{-1}(\mu_h)-\epsilon_h(H)
 \ \ge\ \frac{\mu_h}{2Na+b}-\epsilon_h(H).
$$

若 $m_*$ 有一致正下界，$\|P^N|_{\mathcal H}\|\le e^{-Na m_*}$。未用算子 Jensen 或非对易幂序。代价明确为 $b_d(H)=b_d(P)/a$（$d>0$）。若不能证明这个损失足够小，仍须回 C 比较长窗。

还有一种避免逐斜带求和的付款方式。设 $S_0=\sum_i i\Delta_i$，$\|[S_0,[S_0,P]]\|/a\le\Gamma$。将 $e^{i\theta S_0}H e^{-i\theta S_0}$ 按概率密度 $|\sum_j\eta_j e^{ij\theta}|^2/(2\pi)$ 在 $[-\pi,\pi]$ 平均，恰得 $\sum_k J_k H J_k$。一阶项因对称消失，二阶余项范数至多 $\Gamma\theta^2/2$。由 $\theta^2\le(\pi^2/2)(1-\cos\theta)$，可将 $\epsilon_h(H)$ 换成 $\Gamma\pi^2(1-\rho_1)/4$，两种支付取小。交换子的界依赖揭示顺序，绝不由 $\|P\|\le1$ 自动推出。

### PDE-F · 原 Wilson 律的前缀条件窗口下界（PROVED-DRAFT，尺度不足）

对全盒做一次 Haar 比较会随体积指数衰减。PCV-R2 已得到在**全补集给定**时对局部条件方差的比较。这里窗口允许依赖此前所有边，输入方差须相对于前缀，条件变量和代价均不同。

记 $S$ 为连续揭示的至多 $h$ 条边，$A$ 为其之前的前缀，$R$ 为 $X$ 中除 $S$ 外的所有边，$Z=X_1$ 表示第一步时片。对 $g=g(A,X_S)$ 且 $\mathbb E[g\mid A]=0$ 有

$$
 \mathbb E\operatorname{Var}(g\mid A,Y)
 \ \ge\ \mathbb E\operatorname{Var}(g\mid R,Z,Y)
 \ =\ \mathbb E\operatorname{Var}(g\mid R,Z)
 \ \ge\ e^{-12\beta h}\|g\|^2 .
$$

前两步用嵌套条件化及 Markov 性，含 $N=1$。证明末步：令 $v=M\Omega$，由 Perron 方程 $v=M^2(Kv)/\lambda_0$。给定 $(R,Z)$，$X_S$ 对乘积 Haar 的密度正比于

$$
 M(X)^2(Kv)(X)\,k(X,Z).
$$

固定三维空间片内，一条键有两个横向空间方向，每个方向有正反两侧，故属于 $2(3-1)=4$ 个空间面。另两个时间面已分别进入下述时间因子。逐边改变 $S$ 时，$M^2$ 最多涉及 $4h$ 个取值在 $[-1,1]$ 的归一化空间迹，每项对数振幅至多 $2\beta$。直接时间因子给 $2\beta h$，$Kv$ 从相同时间因子对正测度积分再给 $2\beta h$。归一化后密度处处至少 $p=e^{-12\beta h}$。该论证没有分解 $\Omega$ 或引入独立的物理配对。

固定 $A$，将每个条件行写成 $p\nu+(1-p)\xi_{R,Z}$，其中 $\nu$ 是公共 Haar，$\bar\xi$ 表示对其余条件平均后的剩余律。条件均值的行间方差至多 $(1-p)^2\operatorname{Var}_{\bar\xi}g$，而总条件方差 $\operatorname{Var}(g\mid A)$ 至少为 $(1-p)\operatorname{Var}_{\bar\xi}g$。由全方差公式得结论，$p=1$ 时直接成立。

因 $L_N(g)\ge\mathbb E\operatorname{Var}(g\mid A,Y)$，B 的单边对角可取 $c^2=e^{-12\beta}$，且 C 的任意 $h$ 链接窗可取 $\mu_h=e^{-12\beta h}$。这不是体积依赖的全局 Doeblin 常数。沿 PCV 仅作诊断的 $\beta/\log(1/a)\to11/(3\pi^2)$，即使一步、$h=1$、忽略所有拼接费，$e^{-12\beta}/a\to0$，这个估计也无法给出一致正的物理速率。

## 4. 下一次实攻与复验

- 现场优先核算一步 $N=1$。同一前缀固定一套次序，从真实 $v$ 得条件行重叠，尝试以源加权下界替代 F 的最坏 Haar 值。对坏行使用 PCV-R1 时核对源是否仍在能窗内，$\Delta_i f$ 通常不在。只要对窗口给出 $\mu_h$，且 $b=0$ 时 $\mu_h/(2a)-\epsilon_h(H)$ 一致为正，DE 即可推出任意固定物理时间的收缩。保留所有相位、电荷和隐藏条件均值。
- 测试优先级为原律联合窗口、相邻及远带、首尾截断窗、随盒长移动的秩一源。若出现中性隧穿或带电慢模，其能量趋零，C 或 DE 的净余量必退化。无质量 U(1) 对照同理。若有质量 Gaussian 的相互独立本征坐标直接构成过滤，则跨带为零，最慢非真空乘子控制窗口。F 本身无法识别非阿贝尔性。
- 所有窗口层数和余量先于细化及扩盒定下，或沿指定联合路径显式控制。源位于同一有限格的同一律，跨格子并未默认存在等距识别。稠密局域场、极限真空匹配及真实集体估计均待证。

运行同目录的 **python3 -B ym_pde.py**。A、B、C、DE、F 均输出 PASS。仅有理数对照，依次覆盖高斯相关平方、交替增益逆、两层窗及失效矩阵、标量凹性和非对易代价、公共行混合。没有对 Wilson 积分做数值认证。

## 5. 检索与计数边界

A、B、C、DE、F 为五组障碍和回攻。D 的能量损失和 E 的交换子费用使用同一组合引理，合并登记。全局计数仍需与并行稿及旧账本去重。来源只作方法对照：

- A、B 的 [Hermite SVD，Theorem 2](https://web.mit.edu/18.338/www/2016s/projects/makur_report.pdf#page=8) 与 NS IV 指定证明段。C 参照 [Stable Approximation and Spectral Theory `3.2 Lemma 3.3](https://tore.tuhh.de/dspace-cris-server/api/core/bitstreams/0c0ccab7-17b1-4981-b089-0d00679a65bc/content#page=35) 的带算子局部下范数思路，改为二次型的平移相关损失。
- DE 对照 [Burq–Dehman–Le Rousseau，Theorem 3.2](https://arxiv.org/pdf/2306.00536) 的频带可观测性及唯一延拓附加条件和[向量态 Jensen](https://ele-math.com/static/pdf/books/571-MIA01.pdf#page=19)。F 参照[擦除通道及数据处理](https://people.lids.mit.edu/yp/homepage/data/symch_dom.pdf)和 PCV-R2，另证公共行混合的方差公式。以上均未调用外部谱隙结论。
- 跨组筛查包括 [Anthropic 模自举研究](https://www.anthropic.com/research/claude-black-hole-physics) 与[预印本](https://hexagonmath.org/pdf/2611.00174v1)，[DeepMind ACGKMP](https://github.com/google-deepmind/superhuman/tree/cec5818b73529a492d37c2cdc09e45d21dd368a0/aletheia/ACGKMP) 对应[附录 H 的有界整数组合尺度计数](https://arxiv.org/pdf/2601.23229)，[公开 Wilson 题面](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/main/PublicWilson.lean)，OpenAI [388](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/lean/docs/388.md) 与 [390](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/lean/docs/390.md) 的形式化范围。模不变与有界整系数均未在真实源上获得，不能借用其常数。这是同一轮共享检索，非逐项重跑各机构证明或外部审计。
