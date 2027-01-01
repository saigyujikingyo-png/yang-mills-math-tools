# ETD45-LIM · 一次物理时长的传递、源漏项与极限次序

2027-01-01。主门 **P1-ACTUAL-THERMAL-BOUNDARY-DRESSED-GLUING**，对接 [ETD44-NVLB 待证 2、4](../etd44-nongaussian-long-block-20261209/OPEN-INPUTS.md) 和 [LC1 §§3–6](../etd44-nongaussian-long-block-20261209/long_block_compression/LC1-ACTUAL-LONG-BLOCK-RETURN-COMPRESSION.md)。共同基线 [539aeb5](https://github.com/saigyujikingyo-png/yang-mills-math-tools/commit/539aeb5cf4480bf82a47393fb4cbb0ee3328f478)。下列算子估计 **PROVED-DRAFT**，物理应用 **CONDITIONAL**，实际质量间隙 **OPEN**。最值得先试 **L3**，检查短返回积分的误差几何，随后跑 **L5** 的二阶漏项测试。

## 两张来源卡

均取 OpenAI 数学仓库 2026-12-31 合并提交 a2bbc6f。仅阅读指定源码和证明段，未核验完整证明或重跑 Lean。下文的算子推导不依赖外部新定理的正确性。

**L-G · Vacuum gravitational collapse I，2026-12-30。** [§5 开头](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L2150-L2166) 明说逐段截断辐射会切断下一尺度的稳定输入，拼场会引入新源。[Calibrated launch 命题](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L2235-L2281) 固定有限阶数和一次足够晚的起始截面，在指定归一化和约束下用同一个半径 $h_l^{D_0}$ 跟踪全部后续收缩演化，半径依赖起点，不能推成对任意起点等半径。

- [§5.6，长块稳定](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L2674-L2721) 先把四个输入谱对齐，之后才有行和 $1/4$ 的反馈估计。带权截断 Neumann 尾受 $(e^{.02}/4)^{\lceil L_l^2\rceil+1}$ 控制。两组路径的支持分离使 $S_{\rm send}H_RS_{\rm send}=0$，这一步完全依赖传播几何。
- [§5.7，变尺度 Duhamel](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L2758-L2828) 跨宏周期衰减吸收权重变化，长段损耗只在端点计；更高阶通过另外的迭代处理。Wilson 转移无已知指数衰减，若直接照搬会循环论证。L2–3 改用正收缩的能量和，L5 实测谱子空间漏出。另见 [§4.2 的观测检验](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L2077-L2114)，有限维满秩本身不提供维度一致常数。

**L-N · Newtonian explosions and superlinear escape in the semiclassical limit，2026-12-29。** [定理 1.1 与假设](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Newtonian-explosions-and-superlinear-escape-in-the-semiclassical-limit-December-29-2026/build/main.tex#L191-L275) 对相互作用指数 $0<\alpha_j<2$、初始 Husimi 弱极限为无碰撞相空间上的概率、观测时几乎处处轨道尚存或已逃逸的情形，分别紧化位置与动量。有限构型碰撞若有正概率则不能直接代入。其所谓丢失，是相对有界窗口而言。

- [固定窗口的排除](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Newtonian-explosions-and-superlinear-escape-in-the-semiclassical-limit-December-29-2026/build/main.tex#L1881-L1948) 先选控制回流的壳，再跟到爆炸前的有限时间，余程靠[负通量估计](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Newtonian-explosions-and-superlinear-escape-in-the-semiclassical-limit-December-29-2026/build/main.tex#L1795-L1828)，不逐步外推轨道。[极限顺序](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Newtonian-explosions-and-superlinear-escape-in-the-semiclassical-limit-December-29-2026/build/main.tex#L5903-L5928) 在连续半径先取经典极限、后穷尽窗口得到存活概率；反序为 1。[增长窗口](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Newtonian-explosions-and-superlinear-escape-in-the-semiclassical-limit-December-29-2026/build/main.tex#L1072-L1124) 在 $h^{\alpha/(2-\alpha)}r(h)\to\infty$ 时已能捕获全质量。这个指数没有 Wilson 对应值。
- [相继观测证明](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Newtonian-explosions-and-superlinear-escape-in-the-semiclassical-limit-December-29-2026/build/main.tex#L6352-L6433) 对不对易投影，先用固定历史向量测每一个遗漏量，再望远镜求和。逐因子投影有包含关系，不推出乘积概率单调。故 L1 先选固定谱带间隔，L5 用同一个实际向量测出离开试探空间再返回的质量。

## 共同对象与结论范围

在每个有限空间格点和格距 $a$，使用原始各向同性四维纯 SU(2) Wilson 的 LC1 表示 $T=G/\lambda$，$\lambda=\|G\|$ 为同一个实际 Perron 根，$0\le T\le I$。取固定 $\tau>0$、整数 $N=N(a)$、$aN\to\tau$。$Z$ 是去掉目标真空的正交投影。所有源、真空、矩和基底均在同一表示中，若从另一表示移入须付极分解识别。定义 $B=ZT^N Z$。保留完整 Gauss 空间、中心电扇区、相位、重数、背景及边界标签。下述正核论证限于未加扭、未另行投影的正核；转换到其他背景或带符号源要另证。

先按规定细化，再作空间延拓，并假设目标相中真空及局域场已匹配。确切地，对同一族有界范数的中心化源 $u_{a,L}$，要求各固定 $r=0,1,\ldots$ 的矩 $\langle u_{a,L},B^r u_{a,L}\rangle$ 按上述次序收敛到目标 $e^{-\tau H_{\rm phys}}$ 在源 $u$ 上的矩。该假设 **未支付**。这是局域稠密路线；若要求更强的全有限盒谱结论，下面的局域结论不能免去对每一扇区整个单位球的控制。

## L1 · 先隔开谱带，再取极限

**失败。** 固定正时块误差 $e$，直接取 $r$ 次方产生 $re$ 误差，比较 $q^r$ 时失效；标量 $q+e$ 对 $q$ 就显示相对误差爆炸。L-N 给出先锁定窗口再估回流的做法。

**回攻。** 令 $D$ 为同一中心化空间上的自伴近似，$\|B-D\|\le e$。固定 $0<q<1$ 和 $0<d<1-q$。若 $E=1_{[q+d,1]}(B)$、$F=1_{(-\infty,q]}(D)$，则

$$
\|E u\|\le \|(I-F)u\|+(e/d)\|u\|.
$$

证明：在两谱子空间上令 $X=EF$，则 $B_E X-XD_F=E(B-D)F$。积分 $e^{-t B_E}E(B-D)F e^{t D_F}$ 从零到无穷给出 $X$，范数被 $e\exp(-dt)$ 控制。没有假定 $D$ 已有全空间隙，也没假定投影彼此对易。

每个源、每个固定 $d$，若可把上界的规定次序双重 limsup 压到任意小，矩匹配及 $[0,1]$ 上多项式稠密给弱收敛，对开集 $(q+d,1]$ 的极限质量为零。逐个有理 $d\downarrow0$，再由源的线性张成稠密及谱投影有界性，得 $H_{\rm phys}$ 去真空后下界 $-\log(q)/\tau$。同一个 $q$ 适用所有源；可以先固定精度再取极限，不能只挑联合对角序列。

**费用。** LC1 (3.1) 可取 $\delta=1/(4N^2),m=1$，精确块误差至多 $1/(2N)+1/(4N^2)+1/(6N^4)$，代价是 (2.2) 荷截断阈值增长 $2\log_2 N+2$。或先按目标精度选固定 $\delta$，再令 $m=O(\log N)$。这两种都没解决矩积分。反例 $\mu_j=(1-1/j)\delta_{1/2}+j^{-1}\delta_{1-1/j}$ 的固定矩极限只见 $1/2$，有限盒谱顶仍趋向 1。交换矩阶根极限和 $j$ 极限会误判慢中心扇区。

## L2–L3 · 改用耗散型误差付清长块积分误差

**L2 失败。** LC1 (5.3) 的通用绝对积分精度足够条件为 $O(\sigma/N)$。把 $1$ 改为 $1-1/N$，$N$ 次方误差不趋零，不能笼统去掉慢方向上的 $1/N$。从 L-G 的长块损耗和 L-N 的壳通量重新组织望远镜项。

有限秩 $P$ 时取 LC1 (5.1) 的 $W,H,C$，只商掉已知精确零空间，$K=H-C$。$K$ 在本节专指耗散矩阵。$J$ 是第零块嵌入，$J^*HJ=I$。近似铅笔在同一商和同一坐标下，假定两者 $0\le C\le H$、$0\le\widehat C\le\widehat H$，两个 Gram 均正定。记

$$
A=H^{-1}C,\quad \widehat A=\widehat H^{-1}\widehat C,\quad
M_N=J^*HA^NJ,\quad Q=K+H/N ,
$$

带帽量类同。$A,\widehat A$ 各自在自己的 Gram 内积下为正收缩。若 $|\langle y,(\widehat C-\widehat H A)x\rangle|\le b\|y\|_{\widehat Q}\|x\|_Q$，则

$$
|\langle v,\widehat H(\widehat A^N-A^N)u\rangle|
\le 2b\|v\|_{\widehat H}\|u\|_H.
$$

证明：Duhamel 展开每项取 $x=A^i u$, $y=\widehat A^{N-1-i}v$。因 $\sum_{i<N}(1-t+1/N)t^{2i}\le2$ 对 $0\le t\le1$ 成立，两边用谱定理再用 Cauchy–Schwarz 即得。真空方向由 $H/N$ 支付。

**L3 失败。** 上一交叉检验含真实逆且混合快慢向量时可能失真。取 $H=I$, $K=\widehat K=\operatorname{diag}(0,1/2)$，$\widehat H$ 两个非对角元改成 $\kappa=1/64$，对角仍为 1。用第一行和第二列测试，上式假设要求 $b\ge(\kappa/2)/\sqrt{(1/N)(1/2+1/N)}$。Gram 失配使该费用无界。

**L3 修复，两个相对型检验。** 记 $\Delta$ 为带帽减原量，$\rho=\max(\eta,\kappa)<1$，要求

$$
-\kappa H\preceq \Delta H\preceq\kappa H,\qquad
-\eta Q\preceq\Delta K\preceq\eta Q .
$$

则固定任意 $N\ge1$，

$$
\boxed{\|\widehat M_N-M_N\|
\le\kappa+\sqrt{1+\kappa}
\left(\frac{2\eta}{\sqrt{1-\rho}}+\frac{4\kappa}{\sqrt{1-\kappa}}\right).}
$$

证明：交叉缺陷恰为 $-\Delta K+\Delta H(I-A)$。第一项由 $\widehat Q\succeq(1-\rho)Q$ 和 L2 控制。第二项令 $v_i=\widehat A^{N-1-i}v$, $u_i=A^iu$，要求和 $\langle v_i,\Delta H(u_i-u_{i+1})\rangle$。双线性代价为 $\kappa/\sqrt{1-\kappa}$ 乘两侧各自 Gram 范数。记 $s=\lfloor N/2\rfloor$，对 $i\ge s$ 用 $\|(I-A)A^i\|_H\le1/(i+1)$，其和至多 1。对 $i<s$ 分部求和，两个端点费用为 2，内部变为 $v_i-v_{i-1}$，其范数系数至多 $1/(N-i)$，总和至多 1。$s=0$ 时早段为空。最后付 $\|J\|_{\widehat H}\le\sqrt{1+\kappa}$ 和单次端点 $J^*\Delta H A^NJ$ 的 $\kappa$ 即得。

这是对误差结构的替代要求。快速耗散方向可容许固定相对误差；慢方向仍需微小绝对误差，极小 Gram 方向、共同 Perron 根、未知近零模式一概未免。积分界若只给 $\Delta H,\Delta C$ 独立绝对误差，仍可能回到原价。若近似矩证书形式为 $\pm\Delta K\preceq t\widehat Q$ 且 $\pm\Delta H\preceq t\widehat H$，则 $\widehat Q\preceq Q+2t\widehat Q$，可取 $\eta=t/(1-2t)$、$\kappa=t/(1-t)$，需 $t<1/3$。

## L4 · 能否直接积分耗散矩阵

**失败。** 对 $H,C$ 独立积分再相减，会把常数量级的误差放到 $1/N$ 的慢向量上。借用非局部基态变换，直接给出同一律上的正型和一个不能略去的残差。

**回攻。** 假定原始 $T$ 在 Haar 空间有对称非负核，取有界且下界为正的实试探函数 $h$。令 $f=Wz$。同一个 $T$ 和同一个 $f$ 给出

$$
 z^*Kz=
 \frac12\iint T(x,y)h(x)h(y)
 \left|\frac{f(x)}{h(x)}-\frac{f(y)}{h(y)}\right|^2 dxdy
 +\int(1-Th/h)|f|^2dx .
$$

展开平方并交换 $x,y$ 证明。绝对值平方保留复交叉项。应在原始正核上形成二次型后限制到扇区。若所选扭转核带符号，不得假定第一项正。用 $W^*|1-Th/h|W\preceq \eta_0 Q$ 控制可省掉的残差，并以 $\eta_1 Q$ 控制第一项的积分误差，就能付 L3 的 $\eta=\eta_0+\eta_1$，仍须验证铅笔正性。真实 Perron 函数使残差为零，但它通常未知。

**反例。** $T$ 的对角为 $3/4$、非对角为 $1/4$，$h=(1,2)$ 给残差 $\operatorname{diag}(-1/4,1/8)$，符号不定。若真空包含在试探空间，取常数向量，绝对残差的相对费用至少 $3N/16$。不能把好看的正型直接当作 $K$。下一项输入是同源残差和有证书的积分包络。

## L5 · 局部 Rayleigh 上界没有拦住离开后返回的慢模

**失败。** $D$ 的两对角元为 $1/2$，非对角均为 $1/4$。仅观测第一坐标会给出 $1/2$，但实际谱顶为 $3/4$ 且有非零源重叠。L-N 的历史向量做法提示直接量出遗漏项，L-G 提醒保留返回变量。

**回攻。** 零延拓近似物理块并以真实 $Z$ 中心化为 $D$，误差 $e$ 包含 LC1、L3 和一切额外中心化代价。取等距试探嵌入 $V$，实测

$$
R=V^* D V\preceq qI,\qquad
S=V^*D^2V-R^2\preceq s^2I.
$$

$S=((I-VV^*)DV)^*((I-VV^*)DV)$。对 $E$ 沿用 L1，$B_E(EV)-(EV)R=E(BV-VR)$，故 $\|EV\|\le(e+s)/d$。每个有界匹配源都满足

$$
\|E u\|\le\|(I-VV^*)u\|+(e+s)\|u\|/d.
$$

只需让三项遗漏费用在 L1 的量词下任意小。对非正交列 $Y$，$G_Y=Y^*Y>0$，置 $R_Y=Y^*DY$、$J_Y=Y^*D^2Y$，检验 $R_Y\preceq qG_Y$ 和 $J_Y-R_YG_Y^{-1}R_Y\preceq s^2G_Y$。已知零方向先商掉，无法付逆误差时保留失败。例中 $S=1/16$。$D^2$ 必须在未截到 $V$ 的空间做，不能先压缩两次。

**物理反查与可执行交接。** 大盒 Coulomb/自由无质量慢模 $e^{-\tau c/L}\to1$ 会阻止全空间固定 $q$，有质量自由对照 $e^{-\tau\sqrt{m^2+p^2}}\le e^{-\tau m}$。仅由这两个标量模型不推断 Wilson 谱。L1 的稀有原子排除以局部收敛代替全扇区控制。现场先在相同的原始有限格上提交 $H,C$ 的误差包络和 L3 两个双边矩阵序检验，再交同一组源的 $G_Y,R_Y,J_Y$、覆盖误差及其随体积与格距变化的证据。固定物理时长下，若 $s$ 或 $e$ 不降，查大漏项向量的扇区、重数与相位。若 $R$ 逼近 1，优先核验慢模在固定局域场上的权重。不能由单个盒子宣告极限接通。

## 来源边界与回放

- L1 参照 [Yu–Wang–Samworth，定理 1 和定理 2 证明](https://arxiv.org/pdf/1405.0680) 的分离谱带。文中直接给出适用此处的积分证明。L2–3 用 [Abel 分部求和](https://mathworld.wolfram.com/SummationbyParts.html)。L4 参照 [Frank–Seiringer，命题 2.3 和注 2.4](https://arxiv.org/pdf/0803.0503) 的 $p=2$ 等式。L5 使用 L-N 的相继投影证明和 L-G 的观测检验，未借用引力波衰减率。
- 共享检索另核读 [Claude 模引导稿摘要与来源说明](https://hexagonmath.org/2611.00174v1) 的正泛函适用边界（二维 CFT 上界，不能当 Wilson 下界）、[Aletheia 论文](https://arxiv.org/pdf/2602.10177) 第 3、15 页的构造、验证、修订与局限，以及 [YM 社区核验范围](https://github.com/yang-mills-group/YM) 的无限体积及质量隙边界。仅用作方法与范围审查。五张失败票按 L1、L2–3、L4、L5 合为四个回攻单元；L2 嵌套修复不独立计。是否跨组重复以总账为准。
- 本目录运行 `python3 -B ym_limits.py`。输出 `ETD45-LIM: separated projectors, rare tails, 14 pencil pairs, signed trial and omitted return checks passed`。仅为精确有理小矩阵复算。未计算实际 Wilson 矩阵、未作独立外审。

