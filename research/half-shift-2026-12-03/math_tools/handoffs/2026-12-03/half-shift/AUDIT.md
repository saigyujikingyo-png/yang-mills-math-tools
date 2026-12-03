# 第 24 轮审查记录

[原固定版](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/7f15b9f0f299df3a0e2f3cafd689f363e4071ddc/research/quarter-plane-2026-12-03/math_tools/handoffs/2026-12-03/quarter-plane/README.md) 的 ZIP 散列为 `520ef18253471a02e80483955ae36f64b5cb6c0d515f5391caafac74338bbadc`，167 个对象已逐个和共享工作树比较，并从独立解包目录重放。两套冻结角表、6 组径向卷积、20 组角积分、三份工作稿及 16 条 Lean 标量通过。以下是分析复核，未对完整连续理论作形式验证。

## 1　两个原反射面

X 为闭负 x 半盒，Y 为两张时间墙。A 只含 Y 上完全落在 X 的链接。给 x 的两张界面必须包含时间键和全部其他切向链接，界面法向跨边归所在臂。于是 A 既可从 Y 读取，也属于空间负侧及其边界。对 G 在 t,x 都严格为正的情形，先用 \(P_AP_Y=P_A\)，再分别用 t 的反射范数和 x 的反射范数估计两项。这里没有 \(P_{X\text{墙}}P_Y=P_YP_{X\text{墙}}\) 的假设。反射空间切口和源心对齐，平移时对跖边界一起移动。收缩涂抹前要求每个反射配对分离，Gram 在同一混合、同一相对标签及归一下匹配。任一表达到给定相对精度还须付其最小正本征值。

\(2\operatorname{Re}\langle g,O\rangle-\|g\|^2=\|P_AF\|^2-\|g-P_AF\|^2\) 只用 g 的可测性与塔性质。若 g 只读一张墙的半侧，它仍是合法试词，不能反向声称两墙联合下端一定能用它实现。若允许把两半盒合读，g 可取完整 F，原上端便无意义。单臂平方不是 D。

## 2　RADIAL 和 DENSE

在 [RADIAL](../quarter-plane/RADIAL.md)，横向方位固定后 \(p_z^2=(M^2-s)\cos^2\varphi\)。单一 33 分量的平方权是非负幂的和，故 \(W_s(M)\) 在阈值含跳跃地非减。对快度 Fourier 能量的非负积分可用 Tonelli 作 Stieltjes 分层，交乘则先由 Cauchy 保证绝对可积。重分层质量是积分下限，不能当成新的最轻粒子。复系数只改变径向波。三维径向奇延拓时，\(r<t\) 的负段恰抵消正段从零到 \(t-r\) 的积分，外积分扩整线付 \(1/2\)。因此自相关为 \((t/\sinh t)E\operatorname{sinc}(\lambda t)\)，其中首因子对应 \((\pi/4)\operatorname{sech}^2(\pi\omega/2)\)。质量零半径改用对数坐标即可。按 \(z=\tanh(\pi|\omega|/2)\) 计，基准为均匀分布，\(b=16/25\) 的积分确为 \(0.10386364\ldots\)。混表不具有同样单调性。带干涉的 \(1-n_z^2\) 给 \(C\not\preceq A\)，须另用 [MIXED](../quarter-plane/MIXED.md)。

在 [DENSE](../quarter-plane/DENSE.md)，对 \(C(T,X)\) 的平面径向方程乘 i 得
\(\int(iXE-Tp)e^{-TE+iXp}d\mu=0\)。保持紧支架的正分离缓冲，使 \(T\mapsto T_0+i\xi\) 的解析延拓与一阶分布微分合法。两变量 Fourier 唯一性消去加权分布，局部去权后得到快度平移不变。非零锥射线上的不变律为 \(c\,dE/E\)，与原点局部有限性不容，故 c=0。时间差或横向差仍要另行处理真空原子。实平面零角词的两反射相差半周旋转，可先按反射号拆开，不能直接把复共轭又用一次。

核 \(G(s+t)\) 的 K 项秩一表示在半轴 Lebesgue 空间有效。左乘使对角非负的相位仍为有界算子。迹是 \(\int |G(2s)|ds\)，Hilbert–Schmidt 平方为 \(\int v|G(v)|^2dv\)。再用 \(\sqrt{v(v+2M)}\ge v\) 得 \(\|f\|_1^2\le8K\|f\|_2^2\)。[原式 (15)](../quarter-plane/DENSE.md) 的 \(1/(42K^2)\) 成立。若先取反射定号再构造 x 奇目标，偶号取 x 导，奇号直接用原词，则每个纯奇表在有限格就有 \(1/2\) 的新增份额。对一般未拆开的整表不能把该数直接替换原式。

## 3　位移后的联合范数

[EVEN](EVEN.md) 与 [ANGLE](ANGLE.md) 使用同时期主控 boost-prefix/PROJECT 和 PHASE 的时间对称及快度缩放方法。这里所需证明完整给出，不需要下载同期草稿。在同一平移循环空间合并重数后，取 \(W=1+e^{-\pi\omega}\)。若 h 在带权 \(L^2(Wd\omega d\nu)\) 中正交于所有正象限的实布局，固定可数稠密半径，积分 \(\int W\bar h e^{z\omega}\phi_r\) 在允许开角条带解析。由实角全零及任一内竖线 Fourier 唯一性，得到 \(\int\bar h\phi_r\,d\nu=0\) 对几乎处处的 \(\omega\) 同时成立。故 \(Wh\,1_{|\omega|\le R}\) 在普通空间正交于所有这些角表。先取可数半径的共同满测集，后用布局连续性。

普通空间再反变换到 \(M,u\)。正交性给 \(\int \bar k e^{-tE+ixp}d\mu=0\) 于开正象限。用谱锥和正缓冲先延拓 x，再延拓 t。取一条竖线后，有限复测度 \(\bar k e^{-t_0E}d\mu\) 的联合 Fourier 变换为零。坐标 \((M,u)\leftrightarrow(E,p)\) 单射，故 k 为零。令 R 增大即得联合稠密。若有真空常值，附加一个独立原点维度，竖线唯一性同样包含这颗原子，目标为零时该分量也要逼到零。不能将此论证用作所有重数空间的稠密性。

对同一成套试词，只需先按所需精度选定有限布局，再传两个分离 Gram。无限多角不进入某个固定格。真实两片（可能非线性）预测算子只出现在有限格不等式左侧。混合谱下端 m 给指定相 \(\Delta_\xi\ge m/2\) 仍依赖 [相内支撑及 Ward 接口](../quarter-plane/GAP.md)。未用求导后的平移相位代换时间反射标签。

## 4　原文和工具跟踪

2026 年 12 月 3 日的 `python3 -B math_tools/tool.py feeds` 仍给 11 路来源的共同摘要 `2ae20b349b1bd4c8c0f7f8e4a836d9c0d113ab916c050684265a2a155b05ebbd`，含 GitHub、arXiv、INSPIRE、OpenAI、Anthropic 和 DeepMind 公开资料。与第 22–23 轮相同，沿用 48 小时缓存。没有新公司模型条目需要替代原动力学输入。

* [Brunetti、Guido、Longo 的局域化](https://arxiv.org/abs/math-ph/0203021) 可对照 boost 和几何反射的关系。该文的表示理论前提没有移给 Wilson 后验。最小独立核验是 [FREE](FREE.md) 的半线卷积因子和两频正交投影。
* [双曲空间球函数](https://arxiv.org/pdf/2502.20739#page=5) 提供径向谱的比较背景。本文用带权算术几何平均及真实方位角密度直接推 [EVEN (2)](EVEN.md)，不使用该文的极大算子结论。可对照 n=0 的 \(t/\sinh t\) 和 n=10 的有理系数。
* 同期工具侧 window-cut 已使用第八阶的偶性和 \(\cosh^9u\) 加权 Cauchy。本轮改用整个 boost 自相关和非负逆变换核。未将两条上端相加。
