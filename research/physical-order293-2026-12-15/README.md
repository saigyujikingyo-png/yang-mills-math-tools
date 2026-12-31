# 第 293 轮　同一批原键换个次序，能把颜色转多远

2026-12-30。沿原四维各向同性基本表示 \(SU(2)\) Wilson 测度，正面一次、基本实半迹、边上概率 Haar。见 [卡片](math_tools/handoffs/2026-12-15/physical-order293/card.json)。本轮处理 P2 的一项试探代价。它也限制 P1 里能从预存绕行路中选出的颜色测试。没有把这种选路变成热谱上的公共标签。

## 三个不同的实验

固定纵向时位、三路横距 \(h,h'\)，令 \(A=X_1 X_2^{-1}\)，\(B=X_3 X_2^{-1}\)。两条路分别是 \(ABX_2\) 和 \(BAX_2\)。原键、方向、使用次数全部相同。两路之差除以二后的模平方由 \(|\Im A\times\Im B|^2\) 给出，见 [S1](math_tools/handoffs/2026-12-15/physical-order293/Single.md)。令 \(C\) 为这两个小环的格林协方差，\(d_*=\sqrt{\det C}\)。各页式号在本页内编号。

|做法|在相应限序下的判据|输入和限制|
|---|---|---|
|两张确定号序，在 \(d\) 步上相异，给全部非私键|最坏相对和乐密度的热时为 \(d/(9\beta^2)\)，一致趋 Haar 须且只须 \(d/\beta^2\to\infty\)|[TW1–11](math_tools/handoffs/2026-12-15/physical-order293/TwoWords.md)，取等使用全单位的细条件边界。平均边界后不自动取等|
|给同一份完整场，逐位再公平抽签|相对中点路各固定自旋的热时为 \(kd_*^2/\beta^2\)。有限码本另付离散原子费|[VO1–8](math_tools/handoffs/2026-12-15/physical-order293/Visible.md)、[CB1–6](math_tools/handoffs/2026-12-15/physical-order293/Code.md)。前者给弱读数，后者给三球读数热平滑后的平方距离|
|事前预存码本，看完原场再挑符号|\(k/\beta\to c>0\) 时，全体可达半径 \(\min(\pi,cd_*)\)。预存表每步率 \(R\) 时，最优半径 \(\min(\pi,cd_* q_R)\)|[AS1–5](math_tools/handoffs/2026-12-15/physical-order293/Steer.md)、[IF1–6](math_tools/handoffs/2026-12-15/physical-order293/Information.md)、[OP1–6](math_tools/handoffs/2026-12-15/physical-order293/Optimal.md)。\(q_R\) 用真实行列式过程的块互信息反演。不能免费另挑活动段|

第二行的固定自旋热时按超出无穷小误差的有界时间窗陈述。第三行的预存表可用于任意方向的目标，输出最终仍是一条真实原路。对数表长 \(o(k)\) 时整表在中点附近收缩。若改成均匀随机预存，则率可由一维积分计算。两种最优性所对应的约束不同。

### 从原场到可计算的有限盒

* [第 291 轮 D1](math_tools/handoffs/2026-12-15/physical-regulator291/Log.md) 用于一个小段的联合有界矩逼近。[Joint A6 和第 8 节](math_tools/handoffs/2026-12-15/physical-tube288/Joint.md) 用于保留相邻组横键后的边界回归。OP5 以每步 \(O(1/l)\) 的平均误差保留一组 \(l\) 步内的相关。OP4 另给互信息率的 \(384\sum r\|C_r\|_{\rm HS}^2/l\) 有限组误差。两项都须在真实测度下按文中顺序使用。
* [边界与反例](math_tools/handoffs/2026-12-15/physical-order293/Boundary.md) 核零分母、弱导数、允许看场重选整段的漏洞及一个可直接复验的随机码率值。用独立均匀球面旋转代替原伴随前缀，或直接给每步重新抽一张原场，会改变题设。
* [主比较](math_tools/handoffs/2026-12-15/physical-order293/Holonomy.md)、[三槽次序](math_tools/handoffs/2026-12-15/physical-order293/Order.md)、[闭迹](math_tools/handoffs/2026-12-15/physical-order293/Invariant.md)、[独核](math_tools/handoffs/2026-12-15/physical-order293/Review.md) 比较同场与独立两路的矩阵。条件重抽的三槽组合系数 \(192\) 与原场两种次序的 \(6\det C\) 属于不同实验。
* 长管和横截面见 [Long](math_tools/handoffs/2026-12-15/physical-order293/Long.md)、[CrossSection](math_tools/handoffs/2026-12-15/physical-order293/CrossSection.md)、[Many](math_tools/handoffs/2026-12-15/physical-order293/Many.md)、[Shared](math_tools/handoffs/2026-12-15/physical-order293/Shared.md)、[Stair](math_tools/handoffs/2026-12-15/physical-order293/Stair.md)。真运输与条件重抽见 [Transport](math_tools/handoffs/2026-12-15/physical-order293/Transport.md)、[Aligned](math_tools/handoffs/2026-12-15/physical-order293/Aligned.md)、[Angular](math_tools/handoffs/2026-12-15/physical-order293/Angular.md)、[Fixed](math_tools/handoffs/2026-12-15/physical-order293/Fixed.md)。正核与尺度表见 [Positive](math_tools/handoffs/2026-12-15/physical-order293/Positive.md)、[Shell](math_tools/handoffs/2026-12-15/physical-order293/Shell.md)、[Flow](math_tools/handoffs/2026-12-15/physical-order293/Flow.md)、[Nested](math_tools/handoffs/2026-12-15/physical-order293/Nested.md)、[Controls](math_tools/handoffs/2026-12-15/physical-order293/Controls.md)。

## 复算与反查

本目录运行

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B check.py --lean
~~~

[入口](math_tools/handoffs/2026-12-15/physical-order293/check.py) 以隔离模式依次运行 [原线](math_tools/handoffs/2026-12-15/physical-order293/first.py)、[独算](math_tools/handoffs/2026-12-15/physical-order293/independent.py)、[有理阈值](math_tools/handoffs/2026-12-15/physical-order293/check_rate.py)、[换序](math_tools/handoffs/2026-12-15/physical-order293/steer.py)、[分组与通道](math_tools/handoffs/2026-12-15/physical-order293/channel.py)、[两词谱与码表](math_tools/handoffs/2026-12-15/physical-order293/spin.py)。需 NumPy，Lean 部分用项目原有的 4.32.0 与 Mathlib 库搜索路径，详见 [复算说明](math_tools/handoffs/2026-12-15/physical-order293/Reproduce.md)。[55 条 Lean 声明](math_tools/handoffs/2026-12-15/physical-order293/Audit.lean) 只审计标量和有限和，未形式化 Wilson 原场、无限格回归与编码定理。

四种纵向拼接枚举 159936 张面，包含满周接头与余步。有限自旋矩核用中心权 \((1+\Re U)^p\)，2295 项有理比较及 216 组张量积检验。另有 10784 个距离码、49128 条有序路、80 个离散信源及 21 张高斯分块表。离散和连续对照只验公式，未开生产链。外部读物跟踪到 [OpenAI 12 月 25 日稿件批次](https://github.com/openai/math/commit/0364b3e06d1c3b91010358658966a9ae79491f15)；本轮所用变分、角动量与有限盒推导独立给出。

## 仍未跨过的三项对照

1. 紧致 \(U(1)\) 和三色 Maxwell 的真正交换传输逐场相同，\(G_\sigma\) 与顺序无关。为三个自由颜色另装叉乘可以仿造高斯局部统计，不能推出红外遗忘。纵模 \(2\pi/x\) 在方盒 \(x=Y\) 乘 \(Y\) 为 \(2\pi\)，固定 \(Y\) 后 \(x\to\infty\) 则为零。本文不交换这两个极限。
2. 两私键条件独立和六钉强度用纯 Wilson 单面权。带伴随物质的 Banks–Zaks 与热边界 \(\mathcal N=4\) 无此给定的条件核。非交换叉乘本身不能区分它们的共形红外行为。
3. 对固定 \(Z_c=1/T_c\) 的三维 Ising 型解禁闭临界，局部可达性不约束中心奇长程读数。按通常对数裸斜率，\(k=O(\beta^2)\) 时实际物理长度趋零。未得 \(Y e_*\ge32\)、\(X_nJ_n=O(1)\)、\(b_n\to0\)，也未排除同史零动量近零堆积或给出指定相正隙。
