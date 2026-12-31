# 第 300 轮　驻留段、折线墙及同一批样本上的慢谱检验

2026-12-30。接 [#299](math_tools/handoffs/2026-12-15/physical-collar299/README.md)。沿 [A277.1–15](math_tools/handoffs/2026-12-15/physical-peakrelay277/README.md)、[SR1](math_tools/handoffs/2026-12-15/physical-relay290/Clockwork.md) 的四维各向同性基本表示 \(SU(2)\) Wilson 原史、指定相、普通全尾 S1 及反证计数。固定相容物理前缀、格距分母、正缝和全部菜单，原外盒内先细化，沿同一提取扩外盒，再升立方峰列，最后才增加固定的比较份数。保留原时间键、全重数、共同四体积减法、整步正传递及真实换轴。

## 本轮在哪一步限缩逃逸

立方的空间边长为单位，\(M\ge4\) 为固定二幂，\(L=\log X,\ b=L^2\)。普通长圆律为 \(\mu\)。用 SR1 的两片换圆对照 \(R\) 和同一中片两小区交换 \(S\)。记 \(\omega\) 为该处单片共同质量，定义
\[
 \Delta=(1+\omega)/2-E_\mu\min(1,(R+S)/L).
\]
若此左差沿任一子列有正下端 \(\Delta_0\)，下列结论须在该子列同时成立。它们是反设下的必要条件。

1. 用 [SO4](math_tools/handoffs/2026-12-15/physical-slice300/Free.md) 的完整私墙。二向的一份 \(M^2 s_2/b\) 系数为 4，三向再付 \((16/3)M^3s_3/b\)。这里的 \(s_j\) 是给实际旧墙后，按真律另抽一份并用交换交叉与原信息密度较小者的正截断均值。四份错位的第一组可选最贵者。用短壁时新增资料需另计，故保留 [O1](math_tools/handoffs/2026-12-15/physical-slice300/Ordered.md) 和 SI13 的相应系数。
2. 消去色表后可在**实得首样本**上选整份预列布局、任意既定条带和位置内的最小费用。[SO10–14](math_tools/handoffs/2026-12-15/physical-slice300/Slots.md)、[独核](math_tools/handoffs/2026-12-15/physical-slice300/Independent.md) 和 [V1–5](math_tools/handoffs/2026-12-15/physical-slice300/Valley.md) 给全部直墙同时成立的版本。\(Mm\) 个相位与 \(m\) 个宽度中至少 \(m(m+1)/2\) 条带必须过线。此计数可以取等。[Mesh](math_tools/handoffs/2026-12-15/physical-slice300/Mesh.md) 说明超出 \(r\le w/3\) 后最大间隙条件如何变化。
3. 令 \(0<\tau<\Delta_0/2,\ p_0=(\Delta_0-2\tau)/(4(1-\tau))\)。取 \(D=1/(64M)\)。在**事先固定**的 \(8D\times4D\) 位置窗内任选有限相容表。宽度可为 \([9D,11D]\) 内任意值，两端到中央的距离可为 \((0,D]\) 内任意值。各试验只给两段短侧壁。[V9](math_tools/handoffs/2026-12-15/physical-slice300/Valley.md) 证明原场上以至少 \(p_0/(32M^2)-o(1)\) 的概率，表内所有矩形的同场交换分均大于 \(b\tau/(32M^2)\)。这由一张折线墙同时容纳各接点实现，不要求各试验独立。
4. [SW1–8](math_tools/handoffs/2026-12-15/physical-slice300/Window.md) 在同一事件上收入各试验的实得前缀费用。任一预定权重的负半阶幂平均都有正概率正下端。可用给原前缀后的整色热浴在 \((1-a,1]\) 硬窗中的单边谱质量支付，格距 \(d\) 时 \(a=O((\log d)^2/d^2)\) 需要 \(\log(1+\beta)=O(\log d)\)。可先用有限矩阵广义逆。这条检验既保留当前边的实得值，也保留菜单间的同场关系。

因此，只需在同一子列找到一套允许表及预定权，使 SW8 左端依普通概率趋零，就能排除相应的 \(\Delta_0>0\) 分支。没有得到该上端。即使排除这支，\(\Delta_0\le0\) 时仍需控制原 \(R,S\)。三向用不同的几何模板，[V6–8](math_tools/handoffs/2026-12-15/physical-slice300/Valley.md) 中纯三向下端另要求二向均费小。

## 证明与复算

* [原段落](math_tools/handoffs/2026-12-15/physical-slice300/Slices.md)、[SI1–7](math_tools/handoffs/2026-12-15/physical-slice300/Layers.md) 给有限码本中每条驻留段的联合截断。仅给平均互信息预算时只取 Jensen 版。[同段多个时距](math_tools/handoffs/2026-12-15/physical-slice300/Weakest.md) 可用同一段最弱的一对。
* [SI8–13](math_tools/handoffs/2026-12-15/physical-slice300/Geometry.md)、[SI14–22](math_tools/handoffs/2026-12-15/physical-slice300/Tests.md) 保留真实交线与原开核分母。[边界核查](math_tools/handoffs/2026-12-15/physical-slice300/Review.md) 和 [SO 复核](math_tools/handoffs/2026-12-15/physical-slice300/Independent.md) 分开标出有额外资料的收费与限序。本轮前半的 \(16/3\) 是中间系数，完整二向最终按 SO4。
* 在本目录运行 `OPENBLAS_NUM_THREADS=1 python3 -B check.py --lean`。八个入口同时包含有理链式、有限组合枚举、浮点正表和有限自伴算子校验。`valley.py` 核查 6,291,456 个基本面投影和 2,048 处局部分隔。`window.py` 核 17,280 个下尾事件、2,046 个条件事件、864 组硬窗比较和 1,640 个奇异例。`Audit.lean` 以 Lean 4.32.0 核 52 条标量，逐条审计公理。几何、实条件律、极限和物理前件仍由正文承担。
* 源表筛查沿 [#299](math_tools/handoffs/2026-12-15/physical-collar299/README.md) 的原项目和公开数学目录。本页没有从外部新稿引入物理假设。未增生产场链。

**边界。** 完整热浴的步数是辅助时间。抗磁探针、慢谱或位置信息单独均不能排除紧致 \(U(1)\) 或三色 Maxwell。后者纵模 \(2\pi/x\) 在 \(x=Y\) 有 \(YE=2\pi\)，固定 \(Y\) 后 \(x\to\infty\) 则趋零。Banks–Zaks 和热边界 \(\mathcal N=4\) 的共形候选没有本稿所需的纯 Wilson 反向估计，有限厚度 \(Z_c=1/T_c\) 的 3D Ising 临界也未排除。没有求得有限纵长门槛 32、低温费用上端或各指定相正隙。三座冻结底库保持只读。

## 第二次交叉核查

[交替接点](math_tools/handoffs/2026-12-15/physical-slice300/Contacts.md) 让每根带的两个端点落在同一半段，邻带再换半段。仍用 V9 的位置窗和全部菜单，可将该处门槛换为 \(\tau/(15M^2)\)，概率下端换为 \(2p_0/(15M^2)\)。[分位数](math_tools/handoffs/2026-12-15/physical-slice300/Quantile.md) 保留 SW1 的已用预算，在至少一半条件质量上把 SW8 的 \(cp/16\) 改成 \(cp/8\)，另给有熵损失的调和平均版。两界可合用。

[独立圆链](math_tools/handoffs/2026-12-15/physical-slice300/Log.md) 给出硬窗的尺度障碍。单边真条件热浴、单边峰值与有限传播三项即使同时具备，也可以在逐边窄窗内完全没有谱质量而整墙交换过线。不能据此把 Wilson 专属的改进排除。`contact.py` 另核 134,856 个二进中心、1,998 组停止式、80 组分位数和 18 组正链参数。
