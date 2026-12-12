# 第 56 轮　规范中性截断里有多少真实热态

先固定格距。这一轮分辨了三个计数对象。用 \(\beta\) 表示裸耦合，\(V=L^3\) 表示空间格点数，\(g\) 为群的实维数。对正维紧连通半单群、任意固定忠实酉表示，以下三个结论可以在**同一**中性、指定空间等型的有限矩阵上使用。真空归一沿用未截断的原转移。

| 对象 | 可证的界 | 仍需保留的条件 |
|---|---|---|
| 全部保留空间 | 对数维数为 \(g V\log\beta+O_G(V)\) | 大 \(\beta\)，立方空间偶周期至少四，含所有局部 Gauss 约束 |
| 真实格点能量不超过 \(E\) 的态 | 对数个数渐近于 \((4/3^{3/4})(g\pi^2/45)^{1/4}V^{1/4}E^{3/4}\) | \(E/V\to0\)，但远大于 \(\epsilon=(1+\beta)^{-1/4}\log(2+\beta)^{5/4}\)，另有[最小空间长度](math_tools/handoffs/2026-12-12/neutral-growth/MICROCANONICAL.md) |
| 任意固定物理能量窗 | 在十月先细化顺序下，对数个数为 \(o(V)\) | 还允许许多低能态。判断正质量隙需要比 \(o(V)\) 更小的余量，或控制这些态与局域词的重叠 |

这里对空窗可把个数加一后取对数。在有渐近主项的第二行，加一不改变结果。指定空间类型可以是零动量的立方剪切双重态。结论也保留真实原转移的热计数，不依赖将连续理论近似为自由场的假设。

**另有强耦合下端。** [短圆推导](math_tools/handoffs/2026-12-12/pressure55/README.md)对基本表示 \(SU(2)\)、\(0\le\beta\le0.63\)、立方空间 \(L\ge64\) 给出 \(a\Delta_{L,\beta}>0.14\)。一般连通半单群的充分范围包括 \(0\le\beta\le0.233\)。这里的间隙是原周期空间转移的谱隙，对体积一致。十月细化族最终离开这个耦合范围。

## 推导顺序

1. [具体的两盒整数](math_tools/handoffs/2026-12-12/neutral-growth/RANK.md)把奇标签的局部交织重数和整表的自由轨道合成。在 \(\beta=2.299188,2.510363\)，只用前两个非平凡标签，四格与六格的指定 \(E_g\) 等型已经分别超过 \(2^{301},2^{1043}\) 维。截断的完整中性块分别超过 \(2^{311},2^{1054}\) 维。它们是确定性的维数下端。
2. [Wilson 单边的上下界](math_tools/handoffs/2026-12-12/neutral-growth/CASIMIR.md)以不可约表示的张量转移直接处理原电面。若 \(r^2\) 为 Casimir 值，主指数的尺度是 \(r\log(1+r/\beta)\)。双向估计都没有额外的 \(\beta\) 幂损失。
3. [截断与维数](math_tools/handoffs/2026-12-12/neutral-growth/TILT.md)在两档电耦合间作比较。单片总荷取 \(\sum_e\min(r_e^2/\beta,r_e)\le C_*3V\)。遗漏方向造成的原单切口热迹比例至多 \(e^{-3V}\)。用六价字符积分、中心平均与边标号的自由轨道，同时给上、下计数。
4. [十二边标记](math_tools/handoffs/2026-12-12/neutral-growth/MARKER.md)把全原热迹传到任一中性空间类型。改动十二根边的动能，只用二十四个电面支付局部截断误差。对任何偶数 \(n\ge4\)，损失的对数至多 \(C_G n\log(2+\beta V)\)。
5. [保持时间圈的分块](math_tools/handoffs/2026-12-12/charge-pressure56/BLOCKS.md)给[原压力](math_tools/handoffs/2026-12-12/charge-pressure56/README.md)的双向估计。[能量段计数](math_tools/handoffs/2026-12-12/neutral-growth/MICROCANONICAL.md)由两个邻近时间的指数倾斜推出，解释为何不能代入固定物理低能窗。

## 复算

发行包解压后，在解压目录运行

    python3 -B replay-all.py

三个独立目录各有标准库核验。说明见[本轮对照](math_tools/handoffs/2026-12-12/neutral-growth/SOURCES.md)、[强耦合来源](math_tools/handoffs/2026-12-12/pressure55/SOURCES.md)和[分块来源](math_tools/handoffs/2026-12-12/charge-pressure56/SOURCES.md)。这些有限复核没有形式化所有连续积分估计。没有新增蒙特卡洛样本，也未采用先前撤下的开发档。

下一项可直接证伪的目标，是把目前固定物理时距上的 \(V\epsilon^{3/4}\) 余量替换为随物理盒边 \(R\) 次线性增长的量。若在 \(t_R=C\log R\) 时原归一热迹的对数至多为 \(R^{\delta+o(1)}\)，\(\delta<1\)，则由[第 54 轮](math_tools/handoffs/2026-12-12/thermal-entropy/ENTROPY.md)得到各支撑相的下界 \(3(1-\delta)/C\)。本轮未取得这个红外估计。
