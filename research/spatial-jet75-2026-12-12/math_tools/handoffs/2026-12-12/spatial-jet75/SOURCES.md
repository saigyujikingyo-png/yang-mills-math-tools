# 来源、记号和可推翻点

沿用 [第 74 轮固定版](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/b6c1d8a4a5cdf3a9887c4963a9e765823b1ee505/research/spatial-match74-2026-12-12) 的同一真空归一和表示比较。上游井计数及逐阶余项分别来自 [第 71 轮](../spatial-well71/SPECTRUM.md) 和 [第 72 轮](../spatial-shape72/REDUCE.md)。同一来源扫描记录可参照 [第 74 轮](../spatial-match74/SOURCES.md)。

[中心商构造](TOPOLOGY.md) 所用紧群 Peter–Weyl 完备性可查 [P. Etingof，Lie Groups and Lie Algebras，Theorem 35.9](https://math.mit.edu/~etingof/lnlg.pdf#page=161)。[秩一项](RANKONE.md) 的不可约权表也可直接取二元齐次多项式的 \(SL_2\) 作用。这里使用的中心商选择、极值阶次和逐支谱差由本轮推导。其他出处见 [方向与单边对照](../small-coulomb75/SOURCES.md) 和 [整簇及收缩](../small-shape75/README.md)。

## 审查顺序

1. 归一实迹先除二次型倍数 \(m\)。同一参考度量下的 \(b=\beta m\) 才能横比。电 Haar 的标量项在各自格隙内相消。若直接作两个真空的自由能差，常数项须重新保留。
2. [主式 (2)](RESPONSE.md) 中的慢电位移和非零横向动量都贡献方差，尤其 \(1-s_i\) 的常模不能漏掉。[角色检验](../small-coulomb75/BESSEL.md) 的两份动作是 \(\chi_E,\chi_O\)，与 [PARITY](PARITY.md) 的两份动作不同。四次差方向和倍数须跟随原定义。
3. 给定矩形，先压缩再求本征值。只有已证为标量或有严格型序，才把同一式直接用于有序格隙。重根处分支可交换，禁止除一个未获正下端的能量差。
4. [RANKONE](RANKONE.md) 的整数级数由交替二项式给出。重数重建必须同时检查正负权。负频的符号用奇偶性计算，避免把负次幂转换成浮点数。本轮的最小维数只限制 \(SU(2)\) 一侧，另一侧受自旋截止，未优化两者维数之和。
5. 匹配任意给定的有限阶与配出一份完全相同的忠实作用是两种量词。若同一个解析面价在公共覆盖群上处处相同，其零点确定核，因此无法有两个不同忠实中心商。局域慢谱的配准也不控制非平凡中心特征与平凡真空之间的分裂。
