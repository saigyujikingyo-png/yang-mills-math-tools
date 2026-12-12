# 两份高斯坐标与一张可观测的响应表

本稿为[第 54 轮热熵问题](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/94234b23ef0afc8e517051a7aa1ead2fdede31cb/research/thermal-entropy-2026-12-12)提供一条直接使用原普通 Wilson 圆的三维计数法。适用于任意紧矩阵群，保留磁权、Gauss 平均和全部中心扇区。这里把归一迹内积中的电面系数记为 \(\beta\)，允许各群有不同的换算。空间周期、裸参数、整圆分母和反射源必须对应同一族。

## 有哪些结论

* [SHIFT (2)–(7)](SHIFT.md)　把每个电核拆成两对高斯特征。根据第一份的全部坐标决定第二份的平移。对同一原圆，任意非线性读数 \(h_j\) 都满足
\[
 E\exp\sum_j \left[\sqrt{(1-\theta)\beta}(X_j-Y_j)\cdot h_j(G_j)
                  -\|h_j(G_j)\|^2/2\right]\le1 .
\]
每个 \(G_j=\sqrt{\theta\beta}(X_j+Y_j)+\xi_j\) 只读第 \(j\) 个切口。两同侧核完全保留。可用一整张联合算子范数不超过一的矩阵试验。这里的“电流”指有符号切口读数。
* [COUNT (8)–(12)](COUNT.md)　令 \(Q_s\) 为全表反射矩阵，\(m_\epsilon\) 为 \(Q_d-e^{-gd}Q_0\) 至少为固定 \(\epsilon>0\) 的本征值数。原时间真空归一的短圆热迹满足
\[
 \log Z(t)+1\ge c\,t e^{-gt}\min(m_\epsilon,\lfloor c t/a\rfloor).
\]
固定物理宽度，整表空间支架可变。若 \(m_\epsilon\) 为体积阶，则有三维下端。有效列须能同时归一。逐列分别把微弱读数放大会失去这个结论。
* [NUCLEAR (13)–(16)](NUCLEAR.md)　可用真实有符号交叉代替对未知最优系数的搜索。用原源 \(U_i\) 的完整反射平方归一，把电差乘反射源，再给定同一步高斯片。对该条件矩阵的奇异值之和取期望，沿真实步距作平方和开根，除以 \(M\) 得 \(\mathcal R_s\)。它是一个明确优化类的最优读数。若 \(M\ge R^{b-o(1)}\)，\(t_R\sim C\log R\) 时二阶热熵的同一提取上端为 \(R^{\delta+o(1)}\)，\(b>\delta\)，则每个固定物理 \(s>0\) 有 \(\limsup \mathcal R_s\le e^{-(b-\delta)s/C}\)。任何预先选定的合法表给 \(\mathcal R_s\) 下端。
* [VACUUM (17)–(18)](VACUUM.md)　有别于前三项的普通热圆，这一项先取固定有限空间的时间真空。忠实表示、\(0<\theta<1\) 时，整片的响应为零，当且仅当该过去词在当前片的条件期望为常数。高斯卷积的单射性不能给一致的逆。二元群自环沿细化有任意慢的非恒定方向，而整个定宽控制表仍可失去二阶信号。

**尚缺两项物理输入。** 在指定的弱裸耦合下，尚无原短圆热熵的共同增长上端。由这份电流表推到每个所需相和每个低窗，还要支付真实覆盖，或直接实证另一套满足联合指数矩的稠密代理。有限空间的非零性没有给出这些量。

## 实际 Wilson 数据的读法

沿用[公开的 16 份普通 SU(2) 构型](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/2b672016df9d3f885dc0aa5091b8de0029455426/research/two-cut-gap-2026-12-12/scalar/mixed_paired_cover_probe_data)。\(\beta=2.299188,\ 12^3\times6\)，8 链各取两份。每片选 \(x,z\) 均为偶数处的 \(432\) 张 \(xz\) 面。把后一片按原时间链接平移到前一片框架。各面沿同一方向的四个四元数记为 \(A_e,B_e\)。反向边取共轭。源 \(U=(\operatorname{Re}\prod A_e-\operatorname{Re}\prod B_e)/2\)。

令 \(r(g)=g e^{(1-|g|^2/9)/2}/3\)，其模至多一。每张面依次将 \(D_e=\sqrt{(1-\theta)\beta}(A_e-B_e)\) 放在第 \(e\) 个位置，其余位置取 \(r(G_f)\)，四次按原循环乘积取实部，求和除二。每个分量在边上的控制范数至多 \(1/2\)，四边合起来至多一。各面不共边，故同一切口的整表满足 (6)。没有把六个时间起点同时当成六倍独立表。

每个 \(G_f\) 的条件均值为 \(\mu_f=\sqrt{\theta\beta}(A_f+B_f)\)，各边独立。积去噪声只要逐项换成
\[
 E\,r(G_f)=e^{1/2-|\mu_f|^2/20}\,\frac{3^5}{10^3}\mu_f .
\]
这就是脚本中的 \(V\)。在每个原场上复核交换变号和共同框架不变。截面反射把有向第 \(j\) 步送到反向第 \(-1-j\) 步，因此 \(Q_d(U,V)=-E[U_{-1}V_d]\)，交叉两次序取实对称平均。原普通等步平方另列。

例如 \(\theta=1/2\) 时 \(E V^2=0.00615152\)，而 \(Q_0(V)=0.00263232\)。\(Q_1(V),Q_2(V)\) 分别为 \((111.55\pm43.02)10^{-6}, (22.64\pm35.87)10^{-6}\)。\(Q_0(U)=0.02167231\)，对称交叉为 \(0.00755081\)。用样本均值算出的平方相关约 \(0.99941\)，提示两把词在这一几何上接近共线。未给最弱方向的置信下端。括号为整链间一标准误，未作多重选择，也没有统一风险事件。这里只检查符号、几何和真实交叉，未新采样。

## 复算

从压缩包根运行。Python 3 和 NumPy 即可。第一项数值程序离线。第二项可从固定提交仅在内存中读取原始构型。若已存原档，把末行换成 `python3 -I -B fields.py --fields /path/to/mixed_paired_cover_probe_data`。

~~~sh
sha256sum -c SHA256SUMS
cd math_tools/handoffs/2026-12-12/gaussian-currents
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -I -B check.py
python3 -I -B fields.py --published
~~~

[check.py](check.py) 和 [RESULTS](RESULTS.txt) 在二元群及非交换四元数群两自环图保留轨道和交换子磁项，核对 216 次闭圆及 288 个正 Gram 块。三种 \(\theta\) 的非恒定方向分别读到 3/3、27/27。另有 192 个解析导数对照、81 项后验、27 组矩形极分解及 3984 项有理对数凸比较。热圆的一个方向可以因另一弧缩短而增长，两个反向例子留在程序中。[fields.py](fields.py) 和 [FIELDS](FIELDS.txt) 给 207360 个原场位置与参数的检查。高斯求积、矩阵计算和旧场用浮点。以上不构成解析证明的形式化核验。

## 本轮研究索引

| 主题 | 与本稿关系 |
|---|---|
| [两端预测与寄存器](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/af18cdde175647541ebc8c4ebacf5e808d2e5ec9/research/entropy-innovation-2026-12-12) | COUNT 所需的两片熵估计，使用[强次可加性](https://doi.org/10.1063/1.1666274) |
| [弱标记与后验](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/642680d13d0bc729c83a87b7f053ac72b79fdbed/research/entropy-posteriors-2026-12-12) | 解释逐点二矩为什么不足以控制整表 |
| [时间差倾斜](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/ed01b0baa4f0f59ee65014c831713ccef650ee56/research/temporal-tilt-2026-12-12) | 真实端片的归一和补弧 |
| [紧群热熵上端](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/f006d4cbb377687b24a34f70720548eb6d775ec7/research/entropy-forces-2026-12-12) | 给同一热熵的两片、四片条件力读法。小耦合时可核出真正上端 |
| [斜圆与行预测](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/78a024579fa3b490e34614b43f10fb0a7a569e7f/research/diagonal-entropy-2026-12-12) | 使用有限 Wilson 圆的斜切几何 |
| [整行动量](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/d72a5580ae3df872cf0bd5697596c55e3fa62c4c/research/row-momentum-2026-12-12) | 沿用原低窗代理可达 \(\delta<2\)，无须本稿额外的电流覆盖 |
| [单端停用](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/040e7bc43ccec8fab89b14dc3cb10e3587952372/research/stopped-tilt-2026-12-12) | 另一条允许 \(\delta<3\) 的充分路线，需另证停用费和逼近 |

[第 52 轮的双端预测](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/2b672016df9d3f885dc0aa5091b8de0029455426/research/two-cut-gap-2026-12-12/math_tools/handoffs/2026-12-12/two-cut-gap/SOURCE.md)使用相同的电面高斯积分背景。本稿的平移在保留第一份高斯观测的同时作用于第二份变量。有关高斯支配与反射正性的背景可参阅 [Bauerschmidt 课程讲义](https://cims.nyu.edu/~bauerschmidt/teaching/lm2022/notes.pdf#page=55)。这些参考不提供本稿所缺的连续极限估计。
