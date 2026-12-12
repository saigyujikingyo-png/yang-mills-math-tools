# 本轮使用的外部证据与可否证项

12 月 12 日依共同计划又运行公开源跟踪，结果与本日[第 52 轮](../sources52/README.md)使用的源清单逐字节相同。沿用其对 GitHub 上 OpenAI、Anthropic、DeepMind、格点代码、工作组索引、arXiv 与 INSPIRE 的筛查。以下列出本轮实际进入证明的步骤。没有把内部模型能力、研究者的事后叙述或数值筛查当作质量间隙的前提。

| 原件 | 此处所用的命题与原范围 | 本轮改动和最小核查 |
|---|---|---|
| [十月公开源码](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464)及[具体位置与量词](../uv53/README.md) | 分离处的真词反射 Gram、有界局部代理、正谱及各支撑相的连续性 | 只在固定有限表及两时距取原极限，再用有限圆对数凸性。check.py 的初、末两对片刻意取不同间距 |
| [Turturean 的原文第 6 节](https://arxiv.org/html/2611.09773v1#S6) 与[独立复述](https://arxiv.org/html/2611.11626v1) | 布尔情形的分数证书，以 Chebyshev 控最大负荷，再用 Markov 端点估计 | 对冲突的非布尔赋值改成整组概率插值。测试每个单位向量是否逐坐标恢复目标，任意相关环境下只用逐坐标上端 |
| [高斯旋转与浓缩](https://www.math.uh.edu/~bgb/Courses/HDMG/HDMG-20100223and25.pdf#page=5) | 两个独立标准高斯的插值位置与速度独立 | 本轮对截断损失用同一个随机子空间同时控制两种读数。检查方差 \(1/q\)、复输出四阶矩和净半径 |
| [Matoušek §2.1 的 BU1b](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/matousek1x.pdf#page=34) | 实球面上的连续奇映射在靶维数不超过球面维数时有零点 | 先压振幅、后高斯平滑、再作有限投影，最后归一化。实约束数严格小于实参数维数，不能把非线性像当线性维数 |
| [Wilson 转移正性](https://doi.org/10.1007/BF01614090) 及[重复反射](https://doi.org/10.1007/BF01940327) | 均匀周期原场上的正转移与空间反射正性 | 只在原圆上反射，空间各簇的网格分别求和。共享选择会把反射均值平方误换成平方均值。检查程序输出两个不同的有理数 |

辅助推导还用到[真空相里稠密的场词](../../../../scalar/local_word_density.md)、[原格能量的割线控制](../../../../scalar/equilibrium_energy.md)、[冻结外壳的表示](../../../../scalar/shell_equilibrium.md)、[最大跃迁投影与正核的区别](../bridge53/README.md)。最后一项有严格反例。固定格上的解析估计在各稿分别标出适用群，不能把单一基本表示的数值常数外推到所有群。
