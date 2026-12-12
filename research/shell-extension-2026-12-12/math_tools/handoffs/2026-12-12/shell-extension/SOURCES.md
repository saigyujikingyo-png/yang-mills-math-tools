# 第 55 轮来源核对与反向试验

12 月 12 日逐项复查[同日来源记录](../sources52/README.md)。再次运行公开源追踪。Yang–Mills 审阅仓的检查时间更新，内容 ETag 未变，最新记录仍为 [319ecd52](https://github.com/yang-mills-group/YM/commit/319ecd5274241200b27bb5b143a59133fd670ea6)。其余 GitHub、INSPIRE、arXiv 候选和本日第 54 轮相同。OpenAI、Anthropic、Google DeepMind 的公开方法跟随同日去重表。沿用“固定目标、第二条证明、反例先走”的工作顺序。本轮定向核查以下原件。

| 原件 | 使用的部分 | 还需独立检验 |
|---|---|---|
| [原四维 Wilson 作用](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicWilson.lean#L21-L44)及[尺度](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Scale.lean) | 在基本 \(SU(2)\) 以半迹作一次作用，\(\beta\) 乘全部面和。按[原族参数核对](../../../../scalar/column_elimination.md)得到斜率 | \(a^{-1}\) 的梯度权和 \(a^{-3}\) 的面积同时计费，两者不能混。比较不同群需重算作用、斜率和曲率代数 |
| [Gursky、Kelleher 与 Streets](https://arxiv.org/pdf/1708.01157#page=5) | 利用二形式的一阶约束改进 Kato 不等式，选择平方根权。极限主常数由四维 Sobolev 决定 | 原文在连续四维几何中工作。本轮先从开路径算出格点 Bianchi 与径向修正，再分别用局部弱极限和直接加权验证 |
| [Talenti，Sobolev 最佳常数](https://math.jhu.edu/~js/Math646/talenti.sobolev.pdf#page=1) | 实四维标量梯度的 \(\|\nabla g\|_2^2\ge (4\pi\sqrt6/3)\|g\|_4^2\) | 对 \(g=(1+|x|^2)^{-1}\) 直接积分，四次积分为 \(\pi^2/6\)，能量为 \(4\pi^2/3\)。原格需另付插值误差 |
| [Sphalerons and Other Saddles from Cooling](https://arxiv.org/abs/hep-lat/9403026) | 以冷却得到的鞍点为驻点与极小场的区分提供参考 | 文中有周期和扭曲边界。这里用一根负中心边作无限格反向检验，核对力为零和作用下降方向 |
| [On Dirac sheet configurations of SU(2) lattice fields](https://arxiv.org/abs/hep-lat/0310030) | 注意有限温度、磁通和长宽比使得低于单瞬子作用的数值构型可能存在 | 不能将有限热圆的这类构型解释为无限格弥散驻点反例。最小核查是先明确固定空间盒、时间长度及无限格有限总作用的区别 |

本轮的 \(2\pi^2\) 是格点驻点列的作用下极限。不能将 \(2\pi^2\) 除以一个选定的时间就当作海森堡能谱下端。正式的送入点仍是[梯度测度](../curvature54/FORCE.md)与[物理极限中的成本](../seam-order/DENSITY.md)。
