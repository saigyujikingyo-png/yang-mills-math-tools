# 12 月 3 日版本、外部方法与审计

固定 [rank-shift 原稿](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/e2c617d29aff02b4fd3e1e716840210550b139c7/research/rank-shift-2026-12-03/math_tools/handoffs/2026-12-03/rank-shift/README.md)及 [59 项原包](https://raw.githubusercontent.com/saigyujikingyo-png/yang-mills-math-tools/e2c617d29aff02b4fd3e1e716840210550b139c7/research/rank-shift-2026-12-03/wilson-rank-shift-2026-12-03.zip)，SHA256 `121579b90be438b962fad18985b9e005e9ece68d3cf7bb169a36308630fcdfd6`。下载后 59 个成员已与项目文件逐一比对。独立解压运行三篇附录、上游试验和 16 条 Lean 标量。[DICTIONARY](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/e2c617d29aff02b4fd3e1e716840210550b139c7/research/rank-shift-2026-12-03/math_tools/handoffs/2026-12-03/rank-shift/DICTIONARY.md) 的 GitHub blob 为 `52248cceca91b4a08ac1040179709ea1686c204d`。上一轮 [paired-seams](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/paired-seams-2026-12-03) 固定 `281757a11a654a8df4a04ee657558ba6e7e0438f`，ZIP SHA256 `9b06d2c20d79ea763cf497edf88c6754b2b1aeb77788a6cbfcd6bd20007e83b1`。[265 个输入](inputs.sha256)为两包内项目文件按路径去重并核对相同内容所得。265 个输入这个数与第 265 阶段没有关系。

项目 `python3 -B math_tools/tool.py feeds` 覆盖 GitHub、INSPIRE、arXiv，当前输出 SHA256 `b71e20bdfda07edd564dabe5806dc7616fb2344bcc40a232b0d765f577ab7413`。仍在前一批的 48 小时窗口。另定向核读三份原文。

* [Mendo，Bernoulli 函数模拟](https://arxiv.org/abs/1612.08923v5)。正系数生成函数允许将一次未知概率的独立掷币变为另一枚掷币。[POSTERIOR](POSTERIOR.md) 对每个条件起点独立重跑分支，给平方根模拟及截断误差。另用首次命中后再等待一次的无界加权读数，将平均分支数降至四。初始掷币无偏仍要求同一条件状态下分支独立。补充了逐项有理检查。
* [Guruswami 和 Sinop，低秩矩阵重建](https://arxiv.org/abs/1104.1732)。选原列的代价与任意秩逼近不同。本轮[输出滤波](OUTPUT.md)对连续参数分别计实际矩阵的平方残差，用任意可检验候选作上端。没有假定物理切片自动给出最优奇异向量。谱截断和固定秩误差沿用上游 (6)。
* [El Alaoui 和 Mahoney，随机核方法](https://arxiv.org/abs/1411.0306)。核矩阵正则化和有效维数提供候选滤波形状。这里的输入输出各用一次不同尺度，积分收回同一带源谱，乘积不要求可交换。论文没有给本问题的四词矩、源子空间或格距一致估计。保留随机非对易矩阵和不等权旁观系统对照。
* 公开模型成果、数学仓库版本及官方形式化流程沿用[本日已核清单](../cycle-entropy/SOURCES.md)。本轮迁移有限体积的真实全迹核查、退化对照先行、代数与数值检查分开。21 条 Lean 只用于分数标量，核操作和极限仍是手证。没有采用对未公开推理记录的猜测。

## 独立核查范围

[DICTIONARY](../rank-shift/DICTIONARY.md) 的变分式由正交投影直接验证。式 (7) 把 $p_i<t/L$ 的第一支误差从 $Lp_i$ 积分，第二支 $p_i<t/(LQ')$ 从 $LQ'p_i$ 积分并保留 $Q^r/M$。式 (8) 对单个 $p_i$ 分成 $p_i\le\delta$ 和大于它两段，求和即得。近零端不允许由固定正残差的直线延长。两倍率取整的反例已复核。

[seed7-explore 的 (17)](../corner-team/seed7-explore.md) 使用正算子序逐行与 $C_i$ 配对，之后才可在共同 Y 上一次作 HS Cauchy。$Y^2=\sum_i p_i P_i$ 通过平方根单调性确为一组充分解。有限秩近似若按每个 i 单独计量，会多付重复输出。本轮给另一种直接作用于带源半圆的检验。能窗、实际支撑相、无界层的必要前提继续按原文。没有独立认证十月构造、原实轴放大全部推导或各向异性长距极限。第 265 阶段仅按上游原表复算，约 20.911742 倍的旧上端未移入本轮几何。
