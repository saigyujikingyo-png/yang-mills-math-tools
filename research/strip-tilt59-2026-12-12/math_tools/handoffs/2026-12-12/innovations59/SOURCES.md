# 原件、外部参照与复算

## 固定原件

采用[十月提交 3456e5e](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464)。2026-12-12 按提交内的 [SOURCES.sha256](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/SOURCES.sha256) 对以下七件本地原件复验，全部通过。沿用用户指定的原构造前提，本轮未重建全部 Lean 工程。

* [PublicWilson.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicWilson.lean#L19-L90)、[Law.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L22-L87)、[MatrixGroup.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/MatrixGroup.lean#L104-L141) 给真实四维作用、面方向、积 Haar、酉矩阵与实迹。斜切使用同一面价。斜环仅用作上界的辅助配分，探针和标记全在原方环。
* [Scale.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Scale.lean#L28-L100)、[RawAxis.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Pert/Asymptotics/RawAxis.lean#L13-L44)、[Continuum.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/Continuum.lean#L25-L43) 给分母、周期、裸参数及细化量词。本文 \(N=RD\) 是每轴格步数。空段 \(r\) 单独计费，只用 \(4\mid R\)，不增添整除要求。
* [KernelLocal.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/GRID_APPROXIMATION/KernelLocal.lean#L119-L160) 的回拉局部性和不交点集乘法用于[真实粗层式 (21)](THERMAL.md)。核的站点选择可由相邻边共同使用。检查每一层的点集和实际读取范围，不能只看最粗层边集。

## 论证接口

* [第 18 轮选态第 1 节](../../2026-12-03/corner-team/seed18-sources.md)及[第 19 轮斜墙](../../2026-12-03/mirror-state/DIAGONAL.md)分别给半体积斜环和穿镜面高斯提升。本轮 [DIAGONAL](DIAGONAL.md) 改用同体积斜环，并在原方环闭合时保留切向酉对合。先前固定格距无限体积的选态结论未用作本轮输入。
* [第 52 轮有界回拉](../uv53/README.md)、[第 54 轮热迹第 1 节](../thermal-entropy/ENTROPY.md)用于低窗给出真实小带差分词。验证点为分离距离 \(0,4\) 的固定严格余量，以及 \(q_*\) 不随测试的物理时间 \(A\) 衰减。本轮允许代理随细化变动。复合核上的单相后验收敛没有作为前提。
* [两片熵式 (11)](../entropy-innovation/PROOF.md)和[符号试验](../entropy-posteriors/SIGNS.md)提供热迹与剩余方差的接口。本轮通过第一轴短带复制、第二个空间方向的对角反射补出[式 (7)](FOLD.md)。[式 (22)](ARMS.md)使用两半带各自归一化的方案。对应的原矩阵和秩尾仍用两片稿的约定。

## 外部原文

* [Kazakov 与 Zheng，arXiv:2404.16925v4，第 3.2 节](https://arxiv.org/pdf/2404.16925v4#page=20)说明对角反射及穿镜面拆分。这里自行核对一般酉表示中两条二步路径的顺序。原文局部拆分没有给出本文原方环扭转的消失。最小检验用非交换置换群的四条有向边。
* [Bhatia 与 Kittaneh，SIAM J. Matrix Anal. Appl. 11 (1990)](https://doi.org/10.1137/0611018)给紧算子乘积的逐奇异值上端。[式 (6)](DIAGONAL.md)直接给分块矩阵证明。[第 54 轮多位置估计第 2 节](../many54/README.md)同样使用 Schatten Hölder。本轮核对指数 \(2p\) 为偶数，聚合穿镜特征后才逐路径使用正性。
* 两片熵稿使用 [Lieb 与 Ruskai 的强次可加性](https://doi.org/10.1063/1.1666274)和[数据处理](https://arxiv.org/abs/1209.5545)。本轮的后验复制另用经典条件互信息，折回原方环后的相对熵只收一次条件互信息。第二次反射若使用不同的外部边缘，不可继续援用第一步恒等式。

## 离线复算

从项目根运行

    python3 -B math_tools/handoffs/2026-12-12/innovations59/check.py

仅需 Python 3.10 或更新版本的标准库，无外部数据，不联网，不写文件。脚本 SHA-256 为 a5e4d4f12f9c63ac4d4808f9925cfd1ee882cac6e46c4b2d46f8ede2fe2d64dd。

1. 对 \(S_3\) 全部 1296 组非交换四边元核对穿镜路径的矩阵迹。
2. 对 \(4\times4\times1\times1\) 周期二元群 Wilson 玩具格，用整数面权 \(5,3\)，普通计数代替 Haar 概率。面积相同的比值不变。两个单层方向留下点环，作用分为二维规范部分和两张 Ising 表。分别构造轴向、对角向转移，核对带扭转的迹等于原迹，不带扭转的较大。反对称插入和归一两半带用有理数精确比较。
3. 在 12 步二值链上用全局噪声标签，按原切片边缘逐项计算三次复制。后验交乘和预测平方为有理恒等式。相对熵部分用自然对数，对照为 \(0.00100308\le0.03699879\le0.20354732\)，只作数值核对。
4. 逐端检查 128 组方环物理单位与细格位置。对三个周期精确计数轴号模型的负 \(\Gamma\)，对四个周期数出扭转游走的两条极端路径。
5. 对 [MOMENTS](MOMENTS.md) 的两重有限差分修正，在 \(M=8,16,32,64,128\) 上用整数算至 \(2M+2\) 阶，在 \(M\) 阶用有理数直接核对配分比。最大组的 \(\Gamma/M\) 约为 0.07766233。这个标量对照取单位格距，没有在十月全细化族上复制这些矩阵。

这些是归一和几何的有限测试。没有对真实原群的 \(\Gamma\) 或 \(S(t_R)\) 作数值外推。
