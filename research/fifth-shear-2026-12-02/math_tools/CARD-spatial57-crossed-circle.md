# 对角第五距的全圆两维检验

在 \(4^3\times12\) 的原 \(SU(2)\) Wilson 盒上固定 \(\beta=2.299188,\ z=(2,2,2)\)。用户提出用正负抵消估计慢窗。第一张卡找到一个交叉放置的第五距试词 \(F=s_{0,5}-s_{z,1}\)。主控随后逐位置分析全部十二片，10 个合法位置在利用对称性后只需两个方向。分别取 \(F\) 与其时间镜像的平均 \(F_+\)，以及 \(F_0=s_{0,6}-s_{z,0}\)。任意这类外部线性试词的最优扣除为 \(g^\top G^{-1}g/2\)，\(g,G\) 均可由原格两点量给出。[主控的推导及原作用非退化证明](../scalar/shear_crossed_midpoint.md) · [前轮第五距的发现与谱对照](../scalar/shear_displaced_result.md)

**严格增益。** 对同一非零尺规 \(\lambda\)，以 \(F_+\) 代替 \(F\) 得分严格提高 \(73\lambda^2/30000\) 以上。两维 Gram 的下界是 \((73/15000)\operatorname{diag}(1,2)\)。复算覆盖原盒的 4608 张基本面、10 个合法位置和 18 条私有时间边。在原尺规 \(\lambda=3884/10^7\) 处，镜像处理带来的确定性提高 \(>3.67079\times10^{-10}\)。[精确几何与有理核](../scalar/shear_crossed_midpoint.py)

**独立验收。** 补算与前轮同一批次、同一帧的 \(C_6(0),C_6(z)\)，最大归档误差小于 \(6.1\times10^{-16}\)。用 16×48 中点档拟合，取两维有理系数 \((5209,6449)/10^7\)，以另一套种子的 24×96 确认档读出。两条线性项、三项 Gram、镜像及全两维冻结得分、镜像增量共八项，按 16 个单侧 Student 端点分配总风险 0.05。

| 24 条确认链，各 96 帧 | 均值 | 同一统计工作事件的范围 |
|---|---:|---:|
| 同一原尺规下，镜像相对单侧的增量 | \(6.92182\times10^{-9}\) | \([6.9020,6.9416]\times10^{-9}\) |
| 原尺规改用镜像后的净得分 | \(-8.40545\times10^{-9}\) | \([-8.586,6.905]\times10^{-8}\) |
| 训练后冻结的全两维净得分 | \(-2.66381\times10^{-7}\) | \([-5.921,0.594]\times10^{-7}\) |

镜像相对于单侧的改善已有原作用证明，实际改善的大小也在这批数据上分辨出来。第五距净扣除的两种冻结选择都尚未验出正号。真实总体最优值至少为零，方向性的固定候选在训练档以外可以为负。余下的原作用目标是两项线性量 \(C_5(0)-C_1(z)\) 与 \(C_6(0)-C_0(z)\) 的定量围界，并与块预算在同一归一化下比较。冻结的两维试词已编译为 515 项原环系数。[结果及全部矩阵元](handoffs/2026-12-02/spatial57-return/crossed-circle-results.json) · [515 项原环](handoffs/2026-12-02/spatial57-return/crossed-circle-loops.json.gz)

在主包的研究根目录上叠加补充文件后，以下命令核对来源、重新训练并读留出链。第六距重放只需原来的两个链前缀。

~~~sh
sha256sum --quiet --check SHA256SUMS
sha256sum --quiet --check SHA256SUMS-crossed-circle
python3 -B math_tools/tool.py show spatial57-crossed-circle
python3 -B -m scalar.shear_crossed_midpoint --rulers 3884/10000000 0
python3 -B -m scalar.shear_cross_fifth_circle --verify-row math_tools/handoffs/2026-12-02/spatial57-return/crossed-circle-loops.json.gz
python3 -B -m scalar.shear_displaced_replay --ensemble midpoint --chains 16 --frames 48 --lags 6 --output /tmp/spatial57-cross6-train.json
python3 -B -m scalar.shear_displaced_replay --ensemble confirmation --chains 24 --frames 96 --lags 6 --output /tmp/spatial57-cross6-test.json
~~~
