# 来源、量词与复算登记

## 原作用与局部核

采用[十月原件固定提交](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464)。2026-12-12 按提交内的 [SOURCES.sha256](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/SOURCES.sha256) 对下列六件本地原档再次校验，六件均通过。这里按用户指定以前述构造为前提，没有重新构建全套 Lean 项目。

* [PublicWilson.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicWilson.lean#L19-L90) 与 [Law.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L22-L87) 规定四维正向面、原作用与积 Haar。原 Wilson 部分始终读完整周期法则。每个面按三个可能起点归入邻胞图。
* [MatrixGroup.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/MatrixGroup.lean#L104-L141) 给固定酉矩阵像与实迹归一。辅助不可约表示只用来读矩阵元，未更换裸作用。
* [Scale.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Scale.lean#L28-L100)、[RawAxis.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Pert/Asymptotics/RawAxis.lean#L13-L44) 允许取原最细层，给 \(N=RD,\ \beta\asymp_G\log D\) 的记号换算。原件中的层号与本文的细格边长 \(N\) 不同。[Continuum.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/Continuum.lean#L25-L43) 规定按家族先去截止的量词。
* [原场路径计数](../pressure-bridge57/FRONTIER.md)及[有界源方差版本](../pressure-bridge57/VARIANCE.md)是本轮接入点。重要核查是把前缀作为确定的胞集，钉值和混合输入仍取原场边缘。把壳层核替换为[规范压缩](WILSON.md)只去掉被当前对称群严格禁止的分量。要进入质量隙结论，仍须对物理尺度上的剩余系数给真实路径矩上界。

## 外部原文

* [C. Garban、A. Sepúlveda，arXiv:2107.04021v2，定义 2.12、2.13](https://arxiv.org/pdf/2107.04021v2#page=12) 给一形式高斯自由场和其二形式梯度的离散设定。原文所列边界条件不能直接当作周期零模约定。本轮用[有限正密度模型](MAXWELL.md)和[逐模逆算子](LONG.md)独立得到非零模投影，零模单列，并以空间差分删掉。核查 \(F_{12}\) 的空间模有非负时间核。
* [I. Nourdin、G. Peccati、X. Yang，arXiv:1812.08838v2，定理 6](https://arxiv.org/pdf/1812.08838v2#page=10) 给高斯子空间上的 Gebelein 相关界及 Hermite 秩幂次。这里在有限维直接白化和对角化，取第一次及第二次 Hermite 多项式验证上端可达。条件化非零钉会移动均值，故偶函数不能只按未条件化的 Hermite 秩推算。
* [S. Chatterjee，arXiv:1602.01222v6，第 9 节引理 9.3](https://arxiv.org/pdf/1602.01222v6#page=20) 给轴向规范固定后独立 Haar 坐标的背景。本文[周期三角消元](PLAQUETTE.md)另保留每个方向一条回绕参数，自行计算单面估计。核验四维有 \(3N^4-3\) 个独立面坐标，而固定生成树后有 \(3N^4+1\) 条剩余边。
* [P. V. Pobylitsa，arXiv:hep-th/0702123v1，式 (1.2) 和第 4.6 节](https://arxiv.org/pdf/hep-th/0702123v1#page=22) 讨论矩形 Wilson 环的 Bachas 不等式及谱表示。本文[长方形比较](RECTANGLE.md)在同一有限周期格上插入两个静源表示，保留两空弧时间权，直接证明离散方向对数凸。最小核查为 \(W(r,0)=1\) 和矩阵内积中的 \(1/d_\sigma\)。面积型**下**界只用于见证未压缩通道存在，不能拿来上控剩余关联。

## 反向检查

1. [无钉单胞上端](MAXWELL.md)与[长程偶场下端](LONG.md)在同一四维正密度模型上同时成立。因此从无钉方差比直接套三次壳数门槛会误判。模型保留原邻胞图和正转移，但改成实二形式，不能据此断言紧群无隙。
2. [针管](TUBE.md)的入口不能已被钉完全决定。检验用 \(v=d\alpha\) 保持每个永久钉且入口通量为一。仅作 Stokes 上界而不作该方差下界，无法得出收缩系数接近一。
3. [森林](WILSON.md)的带荷开线可使未压缩范数极大，规范不变投影后却为零。反向地，有圈端点容许中性正反桥。[两臂算式](TWO_ARM.md)的四次方改进只在中性一次项另受控制时可用。
4. 物理胞上删除幂迹为正，不等于最大非平凡本征值严格下降。证明用原场平均，不把不同步的平均相乘。

## 离线复算

在项目根目录运行，使用 Python 3.10 或更高版本标准库。脚本无需网络、外部数据和写盘，SHA-256 为 11f3b7753a918af751e2cc8390f5edc10e3b3c91a34b250df1fa1b719db61c6b。

    python3 -B math_tools/handoffs/2026-12-12/conditioned-shell58/check.py

* 在含负坐标的格点上核对 \(dH+Hd=1,\ d^2=0\)，对四个周期精确检查 \(\gamma=1/2\) 的格点 Green 核，对三个周期检查对应的振子行列式。
* 检查四组针管的实际候选表、外界、全部有向三胞和相消后的正向面起点。最大组 \(s=9,D=4\) 有 4608 个三胞、2432 个边界面、试探能量 4674。逐面核对试探不触及过去和当前任何钉。
* 对 \(3\le s\le18\) 检查六步细格森林路径及实际闭线的每个起点。再检查三个正交臂长方形，细格面积为 12、168、3300。
* 在 \(1\) 至 \(4\) 维、边长 \(3,4,5\) 的十二张周期格上，用非交换六元置换群逐个恢复三角消元中的未知链接。对二元群的双边电卷积和二维 Wilson 长方形用精确有理数核对投影与正性。

有限检查复核归一、几何、交集和符号。所有无界尺度论证见相应手稿。脚本未对真实四维弱耦合下的中性路径矩作经验拟合。
