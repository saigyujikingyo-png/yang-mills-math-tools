# 十月源头与本册用量

固定文件树是十月公开包 OpenAI-YM-20261028，提交
`3456e5e75cf8d4cd558955a5c7638fba2d68f464`。
下表相对其源码根列出可重读的行号。
没有在交接目录复制整个上游，也没有运行 Lean 编译与内核重放。
[check.py](check.py) 的可选源码参数逐字核对下列十二个文件及原包清单的 SHA-256。

|十月模块及行|取用的内容|
|---|---|
|`YM/Gauge/Lie.lean` 178–182|Simple 限于 Lie 代数实单和非阿贝尔，没有群连通条件。|
|`YM/Gauge/MatrixGroup.lean` 20–26, 112–165|紧闭酉矩阵群，实迹面价的区间、弦距平方公式及共轭、取逆。|
|`YM/Gauge/Colors.lean` 179–184|十月斜率所用颜色归一。斜率正性及原历史选择沿用[第 83 轮逐层入口](../../2026-12-12/physical-rg83/INPUT.md)。|
|`YM/Wilson/Law.lean` 29, 45–69, 74–89|全正边概率 Haar，面价和、规变和仿射对称，未扣真空的密度。|
|`YM/Lattice/Scale.lean` 28–55, 67–84|每步奇数，原盒长为四的倍数，一粗步含奇数原格步。|
|`YM/RG/Patch.lean` 29–57, 102–188|真实候选集合、框架和预测器的局部性。这里只用采样输出，不将预测器换为直边积。|
|`YM/RG/Block.lean` 36–79, 114–155|先选整组站点和键标签，随后独立逐边的惩罚噪声。权重和为一，单边归一使用概率 Haar。|
|`YM/RG/History.lean` 68–80, 120–128, 209–240|层表、同步规变与反射、真实递推、Running 的一致量词。第 \(m\) 层从 \(m+1\) 得到，惩罚使用 \(m+1\) 耦合。|
|`YM/OPE/Therm/Request.lean` 12–34|Poetry 规定每步比率不超过 \(\log b\)，用于 \(b_{m+1}/b_m\to1\)。|
|`YM/R2I/Campaign/Clock.lean` 55–63|allFactor 在起点接收任意严格正惩罚并调用 Axial.viable。|
|`YM/R2I/Campaign/Accepted.lean` 74–84, 169–180|selectRun、investPlan 与 commencement 保留同一个预定惩罚。|
|`YM/OPE/Measuring/Joined.lean` 25–34, 54–61|simultaneous 也保留给定正惩罚及同一 Family 的量词。|

## 1　哪些属于本册推导

* [ERASE](ERASE.md) 的两单坐标预测、熵下降和随盒增长的独立群平均。
  原远近比较引用同轮 [SQUARE (1)](../physical-order95/SQUARE.md)，
  真实层的逐栏估计采用[第 94 轮 (101)](../physical-speed94/COARSE.md)。
  同轮[另一条普通圆抹中心路线](../physical-pair95/MASK.md)
  用固定位置的罕见错报事件给隙判据。本册 (J7) 给原完整后验的数值上端，
  另用少量邻近时间位置作公示平均。
* [PROFILE](PROFILE.md) 直接对真实低窗做多位置分类，
  所需局部码全在第 \(m\) 层。
* [MOMENTS](MOMENTS.md) 用 (C1) 及电面底边的几何直接推得 (K1)，
  然后作有限 Fourier 相位恢复。未假设时间方向的独立增量。
* [MIDPOINT](MIDPOINT.md) 的整步条件估计、距离求和、整带反向费用。
  正高斯板采用 [第 89 轮 (M2)](../physical-real89/MIDPOINT.md) 的普通积分。
  [第 94 轮 (N1)–(N3)](../physical-poweraudit94/INCREMENT.md) 对应偶数步，
  [同轮 (Z1)](../physical-poweraudit94/BRIDGE.md) 传到两完整带。
* [COARSE](COARSE.md) 的条件带替换、宽度补偿、向外移两条件片的递推。
  输入是上游[原盒局部核条件估计](../../2026-12-12/physical-axis84/RECURSION.md)
  及其[分支与中心处理](../../2026-12-12/physical-axis84/TOPOLOGY.md)，
  采用 [第 94 轮粗带选择](../physical-poweraudit94/COARSE3.md)。
* [FRAMES](FRAMES.md) 由 Block.noise 的逐边下端在原层找到生成分支的局部元组，
  并对整带定出模规变和有限群的重构误差。连通群另有
  [第 93 轮固定短迹](../physical-gauge93/ALLTRACE.md)。
  [OBSTRUCTION](OBSTRUCTION.md) 用同一个逐边下端给出非连通群的局部重构限制。
* 相隙后果采用[原窗与一侧预测](../physical-poweraudit94/LOCAL.md)全部纸面输入。
  不把本册估计或质量隙归于十月形式化证明。

## 2　常见换错

一，层核输出在已知细场和全部标签后逐边独立。取消条件后只能用密度上下端混合，
不能把不同顶点的成功事件相乘。二，粗带包含最末起点向外的法边，
只有在证明悬边的顶点规变自由后才忽略它。三，有方向的带在时间反射下
不能只改中心，需付 (A6)。四，互信息的两侧可逐栏换粗，
条件栏要用 (B2)–(B5) 另行计算。五，删除有限个中心号与外作用号至多损失
常数个熵单位，直接删除时并没有任意小的二元后验平方误差。

