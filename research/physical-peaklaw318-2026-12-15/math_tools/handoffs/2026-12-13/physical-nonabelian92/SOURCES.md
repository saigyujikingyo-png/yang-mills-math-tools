# 来源、范围和复算

## 1　十月原定义

直接核读的是公开提交
[3456e5e75cf8d4cd558955a5c7638fba2d68f464](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464)
的本地快照。下列五文件的预期 SHA-256 已写入 [check.py](check.py)，
运行时可与原始文件及其同版 SOURCES.sha256 双重核对。

| 文件 | 本册使用的内容 |
|---|---|
| [PublicWilson 20–33、83–90](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicWilson.lean#L20-L90) | 每正向面计一次的原作用、积 Haar 与原调参、在给定物理周期先细化的原量词 |
| [Gauge/Lie 178–182](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/Lie.lean#L178-L182) | 单性是实李代数的非阿贝尔单性，未在该定义中要求群连通 |
| [Gauge/Colors 70–103、177–184](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/Colors.lean#L70-L184) | 颜色长度的归一化、伴随 Casimir 与斜率 \(11C_A/(24\pi^2)\) |
| [Lattice/Scale 99–115](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Scale.lean#L99-L115) | \(a_N=1/d_N,\ \mathrm{scale}(N)=\log d_N\) |
| [RG/History 79、225–240](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean#L79-L240) | 参考温度和 Selected.running 的一致量词，取 \(m=N\) 给实际裸值 \(\beta_N(N,p)=(c_G+o(1))\log(1/a_N)\) |

这里使用的是已给定历史的参数事实。
原指定历史及辅助实形状表所需的额外纸面步骤见
[第 83 轮历史入口](../../2026-12-12/physical-rg83/INPUT.md)、
[第 89 轮实际轨迹极限](../physical-real89/LIMIT.md)
和 [第 91 轮尺度律](../physical-renorm91/SCALING.md)。
本册不需要从一阶裸斜率推出不规则网格之间的精确位移律，也不假设该斜率排除红外固定点。
没有重新编译十月 Lean 工程。本册新增命题均为纸面推导。

## 2　所接的前轮结果

| 入口 | 引入的事实和本次使用 |
|---|---|
| [第 54 轮负曲率](../../2026-12-12/curvature54/NEGATIVE.md) | 先前考察的是切口边缘。本册 [NEGATIVE](NEGATIVE.md) 单独处理完整 Wilson 作用的水平负方向，给出新的有限支撑模板、指数及验证 |
| [第 61 轮 HODGE](../../2026-12-12/variance61/HODGE.md) | 原连接上的右端点协变导数。本册再作一次外微分，得到四维局部方阵 |
| [第 67 轮水平块](../../2026-12-12/bulk-seven67/HORIZONTAL.md)、[波传播](../../2026-12-12/bulk-seven67/WAVE.md) | 用实际面混合 Hessian 及实预解式推连续波。有限格复预解式与三角滤波另在 [DIRECT](DIRECT.md) 证明 |
| [第 83 轮 CONE](../../2026-12-12/physical-cone83/CONE.md)、[第 84 轮 RECTANGLE](../../2026-12-12/physical-axis84/RECTANGLE.md)、[压力](../../2026-12-12/physical-axis84/PRESSURE.md) | 原局域正能窗回传、固定短时间每空间体积的上端及热力学限序。只有引用这些页的物理传递使用相应输入 |
| [第 89 轮 LINEAR](../physical-seed89/LINEAR.md)、[第 91 轮熵接口](../physical-entropy91/README.md) | 普通全迹在同一实形状表的一次门槛。显式使用 \(m\ge2^{22}K\)，最后给 \(3/(2^{19}s)\)。第 91 轮 \(71/60\) 的非显式起点仅作可选推论 |
| [第 90 轮对照](../physical-superlinear90/NEON.md) | 对区分阿贝尔组、中心荷、同一提取和固定形状的反例要求 |
| [第 91 轮 THERMAL](../physical-stein91/THERMAL.md)、[预测](../physical-stein91/PREDICT.md)、[两副本](../physical-stein91/ARM.md) | 普通弧信息的余量、投影平方及两种配对闭成普通热圆。本册分别加入角度平方消元、后验传播及长时间局部符号动力学 |

新推导不把数值物理假说、红外拟合或未核实的外部引理作为输入。
高斯信息表示、有限传播、标架反演、四维方阵的李代数论证和信息编码均在正文给出。
使用常规光滑流形分部积分、有限维 Sard 定理、谱定理、紧椭圆正则性、
有限图 Markov 条件期望及相对熵的基本性质。

## 3　复算

从项目根可运行

~~~sh
python3 -I -B math_tools/handoffs/2026-12-13/physical-nonabelian92/check.py --workspace
~~~

独立取出本目录时去掉 --workspace，或附 --standalone。
有原始快照时另加 --source 及其根目录。只读，Python 标准库，不创建缓存或下载文件。
本次完整输出见 [CHECKS.txt](CHECKS.txt)。

* 整数模素数验证四元数旋转、正向 curl 与二次外微分。非零行列式模素数是一个真实有理方阵可逆的证书。一般群和条件概率界仍由纸面证明。
* 有理数验证负方向有限支撑、散度、正负余量和指数门槛。余弦用相邻 Taylor 部分和严格夹逼。小数行只为易读。
* 有理四元数检验十二磁面的 43 个局部读数、三重积和所有绕圈中心变号的不变性。三维周期格上以二元消元核对顶点、面和绕圈的秩。另验分位区间编码。
* 两副本配分用二态核精确相乘。局部传播另以有限自旋环上的线性条件均值精确求解。两项为有限代数对照，均未测生产参数翻转率。
* 有限转移的熵恒等式、余弦函数和标量调和环的数值检查只排查实现与常数错误。没有以这些小系统验证规范群热谱或无限体积结论。

## 4　优先独立复核

1. [FRAME 第 3 节](FRAME.md) 中的 KL 参考必须由已知报告、独立条件锚及中心记录决定。用于证明距离小的实际规范变换可以依赖真锚，但参考的目标片分布不可依赖它。
2. [DIRECT 第 3、4 节](DIRECT.md) 的复频率估计只给不同时间权的块计费。对任意锚势，检查同一时间片的非局部项是否全部消失。
3. [SWITCH 第 3 节](SWITCH.md) 用的是更新**前**的函数支撑。试验起点给定两位相同，末态两位一起变号的情形仍计入。
4. [CUBE 第 2 节](CUBE.md) 的两个指数选择和每对选腿的符号必须同时匹配。四维性用于行列式为方阵。连通性只在 [LOCAL](LOCAL.md) 的有限中心重建中另行要求。
5. [NEGATIVE](NEGATIVE.md) 的试函数在当前构型依赖下选盒。它们没有同时成为固定的负方向，不影响对每个固定标量的积分型非负性。
