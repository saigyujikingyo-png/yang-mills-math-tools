# WS452–469 · 四维盒填充与指定源传递

2026-12-21 · **证明草稿，后验部分有条件，物理质量间隙仍开放**

[正文](Wilson_Filling_20261221.md) · [前稿与条件清单](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/bcc729afc3c23ebc184f9b04110e8bc927e5405d/research/wilson-schur-2026-12-21) · [本轮正文与复算快照](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/7975418ae12aa735c5bc926c10a4d441e7d24662/research/wilson-filling-2026-12-21)

**问题。** 在指定短臂源的同一带根极限里，非阿贝尔的共面运输能否使（433）允许的 Schur 余量严格小于远端信号？本轮把（450）没有分类的四轴无限背景处理到全平坦，再检验全平坦背景的剩余费用。

| 结果 | 范围 | 可判否的对象 |
|---|---|---|
| （453）–（458） | 任意全格 SU(2) 链路，独立于后验 | 有限改动可节约作用的上确界等于全部作用。非平坦绝对极小构型被排除 |
| （460）–（464） | 前稿（V3）、（V11）、增长界、指定源与费用比较，三个空间周期都发散。固定空间可改用（V2） | 所有固定程矩阵校正的下确界等于全平坦空间根的加权质量。没有给出每个有限标量菜单的等号 |
| （465）–（466） | 保留预解参数费用，先固定参数再取格子极限 | $c_0=1$ 时 $\theta=1$ 的归一化残差平方至多 $K_*/\sinh^2 7$。只用（443）时有 $c_0=2/\sqrt3$ 的较弱版 |
| （467）–（469） | 同一源与远端投影，固定费用比上界 | 显式谱窗内所需的最低费用。费用比趋一时全部归一化费用集中在超低谱 |
| （70）对应的真实过渡角带 | **开放** | 需要能实际排除该谱质量的上界，且要控制同一速度族的费用比和限序。部分轴保留短周期的背景分类也未完成 |

## 证明路径与复算

1. [FR 随机取边](Fill_random.md) 的随机性只用于选择比较构型。边界链路逐条固定。接 [L 逐胞腔延拓](Fill_local.md) 或 [FS 光滑单形替证](Fill_smooth.md) 任意一篇即可。两个证明都避免延拓一个任意的三球到三球的边界规范。
2. [HF 额外费用](Schur_Hessian.md) 给出（465）的加强和 Ward 容量检验。只用（465）时可在外微分平方处舍去非负项。HF.5 对热涨落尺度的整套近似平行标架加了额外假设，不把逐个固定窗口的极限平坦视为其充分条件。
3. 前稿（451）的真实端片例依然说明局部几何不能单独完成反证。它使用的参数趋于 $\theta=1/64$，且不满足（282）。本稿的 $L_{\rm sc}$ 是构型生成元。

在本目录运行下列命令。第一和第三个脚本只用标准库，第二个另需 NumPy 和 SciPy。本次为 Python 3.12.16、NumPy 2.3.5、SciPy 1.17.0。

~~~bash
python3 -B verify_wilson_filling.py
python3 -B verify_schur_hessian.py
python3 -B ../wilson-schur-2026-12-21/verify_wilson_schur.py
~~~

[填充及谱窗检查](verify_wilson_filling.py) 通过边长 32 到 2048 的 8262 个嵌套层转换、131040 次改边与邻面关联、256 个精确四元数盘及 100100 个谱乘子采样点。去掉基点路径后 209 个盘给出错误群元。[HF 检查](verify_schur_hessian.py) 通过 100 组高斯恒等式、36 组单线差分和 100 组 SU(2) 单面 Ward 试验。相应最大 HF1 相对误差约 $2.4\cdot10^{-14}$，最大 Ward 绝对误差约 $1.26\cdot10^{-10}$。亦重跑前稿脚本。测试覆盖代数、计数和常数，未数值实施整套连续插值，未采样物理过渡角带，未做 Lean 形式化或外部独立审稿。

## 同一传递问题的回查记录

对照[主线入口](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/c405a2a3e3aa0c7f2a4576520ba44f5e3c173ab3/AGENTS.md)、[整合分支](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/539aeb5cf4480bf82a47393fb4cbb0ee3328f478/research/convergence-airy-gccr-20261206)及前稿的 PA1 输入表。以下五项按具体数学障碍及针对它的回攻记录。引用是阅读过的机制线索，本文所需的离散估计和有符号极限在稿内推导，未把公开论文当作本结论的证明。

| 编号与先前障碍 | 阅读范围与机制 | 在同一门上的回攻、证据及限度 |
|---|---|---|
| WF1　共享面相乘不能按独立标量处理 | [非阿贝尔基本面表示](https://arxiv.org/abs/hep-lat/0508003) 摘要与连接路径讨论。三维模型强调 Bianchi 的连接路径 | 回到四维同一链路，FR 逐圈共轭消边。用精确群乘法做有无基点路径的对照。只解决有序相消，尚需避免面积计数发散 |
| WF2　直接重置内部只给 $O(R^3)$ | [Petrache–Rivière](https://arxiv.org/pdf/1812.04432) 第 4 节切片与第 5 节网格延拓讨论。区分低维骨架数据与高维填充 | FR2–3 在原壳随机取数字路径，局部命中率与面积结合得到每层 $\ell A$，再与总面数取小。此处不采用连续弱联络逼近定理。仍须把骨架还原到单位格 |
| WF3　整个三球值标架可能无法向四维延拓 | [Lang–Schlichenmaier](https://arxiv.org/pdf/math/0410048) 第 3 页的 Lipschitz 连通维数条件 | L2、FS4–6 把所需群值延拓限制到真子面。用遗漏点和归一化锥或立体投影自行给一致界。还需处理跨片小方格 |
| WF4　分片势有法向跳跃，不能在整格面直接用光滑公式 | [Chanillo–Van Schaftingen](https://sites.math.rutgers.edu/~chanillo/holocurv.pdf) 定理 1.1 的曲率面积界和正则性说明 | L8、FS9 逐片径向积分，按公共标架拼接并按面积加权，四维计数抵消曲率平方。再用（456）–（457）迭代得到（455）。剩余平坦支校正增益恰为零 |
| WF5　（466）只有一个随参数变小的固定上界 | [Sikora](https://arxiv.org/pdf/math/0307291) 定理 2 的波支撑与衰减联系及其证明思路 | 这里没有全算子的 Davies–Gaffney 假设。改用指定源的交叉谱、实轴整数 Laplace 矩及 Poisson 反演，导出（467），再以（468）的紧支核给（469）。尚缺同窗独立上界 |

沿用前稿的三家公开材料范围卡，复核固定版本入口。[OpenAI 381](https://github.com/openai/math/blob/14ea6cac63e09eabec378c78c21b8c106640cc33/lean/docs/381.md) 和 [Anthropic formal-math](https://github.com/anthropics/formal-math/blob/6bb031d7ecd6f25331359cd20e5d4333f389da9b/README.md) 用于区分形式化覆盖、可执行核验和手稿。[DeepMind Aletheia](https://github.com/google-deepmind/superhuman/blob/cec5818b73529a492d37c2cdc09e45d21dd368a0/aletheia/README.md) 与[社区校订](https://github.com/mathcommunity/oai-math-revised/blob/a6ec047dee309f5e1348a0815e3249617edf8870/README.md) 用于来源与独立性检查。这些范围卡不作为本稿的数学输入，也不额外计次。没有调用外部模型或宣称已有同行评审。
