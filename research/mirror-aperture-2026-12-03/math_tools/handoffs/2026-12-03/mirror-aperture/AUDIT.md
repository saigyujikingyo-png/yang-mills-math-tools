# 独立复核和来源

2026 年 12 月 3 日。[主控第十三轮](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/82ce92a21a47ef14de640c1d1ef65aa189395603/research/mirror-prefix-2026-12-03/math_tools/handoffs/2026-12-03/mirror-prefix/README.md)的 [156 项包](https://raw.githubusercontent.com/saigyujikingyo-png/yang-mills-math-tools/82ce92a21a47ef14de640c1d1ef65aa189395603/research/mirror-prefix-2026-12-03/wilson-mirror-prefix-2026-12-03.zip) SHA256 `76dd30bbfc8f3d6b01c1ffbbd49c55759d63861782797d75047c6fa4b0532af7`。COVERAGE 的 Git blob 为 `c701e365bb14345ea9ef3f234863eb3a66d1bbab`。下载比对 156 件，三份附录、复矩阵及 17 条 Lean 算术重新运行。从冻结外种子用原 C++ 编译开关、五个低优先级进程重建 8448 帧，训练、验收各与原表逐项相等。

## 上游逐项核查

* [MIRROR (1)–(3)](../mirror-prefix/MIRROR.md)。两道 x 站点墙必须含四维切向边。两半侧的条件独立先给 \(H=\|E[g\mid\chi]\|^2\)，再向负侧子信息收缩，不能把 \(\chi\) 当成旧时间片上的变量。式 (2) 展开后四项非负。按终点归 x 层，移位错开 k 个前缀时边界成本为 \(k/(L+1)\)。主文 (8) 是同一试验在变换列直和上的形式。
* [COVERAGE](../mirror-prefix/COVERAGE.md) 的正方向用严格不同的时间参数。y 的奇次权和信号中的另一个 y 相乘，\(x=y^2\) 后权为 \(x^{j-1+1/2}\)。其余两个坐标的积分只给正列因子。指数行列式和多项式行列式乘积符号不变。反向角常数是 \(1/5\)，Laguerre 权为 \(x^{3/2}\)。先取 T 再合并指数得到坏表，原量词正确。[WIDTH](WIDTH.md) 直接比较每个特征值，[SLAB](SLAB.md) 给额外条件下完整带的极限。
* [低带](../corner-team/seed13-explore.md) 的式 (11) 给零点对角 6、非对角 8，最高根 22、其余 −2。最高向量的二次项为 \(-1-4/3=-7/3\) 倍 \(|p|^2\)。与 [Langelage、Münster、Philipsen 第 10 页式 (29)](https://arxiv.org/pdf/0805.1163#page=10) 的零动量两支系数相合。该原文不能认证非零动量余项。本轮保持原局域解析带和热圆一致误差为明确依赖，没有独立完成全部聚合物展开的形式化。
* 工作区内同时形成的 mirror-cone/ALL_TABLES 和 corner-team/seed14-explore 独立得到逐表的径向限制、变化节点及宽度量级。本文细化的是固定 K 后完整坐标带的极值、常数和临界曲线。没有把对方在联合增长下的试词估计当成本稿的精确极限。mirror-cone/ROTATION 的有限相消时间表与本稿共享角源约定，本文另处理次指数相消和增长阶时间差。并行草稿不列入复算输入，未对优先权作判断。

## 外部扫描

项目 `python3 -B math_tools/tool.py feeds` 本轮输出 SHA256 `2ae20b349b1bd4c8c0f7f8e4a836d9c0d113ab916c050684265a2a155b05ebbd`。按 48 小时缓存读取 GitHub、arXiv、INSPIRE 和官方数学仓。筛选后的直接用途如下。

1. [Rebeschini 与 van Handel 的比较定理，推论 2.6](https://arxiv.org/pdf/1308.4117#page=8)及[项目首达界](../../../../scalar/weighted_local_wilson_block.md)。使用原四维条件影响沿未钉图求和，须有 \(9\beta<1\)。最小复核是在旧坐标已经钉住后比较两个不同的新带值。旧信息若为压缩函数，必须另论。
2. [OpenAI 公开 Ising 手稿定理 1.1 与引理 2.2](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/Buffered-comparison-and-stopping-band-resolution-in-critical-Ising-September-23-2026/paper.pdf)，原 PDF 的 SHA256 `d5167e3fe5fb85f402954437c9474fb3ccfa518f8a5e8be92d8d572475410947`。可借用的检验是明确哪些边界值在两份条件律中相同，在余图上比较。原文的铁磁 Ising 与 FK 连接论证不移给 SU(2)。本稿在 [SLAB 第 2 节](SLAB.md) 用 Wilson 自身的首达路径完成。公开[数学集合](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/README.md)区分手稿与已形式化结论。
3. [Anthropic formal-math 固定版](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/README.md)。沿用分开列出命题、工具链、实际核验范围的组织方式。同期 lattices 目录处理数论中的格，未作为 Wilson 格点的不等式输入。本轮只使用公开材料。
4. [NIST DLMF 表 18.9.1](https://dlmf.nist.gov/18.9#T1)的广义 Laguerre 递推。按正首项归一，实空间在 \(t=2\) 合流后变量要再除二。有限 Gram 由 Cartesian 方向的误差函数和径向不完全 Gamma 各自复核。987 个有理系数比较另计。
5. [Hao Shen 的各向异性格点结果，定理 1.2](https://arxiv.org/pdf/2611.39042#page=2)允许部分面方向的耦合不小，对其余方向仍有小参数要求。其局部面协方差不能直接充当 [SLAB (2)](SLAB.md) 对所有已钉边的预测上端。若要迁移，需先证明同一取向、条件于两片任意共同坐标后的比较。
6. [欧氏相关谱泛函的不确定度工作](https://arxiv.org/pdf/2611.24374)使用有限时距、带协方差的观测。这里将原链保留到最后，给出真实线性行和未通过项。没有将其它论文的抽样模型当成本次 128 链的严格覆盖保证。

[Lean](MirrorAperture.lean) 只核 24 个有理或自然数算术步骤。解析延拓、正反射极限、低带局域性、特征值单调、增长阶数及全部抽样假设仍是纸面证明或诊断。旧 265 阶段单弦复算上端仍为原预算 20.911742 倍，几何不同，未使用它填任何新行。
