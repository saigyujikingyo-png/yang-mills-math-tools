# 核验边界与来源

2026 年 12 月 3 日，工具侧。上游取 [mirror-prefix 固定稿](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/82ce92a21a47ef14de640c1d1ef65aa189395603/research/mirror-prefix-2026-12-03/math_tools/handoffs/2026-12-03/mirror-prefix/README.md) 和 [156 项压缩包](https://raw.githubusercontent.com/saigyujikingyo-png/yang-mills-math-tools/82ce92a21a47ef14de640c1d1ef65aa189395603/research/mirror-prefix-2026-12-03/wilson-mirror-prefix-2026-12-03.zip)，SHA256 为 76dd30bbfc8f3d6b01c1ffbbd49c55759d63861782797d75047c6fa4b0532af7。在独立解包目录执行该稿全检查及 Lean，主报告、三份附录、复矩阵和 17 条有理命题通过。没有在这里重新模拟上游 8448 帧。另开的两个新批共 8192 帧都重建了两次，见 [DATA](DATA.md)。

[输入记录](inputs.json) 的 16 个源文件均逐字节核对上游下载件。附入本包供核对推导和运行**本卡**复算。上游完整记录及其他引用的相邻卡需读上述原包。原文相对路径以各自目录为准。工具侧独立核对 [COVERAGE](../mirror-prefix/COVERAGE.md) 量词和 Laguerre 逆根和。新的除根论证在频率空间给每张时间表的端点比较。另一路在实空间讨论全带宽度的同方向结果不作为这里的前提。小耦合四词和窄带结论仍以 [低带局部展开](../corner-team/seed13-explore.md)、[联合归一](../corner-team/seed13-innovation.md) 为输入。未对该展开全部收敛论证作独立形式化。

本轮按项目约定查阅公开源记录，覆盖 GitHub、INSPIRE、arXiv 数学物理与格点、OpenAI、Anthropic、DeepMind 各条目。扫描输出摘要 2ae20b349b1bd4c8c0f7f8e4a836d9c0d113ab916c050684265a2a155b05ebbd。无新增公开模型结论用作本卡的动力学假设。外部交叉检查取 Langelage、Münster、Philipsen 的 [原文式 (29)](https://arxiv.org/pdf/0805.1163#page=10)，核对强耦合零动量两类胶球四次项 −98/3 和 −26/3。该式没有给出本卡所需的色散曲率、局域可重构性或物理极限下的统一响应。这些系数只在上游第 4 节作独立符号检查。

## 复算层次

* [table.py](table.py) 用有理 Jacobi 主子式符号变化核 20 个最小根区间。端点可以恰为根。另以 115 位精度求解 36 个非正交指数表。数值不能证明任意表定理。
* [four.py](four.py) 的径向尾、余量和窄带 Jensen 端点用分数，84 个 Laguerre 积分与 6060 个窄带位置用浮点交叉核验。[window.py](window.py) 保留固定谱选窗反例和 180 组角度测试。
* [well.py](well.py) 用分数和交替 Taylor 余项核谱底换算。另核 152 个前缀布局、200 个离散方势阱和十个积分。频率证明用同一时间表作用于全部标签。若试验随标签改变时间组合，需另证其真实平移谱仍有同一频率上端。
* [measure.py](measure.py)、[starts.py](starts.py)、[audit.py](audit.py) 读两批原始列。第三份用独立生成的分数系数先读逐帧，再取整链方差。两批共 278528 个实读数，九项和六项两组检验分别记账。[fixture.py](fixture.py) 借用上游复矩阵基础面定义，另写两臂及三源收缩，核全部 544 项。
* [MirrorCone.lean](MirrorCone.lean) 有 30 条整数、有理恒等式和不等式，含任意长度共同起点望远镜和与错位损失。入口逐条查公理，无 sorryAx。算子极限、空间混合、谱几何和统计覆盖都不在这 30 条中。
* [第一批冻结](frozen.sha256)与[复验冻结](starts.sha256)共 14 行。首批数据与首批报告也在第二批的冻结范围中。分别核对本机冻结、复算一致、公开可得三件事。没有在采样前取得可信第三方时间戳。
