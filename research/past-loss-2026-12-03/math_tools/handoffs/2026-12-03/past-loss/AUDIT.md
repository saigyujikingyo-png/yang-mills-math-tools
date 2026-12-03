# 核验边界和来源

## 固定版

* [forward-rank](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/771b8b5971d4165ffa76baf90e54ea922ef63ccb/research/forward-rank-2026-12-03/math_tools/handoffs/2026-12-03/forward-rank/README.md) 193 项原包 SHA256 3892fa39c77e91e7e22be039e6ce076601619eda854e42e74f744b3a57139cea。重放原四档、三附稿、480 个复矩阵项和 21 条 Lean 标量。另从种子各抽外链 0、1、46、47，共 16 条，每条全部 48 帧逐位相同。没有重生其余 176 条链。旧 265 阶段的工作上端仍为原预算 20.911742 倍，与本轮口径分离。
* [forward-loss](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/97df46e2bedefa53a495c715aa19fecf0d012c6f/research/forward-loss-2026-12-03/math_tools/handoffs/2026-12-03/forward-loss/README.md) 23 项原包 SHA256 95a5412db4147ca0f691c7f176ca50983c844a6d0e89f4546f0b9468b4268410。原检查通过。另用独立的有理 LDL 完成 [4680 个时空表顶点](joint.json) 的核对。
* [输入清单](inputs.json) 只收这两包中实际使用的 28 项，逐个与固定包比过字节。上游说明内其他链接请由原固定版访问。各盒扫描的完整输入在包内，附带原生成器及五行上游冻结指纹。本轮未重新冻结新统计目标，未开新链。
* [权](cut.json) 在四边循环群中核过三个圆的 48 个配对。把条件分母逐个对径片归一，27 个后时刻非平凡角色行发生偏移。另验 384 个倾斜比较及含对数的常数。该有限群用实余弦，不能用作 SU(2) 的单阶系数证明。
* [负臂](band.json) 的 368 个带符号分数例包括邻节点加强和近端零点。[热圆](fold.json) 核对 12270 个同侧代价项、162 项反向比较、180 个浮点链谱。反例中单边差为 \(-9/1024\)，两端平均后的差为 \(9/2048\)。[连续及重抽](physical.json) 另用 108 个迹、208 个近端及余项、15 个带符号非可逆平稳路径对照。[扩表](extend.json) 检查两个 Jacobi 矩阵族、三个阈值核及 34 个物理带 Schur 检验。浮点例只检验读法和边界。
* [PastLoss.lean](PastLoss.lean) 含 32 条局部有理及自然数等式、不等式和预算。检查程序逐条打印公理并拒绝 sorryAx。未将正算子重构、条件场积分、稠密性、主定理或统计覆盖形式化。

## 外部方法

12 月 3 日复查 GitHub、INSPIRE 和 arXiv 项目跟踪记录，快照 SHA256 2ae20b349b1bd4c8c0f7f8e4a836d9c0d113ab916c050684265a2a155b05ebbd。公开方法索引沿用 [OpenAI 数学稿](https://github.com/openai/math/commit/3344da59991ed94f9ba711217b29c1d760badfa6)、[Anthropic formal-math](https://github.com/anthropics/formal-math/commit/487d55985d80f85f6b749248c513ec43eae38336)、[DeepMind AlphaProof](https://github.com/google-deepmind/alphaproof-nexus-results/commit/0647711a71183c1ea492ad60860776617ce1ea88)。本轮未从这些成果引入动力学前提。

* [Beckermann 与 Townsend](https://arxiv.org/abs/1609.09494) 用有理逼近控制结构矩阵奇异值，尤其给正定 Hankel 矩阵相对于谱范数的秩界。这里必须同时付原负臂 Toeplitz 成本和目标的真实时间损失。[BAND](BAND.md) 用单位圆等模除法及谱顶多重零点重新推导。最低检查是将多项式的单位圆模保持不变，另算原同侧代价和 \(1-x^h\) 缺口，不能直接沿用普通欧氏奇异值。
* [Lüscher 的格规范正转移](https://bib-pubdb1.desy.de/record/396349?ln=en)提供格上正转移背景，有限热迹要另保留反向比。用 [FOLD](FOLD.md) 中一对互逆原子即可检出漏项。[NIST 的 Bessel 级数](https://dlmf.nist.gov/10.25#E2)用于核对原字符比较，不能自动给出异表下端。时间倾斜常数及两个端点分别重算。
* [Lüscher 与 Weisz 多层法](https://arxiv.org/abs/hep-lat/0108014) 提供固定边界的分开积分思路。这里的有限平稳扫按真实正负交叉付成本。[RESET](RESET.md) 以循环置换直接检验，无独立终点假设。
