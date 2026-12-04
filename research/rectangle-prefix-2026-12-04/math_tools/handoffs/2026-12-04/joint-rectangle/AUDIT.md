# 观测合同、工作风险与来源筛选

- 第 32 轮固定两盒各 \(32\times96\)，普通 288 层，冷热各半。逐帧读取 \(M,R,M_4,M_6,R_6\)，每个量保留三个空间取向。原磁面、四边磁面和原长方环的逐帧差不超过 \(2.75\cdot10^{-14}\)，每链已发 7×3 配对最大差 \(2.78\cdot10^{-16}\)。原修正档使用 8e742267。相同外链重算不能增加独立样本量。[原始设计](DESIGN.md) · [冻结比较坐标](CONTRAST.md) · [逐链可读记录](chains.json)
- 第 32 轮另一批 \(4^3\times224\) 的 \(72\times64\) 已有外链有独立种子，冻结六边读者后才重算这批未存过的四至六格配对。73,728 项以前发表过的逐帧时距 0 至 3 配对最大差 \(1.23\cdot10^{-15}\)。与 288 层分列风险。第 33 轮两份已发新小试另有 16 种子、192 帧，重放得到 4,032 项逐帧原量，最大差 \(8.33\cdot10^{-16}\)。完整成本和与十六读时间桥的同链协方差载于记录。[224 层约定](HOLDOUT.md) · [独立外链](hold224.json) · [第 33 轮重放](pilot33.json)
- 明确两种置信口径。单检 \(h_3\) 的两个 288 层盒分别扣 2.454 个整链标准误、热偏差和舍入工作额，下端 \(1.45913,1.39964\) 乘 \(10^{-6}\)，合用名义风险至多 .05。224 层另外给 \(2.16812\cdot10^{-5}\)。全部 18 行同时验收时取 4.5 个标准误，\(h_3\) 单行在这一更宽事件仍跨零。两词合用的正下端是固定 18 行的代数后果。六边与单端读者通过同链线性组合估同一物理矩。其均方误差的总体排序尚待证明。[两主盒](results.json) · [224 层](hold-result.json)
- 同一时距 \(j\) 的 \(MM,MR\) 热偏差以 \(8Vq^{\lfloor(N-j)/b\rfloor}\) 上控，\(R'R'=RR-UU\) 加倍。逐取向 \(M\) 周期和零，故 \(MR'=MR\)。热迹上端四格 \((b,q)=(8,.43)\)，六格 \((6,.27)\)，风险各 .015。每个原量另付 \(10^{-9}\)，线性行取绝对系数和。烧入误差和 Student 工作模型没有无条件概率证明。独立小试只报有限热圆点估与整链标准误。[上游热风险推导](../../2026-12-03/corner-team/seed32-evidence.md) · [原 32 轮主稿](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/9711a9672eeba47a791f6e1df3d02a8a055da036/research/rest-coercivity-2026-12-03/math_tools/handoffs/2026-12-03/rest-coercivity/README.md) · [移后时间表](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/dfc6979859aba4597ed63d4c478cdc314cc29398/research/rest-time-table-2026-12-03/math_tools/handoffs/2026-12-03/rest-time-table/README.md)

## 本轮来源

按项目 48 小时频率读取 11 路 GitHub、arXiv、INSPIRE 与机构公开来源。快照保留各路最近版本。定向复核得到以下能对照本轮步骤的材料。本次筛选没有提供各向同性连续 Wilson 慢谱的新下界。[来源快照](feeds.json) · [公开核验仓固定记录](https://github.com/yang-mills-group/YM/commit/319ecd5274241200b27bb5b143a59133fd670ea6)

- Lüscher–Weisz 用局部性和分域条件平均降低格点观测误差。Trottier–Woloshyn 给三维 SU(2) 通量管读数中的解析链接积分。二者支持条件化的算法思路。本轮两块三边的精确乘积、六边条件成本、相邻时距的单端处理与三维空间周期为四时的共面检查，分别由本包完成。[Lüscher–Weisz 原文](https://arxiv.org/abs/hep-lat/0108014) · [Trottier–Woloshyn 原文](https://arxiv.org/abs/hep-lat/9303008)
- OpenAI 的公开胶子振幅论文说明，限定运动学条件、产生显式公式、再由作者独立核验，是可迁移的工作方式。这里迁移为固定几何的条件向量与独立球积分。Anthropic 的费马形式化报告显示如何拆成可单独核验的引理。此处落到十二个标量恒等式，统计和原作用另有独立核验。两篇的物理结论均未用作本包假设。[OpenAI](https://openai.com/index/new-result-theoretical-physics/) · [Anthropic](https://www.anthropic.com/research/formalizing-fermats-last-theorem)

转主控与工具侧的具体目标为同一 \(J\) 和最弱时间方向的独立条件分臂配对 \(\mathbb E[\bar O(X)d(X')]\) 及整个 \(\mathbb E[\bar d_i(X)d_j(X')]\)。若该项为零则这把零旧成本词无检出力。任一有限格统计下端都不能替代指定相的稠密物理源与先细化后扩盒的共同余量。
