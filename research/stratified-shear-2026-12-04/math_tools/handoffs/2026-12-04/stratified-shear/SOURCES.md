# 来源与验收

2026-12-04 复查项目 11 个公开源，包括 GitHub、INSPIRE、arXiv 的格点和数学物理分类以及公司公开数学仓。这一轮固定原包含 88 文件，连同 ZIP 89 个对象。独立下载 ZIP 的 SHA256 为 96a65b5a8a99ba48ab4ada2d1a973b255a9b082d031b6a37483287dbbe6db8e8，独立解包运行 replay-all.py。新读数使用它已经公开的外链种子，全部 1,920 帧逐一对照原指纹。[第 39 轮固定原件](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/932fac6c66ad933bee68e28ccb6ee610b502e19d/research/oblique-shear-2026-12-04)

| 公开原作 | 可用的步骤与本轮核查 |
|---|---|
| Lüscher、Weisz 的局部多层测量 | 原作在纯规范理论利用给定边界后的子区间积分降低统计误差，并给 SU(3) Polyakov 环实例。本卡逐项检查在另一时片留下真实因子、何时可把两处四边条件均值相乘，并以原三步行校验所有帧。[原文](https://arxiv.org/abs/hep-lat/0108014) |
| Lehner 关于欧氏谱泛函的区间 | 第 III 节以正谱最优拟合的最小卡方为基点检查统计解释与覆盖。可用于以后六点实测达到可分辨精度时的有约束拟合。本次沿用预定整链端点，保留未分辨的方向，另用无质量应力的精确解直接压力测试正号。[作者稿](https://arxiv.org/html/2611.24374v1) |
| Osborn 和 Petkou 的共形应力相关函数 | 四维自由共形标量的改进应力，在这组横向指标和分离方向给出常数乘距离的负八次幂。代入同一斜向几何，检查四十个短时假阳性及全实半轴的反号。[原文](https://arxiv.org/abs/hep-th/9307010) |
| Misumi 的弱耦合 SU(2) 粒子谱 | 研究几何为带 ’t Hooft 通量的 ℝ²×T²。普通周期、未扭曲的指定相需要自己的边界匹配，本文没有从该文借用谱底。[作者稿](https://arxiv.org/html/2612.00849v1) |
| OpenAI 与 Anthropic 的公开数学仓 | 复核前者的 ComparatorChallenges 与后者的版本固定和独立比较脚本。本卡将可逐位验收的输入、标量形式化、解析证明以及外部检验分别绑定，并预置反号对照。两仓公开记录没有提供本卡未付的普通 Wilson 红外估计。[OpenAI 数学提交](https://github.com/openai/math/commit/3344da59991ed94f9ba711217b29c1d760badfa6) · [Anthropic 数学提交](https://github.com/anthropics/formal-math/commit/487d55985d80f85f6b749248c513ec43eae38336) |

本轮可转用的两项操作是对真实 (A) 条件余量平方再平均，以及把圆到真空的误差在求逆前逐行记入。模型公司公开仓的复现方法与本项目自行推导的 Wilson 结论各有上述来源。
