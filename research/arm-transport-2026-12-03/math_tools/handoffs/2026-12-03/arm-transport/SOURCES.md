# 方法与反向检验

2026 年 12 月 3 日复看 GitHub、INSPIRE、arXiv 和公司公开研究。项目 `python3 -B math_tools/tool.py feeds` 与前一轮共用 48 小时刷新窗，输出 SHA256 为 `b71e20bdfda07edd564dabe5806dc7616fb2344bcc40a232b0d765f577ab7413`。以下按实际进入论证或测试的步骤列出。

|来源|可用步骤|本轮检验与限制|
|---|---|---|
|[Neal，Annealed Importance Sampling](https://arxiv.org/abs/physics/9803008) 与 [Nilmeier 等，Nonequilibrium candidate Monte Carlo](https://arxiv.org/abs/1105.2278)|中间权按路径累乘，倒程选平稳伴随，按完整路径重新判定接法|[有向有限模型](audit.py)给非可逆错扫反例，原场逐步保留条件更新。论文未给本模型的混合常数|
|[perses 路径计功源码，15eb4a57](https://github.com/choderalab/perses/blob/15eb4a57ce5fc49d94b046fdddf32a2af7051fdf/perses/annihilation/ncmc_switching.py)|分别记录累积工作量与终点权，核对对数密度方向|这里记录的是行动方向上的新权除旧权。另行检查切口对合与相反扫描。未移用外部动力学核|
|[Bonanno 等，2026 年 10 月，拓扑抽样](https://arxiv.org/abs/2610.20747)|只在缺陷或其钉涉及的键附近部署可逆变换，按棋色和方向拆分。适合下一轮测试同时搬运两侧上端的内片|原文给 SU(3) 开边界数值结果。本轮采用原 SU(2) 局域热浴作对照。若加入可逆映射，需逐步核对逆映射、Haar Jacobian 和两向条件律，再看 $K\ell$ 与净行|
|[OpenAI 二维 O(4) 有限体积稿](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/Sharp-mass-bounds-for-the-two-dimensional-O4-model-September-23-2026/build/sections/finite-volume.tex)|保留全部真实配分和扇区，分离有限体积输入与增长后果|本轮只用[上游普通圆净门槛](../net-orbit/PROOF.md)。没有把别的模型的阈值移到当前 Wilson 格|
|[Anthropic 的 Lean 形式化报告](https://www.anthropic.com/research/formalizing-fermats-last-theorem) 和 [DeepMind AlphaProof 报告](https://deepmind.google/blog/ai-solves-imo-problems-at-silver-medal-level/)|分开记录形式化语句、程序复算及仍需人工审查的原始问题|本轮形式化只覆盖标量恒等式。三条路径估计所需条件独立、有限能量和几何计数仍要审查原文|

[同期工具侧 seam-motion](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/seam-motion-2026-12-03) 的路径方向费用与本轮第一个归约相同，计费只用一次。把有序积分放到双向检验的两侧后才得到加强指数。其 16 份旧场与本轮 24 对完整圆按不同样本记录。当前外部文献和公司公开方法没有提供普通各向同性四维真空在无界尺度上的共同动力学余量。
