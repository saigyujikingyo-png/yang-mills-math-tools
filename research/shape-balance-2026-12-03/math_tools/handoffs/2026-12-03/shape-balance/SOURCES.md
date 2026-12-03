# 12 月 3 日资料筛选与复核边界

## 上游三个公开工具包

* [diagonal-return，d7527f8b](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/d7527f8b9d41c2498e2a07de5eb978f05d2848f3/research/diagonal-return-2026-12-03/math_tools/handoffs/2026-12-03/diagonal-return/README.md)。38 项，ZIP SHA256 70615ce15408a911297e803fc1f1b5b0eb33a1c51388a15c1ed32000abc6713d。逐项核对，复跑上游三个附录与 18 条 Lean 标量。包内含当时的历史输入，本文没有使用被撤回的四钉估计。
* [cycle-entropy，ac3ee900](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/cycle-entropy-2026-12-03)。160 项，ZIP SHA256 40fa855d95b4917df1b7642ea77b0adb36a5872c07ad141e6cbb7c4627cee89c。原 141 份输入、15 条 Lean 标量及上游回归另行复算。继承 CYCLES 和 TAIL 的真实循环律。新增固定首片后用反射的对称化、两轴共同底盒及有限扫描费用。发行包仅收录直接引用的四份文稿。
* [thermal-blocks，90aeaac6](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/thermal-blocks-2026-12-03)。ZIP SHA256 94c6fd202eb6d201b9d670312227e1f3b11e044b27b46fa9a8a68120e61d61ff。继承 [circle-pins](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/circle-pins-2026-12-03) 的完整普通热圆种子和相对片读数。改变新增观测时复核原来的九列。原 265 阶段同长交换与本文不同时长和四端片固定标签的目标分开保留。

[本包输入表](inputs.json)只锁实际随包附带的文件。另读主控 [real-crossing，ae01741b](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/ae01741badc3fb8bdd9f1b03b487f3edff442ba3/research/real-crossing-2026-12-03/math_tools/handoffs/2026-12-03/real-crossing/README.md)及 [SEAMS](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/ae01741badc3fb8bdd9f1b03b487f3edff442ba3/research/real-crossing-2026-12-03/math_tools/handoffs/2026-12-03/real-crossing/SEAMS.md)。固定 ZIP SHA256 73340ac0e54283003c5b15a73585f228b6aecba16bddcec4fb45d9263c98c29b，匿名回读一致。另跑三份附录与 13 条 Lean 标量。不随本包重发。这里贡献的是原完整两圆到 \(1/X\) 的有限路径读数。它与直接代入两个真弧核的有界分式不同，另需支付保留内场造成的混合损失。

## 论文给出的步骤与本轮新增步骤

* [Nishiyama 与 Sason，arXiv:2004.11197，定理 1](https://arxiv.org/pdf/2004.11197)给相对熵与混合概率的卡方积分。本文用标量 Taylor 公式将其延长到未归一的试词余项，再按每根弦的加权完成场实现。两隐态检验明确比较了加权与漏权的符号。
* [Berg 与 Song，arXiv:2207.12705](https://arxiv.org/pdf/2207.12705)给可逆链自协方差的矩表示。此处直接对未中心化标量应用正谱定理，保留固定端片的条件常数部分。没有使用其大样本一致性来证明当前起点已平稳。
* [Nilmeier、Crooks、Minh 与 Chodera，arXiv:1105.2278，式 6](https://arxiv.org/pdf/1105.2278)使用整条正反候选路径的平衡关系。本文采用路径空间两点条件期望，使压缩核正自伴。固定标签和端片后正反协议、路径权及全部被移动链接的体积因子都要核对。数值试验只跑直接两端，未跑分段协议。
* [Lüscher 与 Weisz，hep-lat/0108014](https://arxiv.org/pdf/hep-lat/0108014)使用子格条件积分控制长环读数的噪声。本卡只继承条件化和先积后乘的次序。该论文的 Polyakov 环效率和本文换标概率之间没有直接推论。原 128 对配准后仍重叠很低即为实际警示。

## 公开研究动态

项目公开源扫描沿用 48 小时窗口，本轮输出 SHA256 b71e20bdfda07edd564dabe5806dc7616fb2344bcc40a232b0d765f577ab7413。已读 GitHub、INSPIRE、arXiv 数学物理与格点索引。数学公开评估仓 [319ecd52](https://github.com/yang-mills-group/YM/commit/319ecd5274241200b27bb5b143a59133fd670ea6)。与前一轮同一批次的 [OpenAI 数学](https://github.com/openai/math/commit/3344da59991ed94f9ba711217b29c1d760badfa6)、[Anthropic 形式化数学](https://github.com/anthropics/formal-math/commit/487d55985d80f85f6b749248c513ec43eae38336)、[费马工程](https://github.com/anthropics/fermats-last-theorem/commit/6e837e75355538c7f80bab5b956861e86c4eacc2)、[DeepMind Superhuman](https://github.com/google-deepmind/superhuman/commit/9b620a92886b3a7655b30ddcfe36e725e9596509)和 [AlphaProof Nexus](https://github.com/google-deepmind/alphaproof-nexus-results/commit/0647711a71183c1ea492ad60860776617ce1ea88)。未发现可直接替代同裸作用热迹输入的更新。沿用先锁参数和作用、用相反几何复核、独立核标量公理的流程。没有声称获得内部推理记录。
