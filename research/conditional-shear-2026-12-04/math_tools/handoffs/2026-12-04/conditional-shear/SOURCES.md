# 本轮公开来源与采用的检验

2026-12-04 重读项目 GitHub、INSPIRE、arXiv 数学物理与格点等 11 路公开源。第 40 轮原 123 项 ZIP 经匿名下载，SHA256 为 70890b94dc0210eb26ce33efd06b7bb3054f32244d66bd82d3274d00af35482c。独立解包运行 replay-all.py，并另跑扩展盲表检查器。本文调整的几何限于同两个物理近邻独立改时间滤子，和同一热圆近侧磁面平方读者。[第 40 轮固定原件](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/2d03cfd20a496d0779d58d23d69572eada00ba2c/research/spatial-prediction-2026-12-04)

| 来源 | 实际可迁移的内容与最小核验 |
|---|---|
| Karateev，*Two-point Functions and Bootstrap Applications in Quantum Field Theories* | 第 3 节给出应力张量洛伦兹二点谱的张量分解及正性。沿第三轴先积方位角，直接求横向剪切三个非负角密度。本文的 \(4/9\) 另由三套有理多项式证明。作者关于有隙理论的后续应用未作为本项目输入。[原文](https://arxiv.org/pdf/2012.08538) |
| NIST DLMF 与 Osborn、Petkou | 球 Bessel 积分可独立核对角矩递推。共形二点张量给无质量四维应力的分离读数。检查同一线性行连续过 42 阶以及 43 后的整个实半轴。[角积分](https://dlmf.nist.gov/10.54) · [共形张量原文](https://arxiv.org/abs/hep-th/9307010) |
| Lüscher、Weisz，*Locality and exponential error reduction in numerical lattice gauge theory* | 采用其在保持真实边界条件下对局部区域积分的原则。这里在一格距离只积一侧，在两格以上先核对两处释放边没有共同作用面。原文的数值实例与本卡的方环平方各有自己的场几何。[作者稿](https://arxiv.org/abs/hep-lat/0108014) |
| Dybalski 等，arXiv:2612.00046 | 近期对问题表述与 Bałaban 路线的讨论可用于复核极限顺序。这里分别对有限热圆、同盒时间真空和带 Ward 匹配的单相写清结论。该讨论没有给本卡同源红外线性行的下端。[作者稿](https://arxiv.org/abs/2612.00046) |
| Yamaguchi，arXiv:2612.03296 | 其四维 \(\mathbb Z_N\) 广义作用及光子相是对依赖规范群和作用的提醒。本次实际采用自由改进应力作精确无质量计算；离散群自对偶条件没有移用到 SU(2)。[作者稿](https://arxiv.org/abs/2612.03296) |
| OpenAI、Anthropic 的公开数学实践 | 从 OpenAI 的证明与独立比较材料，以及 Anthropic 对有希望结论再找反例、独立重证的公开说明，采纳两个可复核操作。一是换计算顺序，由字符作用在角测度一侧独立重算条件二矩。二是在一个预冻方向通过后，给整张有误差的响应表重新寻找可行的不同核。两项都已在本卡落地。两家本轮所读公开原件中没有给本项目的 Wilson 同相晚时正号。[OpenAI 方法说明](https://openai.com/index/sharing-ai-progress-in-mathematics/) · [OpenAI 数学仓固定版](https://github.com/openai/math/commit/3344da59991ed94f9ba711217b29c1d760badfa6) · [Anthropic 公开过程](https://www.anthropic.com/research/riemann-zeta) · [Anthropic 数学仓固定版](https://github.com/anthropics/formal-math/commit/487d55985d80f85f6b749248c513ec43eae38336) |
