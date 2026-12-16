# 假设、来源及复核范围

## 原构造和本轮使用的对象

* 以 [OpenAI-YM-20261028 指定提交](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464)
  的目标运行、群与忠实矩阵表示为基准。[HeadlineSpec](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/HeadlineSpec.lean#L142-L157)
  规定所用的存在性输入，和本轮的低温条件分开。本轮不承担上游工程整体核验。
* 各盒先用同一组裸参数取细化极限，再按原体积提取组成第二层表。
  量词和依赖见 [第 89 轮来源表](../physical-seed89/SOURCES.md)、
  [第 90 轮来源表](../physical-superlinear90/SOURCES.md)。
  另用 [RECTANGLE](../../2026-12-12/physical-axis84/RECTANGLE.md) 的普通热量、缝、轴交换和局域性估计，
  [ROOTS](../../2026-12-12/physical-thermal85/ROOTS.md) 的实能级比较，
  [CUBE](../physical-shear86/CUBE.md) 的三轴移动缝，[INTEGER](../physical-shift87/INTEGER.md) 的整标号，
  以及 [RANK (73)](../../2026-12-12/physical-cooling85/RANK.md) 的逐相传递。
  所有这类依赖均按各稿的纸面命题使用。复算程序检查标量算术、离散几何、试验模型和有限矩阵，不核验所有极限。
* 有限 \(SU(2)\) 的独立例子、压力放宽、连续热表和逐相结论各有不同的适用域。
  对第 265 阶段的既有空间亲和度，仍以[早期重新计费](../../2026-12-10/audit51/README.md)为准。
  本轮未把任何经验单边损失当作联合空间预算。
  真实末层噪声、同层前缀以及两带先验的核对见
  [分析侧固定回件](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/8a84b03cbdc1f67f648201378f8cbafd5e94d1ec/research/bridge-spectrum-analysis-2026-12-13)
  和 [POSTERIOR](../physical-superlinear90/POSTERIOR.md)。这些输入仍须按原提取支付。

## 外部文献和可迁移的步骤

1. [Dybalski 与 Gérard，局域相对论理论中的散射探测器](https://arxiv.org/abs/1211.3393)
   用降能算子和有限能窗控制粒子读数。本轮只采用降能的思路，[PUMP](PUMP.md)
   直接从一张有界交换子矩阵证明 (92)，不从文献引入质量壳、质量隙或散射完备性。
2. [Das、Khatri、Siopsis 与 Wilde，量子动力学中的熵变](https://arxiv.org/abs/1707.06584)
   是辨认正反向总率的背景。[SHARP](SHARP.md) 中的积分式按同一初态的累积跃迁量直接证明。
   [Buchholz，局部观测的相空间与缩放极限](https://arxiv.org/abs/hep-th/9505130)
   提供核性与缩放讨论的参照。本稿未将短距核性移作低温上端。
3. [Ruskai，强次可加性与熵不等式](https://arxiv.org/abs/quant-ph/0205064) 支持
   [INNOVATION](INNOVATION.md) 的条件熵比较。
   [夹心 Rényi 散度](https://arxiv.org/abs/1306.5358) 仅作背景，
   [FOCK](FOCK.md) 已给实际使用的估计。
4. 公开研究中另见 [One Cube Estimate Implies the Yang–Mills Mass Gap](https://hexagonmath.org/2610.00341v6)。
   有限强耦合、固定物理立方上的条件归约及粗层的表示边缘是三个不同的要求。
   本文没有将该文用作原 Wilson 运行满足低温条件的依据。
5. 沿用[十二份公开手稿的固定来源与摘要](../physical-elimination89/readings.json)。
   [第 90 轮的路径反演](../physical-superlinear90/CONTOUR.md) 与
   [本轮的割缝](../physical-barrier91/SLIT.md) 借鉴
   [OpenAI 数学手稿中横截及调和测度的做法](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-p-adic-Schanuel-conjecture-December-11-2026/paper.pdf)，
   参数和估计均在相容热表内重建。未把任何内部模型或未公开推理作为依据。
   复查项目公开 PR，命中[空间锚点及非线性保留](https://github.com/saigyujikingyo-png/yang-mills-math-tools/pull/1)，未见新 PR 改变当前前提。
   另运行项目 feeds，按原缓存期读取公开核验仓、OpenAI 数学手稿、Anthropic 形式化、DeepMind、arXiv 与 INSPIRE。
   未从这些更新引入额外动力学假设。

## 可复算与仍须审计之处

* [两套割缝算术](../physical-test91/AUDIT.md) 的反向检验涉及热时及水平段，须保留同一形状和相同模数。
* [形状证书](../physical-pressure91/CERTIFICATE.md) 的权重在固定字典中求出。
  采用有理数下端保证每个正能量都在覆盖之内。重新优化不会自动保留原数值。
* [裸位移极限](../physical-renorm91/SCALING.md) 的移动参数假设和
  [同侧条件锚](../physical-stein91/SLICE.md) 的物理更新比例须各自审计。
  主热迹判据的证明不借用这两个新输入。
* 根层复算命令为 python3 -B replay-all.py，详见各分册。原先的对数形状分段和 (95) 的归一错误
  已在本轮修复。与具体程序版本相关的记录以对应的审计说明为准。
