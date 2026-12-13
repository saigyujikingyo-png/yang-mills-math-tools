# 方法核读与证据层次

2026 年 12 月 13 日，分析侧第三阶段。沿用当天[十一源巡检记录](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/3c08efe850cf5df22933fcb324a3ac000b31f617/research/thermal-tensor-2026-12-13/feeds.json)。
这次针对委托中的方法另查原文。[固定输入](source-index.json) 记录定稿时读入的源码路径和
Git 对象标识，方便逐段定位。下文只说明哪一部分实际进入证明。

## 张量

* [公开库的说明](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/README.md) 对署名与验证范围分开记录。
  可复用的是已公开的定义、构造、错误检查和证据组织。
  无法从稿件确认内部模型的私人推理、注意力轨迹或训练方法。
* [欧氏张量稿引言](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/intro.tex#L21-L68)
  对一个多点共享标签按归一化平均宽度收费。
  [范围文档](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/docs/379.md) 指明有限维欧氏位置与特定图表的结论，
  无限维 Hilbert 延伸另列。我们每次只用有限点集的有限维实张成。
  [WIDTH](WIDTH.md) 按该价格计输入，在真实 Wilson 时间圈上通过统计切割给稳健下端。
  不直接对近似概率张量断言一个连续谱点。
  [引言中的水平与竖直线反例](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/intro.tex#L105-L130)
  解释为什么多种接线相加要另证。[ADDITION](ADDITION.md) 给本问题的办法。
* [算术稿的单切割](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L391-L480)
  用整除信息和奇值从两端控制子式。
  [第 382 组范围说明](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/docs/382.md) 明确把一般张量界等列在所列比较命题之外。
  [第一包的有理证据](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/3c08efe850cf5df22933fcb324a3ac000b31f617/research/thermal-tensor-2026-12-13/MIXED.md)
  已将模分解与实误差分开。本包的新增应用是对允许负权的近似另算误差放大，
  未对未知 Wilson 配分强加素数整除性。
* [Bryant 与 Tupper](https://arxiv.org/abs/2412.07092) 研究有限点集上的线性、次线性多样性，
  可作平均宽度等集合函数的对照。这个相似性不能单独判断张量谱点构造的先后归属。

## 平面自旋与非交换旋转

* [第 215 组总览](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/overview.tex#L525) 列五篇。
  [正式范围说明](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/docs/215.md) 和
  [比较命题](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/ComparatorChallenges/ClassicalON.lean) 的量词是每个 \(n\ge3\) 和每个有限正强度上界，
  二维方格有限子图、自由边界、各边非负且不超过该上界，有共同的自旋二点指数界。
  比较题中的占位证明须同[比较配置](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/ComparatorChallenges/ClassicalON.json)及
  [实际解答模块](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/Probability/ClassicalON/Main.lean) 分开。
  本轮读了模块文本，未重跑其依赖库或比较器。
  这里不把连续极限、孤立粒子极点、\(O(4)\) 的精确渐近或四维结果写进这个范围。
* [旋转章节](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Exponential-decay-in-two-dimensional-classical-On-models-September-23-2026/build/sections/rotation.tex#L126-L186)
  利用不对易位点旋转产生二阶括号。[环带章节](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Exponential-decay-in-two-dimensional-classical-On-models-September-23-2026/build/sections/annulus.tex)
  将许多空间试函数合在一起。
  本包 [ELECTRIC](ELECTRIC.md) 直接把链接平行运输写入旋转，
  保留原两端和时间键。[FLAT](FLAT.md) 解一张指定价格表。
  文献的二维环带、符号簇和全温度结论均未作为 Wilson 假设。
* [Pei 的各向异性结果](https://arxiv.org/abs/2611.01532) 允许的邻域依赖逆温度，
  [证明介绍第 5 页](https://arxiv.org/pdf/2611.01532#page=5) 的关键是只在一个有限尺度使用各向同性输入。
  可借用这个分工，不可据此令四维弱横向电耦合一路变成各向同性。
  [Ding、Huang 与 Yang](https://arxiv.org/abs/2611.04908) 列另一种二维环汤方法。
* [Oshikawa 的项目空间模型稿](https://arxiv.org/abs/2610.41256)
  给 \(RP^2,RP^3\) 的序参量相关上端形如
  \(C_\beta e^{-c_\beta\log^2(2+r)}\)。
  这比每个固定逆幂快。用它推出按 \(r\) 的正指数，还缺论证。
  新闻评论、模型额度和媒体评价没有作为数学前提。

## 局部高斯比较

* [Chatterjee](https://arxiv.org/abs/1602.01222)
  与 [Brennecke](https://arxiv.org/abs/2511.07297)
  在自由能问题中处理轴规、Maxwell 二次项和边界条件。
  [PACKET](PACKET.md) 只用真实有限盒的 Haar 换元和所列误差比较投影，
  不从自由能首项推概率测度的全变差收敛。
  [FOURIER](FOURIER.md) 附有限维高斯浓缩的短证。
* [主控第 97 轮](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/eae00aba0424af54cbf105bd3c5993a643361627/research/physical-positive97-2026-12-13/math_tools/handoffs/2026-12-13/physical-positive97/README.md)
  的原链接障碍与正生成判据给本次检验的背景。
  [第 62 轮 THIN](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/6576f23080367b3cecdab90da945de5d6f28359a/research/arc-pressure62-2026-12-12/math_tools/handoffs/2026-12-12/variance62/THIN.md#L1)
  是 (I7) 和 (W3) 同阶判断唯一额外调用的项目热迹输入。
  该输入为项目的分析稿，未在本包复核整条推导。
  取消它仍保留不依赖热迹的场律下端与用实际 \(K_j\) 表述的有限上端。
