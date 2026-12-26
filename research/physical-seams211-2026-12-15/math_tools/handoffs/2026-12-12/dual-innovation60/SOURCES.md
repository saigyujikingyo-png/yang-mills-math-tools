# 第 60 轮　输入和文献边界

研究对象按[克雷题面](https://www.claymath.org/wp-content/uploads/2022/06/yangmills.pdf#page=6)及用户指定的[十月构造固定源](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464)。[项目检查记录](https://github.com/yang-mills-group/YM/blob/main/submissions/openai-20261028/docs/checks.md)和[原相、代理与参考域的说明](../thermal-entropy/ENTROPY.md)分开读取。这里沿用既有连续构造接口。没有假设另一套裸作用收敛到相同相，没有声称存在性接口已经包含质量下界。

* [Fröhlich、Israel、Lieb 与 Simon 的反射正性工作](https://www.math.caltech.edu/SimonPapers/93.pdf)给出反射分割的背景。在本项目中，[斜向核的原格推导](../innovations59/DIAGONAL.md)及 [CROSSNOTE](../variance60/CROSSNOTE.md) 的整数带宽处理是必要的，不能据通常棋盘估计删去扭转。
* [One Cube Estimate Implies the Yang–Mills Mass Gap，第 7 版](https://hexagonmath.org/pdf/2610.00341v7#page=1)将强耦合结论、粗化后的单尺度结果及全轨道待证估计区分。本文不引用它作为上界。此编号是该网站的标号。
* [另一份有限体积判据稿](https://www.preprints.org/manuscript/202611.1282)摘要将其已得强耦合区间及更弱耦合时的开放问题分列。这里的 \(\Gamma\) 是同体积异形周期差，\({\cal H}\) 是固定空间、同一裸作用的真空归一热迹差。两份稿件都没有在本文中用来支付这两项。
* [Chat 的项目 PR](https://github.com/saigyujikingyo-png/yang-mills-math-tools/pull/1)本轮回读可见的末项仍为 [ETD44-NVLB](https://github.com/saigyujikingyo-png/yang-mills-math-tools/pull/1#issuecomment-7559888707)。未取得新的同尺度上端。

内部复核分为原带四点费用、核的单格移位和条件信息、精确格步复制及原作用的小盒审计。工具侧指出 CROSS 第 3 节的长短幂合并应取 \(1-\delta/4\)，该系数已改并由分数运算复核。另采用工具侧的四平移式 (P8)。[低窗稿的来源](../innovations60/SOURCES.md)记录表的反向检查。
