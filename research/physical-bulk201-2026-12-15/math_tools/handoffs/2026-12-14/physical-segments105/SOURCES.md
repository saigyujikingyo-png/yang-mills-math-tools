# 第 105 轮的来源、假设和核验边界

本卷提出项目内部尚待同行复核的推导。引用一条带上游条件的证明时保留它的全部前提。后面的离线程序复核有限维不等式、归一和计数，不能代替四维极限。

## 1　从原历史进入

* 十月原件用 [OpenAI-YM-20261028，3456e5e7](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM)。原历史的接入位置、向后运行和活动预算见[第 91 轮来源表](../../2026-12-13/physical-renorm91/SOURCES.md)，本轮另见[逐项核对](../physical-segaudit105/README.md)。这些 Lean 原件不包含本卷的分段、能级、导数或大体积动力学结论。
* 全无限密度减法、四向真谱和形状延拓使用[第 85 轮](../../2026-12-12/physical-thermal85/PRESSURE.md)。分支上的绕圈、成功修补与触边保持用[第 86 轮](../../2026-12-13/physical-confinement86/COMPONENTS.md)。在任一温度引入空间缝时保持完整的 Gauss 作用及时间键。整动量标签沿用[第 87 轮 CHIRP](../../2026-12-13/physical-shift87/CHIRP.md)。
* [第 89 轮 HOLONOMY](../../2026-12-13/physical-real89/HOLONOMY.md)、[第 91 轮 SUFFIX](../../2026-12-13/physical-renorm91/SUFFIX.md)、[同轮 MULTI](../../2026-12-13/physical-renorm91/MULTI.md)、[第 104 轮 FOLD](../physical-bend104/FOLD.md) 和[同轮小盒稿](../physical-curvature104/README.md) 提供在固定小形状取原格极限的条件、局部密度交换及误差估计。带有物理导数的部分另用[第 104 轮原参数盘](../physical-firstaudit104/README.md)和[单历史返回](../physical-bend104/RETURN.md)。本卷无权另换一条产生更好常数的裸轨迹。
* 返回所有指定支撑相时还需[第 100 轮的相传递前提](../physical-roofaudit100/BRIDGE.md)。[第 102 轮 §3](../physical-stiff102/README.md) 是低温累计条件，本文的小盒结果不承担它所需的低温上界。

## 2　外部对照

小周期内常值自由度的量子力学及耦合常数分数幂在有限体积文献中已有历史。可对读 [M. Lüscher 1983](https://www.sciencedirect.com/science/article/pii/0550321383904364) 的小环面谱计算和 [J. Koller 与 P. van Baal 的有限体积研究](https://www.ilorentz.org/research/vanbaal/DECEASED/HOME/JOUR/APNY174_299.pdf#page=1) 的电通量与低能态讨论。本文的原群、四维欧氏短圆、多段共同标记、矩阵权重和时间归一以本项目定义为准。没有借用其中的数值能级或隧穿系数。

[ROOTS §2](ROOTS.md) 单独采用 [Parusiński 与 Rainer 的实根正则性定理 2.1](https://arxiv.org/pdf/1309.2150#page=3)，按其式 (2.1) 处理近简并簇。只需有限次数与固定内区间。另一次推导见[斜率复核](../physical-slopeaudit105/README.md)。

2026 年 12 月 14 日运行项目的公开源扫描，另查 [Yang–Mills 核验仓](https://github.com/yang-mills-group/YM) 与原件。没有从更新摘要引入低温正号。

## 3　离线复算

[check.py](check.py) 锁定第 265 阶段的[原 24 根](../../2026-12-10/audit51/data.json)，重算与目标相比的旧诊断值。主程序另检查重合标签、联合带权、能级分簇、伸缩、热导数、真实有限群电通量投影和高斯空间缝。[split.py](split.py) 保留每个有限群投影的方向。各复核目录的 README 列明各自的外部输入。有些脚本另有本机原件检查，公开离线重放所覆盖的是随包提供的检查。没有新抽四维生产链，也没有将旧格点统计拼进物理定理。
