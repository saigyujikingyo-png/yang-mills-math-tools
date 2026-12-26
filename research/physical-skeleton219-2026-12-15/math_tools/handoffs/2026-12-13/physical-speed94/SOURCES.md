# 复核范围与参考

## 研究对象

沿用[十月固定工程](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464)、
[原命题的量词](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/HeadlineSpec.lean#L142-L157)
及[挑战说明](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/ChallengeSpec.lean)。
[第 83 轮输入](../../2026-12-12/physical-rg83/INPUT.md) 列了用到的格族、水平与传递条件。
本轮用 [支撑相开窗](../../2026-12-12/physical-audit84/WINDOW.md) 把存在正谱的反设送入有限格。
这是条件证明。任何一项输入若只对混合成立，不得据此给每一相分发混合上端。
本包不包含全工程的重编，也未把本轮纸面证明形式化。

## 可追溯的依赖

* 形状估计和时间差分方差见 [MIRROR](../../2026-12-12/relative-pressure61/MIRROR.md) 与 [DOUBLE](../../2026-12-12/innovations62/DOUBLE.md)。
  斜切半周期缝一直保留到迹范数比较。单方向的反射正性不自动给出斜切估计。
* 降到粗层时引用 [第 84 轮](../../2026-12-12/physical-audit84/README.md) 指定读锥之外的原条件律估计。
  [COARSE](COARSE.md) 逐栏保留其余栏和同层旧读数。
  全片联合律在总变差下的连续极限没有在此被假定。
* 原相、谱阶段及近期外部工作查阅范围沿用 [第 93 轮来源](../physical-partner93/SOURCES.md)
  和第 89 轮的公开读物登记。只依据可核查的定理和文件。没有使用未公开的模型记录。
* 作为群与耦合适用范围的检查，阅读 Hao Shen 的
  [Anisotropic lattice Yang-Mills: mass gap at semi-strong couplings](https://arxiv.org/abs/2611.39042)。
  其高维结论允许若干互不共方向的面耦合任意大，其余面耦合须小。
  四维各向同性生产尾不满足这一假设，本轮没有移入该文的隙常数。
* [旧场复核](LEGACY.md) 列出两套不同体积、不同标签和不同误差方向。
  未采新链。小矩阵、紧群算例、正核反例和精度计算只用于审计指定等式。
