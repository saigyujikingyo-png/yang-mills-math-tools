# 本轮来源筛选

2026 年 12 月 3 日。项目 `python3 -B math_tools/tool.py feeds` 的 GitHub、INSPIRE 和 arXiv 索引沿用 48 小时缓存，输出 SHA256 为 `b71e20bdfda07edd564dabe5806dc7616fb2344bcc40a232b0d765f577ab7413`。另行查阅下列固定稿、论文及公开方法。仅记能复核的公开步骤。

| 原始来源 | 可用的具体步骤 | 迁移后要检查的条件 |
|---|---|---|
| [OpenAI 数学仓库的 O(4) 有限体积稿](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/Sharp-mass-bounds-for-the-two-dimensional-O4-model-September-23-2026/build/sections/finite-volume.tex) | 在真实有限体积的全配分上先给一个充分条件，再用轴置换扩盒 | [STRONG](STRONG.md) 先固定时间对，在长圆每次交换尚未增大的轴。指数和常数重新核算，未使用二维动力学界 |
| [十月构造的运行参数](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean#L215-L251) | 路径数据共享与裸端点的量词分开处理 | 本轮所有 $i$ 用同一次提取的 $\beta$，不同 $P$ 的端点未设为相等。共同首项斜率不足以控制加性项 |
| [SU(2) 与 SU(3) 热力学的面能积分，1505.01106](https://arxiv.org/pdf/1505.01106#page=6) | 沿耦合积分面均值差 | 普通短、倍圆的精确因子是 $96n^4$。本轮转入角速度时用短圆 $48n^4$，两个量不可混用 |
| [Mutzel 与 Tilloy，2026 年 6 月，格点谱函数证书](https://arxiv.org/abs/2606.09791v1) 和 [Lawrence，谱重构对偶](https://arxiv.org/abs/2408.11766) | 直接给正谱线性泛函做上端，避免由有限欧氏样本拟合谱形 | [FILTER](FILTER.md) 的目标为热谱的零频原子。余量符号来自可展开的归一平方，数值误差仍要有联合上端 |
| [Simon，Christoffel–Darboux 核及变分原理](https://arxiv.org/abs/0806.1528v1) | 利用指定点归一多项式的最小平方积分 | 在 $y=\cosh(b\omega)$ 上使用，支撑位于 $[1,\infty)$。给出同三矩两种零点质量，检验有限矩的边界 |
| [Anthropic 的 Lean 形式化说明](https://www.anthropic.com/research/formalizing-fermats-last-theorem) 与 [AlphaProof 公开方法](https://deepmind.google/blog/ai-solves-imo-problems-at-silver-medal-level/) | 先独立列出可核验的标量语句，再复核命题与原问题间的对应 | 本轮 20 条 Lean 仅覆盖数值代数恒等式。原作用、谱分解、量词以及外推均需另审 |

## 固定输入和归属

* [seed-envelope，8f572353](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/8f5723536f97bf1b46df15692ff1c6c0debdc027/research/seed-envelope-2026-12-03/math_tools/handoffs/2026-12-03/seed-envelope/README.md)。原 53 项 ZIP SHA256 `49c691a40f65aa3a1dedde10ca1d8d324afe8f2d64f7a611c28abb1780f4124e`。独立解包复跑，53 项原件全部纳入本包。
* [bridge-width，7c3201d5](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/7c3201d5873ff943b3a978e3a636ac7fd99244c2/research/bridge-width-2026-12-03/math_tools/handoffs/2026-12-03/bridge-width/README.md)。原 96 项 ZIP SHA256 `65f8c17d4d45538a06fbabde2a0de31e3bc334155b32d3c6bdb89edf1d967cff`。独立解包执行 `--full --lean`。该包用于对照换缝带宽。没有用观测到的换接率代替纯度，本轮推导不依赖其模拟。
* 原项目既有的时间插入和酉方向消元已经区分简并块导数与基向量变化。本轮将它接到同一短圆多个分离时距的归一平方和逐尺寸能量倒数。原整谱推导见 [上游压力和](../seed-envelope/CLOCK.md)。没有查到给出当前四维真实高耦合段统一预算的外部结果。
