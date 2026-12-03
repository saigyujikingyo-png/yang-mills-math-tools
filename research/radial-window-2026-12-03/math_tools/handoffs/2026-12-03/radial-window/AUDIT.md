# 固定材料与交叉复核

[主控 d05c814a](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/d05c814a1d72ed42ef5374a7e218be6438cad5e7/research/radial-contrast-2026-12-03/math_tools/handoffs/2026-12-03/radial-contrast/README.md) 的 225 项 ZIP 已核 SHA256 `249edaed056f3878353858f227e89ae0e738fae690aea93e060a10b026b902b3`。逐项和共享原档比较后在独立目录解压重放。含原四维格点的解析声明、无质量对照及 12 条 Lean 标量。附件另含已公开的单面得分稿 `scalar/shear_loop_score.md`，共 226 个固定输入。本包不合并更早统计事件。

* [seed27-proof](../corner-team/seed27-proof.md) 第 3–5 节的两种轴向混合、五邻边条件化及旧半墙误差成立。非零阶逆矩对不同时间词的张量索引没有重合。`uniform.py` 对 256 个耦合小区间、17985 组单位四元基收缩及旧漏向的校正次数逐项复算。
* [seed27-explore](../corner-team/seed27-explore.md) 第 3、7 节同层原配对和虚拟接触不可互换；先取 n=2 的平方根差再接原面传播是必要的顺序。`electric.py` 用整数和分数保留各次裸参数缩放，`verify_sphere.py` 用 140 组条件角积分、15 个棋盘和 19 个半带矩阵作数值比较。未把数值积分当作定理。
* [工具侧固定稿](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/600ad6d320b40690fa607981b4cae2b5c1e845ca/research/sector-cost-2026-12-03/math_tools/handoffs/2026-12-03/sector-cost/README.md) 的 ROOTS、COMMON、RADIAL、ORDER 已匿名核对，分别用于根判据、旧半墙次数和同期无隙对照。仅对该固定稿的式 (9)–(10) 提出[勘误](MERGE.md)，未直接改动他方文件。SECTOR 单参数极小极大允许零成本方向，不能用只扫正成本方向取得严格上端。单向新词与全表正交投影仍须分开。
* `radial.py` 对 40 个两倍几何合流表和 2 个短几何表作整数消元与分数二分，避免病态浮点求逆。`kernel.py` 对 112 个壳比较直接求和及两个指数和的独立积分，另测 4 个周期负号例。只有前一种消元给严格小表区间。
* 公共未付量为同一物理源的完整成本。单个有限表、若干位置的绝对响应、缩小的无隙控制值均不足以证明指定真空的质量间隙。

## 来源复查

2026 年 12 月 3 日，项目 `math_tools/tool.py feeds` 的 11 路 48 小时缓存摘要仍为 `2ae20b349b1bd4c8c0f7f8e4a836d9c0d113ab916c050684265a2a155b05ebbd`。包括 GitHub、arXiv 格点与数学物理、INSPIRE、OpenAI、Anthropic 和 DeepMind 公开方法。无新增可代替待证原场估计的公开材料。未引用任何未公开推理过程。

1. [NIST 10.32](https://dlmf.nist.gov/10.32) 的 K 积分给两变量乘积形式，以及正向 I 比的单调性。最小核验为 m=1 的指数分布和二阶对数导数。必须有正实 x，零点另取极限。
2. [NIST 10.25](https://dlmf.nist.gov/10.25)、[10.29](https://dlmf.nist.gov/10.29) 及 [10.31](https://dlmf.nist.gov/10.31) 用于 Bessel 方程、导数、零端展开。它们只解释连续壳。有限热圆取相位 \(\pi/3\) 可立即暴露有符号三项的误用。
3. [NIST 18.23](https://dlmf.nist.gov/18.23#E7) 的 Meixner–Pollaczek 生成函数按主控 ORDER 在基准 sech 权上使用。保留整段频率混合的总质量，不把它当作每个 Wilson 探针的自由场表示。
