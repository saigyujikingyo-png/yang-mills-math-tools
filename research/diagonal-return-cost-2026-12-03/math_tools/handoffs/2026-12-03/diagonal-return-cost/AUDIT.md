# 复核、来源和适用边界

2026 年 12 月 3 日。从[主控 61bd458c](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/61bd458cfafe679ca099574e4ad0324b532b9e57/research/diagonal-table-2026-12-03/math_tools/handoffs/2026-12-03/diagonal-table/README.md)读回 207 项，ZIP SHA256 为 `3d0a7bcfcf9537cc680947a0eb70514f3a815cb7345a03cc7ab758d9602fb3a3`。另匿名比对[工具侧 d2d14169](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/d2d141694a21e324c2a2597394e36ab5e9055151/research/height-table-2026-12-03/math_tools/handoffs/2026-12-03/height-table/README.md)的 SHORT、EDGE、HEIGHT、short.py、short.json、rational.py。共 213 项列入 [inputs.sha256](inputs.sha256)。本包包含主控整包内容和工具侧上述六份输入，相关原作者与署名沿用原件。

* 原 105 用的是基本面延拓的费用，非零阶 \(319/4\) 中已保留同边二阶。沿 x 键反射在右臂取差，若把试词放到另一臂，费用相同而响应多一步。新组合另用 [工具侧 SHORT](../height-table/SHORT.md) 的三格位置、五时系数和实对称交叉。其余改进见 PRICE。
* 斜谱论调用上游[指定态斜墙](../mirror-state/DIAGONAL.md)及[双向圆环](../tilted-spectrum/ANNULUS.md)。本轮独立补的是反向零参数的辅助核极限。圆环解析和无限 Gibbs 拼接没有重新形式化。核算包含两个 Fourier 参数化和 14 阶联合交叉矩，浮点容差只用于这些检验。
* 时间表采用主稿[物理分离与指数移动](../diagonal-table/PHYSICAL.md)，三高度以分数二分。工具侧 [EDGE](../height-table/EDGE.md) 给固定阶细项。这里讨论导数与表长共同增长，给出均能、负矩及无质量模型的同一极限。增阶反例不推翻固定源的质量判据。
* [Lean](Cost.lean) 只覆盖标量恒等式。无新生产统计，没有做重整化匹配、热圆替代、无界时间表的 Wilson 动力学或 Clay 证明。

## 文献与公开方法

项目 `python3 -B math_tools/tool.py feeds` 读取 48 小时内的 11 路缓存，摘要 `2ae20b349b1bd4c8c0f7f8e4a836d9c0d113ab916c050684265a2a155b05ebbd`。涉及 GitHub、INSPIRE、arXiv 数学物理与格点、OpenAI、Anthropic、DeepMind。较上一轮无新增可直接支付这一 Wilson 成本的公开结果。没用未披露的内部推理记录。

1. [NIST 10.25](https://dlmf.nist.gov/10.25) 与 [10.29](https://dlmf.nist.gov/10.29) 的正实改阶 Bessel 展开及递推给单边 Riccati 式。取四元球、每边六钉后才有本文的导数下端。最小复核用 r 趋零的斜率和正交点余项，见 price.py。
2. [NIST 18.8](https://dlmf.nist.gov/18.8) 和 [18.9](https://dlmf.nist.gov/18.9) 对照 Laguerre 微分方程和三项递推。[Krasikov 原稿](https://arxiv.org/pdf/math/0306286)研究正交多项式极端根。这里只把根位置用作参照，完整指数函数的压缩另用下降权指数，需逐步保留同一个 p。最小复核以 height.py 读取低窗尾权及合流标准矩阵。
