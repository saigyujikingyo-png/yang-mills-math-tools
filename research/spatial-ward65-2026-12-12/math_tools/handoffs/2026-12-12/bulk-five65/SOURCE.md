# 来源、原接口与新推导边界

## 十月原始接口

沿用 [OpenAI-YM-20261028 指定提交 3456e5e](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464) 与 [uv53 §2](../uv53/README.md) 的同一 Run。以下新增估计是纸面证明，未在 Lean 中形式化。提交用于确定已实现核的定义、分支和历史，未将新估计归于该提交。

* [Patch 第 29–99 行][patch] 的轴序路线、偏移权与 [第 100–185 行][tags] 的站标签、最优分支和备选预测。本文只在严格小规时对唯一最优分支微分，外围始终按真分支处理。
* [Block 第 32–72 行][joint] 的预测、站标签乘积及给定站标签后的键标签乘积、惩罚噪声。[第 123–155 行][normalize] 是相应的归一性。共同均匀种子的抽法保留相邻边的共同站点，未另抽独立原场。
* [History 第 120–134 行][branches] 的分支条件与 [第 204–242 行][history] 的层和累计历史。[Iterate 第 19–73 行][iterate] 的回拉递推是实际相邻正核的条件期望复合。
* [第 61 轮来源](../bulk-loop61/SOURCE.md) 收录群价格、路径、原核和先前参数。[第 62 轮日历](../bulk-two62/CALENDAR.md) 给 \(\beta_i\asymp\beta\)、各 \(J_i,L_i\)、\(K=J_r\) 和 \(T=\prod_{i=1}^rL_i\) 的允许范围。已用 [verify.py](../bulk-two62/verify.py) 对本地上述提交核查 26 份 Git blob 与 32 处指定片段。复核方法是在项目根执行

      python3 -B math_tools/handoffs/2026-12-12/bulk-two62/verify.py --source-root /path/to/OpenAI-YM-20261028

  本轮 [check.py](check.py) 不下载外部文件，也不要求本地另有该提交。

## 先前数学输入

| 输入 | 用处 |
|---|---|
| [LINEAR (1)–(3)](../strip-tilt59/LINEAR.md)、[PRODUCT (5)–(9)](../strip-tilt59/PRODUCT.md) | 真四维原作用的共同时间规与局部开路指数矩。(530) 单独核实横向周期任意大时只保留开路端点的投影。 |
| [LOG (205)](../bulk-loop61/LOG.md)、[GAUGE (162)–(169)](../bulk-box60/GAUGE.md)、[PROJECTION](../bulk-box60/PROJECTION.md) | 原盒小规、拼接、自由盒 Green 核，(550)–(555) 另外写出三维片的证明。 |
| [DIRICHLET (258)–(264)](../bulk-loop61/DIRICHLET.md)、[ENTROPY (265)–(268)](../bulk-loop61/ENTROPY.md) | 固定墙的真实 Haar 换元、条件强凸性、凸域对数 Sobolev 和单边惩罚得分。新用到的凸域平方传输估计在 (578) 前逐坐标证明。 |
| [TRACE (443)–(447)](../bulk-three63/TRACE.md)、[REJECTION (448)–(452)](../bulk-three63/REJECTION.md)、[REPORT (454)–(457)](../bulk-three63/REPORT.md) | (508)–(511) 的原建议来自分析侧，将局部逐层下确界扩展到无限级，按真实顶点框架补回所有未取轨道的群边。 |
| [COVARIANCE (391)–(397)](../bulk-three63/COVARIANCE.md)、[MEAN (398)–(405)](../bulk-three63/MEAN.md)、[GREEN (476)–(480)](../bulk-four64/GREEN.md)、[SMOOTH (484)–(486)](../bulk-four64/SMOOTH.md) | (512)–(527) 的内点有效方程、二阶差分误差与低秩迹近似。此处只需局部线性项有界，不依赖 [FLAT](../bulk-four64/FLAT.md) 的系数为零。 |
| [FISHER (415)–(419)](../bulk-three63/FISHER.md)、[BRIDGE (420)–(424)](../bulk-three63/BRIDGE.md)、[RESPONSE (460)–(464)](../bulk-three63/RESPONSE.md)、[REVERSE (474)](../bulk-three63/REVERSE.md) | 同一转移下的普通时间圆、亲和度与稍宽圆比较。新 (599)–(604) 直接按真实桥积分。 |
| [FRAME (218)–(223)](../bulk-loop61/FRAME.md)、[REPLICA (245)](../bulk-loop61/REPLICA.md)、[DIRECTION (313)](../bulk-two62/DIRECTION.md) | 单层站点速度、去除整体旋转、按列求和所需的非负路线权。 |
| [TRAIN (336)–(339)](../bulk-two62/TRAIN.md)、[SIGNAL (358)–(364)](../bulk-two62/SIGNAL.md)、[BROAD (365)–(366)](../bulk-two62/BROAD.md)、[INNOVATION (370)–(373)](../bulk-two62/INNOVATION.md)、[SCORE (374)–(378)](../bulk-two62/SCORE.md) | 真实累计历史的局部范围、重选规、整表二算子导数及一份大参考模。新 (583)–(593) 改算整列并匹配任一剩余类。 |
| [DENSITY (492)](../bulk-four64/DENSITY.md)、[RESTART (500)](../bulk-four64/RESTART.md)、[PATCH (505)](../bulk-four64/PATCH.md) | 全图可见信息量与重新起步的限制。对这些冻结结果的交叉核对见 [AUDIT](AUDIT.md)。 |

## 核对范围

本目录 (508)–(604) 按原 Wilson 律、平稳真空与真实推送分别声明结论。条件律可直接用于正质量方向的检验，但未把物理谱隙、固定物理距离的热迹上端或中间层重新起步列作先验。脚本中的有限线性、离散或 SU(2) 模型用于复核公式的方向、归一及退化情形。它们不是原四维 Run 的全尺度数值实验。

[patch]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/Patch.lean#L29-L99
[tags]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/Patch.lean#L100-L185
[joint]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/Block.lean#L32-L72
[normalize]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/Block.lean#L123-L155
[branches]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean#L120-L134
[history]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean#L204-L242
[iterate]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/GRID_APPROXIMATION/Iterate.lean#L19-L73
