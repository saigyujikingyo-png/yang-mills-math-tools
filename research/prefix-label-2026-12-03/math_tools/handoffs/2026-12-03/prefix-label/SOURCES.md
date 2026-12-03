# 来源和本轮的验证范围

2026 年 12 月 3 日。三个固定包分别独立下载、核过归档散列、载荷与本机源文件，并在独立目录运行其附录与 Lean 检查。共用输入只收一份，另补原链重建所需文件。见 [132 项输入](inputs.sha256)。

| 固定稿 | ZIP SHA256 | 原算术 |
|---|---|---:|
| [neutral-tilt，e7282d19](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/e7282d19f96d15bf2f2d6d3e18a33f90bdb9f394/research/neutral-tilt-2026-12-03/math_tools/handoffs/2026-12-03/neutral-tilt/README.md) | `93b8c47a804b3b8a9f2e0b11c55cf983ea1659e9583babf9d48e4cec9660e066` | 16 |
| [face-noise，79b61fbb](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/79b61fbb814b64a46afad04d87b2cf15d54be8c5/research/face-noise-2026-12-03/math_tools/handoffs/2026-12-03/face-noise/README.md) | `64e5b1641825ae561d174b505bfb9b219fa65a67053a00252ce9e5ed49e72de2` | 18 |
| [strip-gram，5d26ac06](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/5d26ac06be2b24cc0cc5adc150b5d07438e374f3/research/strip-gram-2026-12-03/math_tools/handoffs/2026-12-03/strip-gram/README.md) | `4e63f59dc9df9626078fd21e33f731b4d036b37440558416ed4d391b2511f8fd` | 25 |

本轮沿用 [circle-pins 固定发行](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/circle-pins-2026-12-03) 的普通五周期种子与合约。没有改变采样调度。原始九列在输出新列之前逐条核对。新实格结果仅为回溯分析。

## 定向检索与移植

GitHub、INSPIRE、arXiv 的候选按项目 48 小时刷新周期共用。`python3 -B math_tools/tool.py feeds` 的当轮输出 SHA256 为 `b71e20bdfda07edd564dabe5806dc7616fb2344bcc40a232b0d765f577ab7413`。另按条件比、带频率和高斯障碍查阅以下作者原文。

* [Bernoulli Race Particle Filters](https://arxiv.org/abs/1903.00939) 的随机权选择要求非负因子和可独立重抽的硬币。[LABEL](LABEL.md) 把条件单边密度写成受控正混合，按每次重新择圆的方式得到后验符号。原文不提供 Wilson 条件场混合率。小试验用两个有限三球外场混合直接积 Bessel 函数，核对接受率和插值对数。
* [Sason 和 Verdú 的 f 散度比较](https://arxiv.org/abs/1508.00335) 以标量生成函数支配推总体比较。这里在两个密度的局部等权混合下展开，并保留有符号三阶和四阶尾。反例使二阶量有界而对数损失无界。三圆的相对熵恒等式及热耗散归上游。硬前缀与消除对数端点后的系数由本轮另推。
* [Marvian 和 Spekkens 的群协变模分解](https://arxiv.org/abs/1312.0680) 对照了群作用下的模式分解和协变处理。这里在循环群直接分解正算子，保留未命中质量并将位移频率和原角布局相连。原文不推出 Wilson 的角极限或非消失事件。小试验包括 150 个有限字符与 54 个高斯窗口检查。
* [Sheffield，Gaussian free fields for mathematicians](https://arxiv.org/abs/math/0312099) 第 2.4、2.6 节给高斯 Hilbert 空间和条件独立的背景。[BLIND](BLIND.md) 用带质量的两片协方差另算可见方差、全部非线性事件的盲区及恢复试验。检验中使用单个标量源，未声称已移植到非阿贝尔物理极限。
* OpenAI、Anthropic 公开数学成果及实现版本沿用[同日核读清单](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/a54643851b108677f809567df444fd941c776803/research/cycle-entropy-2026-12-03/math_tools/handoffs/2026-12-03/cycle-entropy/SOURCES.md)。这次实际采用有限尺寸量与极限传递分列、先测错误几何、独立算术与代码对照。这里只归纳公开材料中可核查的办法，对未公开内部过程不作推断。

[主控固定带 Gram 上端](../strip-gram/LIMIT.md) 和 [最优命中率](../strip-gram/SHARP.md) 已给固定带的锐系数。本轮给平移整个带的短证和另一条带增量 Fourier 包络。并行 [单频二阶矩试验](../corner-team/seed11-sources.md) 的公式与本轮分开比较。事件上确界的原始等价归 [ONE_SHIFT](../strip-gram/ONE_SHIFT.md)。本轮的新步骤是固定一次空间随机平移后仍保留等价、条件反演、真实高斯受限字典与一条可读的恢复事件。[30 条新增 Lean 算术](PrefixLabel.lean) 只核标量系数、差分、次序和六层逆核。正测度极限、原作用辨认及统计推断均未形式化。
