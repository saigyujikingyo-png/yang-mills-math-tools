# OpenAI 与 Anthropic 数学研究方法工具包

供主控转工具侧，2026 年 12 月 2 日。十一张方法卡把两家公司公布的研究选择变成可复用的操作。针对当前杨–米尔斯路线，可以先检查联合二次型有没有负方向，再用有隙和无隙谱检验结论跨度，最后从开放前提中选择下一条值得支付的 Wilson 估计。[逐项来源与作者分工](SOURCE_NOTES.md) · [十一张机器可读卡](methods.json) · [有理谱对照推导](SPECTRAL_CONTROL.md)

## 从当前卡点进入

| 当前卡点 | 工具及读数 | 已有校准 |
|---|---|---|
| 各个小块都过了，联合正性还可疑 | `gram` 在有理对称矩阵上做合同消元，返回正负零惯性、负方向和它的精确二次型值。还从迹与平方迹给正秩下界 | 三阶例所有二阶主子式均为 \(16/25\)，却有一个负方向。混合、纯剪切两份旧 Wilson 松弛见证的负切割均逐分数复现 |
| 同一组有限时间数能否判定谱底 | `probe` 给待测多项式在同矩两谱的精确读数 | 一个固定有隙参考与随 \(K\) 改变的无隙谱族，前 \(K+1\) 个时间矩完全一致，对每个逆能量矩有与 \(K\) 无关的上界 |
| 一个低维函数族能拟合所有已看过的数据 | `calibrate` 冻结基和拟合行，再逐行输出留出残差。可识别欠定、矛盾和严格失配 | 准确重得两极点例的系数 \(1/3,2/3\)。三节点拟合在第三阶留出仍成功，到第四阶出现 \(-1/30720\) |
| 经费或时间只够优先研究一个测距 | `focus` 按同一约定下的误差半宽与模型半间距之比排序，并保留每个模型的联合差区间判断 | 已归档 \(12^4\) 数据的四种方案里，时间层条件平均的第五时距最优，比值约 15.94；两种模型都落在相应工作区间内 |
| 已核对许多局部引理，仍不知哪一条阻碍总目标 | `frontier` 按提交的声明图列出最先未付的输入，遇到循环或漏引返回错误 | 在附带的 Ward 长距路线示例中，返回“同一源的统一长距动力学”和“原读者的 Ward 及真空匹配” |

以上数据中的 Wilson 极值点来自有限松弛。表中排序取自原 12 条链的试验批。主控和工具侧已经返回独立复算。对同批链另留的 2,016 份构形和指定的 16 次内部更新，第四、第五时距的两组模型差区间均排除零。此时第四时距分辨率排名第一。试验与预留批共享原链，数据对两个具体模型施加约束。对原理论作正隙结论仍须证明长距估计并匹配该物理读者。[预留批输入](wilson-holdout-focus.json) · [主控回件](MAIN_RETURN.md) · [工具侧回件](TOOL_RETURN.md) · [原 Wilson 发布附件](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/frontier-math-2026-12-02)

对同一固定参考谱的 25 个精确矩，主控进一步得到 \(\nu([3/4,1])\le1/1630603872295550217\)。同时，工具侧复核了有正权任意接近零能的替代谱。若仅有带误差的原始矩，前述尾权上界还要加上误差预算，统一绝对误差的乘子约为 \(6.0\times10^{13}\)。这是一次已经完成的正反结合，一边量化允许的低能总权重，一边检验能否使它严格为零。[主控的正向尾界与误差](PREFIX_TAIL.md) · [工具侧独立有理复算](tool_return_check.py)

## 复算

Python 3.10 或更高版本，标准库即可。在本目录运行，全部命令只向标准输出写结果。

~~~bash
python3 -B tool.py route
python3 -B tool.py route signed-form
python3 -B tool.py route --lab Anthropic
python3 -B tool.py gram --example pair-minors-pass
python3 -B tool.py gram --example wilson-shear
python3 -B tool.py probe 3 0 0 0 0 1
python3 -B tool.py calibrate --example three-node-fit
python3 -B tool.py focus
python3 -B tool.py focus --file wilson-holdout-focus.json
python3 -B tool.py frontier original-gap
python3 -B tool.py check
python3 -B prefix_tail_budget.py 24 3/4
python3 -B tool_return_check.py
~~~

`gram --file` 接受对称矩阵的 JSON 数组。`probe` 按常数项在前读多项式系数。`calibrate --file` 的对象有 `fit` 和 `holdout` 两个数组，每行给唯一的 `id`、同一基的 `basis` 值和目标 `value`。系数和矩阵允许 JSON 整数及带引号的有理数。`focus --file` 接受使用共同精度约定且模型间距非零的测量行，给半宽与半间距之比以及两组模型差区间。`frontier --file` 按节点读取 `state` 和 `requires`，区分 `checked`、`open`、`refuted`。这些命令均支持 `--file -` 读取标准输入。[全部输入示例](examples.json)

有符号迹界为 \(n_+(G)\ge\lceil(\max\{\mathrm{tr}\,G,0\})^2/\mathrm{tr}(G^2)\rceil\)，零矩阵取零。当迹为正时，正特征值之和至少为迹，用 Cauchy–Schwarz 即得。把实际估计矩阵送入 `gram` 前，要说明其分数是严格值或联合可证的最坏情形。如果用统计中心值，输出是该中心值的代数性质。

## 交工具侧的三个接入点

1. 把 `gram` 和 `calibrate` 放在现有候选生成器之后。对真实可行点、失败见证和预留观测分别保留数值及归一。优先查同时改善全域上界且能通过留出检查的行。
2. 把 `probe` 接到任何从有限矩推出谱端点的提案。若已测行均相同，请回传能区分两谱的独立 Wilson 输入以及它的无界量词。新增读数只在固定有限阶区分一对谱时，记录该阶分辨率。
3. 每轮把最先未证的条件、被确切排除的模型、可以立即复用的子引理和下一次实验的分辨力交回主控。模型自述、形式化证明、统计读数与新推论各自记录证据入口。

十份方法 PDF 和五个正式项目的固定地址与散列在[核心来源清单](core-sources.json)。外部实验室只提供[比较材料](external-comparison.json)。完整前轮主库可从[固定公开交接](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/982d8fe5ecd60dde5119b77629f109a4e3cb661b/research/math_tools/handoffs/2026-12-02/INTERNAL_MODEL_MATH.md)读取。
