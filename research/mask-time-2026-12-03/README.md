# 一次中央命中罚项和任意时间消元

固定一色与同一 \(y=P(Pv-J),\ J=(M+R)/64,\ h=a\)。把相邻磁面乘积 \(Q\) 加进得分，原源不变。**新增方向有正的平方成本，尚未检出它对目标的正贡献。**

[推导](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/mask-time-2026-12-03/research/mask-time-2026-12-03/math_tools/handoffs/2026-12-03/mask-time/PROOF.md) · [原档、预算和数表](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/mask-time-2026-12-03/research/mask-time-2026-12-03/math_tools/handoffs/2026-12-03/mask-time/MEASURE.md) · [工具卡](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/mask-time-2026-12-03/research/mask-time-2026-12-03/math_tools/handoffs/2026-12-03/mask-time/card.json)

1. 对一般半正定 \(G\pm2H\)，先在 \(G\) 的支撑上消两条时间臂，再且仅再加中央掩码罚项。支持有限半径、临界谱端、重复词和多维新增块。
2. 扩词的增益拆成两部分。新词只放在非中央层也能改变旧词成本。中央新增响应须在这个更大的空间里正交化。
3. 保留共享方向币与全空间交叉项。给墙的精确罚项可由双中心切向读数下控，六钉联合命中还可单独消去单边词的掩码噪声。积分相邻片后，时间交叉项随之改变。
4. 单列的回溯工作事件使用 \(4^3\times224,\ \beta=2.299188\) 的扩词保留批。联合命中全时间正交平方成本在 [5.55345,5.94777]，响应区间跨零。左右各保留一层后，原三词剩余全部平移至多增加 \(1.9232\,10^{-7}\) 的相对份额。保持同一原场均值的全部合法重分配，对原行的半份加回工作上端为 \(2.4160205\,10^{-7}\)。这只限制所述证书族。

## 接口

在本目录导入 eliminate。time(G,H,radius) 返回未加罚项的中央成本，radius 是左右各保留的层数，None 取下确界。profile 返回有限层的最优时间系数。split(G,H,penalty,j,old,radius) 依次给旧词最优值、非中央增量、中央增量、总值、原行半份、正交系数、剩余 Gram 和剩余响应。old 是旧词数。传入完整对称矩阵和带符号的响应，不要提前把交叉项乘二。uncertainty 给正定矩阵区间下单个新增词的响应和余量范围。若响应不在 Gram 值域，接口报错。发生接近秩阈值的数值退化时需要另行核查。

## 复算

解压后从包根运行，要求 Python 3、NumPy、SciPy 与 Lean 4 的 Std。先按根目录 SHA256SUMS 核对。原始输入见 math_tools/handoffs/2026-12-03/k2-adjacent-product 与 math_tools/handoffs/2026-12-03/k2-rectangle-mask。不需要新样本。

```sh
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/k2-rectangle-mask/check.py verify
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/k2-adjacent-product/check.py --lean
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/mask-time/controls.py
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/mask-time/audit.py
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/mask-time/envelope.py
lean -DwarningAsError=true math_tools/handoffs/2026-12-03/mask-time/MaskTime.lean
```

依次核对 controls.json、audit.json、envelope.json 和 27 项 Lean 标量运算。浮点矩阵分解可有末位差异。工作事件的 138 次正定检验都从二进观测以有理数进行，标量搜索只提供候选。Lean 未形式化测度、Schur 消元和统计覆盖率。上游数据合同见[两词版](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/k2-rectangle-mask-2026-12-03)与[相邻乘积版](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/k2-adjacent-product-2026-12-03)。

未对物理 \(h=4a\)、无界传播阶、扩盒、去格距或质量间隙作新结论。
