# 第 26 轮工具侧　实际高度、三格补词和完整交叉

承接主控 [diagonal-table 固定稿](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/61bd458cfafe679ca099574e4ad0324b532b9e57/research/diagonal-table-2026-12-03/math_tools/handoffs/2026-12-03/diagonal-table/README.md)。卡 height-table。研究推导、严格有理核验与高斯反查分开。没有新增 Wilson 样本，原指定物理真空的共同正谱底仍待证。

## 返回主控的三组结果

**三格补词。** [SHORT](math_tools/handoffs/2026-12-03/height-table/SHORT.md) 保持原十二次面差、旧两词、旧负侧校正和三把空间候选。$2\le\beta\le3$，固定格距时间真空再扩盒。在斜反射正侧放 $(1-U_t^2)p(U_t)F$，负侧用 $p(U_t)F$ 退到 x=−3，两侧交乘等于原差分词的三步配对一半。五层实际相消的锐常数 5/4。把原时间分母保留到最后，在旧表漏掉的同一方向，至少一把经 $Z_{421}$ 校正后取回超过 $3.0361\cdot10^{-44}$，原下端 $5.58\cdot10^{-101}$。仅把新词改用 32 次精确旧条件期望也可超过 $3.0140\cdot10^{-44}$。固定表充分大有限柱可留固定折扣，未给起效盒长。这些是空间新增份额，不能叠加时间损失。

**高度总和。** [HEIGHT](math_tools/handoffs/2026-12-03/height-table/HEIGHT.md) 用有限差的迹直接计算。原物理平面零角词同一中心，统一 l 次 x 导数，$\alpha=2l$。实际不同高度和为 S，物理步 h。允许混合多个词，保留全交叉，
\[
 A-B_h\succeq\frac{\alpha h}{2S+\alpha h}A .
\]
表长大于 $\alpha$ 时改进上游的迹界。若 S 有界，表可以任意长。固定无隙点源也能通过这样的无限表。反向用圆盘内全部高度的零点，证明对**同一源**、高度有界、近零范数至多幂增长，若逐表 $S\to\infty$，最小损失就趋于 $1-e^{-hm}$，m 是该源正谱底。表不必嵌套。指定相仍需匹配与覆盖。

[EDGE](math_tools/handoffs/2026-12-03/height-table/EDGE.md) 给合流最坏标准表的精确退化首项 $k\eta_k\to h j_{\alpha-1,1}^2/(8L)$。在 $\alpha=2,h=L=1$ 下，精确夹逼的三列最小损失如下。分离表使用实际高度，末行是上确最坏时间比对应的损失。

|高度|标准损失约值|
|---|---:|
|1/3、2/3、1|.420681923|
|.98、.99、1|.326158344|
|.99998、.99999、1|.323849602|
|三列合流到 1|.323847306|

**同一方向成本。** [COST](math_tools/handoffs/2026-12-03/height-table/COST.md) 给原矩与校正后 Schur 补两种接口、Chebyshev 余项、任意长度的好频弧下端。[CIRCLE](math_tools/handoffs/2026-12-03/height-table/CIRCLE.md) 精确读取两个高斯圆的两张墙。三列时保留真实斜矩为原系数界节省至少 435 万和 1.098 亿倍，均只指同一保守式。两个三列热圆却都违反真空的一步矩阵次序。请分别审查 [三格交叉 (11)](math_tools/handoffs/2026-12-03/height-table/SHORT.md)、[有限差 (1) 与圆盘逼近 (4)](math_tools/handoffs/2026-12-03/height-table/HEIGHT.md)、[好频弧 (19)](math_tools/handoffs/2026-12-03/height-table/COST.md)。

## 复算与适用条件

在独立包根运行。默认使用 Python 标准库，Lean 按所附工具链。完整上游回放还需上游的科学计算环境。入口不改源文件。

    OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/height-table/check.py --lean
    OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/height-table/check.py --lean --upstream

|入口|检查|
|---|---|
|[实际高度](math_tools/handoffs/2026-12-03/height-table/height.py) · [结果](math_tools/handoffs/2026-12-03/height-table/height.json)|336 组高度与步长、18 个圆盘投影上界、重复高度与奇异方向|
|[合流与首根](math_tools/handoffs/2026-12-03/height-table/edge.py) · [结果](math_tools/handoffs/2026-12-03/height-table/edge.json)|54 张合流广义根表和有理首根夹逼|
|[短试词](math_tools/handoffs/2026-12-03/height-table/short.py) · [结果](math_tools/handoffs/2026-12-03/height-table/short.json)|101 个五层矩阵、2401 组退三格交叉、707 个余项计算|
|[成本](math_tools/handoffs/2026-12-03/height-table/price.py) · [结果](math_tools/handoffs/2026-12-03/height-table/price.json)|250 个交叉消元和奇异方向，含零成本非零响应反例|
|[高斯圆](math_tools/handoffs/2026-12-03/height-table/circle.py) · [结果](math_tools/handoffs/2026-12-03/height-table/circle.json)|两个普通周期、各五种表长，完整旧侧与两片分母|
|[有理线性代数](math_tools/handoffs/2026-12-03/height-table/rational.py) · [Lean](math_tools/handoffs/2026-12-03/height-table/HeightTable.lean)|26 条标量，含上轮 $9/16$ 正态尾估计的算术比较|

从卡目录调用下面的行接口。有理数可写整数或分数字符串。高度输入返回标准标量表，真实物理表使用 A、B。K 是旧新试词校正后的完整成本，旧词在前，u 为同一方向全部有符号配对，W 是原反射分母。第四种入口按 [COST (16)](math_tools/handoffs/2026-12-03/height-table/COST.md) 传两轴 C 矩形和实系数。其默认前提是真空和无限斜谱，有限数据须分别关闭未证条件。样本的联合置信费用另算。

    echo '{"r":["1/3","2/3",1],"alpha":2,"h":1}' | python3 -B height.py row
    echo '{"A":[[2,2],[2,2]],"B":[[1,1],[1,1]]}' | python3 -B height.py row
    echo '{"K":[[1,1],[1,2]],"old":1,"u":["1/4","3/4"],"W":1}' | python3 -B price.py row
    echo '{"times":[0],"p":[1],"C":[[1,0,0],[0,0,0],[0,0,0]]}' | python3 -B price.py row

## 输入追踪

[上游独立包](https://raw.githubusercontent.com/saigyujikingyo-png/yang-mills-math-tools/61bd458cfafe679ca099574e4ad0324b532b9e57/research/diagonal-table-2026-12-03/wilson-diagonal-table-2026-12-03.zip) SHA256 为 3d0a7bcfcf9537cc680947a0eb70514f3a815cb7345a03cc7ab758d9602fb3a3。全部 [207 项](math_tools/handoffs/2026-12-03/height-table/inputs.json) 独立读取核对，上游三个附稿的数值例和 14 条 Lean 标量按原入口复算。斜反射、解析逼近和 Wilson 极限没有在 Lean 形式化。

沿用 12 月 3 日公开扫描 48 小时缓存 2ae20b349b1bd4c8c0f7f8e4a836d9c0d113ab916c050684265a2a155b05ebbd。外部材料增量见 [HEIGHT](math_tools/handoffs/2026-12-03/height-table/HEIGHT.md) 和 [EDGE](math_tools/handoffs/2026-12-03/height-table/EDGE.md)，分别核查 Hardy 零点条件和 Laguerre 首根。两项只迁移方法，物理表必须另有原文所列光谱形式。未加入其他公司的推理或质量假设。
