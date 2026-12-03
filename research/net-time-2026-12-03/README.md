# 第 29 轮工具侧　两个正时距的净响应和时间成本

**可用的量。** 两根空间反射轴加一根中央边的分部积分，精确消去所有加性单面。一次交替时间求和把剩余响应转为一步损失。不需先给谱隙来证明这个成本上界。连续短带另有离散逆损失的单壳比较。四格盒旧数据重读给出一批跨零、一批过零的最弱方向检验。

| 入口 | 交出的量 | 限制 |
|---|---|---|
| [双奇投影和两臂](math_tools/handoffs/2026-12-03/net-time/EDGE.md) | (1) 旧表正交，(2) 单个反向电力读出净响应 | 任意单面函数的加性闭包，未消去所有面的联合函数 |
| [时间定价](math_tools/handoffs/2026-12-03/net-time/PRICE.md) | (4) \(2Y^*(I-P)^{-1}Y-K\preceq G_0-G_1-G_1^*\)，(5) 四色扩表 | 时间真空。\(G_0\) 要用完整得分的真实同帧平方 |
| [回溯数据](math_tools/handoffs/2026-12-03/net-time/DATA.md) | 两组原 \(4^3\times224,\ \beta=2.299188\)，目标 \(Pv,P^2v\) 的完整交叉 | 旧梯和平衡假设，非新链确认 |
| [物理短带](math_tools/handoffs/2026-12-03/net-time/SHELL.md) | (7) 求导末项，(8) 离散逆比较，(9) 可见底等式 | 同一零角布局，逐表匹配后扩表，未套给裸面 |

扣去全部旧单面后，40 条和 64 条各自的两个独立时距都有乘积试词响应。两把合成试词控制全部时间组合时，40 条的行列式区间含零，64 条的最弱净空间份额工作下端 \(7.90056\times10^{-7}\)。同一条旧 v 加第一折角，以交替法付清时间成本，最弱时间份额下端依次 \(1.04808\times10^{-6}\) 与 \(2.51438\times10^{-6}\)。后两数含一个旧方向。两批一起读的名义风险上端为 .05611349。完整热修正和失败行都见数据页。

## 可以直接接入的检验

[alternate.py](math_tools/handoffs/2026-12-03/net-time/alternate.py) 接收有理数或分数字符串。输入 A 为目标分母，K 为净条件像 Gram，E 的行是净试词、列是目标。G0 和 G1 是完整分部积分得分的同层及相邻层矩阵。若另有旧表，old_cost 为旧方向的时间损失 Gram，old_response 为旧表与目标的时间损失交叉。只在旧表与净条件像原内积为零时合用。全部列先用同一选定基变换。输出含空间、净时间、合计和扣除目标份额 eta 的原矩阵。示例从本目录运行。

    echo '{"A":[[1,0],[0,1]],"K":[[1]],"E":[[0,1]],"G0":[["5/3"]],"G1":[["-2/3"]],"old_cost":[["3/4"]],"old_response":[["3/4",0]],"eta":"1/2"}' | python3 -B alternate.py row

此例只用新行会漏掉第一方向。加旧行后得到对角 \(3/4,1/2\)。真空 AR(1) 协方差 \(x^{|i-j|}\) 的完整得分
\(S_t=((1+x^2)X_t-xX_{t-1}-xX_{t+1})/(1-x^2)\)
对所有非本片线性场正交，中央像是 \(X_t\)。它使 (4) 取等。40 个参数各用一至三份重复列，价格完全相同，要求再多 .001 就失败。此例中空间读满时，时间损失仍可任意小。程序拒绝四种不相容输入，不能从有限矩反证或证明完整 Wilson 路径假设。统计区间不能只把点估输入上述接口，须像本次[有理余量](math_tools/handoffs/2026-12-03/net-time/combine.py)那样计费。

## 离线复核

从解压根目录运行。Python 3.10 以上、NumPy、SciPy。Lean 按随附版本，复矩阵对照另需 g++、C++17。上游完整回放沿用原依赖。所有复核默认不更新报告，编译使用临时目录。固定版本包含原三份旧读数和 16 条缝合梯，复算不依赖网络。

    OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/net-time/check.py --lean
    OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/net-time/check.py --lean --fixture --upstream
    OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/net-time/check.py --spot
    OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/net-time/check.py --replay --jobs 8

首行核 285 个上游文件、两份选择记录、六份报告及 26 条 [Lean 标量恒等式](math_tools/handoffs/2026-12-03/net-time/NetTime.lean)。Lean 不覆盖算子分析、抽样及动力学。第二行含独立复矩阵、原热浴系数、旧梯、[主包](math_tools/handoffs/2026-12-03/net-time/../sparse-time/README.md)和[补件](math_tools/handoffs/2026-12-03/net-time/../corner-team/seed29-calibrate.py)。第三行按每批第一条路径复验，最后一行才重建每条旧链。逐位对齐依赖与原版一致的编译器和浮点环境。

## 来源、筛除与下一步

2026 年 12 月 3 日复核 [sparse-time 固定版](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/689ef3dd541bf9d9702bb07d72c8dc42eb74785c/research/sparse-time-2026-12-03/math_tools/handoffs/2026-12-03/sparse-time/README.md)的 269 项、[独立补件](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/c8b14b4baa8be480c571c60e8864ff45a82a9a23/research/sparse-time-2026-12-03/math_tools/handoffs/2026-12-03/corner-team/seed29-calibrate.py)及[相关来源](math_tools/handoffs/2026-12-03/net-time/../corner-team/seed29-sources.md)。项目公开源扫描摘要为 4b0bca062f6bd0c2716125644365a0cc01cd1ba909885c23da9e423273a72582。本轮外部方法限于条件积分、零均值控制和特殊函数，链接与复查办法在各页。没有引用模型公告充当证明。

下一批宜先冻结异面距离和相对位置，保留 \(G_1\) 的符号，逐次扫测 \(G_0\)，并在更大盒放弃本次四格投影恒等式。先检验同一物理时距、同一真空下所有方向的净下端，再问能否随表长控制最小份额。若一把词在某个方向失效，先增加内部相对位移，不能只加它的复制列。未获得指定物理族、无界晚阶和全源共同的正隙。
