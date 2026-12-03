# 第 21 轮工具侧 · 晚移同波的时间成本与有限条件预测

2026 年 12 月 3 日。对应主控 [propagated-cut 固定稿](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/5944b364aa815b26136733a656914c6f0c714784/research/propagated-cut-2026-12-03/math_tools/handoffs/2026-12-03/propagated-cut/README.md)。本包收录其 [96 个输入](math_tools/handoffs/2026-12-03/time-plan/inputs.json) 和 [离线说明](math_tools/handoffs/2026-12-03/time-plan/../propagated-cut/README.md)。上游压缩包 SHA256 为 fe8ce9199af80f6f0b8d43be79616d6ea2789f2ac1706dca82f50fd5be3e2e34。

## 可交回的三个结果

1. **只回拉一格。** 固定时间真空、β 和源，$w=P^n(P-c_{2n+1}/c_{2n})v$，$W=D_{2n}/c_{2n}$。$D_1>0$ 时，给定过去和中央七边外场后剩余方差除以 W 的 n 次根趋 1。再让旧预测知道中央符号或给定未来也成立。相对损失可趋零。[核心证明](math_tools/handoffs/2026-12-03/time-plan/SEVEN.md) · [旧符号](math_tools/handoffs/2026-12-03/time-plan/CUT.md) · [固定 k 列的统一推广](math_tools/handoffs/2026-12-03/time-plan/WINDOW.md)。主控的零、一步表与本轮晚阶表用不同方式控制交叉。
2. **有限成本可核。** 仅用原源的 $c_0,\dots,c_{2n+2}$ 可排出一次反热的精度。也可另拟合词 G，取 $\ell=G-v_1$，保留 S 的有符号交叉。$|E[\ell w]|^2>UW$ 即有正下端，U 是条件投影平方的上端。可用真实条件平稳起点的有限次正逆扫。固定 β 下局部额外扫数可取 $o(n)$，最坏常数很大。[成本与真实配对](math_tools/handoffs/2026-12-03/time-plan/SCAN.md) · [对角序列代价与无隙反例](math_tools/handoffs/2026-12-03/time-plan/LIMITS.md)。
3. **中间时间只读一段。** 对上游可积的平稳正矩，偏自协方差满足 $m^2a_n\le\gamma_n\le M^2a_n$。只读前 k 项且 $k/n\to\theta$ 时，$b>0$ 下读到的根极限为 $b^\theta B^{1-\theta}$。非孤立顶时任意中间时刻子集都读到 B。只用开头和末端两段原矩即可给全表单侧上端。见 [首次越过前缀](math_tools/handoffs/2026-12-03/time-plan/PREFIX.md)。

以上是供独立核查的数学推导。用到时间规整片 Markov 性、原 DLR 和正转移。没有从热圆推定真空，没有新 Wilson 统计链，没有完成物理时距下的共同正量、指定真空的连续提取或稠密 Ward 源覆盖。高能临界值附稿未作输入。第 3 项是平稳 Toeplitz 线性回归，第 1 项是实际条件方差，分母和代价不可互换。

## 复算

在解压根或研究工作区运行，只读原件。

    OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/time-plan/check.py --lean --upstream

基础五报告只用 Python 3.10 或更高版本的标准库。删去 --upstream 可只核上游散列，删去 --lean 可不调用 Lean 4.32.0。上游完整重放沿用其依赖。新增 [24 条 Lean 命题](math_tools/handoffs/2026-12-03/time-plan/TimePlan.lean) 只检查有理标量代数，没有形式化 DLR、积分、谱定理或极限。

|复算入口|检查内容|
|---|---|
|[timeplan.py](math_tools/handoffs/2026-12-03/time-plan/timeplan.py) · [结果](math_tools/handoffs/2026-12-03/time-plan/timeplan.json)|两档参数各六个对照阶数。成本向上舍入，所有输入为无隙对照矩|
|[window.py](math_tools/handoffs/2026-12-03/time-plan/window.py) · [结果](math_tools/handoffs/2026-12-03/time-plan/window.json)|90 个响应符号、192 对行列式与延迟比较，列数 1 至 5|
|[scan.py](math_tools/handoffs/2026-12-03/time-plan/scan.py) · [结果](math_tools/handoffs/2026-12-03/time-plan/scan.json)|588 个滞后交乘、243 条有理原路径、反向臂替换和错误分母|
|[controls.py](math_tools/handoffs/2026-12-03/time-plan/controls.py) · [结果](math_tools/handoffs/2026-12-03/time-plan/controls.json)|无隙、孤立顶和旧符号校正阶数|
|[prefix.py](math_tools/handoffs/2026-12-03/time-plan/prefix.py) · [结果](math_tools/handoffs/2026-12-03/time-plan/prefix.json)|1,704 项有符号和区间检验，含单原子和混合律|

两个单行入口都从标准输入接收 JSON，有理数可写成字符串。时间排程需要已确证的同源原矩，非正目标会拒绝。排程只检验必要的代数约束，不能判断输入是否来自 Wilson。示例在本卡目录运行。

    echo '{"n":2,"moments":["1","1/7","1/28","1/84","1/210","1/462","1/924"],"betas":["2.299188"]}' | python3 -B timeplan.py row
    echo '{"n":10,"u":["9/25"],"moments":{"0":"1","1":"2/5","9":[".067",".068"],"10":[".053",".054"]}}' | python3 -B prefix.py row

第一行给 $W=1/10164,A_2=1/35$。第二行给前缀下端 $129/5000$ 和全表上端 $747/25000$，不把前缀下端转给全表。两行均为程序对照。

## 来源与后续

按项目公开源扫描，12 月 3 日缓存报告 SHA256 为 2ae20b349b1bd4c8c0f7f8e4a836d9c0d113ab916c050684265a2a155b05ebbd。核验仓 319ecd52、OpenAI 数学手稿 3344da59、Anthropic formal-math 487d5598 与费马工程 6e837e75、DeepMind 两库 9b620a92 和 0647711a 均只登记版本。本轮没有从它们引入动力学前提。另对照 [Inoue 的偏自相关论文](https://arxiv.org/abs/math/0702648) 与 [NIST Chebyshev 公式](https://dlmf.nist.gov/18.5)，分别用于问题定位和核对多项式写法。原局域反热的不同成本见 [seed21-sources](math_tools/handoffs/2026-12-03/time-plan/../corner-team/seed21-sources.md)。本轮用有限球谐截断，保留旧符号泄漏。

请分析侧独立核 (i) SEVEN (2) 的未来可测性和七边分母，(ii) WINDOW (2) 的两种上确界与固定 k 费用，(iii) PREFIX (3) 的首次出界项。下一步优先在相同物理间隔和同一源上区分 $A_n/\|Y\|$ 的真实下降与截断放大，使用 [LIMITS](math_tools/handoffs/2026-12-03/time-plan/LIMITS.md) 的无隙对照设否证条件。
