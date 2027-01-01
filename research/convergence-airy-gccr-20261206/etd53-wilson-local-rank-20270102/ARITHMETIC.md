# AR · 从谱重数、仿射常数到三周长的正量

**原文核读 / PROVED-DRAFT** · 389 组 39 个 PDF 只对下列四篇的指定段落做证明核读。[索引与范围](OPENAI-MAP.md)。目标是分清“能读出特征值”“知道重数”“能控制整条链”三种断言。

## AR1 · 一次只读一个原子时，窗口要跟着变

[II，22647–22665](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/II/paper.tex#L22647-L22665) 处理两份正的缓增纯点测度。差的傅里叶配对被分解成紧支撑分布与有限测度。取支撑从 T 到 2T 的振荡测试，紧支撑项最终消失，剩下的有限测度项有 $O(T^{-1})$ 界。对固定的测度，频侧由快速衰减作控制收敛，读出单点重数。**这里的“固定”不能删。**

具体地，取 $\eta\ge0$，支撑在 $(1,2)$，积分一，约定频率不带 $2\pi$。有限正测度 $\mu$ 下，用对应频窗读 b 处原子，误差至多
$$
 \mu\{0<|x-b|<d\}+
 \|\eta^{(k)}\|_1(Td)^{-k}\mu(\mathbb R).
$$
直接在远区分部积分 k 次。取 $\mu_n=\delta_1+\delta_{1+n^{-2}}$ 和 $T=n$，读数趋向 2，原子仍为 1。即便对 Wilson 先乘热权使测度有限，右端的总质量正是另一个未知热迹。因此 [RC3](RECORD.md) 用闭窗投影与累计阈值，不试图从固定长度信号区别任意近邻的谱线。这个例子说明缺少一致性，不违反原文的分解假设下的逐测度结论。

## AR2 · 二阶信息失去的两个常数

[IV，910–966](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L910-L966) 的正规化行列式用 Hilbert–Schmidt 预解及二阶修正乘积。比较二阶对数导数后，还需在基点匹配值与一阶导数。对应到 Wilson 圆，先消去每格的自由能，再消去周期无关的重数常数。前者可以直接消去，后者必须留端点。以下结论不使用算术猜想或迹公式。

设 $s_i=2^is_0,\ w_i=V/s_i^3$，固定横截面和格距，$f(s)=\log Z(s)$。定义
$$
 R_i=2 f(s_i)-3f(2s_i)+f(4s_i)
 =\mathcal D(s_i)-\mathcal D(2s_i),\qquad r_i=R_i/w_i .
$$
这是非负量。任意仿射项 $as+b$ 被消除。用 $p_\alpha=e^{-s_i E_\alpha}/\sum e^{-s_i E_\alpha}$，
$$
 R_i=\log\frac{\sum_\alpha p_\alpha^4}{(\sum_\alpha p_\alpha^2)^3}\ge0 .
$$
这等于在概率 p 下对随机变量 $p_\alpha$ 用三次方 Jensen 的对数差。也有
$$
 R_i=\int_{s_i}^{2s_i}2(u-s_i)\operatorname{Var}_u(E)\,du
 +\int_{2s_i}^{4s_i}(4s_i-u)\operatorname{Var}_u(E)\,du .
$$
用 $F''=\operatorname{Var}$ 两次积分，正时间内由稍短热迹支配。公式只需实数幂的谱插值，未要求非整数周长有几何表示。

## AR3 · 单独结算末档的等价判据

记前 M 个 $r_0,\ldots,r_{M-1}$，末档 $A_M=A(s_M)$ 另算，假设 $A_0=O(1)$，$\mathcal P$ 是相邻正增量之和。则
$$
 \boxed{\mathcal P(A)=O(1)\quad\Longleftrightarrow\quad
 A_M=O(1)\ \text{且}\ \mathcal P(r)=O(1).}
$$
正向由 $r_i=A_i-A_{i+1}/8$，$\mathcal P(r)\le\mathcal P(A)+(\mathcal P(A)+A_0)/8$。反向对 $i<M-1$，$[\Delta A_i]_+\le[\Delta r_i]_++[\Delta A_{i+1}]_+/8$，最后一次上升至多 $A_M$。所以 $\mathcal P(A)\le(8/7)(\mathcal P(r)+A_M)$。M 为 1 时同样适用。于是 [CB](CUBE.md) 只需末端一对立方盒，整条链的内段可改查非负的三周长读数。此路**不需要** [VA2](VARIATION.md) 的 W。

等权 D 重根给 $R_i=0$、$\mathcal D=\log D$。即使要求唯一真空，取转移 $T=\rho I+(1-\rho)\mathbf1\mathbf1^\top/D$，$\rho=e^{-1/(s_M D)}$，$D\to\infty$，对 $u\le4s_M$ 有 $|\log\operatorname{Tr}T^u-\log D|\le4/D$，所有 $R_i$ 极小但末档费用增长。可令 $w_M=1,\ D=2^M$ 以保持锚点有界。故三周长消去了恰恰需要在端点另付的量。这是有限正传递对照，并非 Wilson 反例。

## AR4 · 看见扇区与计入所有副本

[VII，1206–1240](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/VII/paper.tex#L1206-L1240) 先证明测试位置的线性组合能分离各类型并张成所需矩阵。插入和在一条线上给标量，交换子部分消失，取对角矩阵单位后读出整数个副本。另在 [VII，3196–3235](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/VII/paper.tex#L3196-L3235)，先逐个识别在分量上为常数的剩余特征，再对其使用零均值，连续与尖点部分仍须分开。[XXII，1666–1689](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/XXII/paper.tex#L1666-L1689) 先以有限特征正交分离标准项，随后用保持不变的三角矩阵反演，才传给不可约项。

在 Wilson 里，平移与中心的特征投影只给第一层分离。在同一标签下做 m 份完全相同的表示，群作用在副本方向都是标量。已知归一字符无法判 m，未归一的全迹才带出 m；有限观测也可能只探到一个线性组合。要用探针 $v_a$ 代替整个低谱窗 P，须另证
$$
 P\Big(\sum_a |v_a\rangle\langle v_a|\Big)P\ \succeq\ cP,\quad c>0.
$$
这时 $\operatorname{rank}P\le\sum_a\|Pv_a\|^2/c$。每个指定基向量分别有非零重叠并不够，二维取唯一探针 $(1,1)/\sqrt2$ 即有盲方向。[FL4](FLOW.md) 给删键后的无限记录族一个子空间下端，[MP](MOMENTUM.md) 处理动量转移的条带可见性。两者尚未给出统一的有限探针预算。

[arithmetic.py](arithmetic.py) 核对三周长、仿射自由度、近重根以及矩阵单位失效对照。
