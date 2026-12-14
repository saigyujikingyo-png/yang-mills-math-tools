# 第 101 轮　用一只有限参考圆估计真实 Wilson 热迹

**正质量间隙仍待证明。** 本轮给出一个参考圆的构造、受限积分到原热表的误差，以及足够取得共同正指数的两个检验。第一个检验对 \(SU(2)\) 把参考格边长的对数控制为 \((\log R)^{1+o(1)}\)。第二个检验使用八种普通盒。两者还缺真实四维低温估计。所有证明都以列出的十月构造和前轮纸面推导为前提，没有整体形式化。

## 1　一个只在有限层上做的试验

固定一份 [十月指定历史](math_tools/handoffs/2026-12-12/physical-rg83/INPUT.md)，\(R=R_p\) 为允许的四方体物理边长。在 [COST (23)–(26)](math_tools/handoffs/2026-12-14/physical-reference101/COST.md) 的 \(m,j\) 层取 \(k\mid d_m\)，\(k\le\sqrt{d_m}\)。取一列 \(k\to\infty\)。时间从 \(R\) 缩为 \(R/k\)，保持本盒原作用参数。

1. 用 [PILOT (17)–(21)](math_tools/handoffs/2026-12-14/physical-reference101/PILOT.md) 的有限路径和单点旗罚在第 \(j\) 层启动。以终层平坦场的两根边 Hessian 回读实系数，命中时钟的 \(b_m\)。输入路径要在指定绝对误差内。层间距和路径字典可以很大。这里无需读取更细原格的实测温度，没有给出取得十月路径系数表的实际复杂度。
2. 在短圆测量层取场 \(V\)。以沿时间重复 \(k\) 次的长场 \(V^{[k]}\) 计算上述参考密度，取 \(1/k\) 次幂。**只在局部合格域 \(E'_k\) 上归一**。取同一短圆上两条对径带 \(C,D\)，两带合计有 \(R^{3+o(1)}\) 根边。记它们的联合密度为 \(p(c,d)\)，\(A=\sqrt p\) 逐点开根。
3. 实际原热表上的物理空间长度是 \(T=R^{1+o(1)}\)，短时长仍为 \(T/k\)。[两带上界 (28)](math_tools/handoffs/2026-12-14/physical-reference101/TWO.md) 给
\[
 (1-1/k)\log\mathscr Z_0(T/k;T^3)
       \le -\tfrac1k\log\operatorname{Tr}A^{2k}+o(1)
       \le -2\log\|A\|_{\rm op}+o(1).
\]
\(\mathscr Z_0\) 按真实首根归一，所有正能根、零能重数和中心扇区均在。长圆的循环积分以正反两个次序作比较，不要求粗化后还有正转移。

沿同一列的无界子列，若下表任一项除以 \(\log k\) 的下极限严格小于 \(3\pi/\mathrm B(1/2,1/4)=1.79721035\ldots\)，按 [COST (27)](math_tools/handoffs/2026-12-14/physical-reference101/COST.md) 和 [第 92 轮](math_tools/handoffs/2026-12-13/physical-spectral92/ROOF.md) 即有各指定支撑相的公共正隙。

| 待付的量 | 可用读数 |
|---|---|
| \(-2\log\|A\|_{\rm op}\) | 任一乘积试律和 \(p\) 的亲和度，取负二倍对数给上端 |
| \(I(C:D)\) | 完整两带互信息，不能用压缩后的小数代替 |
| \(-\log\operatorname{Tr} A^4\) | [无长度损失 (32)](math_tools/handoffs/2026-12-14/physical-reference101/TWO.md) 与 [两对换序的后验位 (30)–(33)](math_tools/handoffs/2026-12-14/physical-pilot101/README.md)，保留硬零与同一参考根 |
| \(\log r-2\log\int\min(p,Q)\) | 任一至多 \(r\) 项非负乘积混合 \(Q\) |

表中实际参考上端尚未取得。\(k\) 的增长只用来取得一只过线的有限物理盒。一旦找到该盒，质量下端不再对增长中的 \(T\) 取极限。

## 2　为什么参考法保留原来的热谱

* [CIRCLE (2)–(8)](math_tools/handoffs/2026-12-14/physical-reference101/CIRCLE.md) 先在原四方体用最细层反射。把所有短圆分在两个时间位置交错换接，任一局部积分只遇到两份坏胞。测量层足够细时再用原转移 Schatten 反向补足，取得双向的绝对对数误差。
* [TRANSFER (9)–(16)](math_tools/handoffs/2026-12-14/physical-reference101/TRANSFER.md) 保证同一层的两份有符号覆盖微扰可比较。参考初值无需反射正性，须保留长短两份相同的局部限制。裸位移先固定物理盒取细化极限后，才按原表的尺度律改算真实长度。没有把另一份裸作用下的真空相拿来替换。
* [PILOT (22)](math_tools/handoffs/2026-12-14/physical-reference101/PILOT.md) 给高测量层 \(d_m=R^{B+o(1)},B>3\) 时的双向还原。另见 [参考与双带卷 §9](math_tools/handoffs/2026-12-14/physical-pilot101/README.md) 的真完整片恢复。只取单向上端时可以早得多停止，[SHADOW (30)–(31)](math_tools/handoffs/2026-12-14/physical-reference101/SHADOW.md) 按中心和连通分支分列修补费用。

## 3　独立结果

[冷端八盒](math_tools/handoffs/2026-12-14/physical-cold101/README.md) 给同一原作用八个矩形上的判别条件及动力学替代法。单个物理能级在固定两端的配置更新中，预解的损失至多 \(12tE_i\)。按以前的读数选择配置时长，可保留临界累计预算。三份紧圆群的 [Abelian 对照](math_tools/handoffs/2026-12-14/physical-cold101/ABEL.md) 在明确的对数裸耦合上不满足该门槛，真实李括号更新逐场消失。这项结论与单向参考积分不共用未经验证的粗化输入。

[稀有倾斜卷](math_tools/handoffs/2026-12-14/physical-rare101/README.md) 给物理片距趋零且格步数趋无穷时的非负混合最优指数、置换交换的锋利率与不等先验的区域。条件与允许的增长盒见该页。特别对双副本换接，负对数每 \((R/\delta)^3\) 的首项为 \(\dim G\,\pi^2/720\)。这排除保留过近片的部分构造，不能外推为固定物理宽度的正隙。

## 4　复算

下载包根目录执行以下命令，一次离线运行本轮四卷。

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B replay-all.py
~~~

主卷的 [check.py](math_tools/handoffs/2026-12-14/physical-reference101/check.py) 另可从任意目录直接执行。附加两个参数时分别给含 YM 目录的十月固定源码根和原始 O(4) PDF，可核对 [16 个来源指纹](math_tools/handoffs/2026-12-14/physical-reference101/sources.sha256)。未附外部完整论文与 Lean 工程。有限测试包括 2,048 个接线规模、87,376 组冻结掩码、10,000 组混合差、39,116 个整数核与圈数组合、径向壳计数、温度初值迭代及浮点正转移。推导依赖与审计见 [SOURCES](math_tools/handoffs/2026-12-14/physical-reference101/SOURCES.md)。没有新增四维生产采样。
