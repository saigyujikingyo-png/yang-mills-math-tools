# 中心读数的原格临界时间与误差窗

固定紧连通、李代数简单的非阿贝尔群与忠实酉表示，使用每边一次电归一的真实 Wilson 转移 \(B_h\)，\(h=\beta^{-1/2}\to0\)。空间周期 \(4\le L_i\le L=h^{-o(1)}\)，\(V=\prod_iL_i\)。保留全部场和所有站点的 Gauss 投影。\(P\) 可为 \(L,1+|\log h|\) 的逐式可变固定多项式，\(O(h^\infty)\) 表示对每个固定 \(D>0\) 都有 \(O_D(h^D)\)。整数 \(n\ge2\)，记 \(u=nh\)。线性读数的上端取 \(n\le h^{-A_0}\)，其中 \(A_0>0\) 任意固定。

[真实末缝](../spatial-clock77/TWIST.md) 有两种读法。

* 非平凡中心特征 \(\chi\) 用权 \(1-\operatorname{Re}\chi\) 合并全部标号，读 \(Z_\chi(B_h)/Z_0(B_h)\)，分母为平凡扇区迹。其线性值为 \(n\delta_\chi\)，其中 \(\delta_\chi=-\log(\lambda_\chi/\lambda_0)\) 用物理扇区首值。
* 单个正标号 \(\eta\) 读 \(p_n(\eta)=Y_n(\eta)/\sum_\zeta Y_n(\zeta)\)，定义见 [REST (R7)](../spatial-horizon82/REST.md)。其线性值为 \(n r_\eta\)。在 \(B_r,C_r\) 有中心的群中，\(\eta_i\) 表示只在第 \(i\) 轴作非平凡扭转。

## 哪些时间是精确阈值

在单连通覆盖上，对每条被检测轴取最短被检测中心对数 \(2\pi J_i\)，令
\[
 \begin{gathered}
 Q_i=C_{\rm ad}|J_i|^2,\qquad c_i=\frac{\sqrt V}{L_i\sqrt{C_{\rm ad}}},\\
 S_i=c_iQ_i\int_0^{2\pi}\!\sqrt{2\Phi_i(t)}\,dt,\qquad
 T_i=c_i\int_0^{2\pi}\!\frac{dt}{\sqrt{2\Phi_i(t)}},\qquad
 S=\min_i S_i,\qquad T_{\rm req}=S\max_i (T_i/S_i).
 \end{gathered}
\]
\(\Phi_i\) 为 [原格单色势](../small-coulomb76/SHAPE.md)。\(I_\chi(u)\) 是 [CRITICAL (D54)](../small-coulomb81/CRITICAL.md) 的定时作用，\(T^\sharp_\chi\) 是从此 \(I_\chi=S\) 的最早时间。多轴混合特征先在全部被检测扭转中取小。单轴正标号固定该条缝，另用其本身的作用。

| 对象 | 真实临界时间 \(T_c\) | 依据 |
|---|---|---|
| \(B_r,C_r,\ r\ge2\) 的特征 | 最长被检测轴 \(i_*\) 的 \(T_{i_*}^\sharp\) | [MIRROR (E36)–(E39)](MIRROR.md) |
| \(B_r,C_r\) 的单轴正标号 \(\eta_i\) | \(T_-(\eta_i)=T_+(\eta_i)=T_i^\sharp\) | [LABEL (E47)–(E48)](LABEL.md) |
| 偶秩 \(D_r\)，以及任意 \(D_r\) 中由具有二阶最短步的轴决定 \(\mathscr T\) 的特征 | \(\mathscr T=\max_i\sup_{q>0}(S-F_i(q))/q\)，范围与截能角积分见 (E51) | [EVEN (E51)–(E54)](EVEN.md) |
| 奇秩 \(D_r\) 中 \(\mathscr T=\max_{S_i=S}T_i\) 的特征，含仅有自旋轴 | \(\mathscr T\) | [EVEN 第 2 节](EVEN.md) |

\(D_r\) 取 \(r\ge4\)，允许有限中心商，只讨论商群上存在的特征。若奇秩 \(D_r\) 同时有向量、自旋两种 \(Q_i\)，且只有四阶自旋步的轴决定更大的 \(\mathscr T\)，目前给出
\(\max_{S_i=S}T_i\le T^\sharp_\chi\le\mathscr T\le T_{\rm req}\)，越过 \(\mathscr T\) 的相对读数仍成立。表中未给多轴**单个正标号**的等式。

在 \(B_r,C_r\) 中，\(T_i^\sharp\) 由
\[
    T_i^\sharp=\inf\{u>0:2A_i(u/2)=S_i\}
\]
精确给出。\(A_i(t)\) 是单轴有序角域内从中心作用的固定集 \(\Gamma\) 出发、末端自由的半路极小。这里的固定集在辛群可有多条同时成立的壁方程。由 [ORDER (E40)–(E44)](ORDER.md) 的重排和 [MIRROR](MIRROR.md) 的切路，半路极小确实等于完整真实扭转极小的一半。仅对几条壁逐一作斜率比较，或只试静止路、直路，都不足以得到这一等式。\(D_r\) 的二阶情形则可由一条直线的截能积分直接求真阈值。

## 临界两侧的真迹

以 \(R_n\) 表示表内相应读数除其线性值。表中所有已识别的时间都有
\[
 \begin{split}
   u\ge (1+h^\tau) T_c,\quad 0<\tau<1/30
        &\quad\Longrightarrow\quad R_n=1+O(h^\infty),\\
   u\le (1-h^\tau) T_c,\quad 0<\tau<2/9
        &\quad\Longrightarrow\quad h\log R_n\ge h^{3\tau}/P .
 \end{split}
\]
第 3 行的 \(D_r\) 可将第二式改为 \(0<\tau<1/3,\ h\log R_n\ge h^{2\tau}/P\)。在第 2 行还有
\(r_{\eta_i}=\delta_{\chi^{(i)}}(1+O(h^\infty))/2\)，\(\chi^{(i)}\) 只检测第 \(i\) 轴。将该行的 \(n r_{\eta_i}\) 换成 [REST](../spatial-horizon82/REST.md) 的跳跃律后，第一式无多项式时长上限。上述结果未判定临界点本身的次阶读数。

关键是 [CIRCLE (E24)–(E31)](CIRCLE.md)。对所有紧连通简单群含有限中心商，在 \(u\ge(1+h^\tau)T_{\rm req}\) 时，至少访问过一次中心小井的正路径已经给出 \(n\delta_\chi(1+O(h^\infty))\)。证明在复圆上用首返与正则化迹估计，仅对访问部分提升。原群其余扭转路径保留全部平坦分支。[OUTSIDE (E32)–(E35)](OUTSIDE.md) 给其作用余量，在 [MIRROR](MIRROR.md) 以越过临界后可删去的时间进一步加强。在 [EVEN](EVEN.md) 把同一圆和补迹估计改到 \(\mathscr T\)。临界前的量化下端采用 [UPPER (U17)](../small-bridge82/UPPER.md)。

另有两条无需变分计算且**包含等号**的充分时间，仅针对特征差。

* \(B_r\) 取 \(u\ge(2-1/r)T_{\rm req}\)，见 [DELAY (E1)–(E5)](DELAY.md) 与 [RANK (E6)–(E13)](RANK.md)。这对所有 \(r\ge2\) 都是统一长宽比的最优倍数。
* \(C_r\) 取 \(u\ge(1+1/r)T_{\rm req}\)，见 [PAIR (E14)–(E21)](PAIR.md)、[OUTSIDE](OUTSIDE.md)。偶秩时倍数最优，\(C_2=B_2\) 同得 \(3/2\)。[VECTOR (E22)–(E23)](VECTOR.md) 另给 \(D_r\) 的向量步中心球估计。

## 带误差的计算

[APPROX (E45)–(E46),(E49)–(E50)](APPROX.md) 将任意秩的 \(B_r,C_r\) 半路严格化为二或三个变量。用无偏取整、梯形势和有序域内的二阶导数，时间分 \(N\) 份、角格分母 \(2N^2\) 时作用包围宽度 \(O(N^{-2})\)。用 (E39) 的立方下端反推时间，可在试点恰好落在平台时终止。计算量随精度增长，稠密实现的存储量为 \(O((2N^2+1)^\nu)\)，其中 \(\nu=2,3\)。

[bounds.py](bounds.py) 用整数和有理数向外包围，周期元组中首轴为计算轴，坐标度量先设 \(\gamma=1\)。一般度量将时间和作用同乘 \(\sqrt\gamma\)。例如 \(C_2\) 的 \((16,4,4)\) 盒给 \(9.621203\le T_i^\sharp\le9.644628\)。相同盒 \(B_2\) 的比值满足 \(1.497570\le T_i^\sharp/T_i\le1.5\)。两组标准坐标在同构下需要相应度量换算。

在仓库根目录运行如下命令。

    python3 -IOB math_tools/handoffs/2026-12-12/small-coulomb82/check.py

[check.py](check.py) 只读取同目录的计算模块，使用 Python 标准库，不联网也不写入。它对 300 组有理谐波、1488 个角格小矩形、正则化迹恒等式、三种降维表与整数极小卷积作复核，另有浮点色散和复圆积分交叉检验。有限计算不能代替全秩与全时长证明。

| 文件 | SHA-256 |
|---|---|
| bounds.py | afe59a196094808e422152489fdb30ed30719d2037cdf760dd07d06dab99c235 |
| check.py | b51b4b278c3358a7a3775302221d2047b7bdb375ad738bb18754f0e2779c1cd7 |

## 原模型与证明依赖

* 十月 [固定提交](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464) 的 [矩阵群和 Haar](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/MatrixGroup.lean#L107-L120) 及 [Wilson 格法则](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L22-L87) 固定原输入。全表转移见 [TRANSFER](../small-flat71/TRANSFER.md)，物理首态见 [SPECTRUM](../spatial-well71/SPECTRUM.md)。
* 根表见 [ORBITS](../small-bridge79/ORBITS.md)，格势的谱和、两侧形状、三阶角导数分别见 [SHAPE](../small-coulomb76/SHAPE.md)、[CONVEX](../small-coulomb78/CONVEX.md)、[SUPPORT](../small-coulomb80/SUPPORT.md) 和 [PULSES](../spatial-action81/PULSES.md)。上层截断与低谱见 [LIFT](../small-coulomb81/LIFT.md)、[LEVEL](../small-coulomb81/LEVEL.md)。真实平坦商定时作用见 [ACTION](../spatial-action81/ACTION.md)、[LOWER](../small-bridge81/LOWER.md)。这些结论限于所写小格盒与耦合窗，未给连续物理质量隙。
