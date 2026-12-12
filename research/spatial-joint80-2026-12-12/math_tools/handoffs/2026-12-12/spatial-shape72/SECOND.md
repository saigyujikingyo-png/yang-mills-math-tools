# 原快模的二阶系数

用 [SERIES (1)–(7)](SERIES.md) 的核记号，\(P\) 为快基态投影。下文的二阶指 \(\kappa^2=u^4\)。为简化书写，快变量有时先乘 \(\psi\) 到 Lebesgue 空间，所有快算子同时按该酉映射变换。在 Lebesgue 空间 \(B=B_D/\Lambda\)。

## 1　对照一族真实 Hessian

在根切片设
\[
 D(q)=\nabla_{h}^2 S(e^{\widehat q+h})|_{h=0,E'},\qquad
             D(q)=D+D_1(q)+D_2(q)+O_L(|q|^3).
\]
其中 \(\widehat q\) 为常边，\(D_k\) 是 \(k\) 次齐次项。把 [ZERO (C1)](../small-coulomb72/ZERO.md) 的商度量 \(g_{\widehat q}\) 限到非零动量 \(E'\)，记为 \(g_h(q)=I-M_h(q)+O_L(|q|^3)\)。它在格平移下与慢块严格分开。设
\[
 B(q)=\Lambda^{-1}
   e^{-z^*D(q)z/4}\, g_{1,g_h(q)} \,e^{-z^*D(q)z/4}
       = B+B_1(q)+B_2(q)+O_L(|q|^3) .                              \tag{13}
\]
中间表示协方差 \(g_h(q)^{-1}\) 的归一高斯卷积。下标 1、2 是 Taylor 的各次齐次项。固定 \(L_i\) 时在 0 的某邻域里两个矩阵都正定，核具有任意阶的 Hilbert–Schmidt 导数，首值简单。\(B_1(x)=M_1(x)B+B M_1(x)\)，本页 \(M_1(x)=-z^*D_1(x)z/4\) 是乘法。由同时共轭不变性，\(P M_1(x)P=0\)。

**对接恒等式**为
\[
 \begin{split}
       {\cal T}_2&=-H B+B_1(x),\\
       P{\cal T}_4P&=\tfrac12 H^2+P B_2(x)P .
 \end{split}                                                       \tag{14}
\]
这是 (3) 上的恒等式，特别第一式对快激发也有效。证明如下。

* 电项用 [FREEZE (C8)–(C10)](../small-coulomb72/FREEZE.md)。根固定和去均值的规积分给同一**物理**算子，故先在每个固定盒对共同核上的所有矩阵元识别系数。核代表本身无需在非不变量上相等。(C10) 是到 \(u^4\) 的点态比较，取 \(\Theta=\kappa^{-1/100}\)，用 (6) 同一截尾可以逐系数积分。\(u^2\) 阶电校正为零，\(u^4\) 阶校正为
\[
   \tfrac12\big(\langle\xi,M_0(x)\xi\rangle-\operatorname{Tr}M_0(x)\big)
      +\tfrac12\big(\langle z'-z,M_h(x)(z'-z)\rangle-\operatorname{Tr}M_h(x)\big).
\]
  第一项在这一阶对标准 \(\xi\) 均值为零，因输入还只需取 \(v(x,z')\)。第二项就是 (13) 中带归一的快卷积变动。若只移动磁 Hessian 而遗漏此项，会改变快频率的二次系数。
* 磁半权把常边部分先提出。由 [OSCILLATOR (3)](../small-valley71/OSCILLATOR.md)，其指数为 \(-\kappa Q/2+O(\kappa^3|x|^6)\)，\(Q=\sum_{i<j}|[x_i,x_j]|^2/2\)。关于 \(h\) 的一次项恒为零。二次项正是 (13) 两端的 \(D(q)\)。三次项的初阶为 \(u^3\) 乘仅含 \(z\) 的三次多项式，再变动背景时已至少 \(u^5\)。四次及以上从 \(u^6\) 开始。三次项在 \(u^4\) 只能与输入位置平移的一次矩相乘，均值为零。这里快速端点 \(z'\) 的转移与 \(\xi\) 在参考律下独立。
* 慢乘子和卷积 \(e^{-\kappa Q/2} e^{\kappa\Delta/2}e^{-\kappa Q/2}\) 到 \(u^4\) 为 \(I-\kappa H+\kappa^2H^2/2\)。磁 Hessian 的线性变动在输出与输入分别乘 \(M_1(x),M_1(x')\)。只含一次 \(M_1\)、另含一次慢算子的两个交叉为 \(-M_1 H B-H B M_1\)，双侧压 \(P\) 后为零，因为 \(P\) 与慢微分对易。未把 \(H\) 当成与 \(x\) 对易。纯二次变动在这一阶可令 \(x'=x\)，所得正是 \(B_2(x)\) 的其余项。合并证明 (14)。

## 2　与非零协变动量核对

把 (14) 代 [REDUCE (9)](REDUCE.md)。慢对角二阶修正为
\[
 \begin{split}
 {\cal V}_L(x)&=-P\big[B_2(x)+B_1(x)\mathscr R B_1(x)\big]P\\
 &=\left[\tfrac12\operatorname{Tr}_{E'}
        \omega\!\left(g_h(q)^{-1/2}D(q)g_h(q)^{-1/2}\right)\right]_{q^2}(x).
 \end{split}                                                       \tag{15}
\]
第一行把 \(P\) 像上的快矩阵元识别为标量。第二行对 (13) 实变化 \(q=sx\) 取真首值的负对数。一次系数为零，首向量的一次补项为 \(\mathscr R B_1(x)\psi\)，与主项正交。所得二次系数就是第一行。用常系数线性变换和一维 Mehler 公式给出第二行。由此快激发的二次回返与单独的快基态压缩在同一项内计入。

反射任一格方向时，指数坐标的方向分量反号并移回一根正边。这是原空间磁权、零均值规方向和商度量的等距变换。它保持非零动量总空间且可独立改变 \(q_i\) 符号。故 (15) 无两轴交叉项。只需逐次在**单轴**背景上算。此时真实常边是平坦场，把切向微分移回群单位处，Hessian 正好是协变旋度的模平方。其核含协变梯度像，非零动量上有商度量的等距辨认
\[
     v\longmapsto P_{(\operatorname{im}A_{\widehat q})^\perp}
                  J_{\widehat q}^E g_h(q)^{-1/2}v
\]
到完整协变横向子空间，记号见 ZERO。确实右端是等距的，且在每个 \(p\ne0\) 维数相同。协变平移在这一背景下两两可交换，同一颜色动量上的横向旋度平方有两份完全相同的正谱值。因此 (15) 用 [AXIS (1049)](../small-shape72/AXIS.md) 的协变频率和的二次项即可。这个等价只在所用平坦方向上辨认；没有把非交换背景的四次势换成标量行列式。

设 \(C_{\rm Ad}\) 由 \(-\operatorname{tr}(\operatorname{ad}X)^2=C_{\rm Ad}|X|^2\) 定义，\(\ell_p=4\sum_i\sin^2(p_i/2)\)。结论为
\[
 \boxed{\quad
     {\cal V}_L(x)=-C_{\rm Ad}\sum_i D_i(\mathbf L)|x_i|^2,\qquad
     D_i(\mathbf L)=-\sum_{p\ne0}
             \left[\omega'(\ell_p)\cos p_i+
                    2\omega''(\ell_p)\sin^2 p_i\right] .
        \quad}                                                     \tag{16}
\]
计算中按普通 Fourier 标签删去**整个**零动量块。对任一固定 \(E\)，(11) 的 \(\mathsf D_{E,L,1}\) 便是 \(P_E {\cal V}_L P_E\)。例如，立方时 \(D_i\) 三个相等；简单可见激发与首态的二次隙系数是 \(-C_{\rm Ad}D_i\) 乘两态的 \(\langle |x|^2\rangle\) 之差。重谱需先压缩并对角化。
