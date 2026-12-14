# 三个方向的动量筛选

这一页是 [SHEAR §3](SHEAR.md) 的附加推论。只对**原子质量**而言，整体基态簇另有更强的 \(g_R/K_t\le e^{-J_R(t)}\)，由 (G28) 即得。以下原子则把同一动量下所有激发、隐藏电标和重数一起算。输入需要一个独立的高动量尾或整除率条件。没有把它当作已知的物理动量锥。

## 1　可用的 Fourier 系数

令 \(M=(R/t_R)^{1/4}\)，\(t_R\sim C_0\log R\)。在无隙反设，即有支撑相在 \((0,g)\) 有谱且 \(C_0g<3\) 时，每个充分大原盒的普通整数动量热律 \(\mu\) 对 (G33) 的三阶数角满足
\[
            |\widehat\mu(\theta)|\le\epsilon,\qquad
                \epsilon=\exp(-c'_g R^3 e^{-g t_R}).               \tag{G42}
\]
这里只用真实热迹 \(f_\theta\)，见 [BALANCE (59)、(63)](../physical-shear86/BALANCE.md) 及 [READOUT](../physical-shift87/READOUT.md)。平移动量原点任意整数不改模。每个轴取一个互不相交的素数池 \(\mathcal P_i\)，各至少 \(cM/\log M\) 枚，全在 \([cM,M]\)。可按[第 89 轮所用素数积下端](../physical-seed89/LINEAR.md) 把同一区间的素数分成三份。取独立均匀 \(p,q,r\) 分别来自三个池。

对目标原子 \(v\) 记 \((X,Y,Z)=\mathbf n-v\)，
\[
       f_p(X)=\frac{p\mathbf1_{p\mid X}-1}{p-1},\quad
                       F_1(X)=E_p f_p(X),
\]
其余下标同理。\(f_p\) 是非零分子的均匀 Fourier 平均。故
\[
                    |E f_p(X) f_q(Y) f_r(Z)|\le\epsilon
\]
对每组三素数成立。更重要的是，在 \(X,Y,Z\) 的顺序下，积中可随意再乘下列三个指标的任意子集
\[
          \mathbf1_{p\mid Y},\qquad
          \mathbf1_{p\mid Z},\qquad
          \mathbf1_{q\mid Z}.                                    \tag{G43}
\]
每个指标由对应角度上额外的全分子平均产生。先前分母的因子在该方向取阶前都已乘回，所以阶数依次仍为 \(p,q,r\)。也可同时重新排列轴及各自指定素数。

## 2　消去坐标平面的误差

先设除热质量 \(\eta\) 以外，三个**非零**坐标对任一素数池都满足
\[
          E_{p\in\mathcal P_i}\mathbf1_{p\mid X}\le d,\qquad
                       E_{p\in\mathcal P_i}|f_p(X)|\le d          \tag{G44}
\]
及另外两坐标的同式。可取 \(0<d\le1\)。得
\[
               \boxed{\mu(v)\le13\epsilon+C(d^3+\eta).}          \tag{G45}
\]
若有 \(\Pr(|\mathbf n-v|_\infty>R^B)\le\eta\)，固定 \(B\)，则每个非零坐标可被池中 \(O_B(1)\) 枚素数整除，故 \(d=C_B\log M/M\) 足够。更一般地可在 (G45) 中把 \(d^3+\eta\) 换成逐动量的最小可用 \(d(\mathbf n)^3\) 的期望，忽略值为零的坐标。特别是若某盒列上 \(\eta\le R^{-3/4+o(1)}\)，上述无隙反设给 \(\mu(v)\le R^{-3/4+o(1)}\)。

**证明。** 下列所有概率均在给定盒的同一份 \(\mu\) 下。先求带 \(Z=0\) 的二项
\[
                  E[\mathbf1_{Z=0}F_1(X)F_2(Y)] .
\]
它与三项积额外乘 \(\mathbf1_{p\mid Z}\mathbf1_{q\mid Z}\) 再平均三素数的差，模至多 \(d^3+\eta\)。因为 \(Z\ne0\) 时这两个指标和 \(|f_r(Z)|\) 分属三个独立池。(G43) 给二项模上端 \(\epsilon+d^3+\eta\)。其余两对相同。

再求 \(E[\mathbf1_{Y=Z=0}F_1(X)]\)。将三项积乘
\[
     \mathbf1_{p\mid Y}\mathbf1_{p\mid Z}
                 (\mathbf1_{q\mid Z}+\mathbf1_{r\mid Y}-1)        \tag{G46}
\]
后求平均。三个展开项分别允许 \(X,Y,Z\) 或 \(X,Z,Y\) 顺序，合计至多 \(3\epsilon\)。在两坐标全为零时恰是所求。若 \(Y\ne0,Z=0\)，括号只剩 \(\mathbf1_{r\mid Y}\)，同 \(\mathbf1_{p\mid Y}, |f_q(Y)|\) 共给 \(d^3\)。若 \(Y=0,Z\ne0\) 对称。若两者都非零，括号模至多一，首项两个指标合起来给 \(d\)，再用 \(|f_q(Y)|,|f_r(Z)|\)。所以所求模至多 \(3\epsilon+d^3+\eta\)。其余两个单项同理。

以原三项积平均减去三个二项、加回三个单项。在恰一或恰两坐标为零时点态消失，三坐标全为零时为一，其余项绝对平均至多 \(d^3+\eta\)。故得 (G45)。只要证明中每份 \(d\) 都先固定 \(\mathbf n\) 再对素数取平均，最后才求热平均，便得到逐动量版本。这里没有把池间的独立性误用到同一素数的两次整除上。

[CHIRP (11)](../physical-shift87/CHIRP.md) 的常数先限于固定正紧形状，[第 92 轮 MOMENTS](../physical-prime92/MOMENTS.md) 的热迹幂次前提也不能在本页反设下直接加入。故本页的 \(R^{-3/4+o(1)}\) 是带额外输入的结果。没有这个输入时保留 (G34) 后面的 \(m^{-1}\) 级结论。

