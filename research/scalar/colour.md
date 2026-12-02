# 阶段九　整张 Wilson 时间界面上的色表示

对连续时间结果回到原始格点。空间是三维有限格点，时间格距为 \(a_t\)，两类 Wilson 系数为 \(\beta_s,\beta_t\)。设 \(p(g)=\operatorname{Tr}(g)/2\)，单边核 \(k(g)=e^{\beta_t p(g)}/\int e^{\beta_t p}\)。在时间规范中的转移算子写成 \(T=MKM\)，\(K\) 是所有空间边独立的 \(k\) 卷积，\(M=\exp[(\beta_s/2)\sum_p P_p]\)。在中性 Hilbert 空间中也可重新插入一层时间链接 \(V_x\)，对各顶点作独立 Haar 平均。层间核为
\[
 Z_\partial(X,Y)=\int\prod_x dV_x\prod_{e=xy}
 k(X_eV_yY_e^{-1}V_x^{-1}).
\]
以下的非单态估计在投影之前作用于协变函数，中性积分核则用于后续闭环计算。

## 任意磁耦合下，裸边界色通量的逐步上界

在一个度为 \(d_v\) 的顶点改变 \(Y\) 的规范旋转 \(g\)。磁因子不变，时间因子中与 \(g\) 有关的权重是 \(\exp(h\cdot g)\)，把 \(SU(2)\) 识别为单位四元数后有 \(|h|\le d_v\beta_t\)。这一条件分布在自旋 \(n/2\) 上的平均矩阵，是某个酉旋转乘以
\[
 r_n(|h|)=I_{n+1}(|h|)/I_1(|h|).
\]
它是 \(n\) 个相邻贝塞尔商的乘积，每个商都是球面倾斜均值，对倾斜参数的导数为方差，故 \(r_n\) 随非负参数单调。设 \(f\) 在给定色空间中规范协变。选取一组互不共边的源顶点 \(S\)，在一步传递中积分其规范旋转。不同顶点的场此时分离，酉矩阵范数和三角不等式给
\[
 \|(Tf)(X)\|_{\rm color}
 \ \le\ \left[\prod_{v\in S}r_{n_v}(d_v\beta_t)\right](T\|f\|_{\rm color})(X).
\]
右侧的 \(T\) 为无源正核。函数范数规范不变，故可将该步估计迭代 \(b\) 次，得到同一因子的 \(b\) 次幂，再用 \(\|T\|^b\) 控制无源项。相同结论传到有限体积真空归一化的转移谱。此处源为指定的静态外部色指标。Simon 和 Yaffe 的周长上界也使用正转移核在非平凡规范表示上的收缩。这里保留 Wilson \(SU(2)\) 条件分布的各表示因子。[Simon–Yaffe](https://www.sciencedirect.com/science/article/pii/0370269382908152) · [GitHub 的单链接 multi-hit](https://github.com/claudio-bonati/yang-mills/blob/c402df8d7f2909a60d9cdde948fdaabcefd76fb8/lib/gauge_conf_multilevel.c#L17)

在完整三维周期空间中 \(d_v=6\)。\(\beta_t=2.6\) 时，单个基本和伴随色表示的一步因子分别小于 \(0.905496,\ 0.767822\)。当 \(\beta_t\) 大时，\(-\log r_n(d_v\beta_t)\sim n(n+2)/(2d_v\beta_t)\)。因此在 \(b\sim\ell/a_t,\ a_t\beta_t\to0\) 的轨迹上，裸外源的固定物理距离因子趋零。该估计只需要时间 Wilson 耦合。外源的静态自能及其重整化不同于真空标量的物理能量。[有理数证书](colour.py)

两条基本色线在**同一顶点**合成 \(0\oplus1\)。同一个 \(g\) 作用在两条线上，单态上传递因子精确为 1，伴随分量为 \(r_2(|h|)\) 乘以旋转。因此把两条线当作两个独立顶点相乘会给出错误的中性收缩。

## 中性投影后第一个非零的空间图形

将一层核中的每一项 \(k\) 写成 \(1+(k-1)\)。给定所有其他连接变量时，边上 \(k-1\) 对任一端点的 Haar 积分为零，因此支持含有度一顶点的项全部消失。对长为 \(j\) 的简单闭路只取每个面的基本归一化实迹，Haar 逐点收缩给
\[
 \int\prod_{e\in C}p(X_eV_yY_e^{-1}V_x^{-1})\prod_{x\in C}dV_x
     =4^{1-j}P_C(X)P_C(Y).
\]
每个基本迹贡献 \(1/2\)，每个顶点的正交关系再贡献 \(1/2\)，最后两个边界的未归一化迹贡献 4。四面围成的小管的系数为 \(1/64\)。这是对四个不同面耦合分别求一次导的系数，更低次不同子集均消失。若保留 \(k-1\) 的所有表示，该闭路的完整活度为
\[
 z_C(X,Y)=\sum_{n\ge1}r_n(\beta_t)^j\chi_n(X_C)\overline{\chi_n(Y_C)}.
\]
同一表示沿二价顶点传递。使用 Haar 交织子把 Wilson 展开组织成表示网络是已有的方法。[Oeckl–Pfeiffer 的严格对偶变换](https://arxiv.org/abs/hep-th/0008095) · [Peter–Weyl 基的公开文稿](https://github.com/tobiasosborne/Lattice-gauge-theory-and-tensor-networks/blob/3c2d329a677d1779ef89e62e9827ce2ad329ce0d/Long-paper/TNS_for_LGT.tex#L203)

相邻两个空间小方格的探针 \(F=P_pP_q\) 在共享边上含自旋零和一。记 \(A=r_1,\ B=r_2\)。在电线 \(\beta_s=0\) 的真空里，任意正整数 \(b\) 给
\[
 \frac{\langle F,K^bF\rangle}{\langle F,F\rangle}
 =\tfrac14 A^{6b}+\tfrac34(A^6 B)^b.
\]
自旋零分量为外轮廓 \(P_{\partial(p\cup q)}/4\)，其规范化谱权是 \(1/4\)。无共边两面的答案是 \(A^{8b}\)。两式适用于环境中其他空间链接也都动态的有限格点。阶段六在同一边上重复作用时发现的更高表示，这里以非单态传播和闭路融合两种方式得到核对。[共享边的能量分解](../columns/hamiltonian.md)

**阶段判断。** 时间上单个带色表示的上界能到达弱裸耦合，但同点的单态保留全部振幅。对实际标量，需要从最短闭路开始估计一次传递里的全部连通项，以及多个时间层迭代后的行和。[阶段十的体积一致估计](interface.md)

~~~bash
python3 -B -m scalar.colour
~~~
