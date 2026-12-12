# 无附加乘法势的两步比较

在 [IDENTITY](IDENTITY.md) 的同一真圆上定义
\[
 R_i^0=(D_i f_i)^*(J_i^*J_i)^{-1}D_i f_i,\qquad L_j=d_j^*d_j.
\]
联合散度的像是闭的，见 [PRESSURE (7)](PRESSURE.md)。式 (1) 表明 \(R_i^0\) 是 \(f_i\) 投到该像的平方 Gram。以下两条不等式不需要细化或根选取。

对任意系数 \(x=x_1+x_2\)，向量 \(d_i x_1-d_{i+1}x_2\) 与 \(f_i x\) 在这一像上的投影完全相同。因此
\[
 R_i^0\preceq L_i:L_{i+1}\preceq(L_i+L_{i+1})/4,\qquad
 2\sum_{i=1}^{n-1}R_i^0\preceq A_0-A_n-(L_1+L_n)/2 .              \tag{27}
\]
并联和按 \(x_1^*L_i x_1+x_2^*L_{i+1}x_2\) 的下确界定义，允许奇异，第二步只取均分。无需平稳或可交换。标量时给 \(L_iL_{i+1}/(L_i+L_{i+1})\)，共同零方向按零处理。

另一种推导保留全部非负余量。令 \(v_i^0=(J_i^*J_i)^{-1}D_i f_i\)，\(Z_j\) 为每缝同列数的任意确定权，\(\widetilde Z_i=(Z_i+Z_{i+1})/2\)。用 \(L(Z)=\sum(-1)^j d_j Z_j\)，\(J^\pm=\sum(\pm1)^iJ_i v_i^0\widetilde Z_i\)。直接展开，非相邻交叉为零，两种符号合并后相邻交叉也相消。得到
\[
 \boxed{
 \sum_j\|d_j Z_j\|^2=
     2\sum_i\operatorname{tr}\widetilde Z_i^*R_i^0\widetilde Z_i
       +\|J^+\|^2+\|L(Z)-J^-\|^2 .}                                \tag{28}
\]
取任意 \(V_i\) 替换 \(v_i^0\widetilde Z_i\) 时，首项改为
\(4\sum\operatorname{Re}\langle D_if_i\widetilde Z_i,V_i\rangle-2\sum\|J_iV_i\|^2\)。式 (28) 的首项和 [TABLE (20)](TABLE.md) 的四倍量各自可单独使用。若在同一权下 \(R_0>2R_\chi\)，(28) 的首项较大。不能把二者相加。

## 真实同源的单侧协方差

对相邻的内片 \(X\)、外片 \(Y\)，把所用环境向量搬进 \(Y\) 的框架。写 \(s=f_{j-1}\)，\(f=f_j\)，则
\[
 D_Y f=\sqrt\beta\,\Pi_Y\operatorname{Cov}(X,s\mid Y),\qquad
 \Gamma_{\rm in}=\beta\,\Pi_Y\operatorname{Cov}(X\mid Y)\Pi_Y^* .
\]
给定 \(Y\)，内外条件独立。两侧真实力的协方差之和为 \(\Gamma\)。由条件最小二乘直接得
\[
    R_j^0\preceq(D_j f_j)^*\Gamma_{\rm in}^{-1}D_j f_j
                           \preceq L_j .                            \tag{29}
\]
逆在实际切纤维上取。中项相当于从前一片能带来的差中，取给定当前片后对入臂切向链接的最优线性解释。

该分子还能在 [CHANNEL](CHANNEL.md) 的同一漂移观测中读取。以 \(Y\) 为固定初值，把 \(X\) 和 \(s\) 同时做条件鞅。末端平方交乘给
\[
  \operatorname{Cov}(X,s\mid Y)
     =\frac1\beta\int_0^1 E\big[\nabla_{Z_t}E[X\mid Z_t]\,
                               \nabla_{Z_t} H_t\mid Y\big]\,dt .    \tag{30}
\]
第一梯度视为逐分量作行的 Jacobian。复源按实虚线性延拓。Cauchy 所需的两个平方积分分别是 (25) 与同式取 \(s=X\) 的各分量之和。该式保留全部空间位置的交叉，若把中间矩阵换成逐边对角，通常只得到另一种试算。
