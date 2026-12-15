# 由随机边界 Gram 读出首根，避免高次有符号均值

## 1　相对误差所需的随机方向数

热转移的真实核是实的，以下改用**实白噪声**。取 \(r\ge1\) 列独立实白噪声组成 \(Z\)。
对于 \(R^*R=G\)，令
\[
     D=Z^*GZ,\qquad U_r=\sqrt{\lambda_{\max}(D)/\operatorname{Tr} D},
       \qquad u=\|R\|_{\rm op}/\|R\|_{HS}=1/\sqrt K .
\]
该读数在 \([r^{-1/2},1]\) 中。只需 \(r\) 份边界的两两配对。
若只能算标量 \(\|Rz\|^2\)，另读各对的和即可极化。
所有列的比例必须相同。对任意非零迹类正 \(G\)
\[
 u-\frac{(1+\sqrt2)u}{\sqrt r}
       \le\mathbb E U_r\le u+\frac{1+\sqrt 2\,u}{\sqrt r},              \tag{24}
\]
故
\[
                 K^{-1/2}\ge
       \frac{[\mathbb E U_r-r^{-1/2}]_+}{1+\sqrt{2/r}}.                 \tag{25}
\]
把首根幅度辨到给定相对误差所需的方向数是 \(O(K)\)。估计总体均值和单个配对的代价单列。
特别在 \(1/p_2\) 比 \(K\) 大很多时，可以直接用 (25)。

**证明。** 以 \(\|R\|_{HS}=1\) 书写。实高斯矩给
\(\mathbb E\operatorname{Tr}D=r\)，方差 \(2r\sum_i\lambda_i^2\le 2ru^2\)。
\(U_r\le1\) 和 \(|\sqrt a-1|\le|a-1|\) 给
\[
  \| U_r-\|RZ\|_{\rm op}/\sqrt r\|_{L^2}\le\sqrt{2/r}\,u .
\]
算子范数的期望至多为 \(1+u\sqrt r\)。
在有限维，可直接用高斯增量比较证明这一步。
令 \(b=R^*x\)，\(x\) 和 \(y\) 分别在输出空间和 \(\mathbb R^r\) 的单位球面上。
比较过程 \(\langle b,Zy\rangle\) 和
\(\langle b,g\rangle+u\langle y,h\rangle\)，其中 \(g,h\) 为独立标准高斯。
第二个过程的两点增量方差减第一个等于
\(2(u^2-\langle b,b'\rangle)(1-\langle y,y'\rangle)\ge0\)。
取有限网，以两个独立过程按 \(\sqrt{1-t},\sqrt t\) 混合，
对 \(\alpha^{-1}\log\sum_i\exp(\alpha X_i)\) 积分分部，
其期望的导数为各对增量方差之差乘 \(\alpha p_i p_j/4\) 之和，
\(p_i\) 是相应的指数归一权。令 \(\alpha\) 趋无穷再取稠密网，
第二个过程期望上端由 \(\mathbb E\|Rg\|\le1\) 给出。
下端直接取 \(R\) 的首左奇异方向，得到 \(u\mathbb E\|h\|\)。
高斯 Poincaré 给 \(\operatorname{Var}(\|h\|)\le1\)，所以
\(\mathbb E\|h\|\ge\sqrt{r-1}\ge\sqrt r-1\)。
有限秩截断后按 Hilbert–Schmidt 范数收敛，结论传到可数维。

另有
\[
           \operatorname{sd}(U_r)\le(1+\sqrt2)u/\sqrt r.             \tag{26}
\]
确实高斯 Poincaré 作用于 \(u\)-Lipschitz 函数 \(\|RZ\|_{\rm op}\)，
再在中心化子空间中使用三角不等式即可。
使用高斯 Poincaré 的两处也可在标准正交 Hermite 基上直接验证，
每个非零系数在梯度平方中乘其总次数，再作光滑逼近。
若 \(u\ge u_0\)，Chebyshev 和 (24)–(26) 即可定出所需精度、风险下的批数。
只有独立且按原分母准确计算时，统计结论才适用。

## 2　怎样安全地用近似热臂

设 \(R,\widehat R\) 用同一输入，输出空间共同嵌入，
\(\|\widehat R-R\|_{HS}\le\eta\|R\|_{HS}\)。当 \(r>2\)，同列计算给
\[
       \|U_r-\widehat U_r\|_{L^2}
                   \le 2\eta\sqrt{r/(r-2)} .                          \tag{27}
\]
近似输出为零的读数可填零。对任意两矩阵，先归一再取算子范数，
差至多为 Hilbert–Schmidt 差的两倍除以真矩阵的 Hilbert–Schmidt 范数。
在 \(G\) 的本征基，\(w_i=\sum_j Z_{ij}^2/r\) 相互独立。
令 \(W=\sum\lambda_i w_i\)，由 Jensen，
\(\mathbb E(1/W)\le r/(r-2)\)。按单独一行取条件协方差，
\(\mathbb E[w_i/W]\le\mathbb E(1/W)\)，因为 \(1/W\) 随该行模方不增。
给所有 \(w_i\) 后，不同行的内积均值为零，所以
\[
   \mathbb E\frac{\|(\widehat R-R)Z\|_{HS}^2}{\|RZ\|_{HS}^2}
     =\sum_i{\|(\widehat R-R)e_i\|^2\over\operatorname{Tr}G}\,
           \mathbb E[w_i/W]\le \eta^2 r/(r-2).
\]
允许任意独立训练后固定的近似。若只需总体的首根，
也可先对 \(\widehat R\) 使用 (25)，再由三角不等式得
\(u\ge(1-\eta)\widehat u-\eta\)。这条免去 (27) 的共同输入要求，
只需有同等的奇异值列误差。若奇异值已归一，则直接减 \(\eta\)。

## 3　直接接原格的边界

有限格的普通 \(s\) 圆，取 \(R=K_{s/2}\) 是真正的未归一半核，
可在全片 \(L^2\) 上作 Gauss 投影。白噪声不需要先满足 Gauss 约束，
\(K_{s/2}\) 自己消去其余分量。有限字典只做 Galerkin 投影时会漏掉迹，
必须另上控所漏 Hilbert–Schmidt 质量。
若改在同一张厚带上取 \(\widehat R=\sqrt{P_{CD}}\) 逐项正根，
记 \(u_c=\|\widehat R\|_{\rm op}\)。
不需反向时间误差就有
\[
 u\ \ge\
 \left[e^{-c/2}u_c-\sqrt{(1-e^{-c})(1-u_c^2)}\right]_+,              \tag{28}
\]
其中 \(c\) 是 (10) 的剩余条件 KL 上端。
证明沿用 [POSTERIOR (27)](../physical-superlinear90/POSTERIOR.md)，
将真实两侧和给定带后的独立参考都开正根，内积至少 \(e^{-c/2}\)，
参考的首左右奇异方向给出一个单位秩一试向量，做二维角度比较。
真根忘掉报告后算子范数只增。右侧随 \(u_c\) 增加，
所以可把 (25) 的下端直接代入。
这一步把真实未知量放到厚带根表及遗漏条件信息，
没有保证大体积时 \(c\) 与 \(1/K\) 同阶。
