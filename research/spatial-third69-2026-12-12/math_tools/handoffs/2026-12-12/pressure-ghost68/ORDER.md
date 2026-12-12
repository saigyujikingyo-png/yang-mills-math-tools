# 两个替代估计的反例

## 1　四维核的次序

在边长 \(m\) 的普通四维环面取 \(N=m^4\)，令
\[
   G=(\Delta+m^{-2}I)^{-1},\quad H=G^{1/2},\quad
   L=\operatorname{diag}(z) H,
\]
其中 \(\Delta\) 为正的标量格 Laplace，\(z_x\) 为独立实标准 Gaussian。该模型只检查 [SQUARE](SQUARE.md) 的矩阵次序。\(G,H\) 分别有 \(C(1+|x|)^{-2}, C(1+|x|)^{-3}\) 的统一上端，按 (2) 的相同频率壳证明，在最小壳计入质量即可。令 \(g_0=G_{xx},h_0=H_{xx}\)，均与 \(x\) 无关。精确地
\[
 \begin{split}
   N^{-1}E\|L^2\|_{\rm HS}^2&=g_0^2+2h_0^2g_0=O(1),\\
   N^{-1}E\operatorname{Tr}\big((L^*L)^2\big)
                      &=N^{-1}\operatorname{Tr}G^2+2g_0^2
                         \asymp\log(2m).
 \end{split}
\]
第一行逐指标留下 \(H_{xy}H_{xz}G_{yz}\) 乘
\(E z_x^2 z_y z_z=1_{y=z}+2\,1_{x=y=z}\)。
第二行按 \(G_{xy}^2 E z_x^2 z_y^2\) 求和。\(h_0^2\le g_0\) 且 \(g_0\) 一致有界，由
\(m^{-4}\sum_p(\kappa_p^2+m^{-2})^{-1}\)
可知。换成逆平方时，半径 \(j\) 的整数最大范数壳在 \(1\le j\le m/4\) 有 \(\asymp j^3\) 个格点，故每点平均的壳贡献为 \(\asymp 1/j\)。其余频率贡献有界。这证明即使是最简单的局部乘子，先把矩阵积改为奇异值四次矩，也可能新造一个真对数。它不表明实际 Wilson 行列式有同样的损失。

## 2　丢失常值模条件

在 \(n\) 个点的循环平移表示中取 \(P=I-\mathbf1\mathbf1^*/n\)，令 \(\eta=P\xi\) 并考虑 \(C=\sum_i\eta_i^3\)。其对称三阶张量 \(D\) 满足 \(\|D\|_{\rm HS}^2=\sum_{i,j} P_{ij}^3=(n-1)(n-2)/n\)。任意两指标收缩都为零，故 \(E\|\nabla C\|^2=18\|D\|_{\rm HS}^2\)。若在同一循环对称性下直接取 \(P=I\)，则 \(E\|\nabla C\|^2=27n\)，而 \(18\|D\|_{\rm HS}^2=18n\)。这说明仅凭平移不变，不能消去 [GHOST §3](GHOST.md) 的线性分量。该处的实际高模空间已经去掉全部不动向量。

## 3　离线复算的边界

[check.py](check.py) 对四点有理卷积矩阵和五点循环三次式取直积三点 Gaussian 求积。每个实变量取 \(0,\pm\sqrt3\)，分别用 \(2/3,1/6,1/6\) 的权重。二次和四次矩与标准 Gaussian 精确相同。每项次数不超过四，故两次都是有理数恒等式。四维周期算例和下面的 \(SU(2)\) 动量块为浮点对照。

对平凡四元组，在单方向常值背景上，伴随颜色取 \(q=-2,0,2\)。每个非零动量 \(p\) 令 \(d_i=1-\exp(\mathrm i(p_i+q t\,1_{i=1}))\)，\(\lambda=\sum_i |d_i|^2\)。\(J\) 的第一方向因子为 \(e^{\mathrm i qt/2}\operatorname{sinc}(qt/2)\)，其余为 1。这里 \(\operatorname{sinc}(x)=\sin x/x\)。取 \(d(0)^\perp\) 的正交基 \(E\)。脚本直接比较
\[
  \log|\det[d,J E]|-\tfrac12\log\det\big((J E)^*
                    (\lambda I-d d^*)(J E)\big) =-\log\lambda .
\]
它是 [MASS §3](../current-audit67/MASS.md) 常值抵消的一个频率块。常值方向另有 \(J\) 在低模上的固定维数行列式。脚本还直接求和
\(\sum_{p\ne0}(2\cos p_1/\lambda(p)-4\sin^2 p_1/\lambda(p)^2)\)
在零背景的二阶方向导数，核对其每点值随周期衰减。极限论证采用 [DET (E2)](../current-audit67/DET.md)，没有使用数值外推。
