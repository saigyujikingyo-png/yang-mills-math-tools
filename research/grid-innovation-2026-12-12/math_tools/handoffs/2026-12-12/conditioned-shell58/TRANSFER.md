# Maxwell 对照的正转移与低能模

[实二形式模型](MAXWELL.md)还有直接的有限格正转移。由它可核对零质量结论和无钉方差的失效确实发生在能定义归一热迹的模型上。

将 \(F\) 按时间层写成纯空间二形式 \(B=(F_{ij})_{i<j\le3}\) 及时间分量 \(E=(F_{i4})_{i\le3}\)。记 \(d_1,d_2\) 为空间中的两个外微分。除 \(\|B\|^2+b\|d_2B\|^2\) 外，一步作用的两倍为
\[
                   \|E\|^2+b\|B'-B+d_1E\|^2 .
\]
高斯积分掉 \(E\)，得到转移核
\[
 T(B,B')=C_b\exp\left[-\tfrac14\langle B,M B\rangle
   -\tfrac14\langle B',M B'\rangle
   -\tfrac12\langle B'-B,L(B'-B)\rangle\right],
\quad
 M=1+b d_2^*d_2,\quad L=b(1+b d_1d_1^*)^{-1}.
\]
中间高斯卷积正定，两端乘正函数，故 \(T\) 为正算子。由 \(d_2d_1=0\)，
\(L^{-1}M=b^{-1}+\Delta_{\rm space}\)，且 \(L,M\) 对易。按 \(L^{1/2}B\) 作变量变换后，转移分解成实标量核的乘积，共同乘法常数在归一化时消失。

每个空间 Fourier 模有三个实分量计数，配对共轭频率后实维数总计 \(3N^3\)。记
\[
 \omega(p)=2\operatorname{arsinh}
           \!\left(\frac{\sqrt{b^{-1}+\sum_{i=1}^3\lambda_i(p)}}2\right).
\]
每个标量核正比
\(\exp[-\cosh(\omega)(x^2+y^2)/2+xy]\)。
直接高斯积分给首向量 \(\exp[-\sinh(\omega)x^2/2]\)。以首向量作相似变换并除首值得到条件均值为 \(e^{-\omega}x\)、方差为 \(e^{-\omega}\) 的高斯转移。各次 Hermite 多项式给出全部本征值比 \(e^{-j\omega},\ j\ge0\)。所以
\[
                 Z(n)=\operatorname{Tr}(T/\|T\|)^n
                         =\prod_p(1-e^{-n\omega(p)})^{-3}.          \tag{1}
\]

在 \(b=N^8,\ n=N\) 时，常空间模给出 \(N^9(1+o(1))\) 因子。即使完全删除常空间模，取 \(p=(2\pi/N,0,0)\) 仍有 \(N\omega(p)\to2\pi\)，物理能量 \(D\omega(p)\sim2\pi/R\)。该模的第 2 次 Hermite 态是偶态，能量同样没有一致正下界。有限 \(b\) 的三个分量中有不满足严格闭性的一支，其幅度在极限中可能消失。判定实际物理读数时可直接用[去常通量的 \(F_{12}\) 计算](LONG.md)，其中固定非零物理动量上的 Maxwell 协方差不消失。没有把三份有限格振子全部当成连续 Maxwell 极化。

将 (1) 代入两张空间二形式薄片的[乘积亲和度公式](../pressure-bridge57/README.md)得 \(H^2(\mu_{XY},\mu_X\otimes\mu_Y)\ge1-Z(N)^{-1/2}\)。这两张薄片分别包含在原近、远物理胞层中。因此[外界路径的热迹版本](../pressure-bridge57/FRONTIER.md)同样迫使至少一条路径的真实混合系数乘积平均不太小，具体为
\[
 \max_{\rm paths} E_\mu\prod_j\kappa_j
   \ \ge\ \frac{1-Z(N)^{-1/2}}{4^M R^3 A_m^{M-1}}.
\]
这里 \(h=1,\ M=\lfloor(R/2-1)/(L+1)\rfloor\)，\(m,A_m\) 同前稿。该式使用热迹及两薄片。若要单独检验与常通量无关的局部偶观测，宜使用[方差版本的长路径结论](LONG.md)。
