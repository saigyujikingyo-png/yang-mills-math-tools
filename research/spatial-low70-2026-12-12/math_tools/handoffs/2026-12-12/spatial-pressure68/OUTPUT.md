# 把三次作用分到最高频的输出

本页固定 [FOURIER (8)–(16)](../variance62/FOURIER.md) 的任一扭转平坦图，\(m\) 为二幂，四边均为 \([m,2m]\) 内偶整数，四维点数 \(N\asymp m^4\)。常数可依图和固定紧连通矩阵群。实际积分还要盖有限多张图。

令 \(\xi\) 是真实高模空间 \(E\) 的标准 Gaussian，\(R=\iota_E D_b^{-1/2},\ Z=R\xi\)。常值低模 \(b\) 可不平坦，满足 \(\max_i|b_i|\le d_a/m\)。取
\[
  P(\xi)=-V_{b,3}(R\xi),\qquad
  U(\xi)=J_{b,2}(R\xi)-V_{b,4}(R\xi).
\]
\(V_{b,j}\) 是 \(\mathscr S(e^y e^b)\) 的第 \(j\) 齐次项。\(J_{b,2}\) 为[体积商](../variance62/VOLUME.md)的对数二次项。以下 \(D\) 表示速度场的导数，与有下标的精度矩阵 \(D_b\) 分开。

## 1　速度与二次矩

用正交 Fourier 坐标，复化时按扭转字符分块，保留实共轭结构。颜色数、格边方向数每个动量上都一致有界。频率权取
\(\kappa_p=(\sum_i|1-e^{\mathrm i p_i}|^2)^{1/2}\)。无零频，
\(\kappa_p\ge c_a/m\)，三元组 \(p+q+r=0\pmod{2\pi}\) 上有三角不等式。以 \(\mathcal T\) 为 \(P\) 的对称三次张量，\(P=\mathcal T(\xi,\xi,\xi)\)。其 Fourier 系数在上述三元组之外为零，且
\[
 |\mathcal T_{pqr}|\le
 \frac C{\sqrt N}\frac{\max(\kappa_p,\kappa_q,\kappa_r)}
                         {\kappa_p\kappa_q\kappa_r}.                 \tag{1}
\]
平移不变性给频率条件。每个 \(R\) 给一份逆频率，局部顶点的三个归一基向量乘 \(N\) 给 \(N^{-1/2}\)。在 \(b=0\) 时，面作用是矩阵弦距平方的一半，三次项含一阶有向边和，至少有一次差。背景改变的顶点系数为 \(O(1/m)\)，也由最大频率支付。

定义权 \(\omega(p;q,r)\)。若 \(\kappa_p\) 不是三者的最大值，则取零。其余情形在所有达到最大值的位置平分单位权。令
\[
  \langle h,v(\xi)\rangle
       = \sum_{p+q+r=0}3\omega(p;q,r)\mathcal T_{pqr}(h_p,\xi_q,\xi_r).
                                                                    \tag{2}
\]
这里复坐标按实双线性配对延拓，左端收 \(h_p\) 的输出频率为 \(-p\)。由对称性 \(\xi\cdot v=P\)。权在共轭下不变，故 \(v\) 为实二次速度。它和扭转平移对易，因而 \(Ev=0\)，\(\operatorname{div}v=0\)，后式是一个不变线性泛函。同理 \(E\nabla P=0\)。

设 \(A=Dv(\xi),\,Y=Rv\)。有
\[
 \begin{gathered}
 E vv^*\preceq C I,\qquad E AA^*\preceq C I,\qquad
 E A^*A\preceq C\,\mathrm{diag}(\kappa_p^{-2}),\\
 \|Dv(h)\|_{\rm HS}^2\le C\sum_p\kappa_p^{-2}|h_p|^2,\qquad
 E\|\nabla P\|^2+E\|v\|^2\le CN.                                    \tag{3}
 \end{gathered}
\]
先看固定输出 \(-p\)。以 \(v\) 的二次式逐行平方并作 Gaussian 配对，因已中心化，只有交叉配对。由 (1)，行方差至多
\[
 \frac C N \sum_{q+r=-p,\ \kappa_q,\kappa_r\le\kappa_p}
                              \kappa_q^{-2}\kappa_r^{-2}
 \le \frac C{N\kappa_p^2}
                   \sum_{\kappa_q\le\kappa_p}\kappa_q^{-2}
 \le C .
\]
第二步用两输入至少一个频率不小于 \(\kappa_p/2\)，最后分壳用点数 \(CNs^4\) 于 \(\kappa\le s\)。矩阵在动量上分块。对 \(A\) 的左方差亦可用纯二次混沌的 \(EAA^*=2Evv^*\)。固定输入 \(q\) 时，按另一输入和所有输出求平方和至多
\(C(N\kappa_q^2)^{-1}\sum_r\kappa_r^{-2}\le C\kappa_q^{-2}\)。
这给右方差。由二次速度的极化对称，
\(\|Dv(h)\|_{\rm HS}^2=E|A h|^2\)。
最后一式还用 (1) 按最大频率的位置分三份求和，每份至多 \(CN^{-1}(\sum_p\kappa_p^{-2})^2\)。由 (3) 和 \(R\) 的逐行二范数上端，每根边 \(Y_e\) 的任意固定阶矩一致有界。这里可直接对实标量二次式对角化，均值为零后以成对以上的 Gaussian 矩求和。

## 2　确定性 Lipschitz 与典型算子范数

还有
\[
   \|Dv(h)\|_{\rm op}\le C\|h\|_2,\qquad
   E\|A\|_{\rm op}^6\le C N m^2,\qquad
   E\|A^2\|_{\rm HS}^2\le C N.                                     \tag{4}
\]
第一式的常数不随 \(m\) 增加。在 (2) 的三线性估计中，把两个输入的 Fourier 分量取模再分别除以 \(\kappa\)。由 (1) 它们与输出测试向量的正系数卷积给绝对值上端。对每组三个相容颜色字符，作逆 Fourier 变换，三项乘积求和正好实现带 \(N^{-1/2}\) 的卷积。对测试项取二范数，对两个输入项取四范数。扭转标量模长版 [Sobolev (9)](../variance62/FOURIER.md) 使每个四范数至多是原输入二范数的常数倍。这里允许复标量数组，因为其模长是普通周期函数，模长格差由原差控制。颜色字符仅有限种。

写 \(A=\sum_\ell \xi_\ell C_\ell\) 于实正交基上。设
\[
 B_\ell=\begin{pmatrix}0&C_\ell\\C_\ell^*&0\end{pmatrix},
 \quad B=\sum_\ell \xi_\ell B_\ell,\quad
 \Sigma=\sum_\ell B_\ell^2 .
\]
由 (3) 和频壳计数，\(\operatorname{Tr}\Sigma^3\le CNm^2\)。分部积分给
\(E\operatorname{Tr}B^6=\sum_{j=0}^4\sum_\ell E\operatorname{Tr}
(B_\ell B^j B_\ell B^{4-j})\)。
在 \(B\) 的实本征基取绝对值，按 \(j/4,1-j/4\) 权使用算术几何均值，每个 \(j\) 之和至多 \(E\operatorname{Tr}\Sigma B^4\)。再用迹 Hölder 和概率 Hölder，得
\(E\operatorname{Tr}B^6\le 5^3\operatorname{Tr}\Sigma^3\)，给 (4) 第二式。

第三式保留矩阵积 \(A^2\) 的顺序。Wick 配对给出一个
\(\|\sum_i C_i^2\|_{\rm HS}^2\)，一个 \(\sum_{i,j}\|C_i C_j\|_{\rm HS}^2\)，和一个绝对值至多为后者的交换配对。前者写成一行分块矩阵乘一列分块矩阵，用前者的算子范数与后者的 Hilbert–Schmidt 范数。于是前两项均至多
\[
     \left\|\sum_i C_i C_i^*\right\|_{\rm op}
                             \sum_j\|C_j\|_{\rm HS}^2\le CN .
\]
改成 \(\operatorname{Tr}(A^* A)^2\) 会把右方差的四维临界对数带回来。
