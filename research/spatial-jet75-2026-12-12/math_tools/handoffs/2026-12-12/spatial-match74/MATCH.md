# 不同忠实表示间的真实四阶配准

比较同一紧单李代数的两种**原格** Wilson 族。两者所在的紧连通群可以不同，各自的表示 \(\rho\) 忠实。选定一个共同的 \(\operatorname{Ad}\) 不变内积 \((\cdot,\cdot)_*\)，其正交归一基为 \(e_a\)。定义
\[
 \begin{gathered}
 \mathsf C_\rho=-\sum_a d\rho(e_a)^2,\qquad
 d=\dim\mathfrak g,\quad
 m_\rho=\operatorname{Tr}\mathsf C_\rho/(d\dim\rho),\qquad
 r_\rho=\operatorname{Tr}\mathsf C_\rho^2/\operatorname{Tr}\mathsf C_\rho,\\
 b=m_\rho\beta_\rho,\qquad
 h_b=(bV)^{-1/3},\qquad
 c_L=1-\frac1V\sum_{p\ne0}\sqrt{\frac{\ell_p}{4+\ell_p}} .
 \end{gathered}                                                      \tag{9}
\]
\(L=\max L_i\)，允许所有 \(4\le L_i\le L=b^{o(1)}\)。归一实迹度量等于 \(m_\rho(\cdot,\cdot)_*\)，因为简单性使两内积成比例。设 \(\delta_{E,j}^{\rho}(b)\) 是慢能级 \(E\) 的第 \(j\) 条真能级减真空的格步负对数，参数是共同 \(b\)，能级标签在参考内积下读。每族取一个固定中心扇区，真空均取平凡扇区的真首值。\(E_0\) 表示参考慢基态能量。

对成对的固定能簇与有序指标，
\[
 \boxed{\displaystyle
 \delta_{E,j}^{\sigma}(b)-\delta_{E,j}^{\rho}(b)
     =h_b\,\frac{r_\sigma-r_\rho}{3b}\,c_L (E-E_0)
                           +O_{E,\rho,\sigma}((1+L)^C h_b^5).}      \tag{10}
\]
无长宽比要求，无须在重簇内追踪任何本征向量。相应地
\[
 \delta_{E,j}^{\sigma}\!\left(b+(r_\sigma-r_\rho)c_L\right)
              =\delta_{E,j}^{\rho}(b)+O_{E,\rho,\sigma}((1+L)^C h_b^5).
                                                                     \tag{11}
\]
当 \(\min L_i\to\infty\)，\(c_L\to1/4\)，不要求形状固定。若将 (11) 的 \(c_L\) 换成 \(1/4\)，误差改为 \(o(h_b/b)\)。这些结论只涉及低位固定有序能级。即便两种群的中心阶数不同，也只比较各自固定一个扇区时的能级。

## 1　逐项核对

以表示正交坐标的慢向量 \(x_\rho=m_\rho^{1/6}x_*\) 作酉伸缩。相应的李代数物理常边为 \(\kappa_\rho x_\rho/\sqrt{m_\rho}=h_b x_*\)，其中 \(\kappa_\rho=m_\rho^{1/3}h_b\)。故
\[
  H_\rho=m_\rho^{-1/3}H_*,\quad V_{2,\rho}=m_\rho^{-2/3}V_{2,*},
  \quad D_{3,\rho}=m_\rho^{-1}D_{3,*},\quad
  C_\rho^{\rm ad}=C_*^{\rm ad}/m_\rho,\quad R_\rho=r_\rho/m_\rho.
\]
三阶共同真空标量先在每族内相减。由 [第 73 轮 (1125)](../small-shape73/BLOCK.md)，慢回返每次用预解时多 \(m_\rho^{1/3}\)，故乘回 \(\kappa_\rho^j\) 后首次三阶和四阶的慢回返都与表示无关。四阶的分步余项、完全对称四色伴随迹同样按 \(m_\rho^{-4/3}\) 缩放。

最后检查 [PAIR (1158)–(1160)](../small-shape74/PAIR.md) 的精确逐格动能和非交换磁能。每轴的表示依赖和每对的表示依赖在乘回体积后，仅给
\[
 \frac{V h_b^4 r_\rho}{2}
  \left[\sum_i(1-u_i)K_i-\sum_{i<j}
          \langle(a_i+a_j)g\rangle_L Q_{ij}\right]_E ,
 \qquad
 u_i=\langle(\ell-a_i)g\rangle_L,\quad g=1/\sqrt{\ell(\ell+4)} .
\]
此处 \(K_i,Q_{ij}\) 在参考度量下，\(a_i=\ell_i\)。由单轴伸缩，
\((1-u_i)+(1-u_j)-\langle(a_i+a_j)g\rangle_L=2c_L\)。
因此此压缩是 \(V h_b^4 r_\rho c_L E I_E/3\)。矩阵的其余部分在两族完全相同，排序对加标量不变，由余项范数上界即得 (10)。再以有界的 \(\delta b\) 展开
\(h_{b+\delta b}=h_b(1-\delta b/(3b)+O(b^{-2}))\)，高阶矩阵的变化可计入 (11) 余项。无需区分简并能簇内部是否有交叉。

## 2　未取连续积分时的符号

\(c_L>1/4\) 对任意有限正周期均成立。记 \(t(u)=\sqrt{u/(4+u)}\)。
其导数 \(2u^{-1/2}(4+u)^{-3/2}\) 是正密度的 Laplace 变换（两份正 Gamma 积分相乘）。因此 \(t(u)=\int_0^\infty(1-e^{-su})\,d\mu(s)\)，其中 \(d\mu\) 是上述密度除以 \(s\)，总质量为 1。每个 \(s>0\) 下，环上一维离散平均
\(L_i^{-1}\sum_{p_i}e^{-s a_i}\)
比连续平均严格大，因为多出所有非零绕数的正 Bessel 项。相乘再积分，
\(\langle t(\ell)\rangle_L<\int rg=3/4\)。原点 \(t(0)=0\)，去掉它不影响结果。三边均增长时用连续 Riemann 和给极限。于是 \(E>E_0\) 且 \(r_\sigma\ne r_\rho\) 时，首个真实格隙差的符号由 \(r_\sigma-r_\rho\) 决定。

基本 \(SU(2)\) 取参考度量为单位实四元数。自旋 \(j\) 给
\(m_\rho=4j(j+1)/3\)，\(r_\rho=4j(j+1)\)。以自旋一为 \(SO(3)\) 忠实表示，基本自旋半为 \(SU(2)\) 忠实表示。若先配平二次型，(11) 所需共同参数移动为 \(5c_L\)，极限为 \(5/4\)。直接给两族同一个原 \(\beta\) 将改变首阶尺度。中心扇区总数之差仍保留。
