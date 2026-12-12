# 移动快首态、快奇次修正与原场投影

使用 [FRAME](FRAME.md)、[METRIC](METRIC.md)、[MOTION](MOTION.md) 中的逐阶约定。\(T=T_\beta/\Lambda\)，实际坐标的转移在根切片上读，积分核先以零均值规变表示。下文 \(O_{\rm f}(u^k)\) 表直到 \(u^{k-1}\) 的系数恒等，截断的原场意义按 [FRAME §3](FRAME.md)。本页保留原真空常数，以便在做能级差时再一并消去。

## 1　去掉最低的快奇项

用慢坐标无关的多项式
\[
 \begin{split}
   U_j(z)&=[t^j]S(tz),\qquad j=3,4,\\
   C_1(z,z')&=-(U_3(z)+U_3(z'))/2,\\
   C_2(z,z')&=\tfrac12 C_1(z,z')^2-(U_4(z)+U_4(z'))/2 .
 \end{split}
\]
对快核 \(B=B(0)/\Lambda\)，用 \(B[C]\) 表示其逐点乘 \(C(z,z')\) 的核。定义
\[
   \eta=\mathcal R B[C_1]\psi,\qquad
   \Psi(q,\tau)=\frac{\psi_q+\tau\eta}{\sqrt{1+\tau^2\|\eta\|^2}},
        \qquad (Jf)(x,z)=\Psi(hx,\tau)(z) f(x).                    \tag{1104}
\]
\(\eta\) 是快反射下的奇函数，\(\psi_q\) 对全部常值背景均为偶的。故 \(J\) 逐点等距。它以及后文的旋转均保留同时共轭不变性。所有计算只把 \(\Psi\) 的有限阶 Taylor 作用于慢测试族。可用从 \(\psi\) 到 \(\Psi\) 的实二维旋转完成形式酉映射。例如取 \(C=|\Psi\rangle\langle\psi|-|\psi\rangle\langle\Psi|\)，则 \(I+C+C^2/(1+\langle\psi,\Psi\rangle)\) 将 \(\psi\) 送至 \(\Psi\)。分母常项为 2，各次系数均在测试族上有定义。

记 \(\mathbf E_f\) 是真快首项的端点律 \(\psi(z)B(z,z')\psi(z')\,dz\,dz'\) 的期望，独立慢位移 \(\xi\sim N(0,I_{3d})\)。置
\[
 \begin{split}
   R(\xi)={}&V\left\{\mathbf E_f
                   [C_2(z,z')+\mathcal E(Z,I_0\xi+d_z)]
                    +\langle\eta,(1-B)\eta\rangle\right\}
                         -\tfrac12\sum_{p\ne0} C_p(\xi),\\
   s&=\mathbf E_\xi R(\xi),\qquad
   N(\zeta)=\mathbf E_\xi[((\zeta\cdot\xi)^2-|\zeta|^2)R(\xi)] .
 \end{split}                                                        \tag{1105}
\]
\(C_p\) 是 [MOTION (1101)](MOTION.md) 的二次型，\(\mathcal E\) 按 [METRIC (1094)](METRIC.md)。\(R\) 是次数至多四的偶多项式。\(N\) 也表示这个实二次型的对称矩阵。原电归一和 Haar 的常数都保留在 \(\mathcal E\) 内。

## 2　被压缩的一步

定义
\[
 \begin{split}
     U_h(x)&=S(\widehat{hx})/\tau^2+
                                  \mathfrak F(hx)-\mathfrak F(0),\\
     \mathcal A_h(x,x')&= e^{-U_h(x)/2}\,
      \frac{\sqrt{\det g_0(q_m)}}{(2\pi h)^{3d/2}}
          e^{-\langle \xi,g_0(q_m)\xi\rangle/2}e^{-U_h(x')/2}.
 \end{split}                                                        \tag{1106}
\]
这里 \(U_h\) 包含真正的常值磁势和冻结快首值，快能的商度量在 [FRAME (1089)](FRAME.md) 中。我们证明
\[
 \boxed{\quad
      J^* T J=(1+h^3 s)\mathcal A_h+
                 \tfrac12 h^4\sum_{\alpha,\beta}
                      N_{\alpha\beta}\partial_\alpha\partial_\beta
                   +O_{\rm f}(u^9).
 \quad}                                                            \tag{1107}
\]
证明先固定独立 \(q_m,\tau,\xi\)，\(q,q'=q_m\mp\tau\xi/(2\sqrt V)\)。在核的真快压缩矩阵元中提出 (1106) 所有因子。常值磁势从一开始就精确提出，在独立参数下不展开它。其余磁作用的快线性导数为零，所以除 \(\tau^2\) 后无负次项。称这些因子以外的标量比为 \(P(q_m,\tau,\xi)\)。只取它在零的有限 Taylor。

* \(\tau=0\) 时，快作用恰为冻结值，故 \(P(q_m,0,\xi)=1\)。对固定 \(q_m\) 的一次系数也为零。背景端点之差的线性项在交换两端时变号，冻结重叠是偶函数。磁三次与 \(\eta\) 的单次插入均为快奇项。真实电核在中点固定时没有一次项，余下仅有 \(G\) 沿 \(Z\) 的导数。冻结快联合 Gaussian 的 \(Z,d_z\) 仍为独立中心变量，因为两端对称且精度相同。因此 \(Z\) 的一次项即使还乘 \(\xi,d_z\) 的多项式，期望仍为零。此处无需把 \(g_y\) 在非常值中点假定为分块。
* 在 \(q_m=0\) 读 \(\tau^2\) 系数。纯背景差由 (1101) 给 \(-\sum_p C_p(\xi)/(2V)\)。真实电项是 (1094)，这里 \(g'_0=0\)，故没有它与其他一次项的交叉。快奇项与一次背景变动的交叉仍是快奇，磁三次项的背景导数也为奇。剩下磁乘子给 \(C_2\)，快向量的两份交叉和归一合为
\[
       2\langle\eta,B[C_1]\psi\rangle
           +\langle\eta,B\eta\rangle-\|\eta\|^2
                          =\langle\eta,(1-B)\eta\rangle .
\]
  这里使用 (1104)，\(B[C_1]\psi\perp\psi\)。合起来是 \(R(\xi)/V\)。
* \(\tau^2\) 系数对 \(q_m\) 的一次导数乘 \(h x\) 可达 \(h^4\)。这一项只乘零阶输入 \(f(x)\) 和 \(\mathcal A_h\) 的零阶参考 Gaussian。对 \(\xi\) 积分后，它是常边表上的同时共轭不变实线性泛函，故为零，因为 \(\mathfrak g=[\mathfrak g,\mathfrak g]\)。\(q_m-hx=h^{3/2}\xi/2\) 至少再多半阶。其余 \(\tau^2 O(q_m^2)\) 及 \(O(\tau^3)\) 都至少为 \(u^9\)。

所以到此精度只需在 (1106) 上乘 \(1+h^3 R(\xi)\)。均值部分提为整个算子的倍数。余下 \(R-s\) 的零、一次矩为零，首个保留项来自 \(f(x+\sqrt h\,\xi)\) 的二阶导。端点半权在阶 \(h\) 只给 \(-h Q(x)\)，不读 \(\xi\)。中点慢度量至少 \(h^2\)。于是得到 (1107)。这一步避免把可能随体积很大的真空修正错乘到不可消的 \(h^4 H\) 上。

## 3　快激发回返

用 [MOTION (1103)](MOTION.md) 的 \(\mathcal W\)。在输出原快坐标下
\[
      (1-JJ^*)T J=h^2\mathcal W+O_{\rm f}(u^5).
                                                                    \tag{1108}
\]
确实，把 \(q'=q\) 及纯冻结电磁部分取出后，它将 \(\psi_q\) 精确送回本征线。\(u^3\) 的最低快奇项在补空间是 \(\sqrt V\,u^3[B[C_1]\psi+B\eta-\eta]\)，由 (1104) 为零。\(u^4\) 阶与它交叉的慢平移只取 \(\xi\) 的一次矩，也为零。实际电核的小参数修正从 \(\tau q_m\) 或 \(\tau^2\) 起，均高于本式的首阶。唯一剩下的线性背景差在固定输出 \(q\) 处由 \(\delta q=h^{3/2}\xi\) 乘 (1103) 给出。以常项输入积分为零，乘 \(\sqrt h\,\xi\cdot\nabla f\) 后得到 \(h^2\mathcal W f\)。这里不把端点本征向量的导数单独当成完整跨步导数。

先作 (1104) 的旋转，再依 [REDUCE §1](../spatial-shape72/REDUCE.md) 消去快补空间。非对角块从 \(u^4\) 起，故对角到 \(u^8\) 仅在 (1107) 额外增加
\(h^4\mathcal W^*\mathcal R\mathcal W\)。第一份交换子与二次交换子合成的符号，等价于解补空间的一阶修正 \(\mathcal R\mathcal W\) 后再按等距列归一。定义常系数矩阵 \(N_f\) 的二次型
\[
 \begin{split}
     N_f(\zeta)&=N(\zeta)-2\sum_{p\ne0}
                                   \frac{\Gamma_p(\zeta)}{e^{2\omega}-1}\\
       &=R_{\rm el}(\zeta)+\sum_{p\ne0}
          \left[\left(\tfrac12\coth\omega-\tfrac14\right)
                        \mathcal M_p(\zeta)-\coth\omega\,\Gamma_p(\zeta)\right].
 \end{split}                                                        \tag{1109}
\]
第一式用 (1103)，\(\mathcal W^*\mathcal R\mathcal W\) 含两次慢导，符号为负导数平方。第二式用 (1097)、(1101) 与
\(a_p+t_p/4=\coth\omega/2-1/4\)。令 \(K_N=-\frac12\sum N_{\alpha\beta}\partial_\alpha\partial_\beta\) 对常矩阵 \(N\)。快模消去后的慢块 \(\mathcal B_h\) 满足
\[
     -\log\mathcal B_h
         =-\log\mathcal A_h-h^3s I+h^4 K_{N_f}+O_{\rm f}(u^9).
                                                                    \tag{1110}
\]
因为 (1107) 中 \(h^3s\) 乘整个主算子，取对数时严格只留标量。至 \(h^3\) 的形状依赖除了 (1090) 的二次项，快变量本身只给 \(-sI\)。进一步消去其他**慢能级**时还会出现二次势的回返，见 [BLOCK](BLOCK.md)。
