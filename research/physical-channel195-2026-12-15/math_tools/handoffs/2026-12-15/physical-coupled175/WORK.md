# 用真实短段的作用差读空间流

JX18–28。沿 [JX1–17](BRIDGE.md)。这里测的是原随机扩散的局部有向功和两端标签的条件协方差。给中间场后只减同一短段增量的条件均值。以下使用预定的**正时长** \(a_L=L^{-2}\)，不取零时长极限。

## 1　同一批起末场、一个中间时刻

按正边起点分到 \(4x+\{0,1,2,3\}^4\)，\(x\in(\mathbb Z/(L/4))^4\)。在这张粗格上令
\[
 a_x(W)=\sum_{i:x(i)=x} f_i W_i,\qquad
 K_*=\nabla_{\rm lat}(\nabla_{\rm lat}^*\nabla_{\rm lat})^\dagger,\quad
 \omega_\theta=4\sum_\mu\sin^2(\theta_\mu/2),\quad
 \Pi_\epsilon=\mathbf1_{(0,\epsilon^2]}(\nabla_{\rm lat}^*\nabla_{\rm lat}).
 \tag{JX18}
\]
\(i\) 含同根三方向，差分未缩放，取酉 Fourier，\(0<\epsilon\le1\)。\(K_*\) 杀常值，范数至多 \(C L\)。\(\Pi_\epsilon\) 不含零模。

对 \(P\ne1\) 记
\[
 Q(x)=(1-P(x))/x,\qquad B=DQ(H)Y/\sqrt M,\quad
 c= B\cdot Dy,\quad
 d_x=\frac{a_x(B)}{\max(c,c_0/2)},\quad
 c_0=1152\langle1-P(2\lambda)\rangle_{\rm B}>0 .
 \tag{JX19}
\]
对 \(P=1\) 置 \(d=0\)。取 \(0<\eta<1,\ \alpha=1-\eta\) 为 [JX32](LIFT.md) 所用的固定换元参数。\(P=1\) 时随意取 \(\eta\)。定义逐场量
\[
 C_l=a(W_l)-\alpha d\,\langle D z,W_l\rangle .
 \tag{JX20}
\]
\(d\) 与号表无关。这个校正出自保持真实作用的换元，第二项只用一只总量差，但其在各胞的系数可以不同。一般不能把 \(d\) 擅改成常数。

取原场 \(U,V'\)，按任意预定的全序，从 \(U\) 开始每次把一胞出边换成 \(V'\) 的同名出边，读该次变化的 **\(Y\)** 为 \(\Delta_x(U,V')\)。按 [JC66](../physical-current174/VALUES.md) 每张面只需所遇的至多三个胞。定义
\[
 \begin{split}
 T_x^U(V')&=\Delta_x(U,V')-\alpha d_x(U)(z(V')-z(U)),\\
 \mathcal H_l&=u_l(U_0)u_l(U_m)\big(h(U_m)-h(U_0)\big),\\
 C^a_{l,x}(U)&=\frac1{2a\sqrt m}\int_I
     E\left[\mathcal H_l\,
       \big(T_x^U(U_{m-t+a})-(P_a T_x^U)(U)\big)
                 \mid U_{m-t}=U\right]\,dt .
 \end{split}
 \tag{JX21}
\]
这里条件均值中的上标 \(U\) 固定。真实轨迹只需两个端点以及中间相隔 \(a\) 的两个场，可将 \(t\) 在 \(I\) 上均匀随机化并乘 \(|I|\)。逐胞替换是算函数值，既无重抽也不进入 (29)。对下一条估计，\(a=a_L\) 或更小的任何正时长皆可。

## 2　与一形式的比较

充分晚时 \(0<a\le s/4\)。逐场有
\[
 \boxed{\quad |C_l^a-C_l|\le C_{P,s}\,\beta^{3/2}a\,\sqrt{B_l},
 \qquad |K_*(C_l^{a_L}-C_l)|^2
                 \le C_{P,s}\frac{\beta^3}{L^2} B_l .\quad}
 \tag{JX22}
\]
包含全部胞、标签和输出行的二范，\(B_l\) 见 JX10。这里 \(\beta^3/L^2\to0\)。未先以分量误差乘体积。

首先在对角处有精确等式，对任意场方向 \(A\)
\[
 D_A T_x^U(U)=a_x(A)(U)-\alpha d_x(U)D_A z(U).
 \tag{JX23}
\]
只对第二个场微分。令 \(w\) 为任意胞单位向量，\(T_w^U=\sum_x w_x T_x^U\)。在整个第二个场上
\[
 \|D T_w^U\|_\infty+\|D^2 T_w^U\|_\infty+
                        \|D H T_w^U\|_\infty\le C_P\beta^{3/2}.
 \tag{JX24}
\]
具体地，每个 \(\Delta_x\) 由有界多项 \(\beta\) 倍固定局部面函数组成，每个指定根只落入有界多个邻域。对 \(D,D^2,DH\) 的局部上端分别为 \(C\sqrt\beta,C,C\sqrt\beta\)，最后一个用 \(H=-{\rm tr}\,D^2+f\cdot D\)、\(|f_i|\le C\sqrt\beta\)、\(D f\) 有界邻接。按有限重叠平方合计仍为这些阶。对 \(z\)，固定多项式的每一项是 \(M^{-1/2}\) 乘上述类型的局部函数之和，见 [JC17](../physical-current174/FILTER.md)，故有同样三阶上端。\(B_i\) 的逐项上端为 \(C_P\sqrt{\beta/M}\)，从而 \(|d|\le C_P\beta\)，即 JX24。亦有
\[
 \sup_{0\le v\le1}\big(\|D P_v T_w^U\|_\infty+
         \|D^2 P_v T_w^U\|_\infty\big)\le C_P\beta^{3/2},\qquad
 \|D(P_a-I)T_w^U\|_\infty\le C_P a\beta^{3/2}.
 \tag{JX25}
\]
第一式用 [ZR31](../physical-zero173/WEIGHT.md) 的标量一二阶方程相加和最大值原理，因常数解梯度为零，交换后最低只含一阶。第二式积分 \(D P_v H T_w^U\) 并用一阶最大值原理。

给定中间场 \(U\)，JX21 先对其左边取期望，右边按末时刻的条件期望，得到
\[
 C_{l,x}^a(U)=\frac1{\sqrt m}\int_I\sum_j\alpha_{j,l,m-t}(U)
 \frac{\operatorname{Cov}^{a}_U(T_x^U,P_{t-a} H_{j,l})}{2a}\,dt .
 \tag{JX26}
\]
对标量 \(T=T_w^U,\ H'=H_{j,l}\)，条件协方差等于
\[
 2\int_0^a P_v\big(DP_{a-v}T\cdot D P_{t-v} H'\big)(U)\,dv .
 \tag{JX27}
\]
对 \(P_v(P_{a-v}T\,P_{t-v}H')\) 微分即得。再对 JX27 内部整个 \(v\) 的被积函数微分。由 \(H_1D=DH\)，导数为
\[
 2P_v\left(D^2P_{a-v} T:D^2P_{t-v}H'
       +\langle D P_{a-v}T,(\mathcal M+2/\beta)D P_{t-v}H'\rangle\right)(U),
 \qquad\mathcal M=Df.
 \tag{JX28}
\]
全部用协变槽。JX25 和 \(\|\mathcal M\|_{\rm op}\le C\) 给导数上端 \(C_P\beta^{3/2}\) 乘后端的一二阶导数条件均方根。与 JX15 同法，从 \(P_{\sigma-v}\) 输入扣除固定 \(P_tH'(U)\)，因 \(\sigma-v\ge s/4\)，再作用 \(P_v\) 得该均方根至多 \(C_s\sqrt{\operatorname{Var}^{\sigma}_U(P_{t-\sigma}H')}\)。由此将 JX27 除 \(2a\) 后先换为 \(v=0\) 的被积函数，再用 JX25 把 \(D P_a T\) 换为 \(D T\)。合计误差至多 \(C_{P,s}\beta^{3/2}a\) 乘同一条件标准差。

先对一只标量末号分量在 \(w\) 上取上确界，得到所有胞的平方和控制，再按标签求和，即为整个 Hilbert 误差上端。把它放入 JX26，经 \(\sum_j\alpha_j\le1\) 和时间 Cauchy，即得 JX22。此处先作短段条件协方差，保留两端真号及作用窗的乘积。以全轨道的无条件作用差均值代替 JX21 会消去所需的符号信息。

