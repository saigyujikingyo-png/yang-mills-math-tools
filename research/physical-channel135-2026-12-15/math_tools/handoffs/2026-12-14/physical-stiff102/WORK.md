# 两张普通空间片之间的时间键

以下只条件给两侧原空间场 \(X,Y\)，给定二者以后整条时间连接层为真后验。
取紧矩阵群 \(G\)，忠实酉表示 \(\rho\)，内积为归一实矩阵迹。
设 \(D=\dim G>0\)，\(R:G\to O(d)\) 为固定光滑表示。对有向空间边 \(e=xy\) 记
\[
 P_e=q_xY_e q_y^{-1}X_e^{-1},\qquad
 \phi(g)=1-\operatorname{ReTr}\rho(g)/\dim\rho .
\]
原时间键 \(q_x\) 的条件密度正比于 \(\exp(-\beta\sum_e\phi(P_e))\)。
反边 \(P_{yx}=X_e^{-1}P_e^{-1}X_e\)，磁面及其余所有原变量都按真圆计。
空间、时间均为周期，边长至少四。使用每个左乘速度 \(\xi\) 的导数
\(\partial_{x,\xi}\)，\(dR(\xi)\) 记李代数作用。
取以 \(\rho\) 定义的正交基 \(E_\nu\)。
置 \(Z_x=R(q_x)\)，\(T_e A=R(X_e)A R(Y_e)^{-1}\)，
\[
 \mathcal L Z(x)=\sum_{y\sim x}(Z_x-T_{xy}Z_y),\quad
 S_x=\sum_{y\sim x}\nabla^L\phi(P_{xy}) .
\]
则逐场
\[
 (\mathcal L Z)_x=dR(S_x)Z_x+\mathcal R_x,\qquad
 |\mathcal R_x|\le C\sum_{y\sim x}\phi(P_{xy}).                       \tag{1}
\]
确有 \(T_{xy}Z_y=R(P_{xy})^{-1}Z_x\)。
对 \(I-R(P)^{-1}\) 在单位元的一阶 Taylor 式有全群二阶余量，因为 \(\rho\) 忠实。
由 [单面界](../../2026-12-12/variance69/TRANSFER.md)，
任意固定 \(p<\infty\) 有 \(\|\mathcal R_x\|_p\le C_p/\beta\)，对真圆平均成立。

## 1　只损失梯度的散度

取任一矩阵测试 \(A_x=A_x(X,Y)\)，不读 \(q\)。
\(V_x^\nu=\langle A_x,dR(E_\nu)Z_x\rangle\)，
\(J=\beta\sum_x S_x\cdot V_x-\sum_{x,\nu}\partial_{x,E_\nu}V_x^\nu\)。
对给定两片的条件核，\(E[J\mid X,Y]=0\)。用加权散度公式
\[
 E[J^2\mid X,Y]\le
 E\left[\sum_x|\nabla V_x|^2+
  \operatorname{Ric}(V,V)+\beta\operatorname{Hess}\sum_e\phi(P_e)[V,V]
     \ \middle|\ X,Y\right].                                         \tag{2}
\]
这里梯度是直积群上的 Levi-Civita 联络。局部正交标架下对
\(-\operatorname{div}V+V\cdot\nabla S\) 作一次分部积分，再对
\(-\nabla_j\operatorname{div}V\) 交换导数并分部。
混合项是 \(\sum\nabla_iV_j\nabla_jV_i\)，以平方和控制。
势的一阶项相消，交换导数留下 Ricci 张量。
各连通分支分别成立。

在有限格取标准化矩阵范数或普通欧氏矩阵范数均可，只调整常数。
沿一条边的两个左转速 \(a,b\)（后者已由 \(X_e\) 搬回），二阶导是
\[
 -\operatorname{Re}\operatorname{tr}_0
     \{(a^2+b^2-2ba)\rho(P_e)\}
 \le C(|a-b|^2+|1-P_e|^2|a|^2).
\]
这里在 \(\rho\) 的李代数里相乘。因为
\(a^2+b^2-2ba=(a-b)^2+[a,b-a]\)，括号在单位元迹为零，再用 Young。
又 \(V_x^\nu\) 的规范输运差至多
\(C(|A_x-T_eA_y|+|1-P_e|\,|A_x|)\)。
代入 (2)，并将散度的迹项留在右端，得
\[
 \begin{split}
 \beta\,E\left|\sum_x\langle A_x,\mathcal L Z(x)\rangle\right|^2
 &\le C E\sum_e|A_x-T_eA_y|^2\\
 &\quad +C\beta^{-1}\left(\sum_x\bar A_x\right)^2 ,
 \end{split}                                                       \tag{3}
\]
只要求 \(|A_x|\le\bar A_x\) 有确定上端。第二行也支付
\(\sum_x\bar A_x^2\)、(1) 的余量、Ricci 及散度的迹。期望先条件再平均，
没有声称在任意给定的磁背景上有这个上端。

因 \(K=I-\mathcal L/12\) 是带正交运输的惰性随机游走，
令 \(G_j=(I+\cdots+K^{j-1})/12\)，\(A=(G_j-G_i)\delta_z a\)，\(|a|=1\)。
取 \(0\le i<j\le L_{\min}^2\)，空间三维。由 \(0\le K\le I\)，
\(\langle A,\mathcal L A\rangle\le\langle \delta_z a,A\rangle\)，
各项范数被零背景游走支配。用
[自由核估计](../physical-relative102/GREEN.md) 得
\[
  \beta E |(K^i-K^j)Z(z)|^2
           \le C[(1+i)^{-1/2}+j^2/\beta].                           \tag{4}
\]
三维使 \(i^{-1/2}\) 衰减。这个估计控制真实搬运的整个场，允许任意固定表示。
它本身只在 \(j=o(\sqrt\beta)\) 控制到首项，仍需控制慢部。

## 2　为何改在两次重抽的相对变量上做

令 \(g_x=q'_xq_x^{-1}\)，\(q,q'\) 是给定 \(X,Y\) 后的独立真重抽。
取 \(D=R(g)-I\)，\(R\) 此后取伴随，\(T^D A=R(X) A R(X)^{-1}\)。
以 \(\nabla^L\phi(P_e)=a_e\) 代替虚四元数，因
\(P'_e=g_xP_e(X_e g_y X_e^{-1})^{-1}\)，有逐场
\[
  D_x-T_e^D D_y=dR(a'_e-a_e)
   +O\big(h_e^2+h_e(|D_x|+|D_y|)\big),\qquad
  h_e=|1-P_e|+|1-P'_e|.                                            \tag{5}
\]
也可取任意光滑表示，只要右侧用同一导数。
沿边 \(X\) 的李代数运输与 \(dR\) 交织。此时对测试 \(f\) 的左乘散度为零，
(2) 直接由一次积分得到等式
\[
     \beta E_*\langle d_X f,a'-a\rangle^2
                 =2E_* \operatorname{Hess}\sum_e\phi(P_e)[f,f] .    \tag{6}
\]
这里 \(f\) 只能读 \(X,Y\)，\(E_*\) 只对两个条件重抽平均。由二阶式和
[格林核平方和](../physical-relative102/GREEN.md)，(4) 中的 \(j^2/\beta\)
在对 \(G_{X,j} d_X^*(a'-a)\) 作截尾时改为 \(\sqrt{j}/\beta\)。
(5) 的余项用 \(\|G_{D,j}d_D^*\|_{\rm op}\le C\sqrt j\) 支付。
具体见[极限](LAW.md)。
