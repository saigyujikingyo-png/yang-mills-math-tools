# 全部交换分支上一阶数据的定量延拓

沿用 [COMPONENT](COMPONENT.md) 的 \({\cal C},S_A,\Gamma_A\)。本页的三元组空间和 \(\mathfrak a^3\) 均用**未加权**度量。取固定忠实酉表示，以相应归一实矩阵内积作环境，故 \(G^3\) 等距嵌入实欧氏空间 \(\mathbb E\)，共同共轭、三轴中心平移在环境上均为正交线性变换。对简单型任意所给双不变度量只需把内积整体调一个正常数。这里给 [JOINT (G4)–(G6)](../spatial-joint80/JOINT.md) 的加强，二阶导数只付一次环面磨光半径的倒数。

## 1　由每支的仿射不变函数得到共同数据

取 \(0<\sigma\le1,\ M>0\)。每个分支给一份 \(\Gamma_A\) 不变的光滑 \(f_A\) 于 \(K^3\)，允许在若干分支上恒为零，要求
\[
 \|f_A\|_\infty+\|\nabla f_A\|_\infty\le M,\qquad
                          \|D^2 f_A\|_\infty\le M/\sigma .
\]
有限群的仿射作用用 (1476)。对 \(y=g\cdot B,\ B=A t\)，设
\[
 F(y)=f_A(t),\quad
 b(y)=\operatorname{Ad}_g\nabla f_A(t),\quad
             (B_y)_i=b_i(y)y_i\in T_{y_i}G\subset\mathbb E_i .
                                                                    \tag{1492}
\]
\(b\) 是右平凡化向量，\(B_y\) 是对应的实际切向量。\(B_y\) 的下标为所在点，与三元组 \(B\) 区别。

数据不依赖代表。由 (1475) 和 (1476)，两份 \(S_A\) 中的代表相差一个仿射作用，它按线性部分搬运梯度。再看 \(H=Z_G(B)\) 对 \(\nabla f_A(t)\) 每个分量的作用。\(N_H(K)\) 在 \(N_A\) 内且相应仿射作用固定 \(t\)，所以固定每个分量。特别是 \(H^\circ\) 相对 \(K\) 的每个 Weyl 反射都固定这些向量。它们在 \(\operatorname{Lie}H\) 的中心内，故被 \(H^\circ\) 固定。任意 \(h\in H\) 左乘一个 \(H^\circ\) 元就能正规化 \(K\)，于是全部 \(H\) 都固定它们。也可从紧李代数的根平面分解直接读出中心结论。由紧参数空间的商映射，(1492) 连续。

对 \(u\in\mathfrak g\)，有
\[
 \left(\sum_i |[u,\nabla_i f_A(t)]|^2\right)^{1/2}
 \ \le\ \frac{CM}{\sigma}
        \left(\sum_j |(I-\operatorname{Ad}_{B_j})u|^2\right)^{1/2}.
                                                                    \tag{1493}
\]
共同酉对角化 \(\operatorname{Ad}_{A_i}\) 和 \(\operatorname{Ad}_K\)，在每个复共同本征方向上记相位为
\(\theta_i+\lambda(x_i)\)，其中 \(t_i=e^{x_i}\)，\(\lambda\) 是 \(K\) 的实权。若 \(\lambda=0\)，左侧贡献为零。否则令
\(r_i\in[-\pi,\pi]\) 代表该相位，改 \(t_i\) 为
\(t'_i=t_i\exp(-r_i\lambda^\#/|\lambda|^2)\)。
则这份本征方向属于 \(\operatorname{Lie} Z_G(A t')_{\mathbb C}\)，所以与每个 \(\nabla_i f_A(t')\) 交换。沿此短环面位移用 Hessian 上界得
\[
 \Big(\sum_i|\lambda(\nabla_i f_A(t))|^2\Big)^{1/2}
    \le (M/\sigma)|r|
    \le (CM/\sigma)
                 \Big(\sum_j|1-e^{\mathrm i r_j}|^2\Big)^{1/2}.
\]
乘各方向的 \(u\) 分量后平方相加即 (1493)。没有假设 \(A_i\) 自己在 \(K\) 内，也无需各本征空间一维。

沿 [DENSITY (1488)](DENSITY.md) 的光滑段，令 \(u=g^{-1}\dot g\) 且 \(t=e^x\)。实际右速度在 \(g\) 标架内为
\(\dot x_i+(I-\operatorname{Ad}_{B_i})u\)，两项正交。于是
\[
 |\dot y|^2=|\dot x|^2+\sum_i |(I-\operatorname{Ad}_{B_i})u|^2,\quad
 \dot F=\langle B_y,\dot y\rangle,\quad
 |\dot B_y|\le (CM/\sigma)|\dot y| .
\]
最后一步由 Hessian、(1493) 和矩阵乘法的一阶项得到。对任意 \(y,z\in{\cal C}\)，在同支用 (1488) 积分并用弦长与群距可比，在异支用严格正分离，遂有 \(P_0=C_G M\) 使
\[
 \begin{split}
 |F(y)|+|B_y|&\le P_0,\qquad |F(z)-F(y)|\le P_0|z-y|,\\
 |B_z-B_y|&\le(P_0/\sigma)|z-y|,\\
 |F(z)-F(y)-\langle B_y,z-y\rangle|&\le(P_0/\sigma)|z-y|^2 .
 \end{split}                                                       \tag{1494}
\]
第三行在路径上减去固定 \(B_y\) 后积分。\(P_0\) 对全部分支同时选定。

## 2　带二阶导数控制的显式延拓

只用 (1494) 和 \({\cal C}\) 紧。置
\[
 \begin{split}
  k&=512 P_0/\sigma,\qquad q_y=y+B_y/(2k),\qquad
                       J_y=F(y)+|B_y|^2/(4k),\\
  U(w)&=\min_{y\in{\cal C}}
   \left\{J_y+\langle B_y,w-q_y\rangle+
           64P_0 \frac{|w-q_y|^2}{\sigma+|w-q_y|}\right\},\\
  V_*(z)&=\max_{w\in\mathbb E}\{U(w)-k|w-z|^2\}.
 \end{split}                                                       \tag{1495}
\]
平移一阶数据是为了最后一次取极大时**精确**还原 \(F,B\)。先证 \(U(q_y)=J_y\)。对两点 \(y,y'\)，令 \(r=|y'-y|\)，则
\((1-1/1024)r\le|q_{y'}-q_y|\le(1+1/1024)r\)，并且
\[
 J_{y'}-J_y-\langle B_y,q_{y'}-q_y\rangle
 =F(y')-F(y)-\langle B_y,y'-y\rangle
                         +|B_{y'}-B_y|^2/(4k).
\]
当 \(r\le\sigma\) 右侧至多 \(2P_0 r^2/\sigma\)，当 \(r>\sigma\) 至多 \(3P_0 r\)。两者均小于等于 (1495) 的对应惩罚项，故取最小时达到所述等式。

函数 \(r^2/(\sigma+r)\) 的导数为 \(1-\sigma^2/(\sigma+r)^2\)，径向 Hessian 和切向 Hessian 均介于零与 \(2/\sigma\) 之间。逐项取最小仍保留 Lipschitz 常数和半凹常数，故 \(U\) 全局 \(65P_0\)-Lipschitz，且 \(U(w)-k|w|^2/2\) 凹。于是 (1495) 的极大点 \(w_z\) 存在唯一，目标关于 \(w\) 为 \(k\)-强凹。分别对 \(z,z'\) 的极大点套强凹差额相加，得到
\[
 k|w_z-w_{z'}|^2\le 2k\langle w_z-w_{z'},z-z'\rangle .
\]
故 \(w_z\) 为 2-Lipschitz。在 \(z,z'\) 间互代最优点比较即可求导，得到
\[
 \boxed{\quad V_*(y)=F(y),\quad\nabla V_*(y)=B_y,\qquad
     \nabla V_*(z)=2k(w_z-z),\quad
     \|\nabla V_*\|_\infty\le65P_0,\quad
     \operatorname{Lip}(\nabla V_*)\le6k .\quad}                   \tag{1496}
\]
梯度上界来自把 \(w=z+\xi\) 代入极大式，平移变量后仍是同 Lipschitz 常数的函数族。首两式来自 \(w_y=q_y\)。确实 \(U(q_y)=J_y\)，且 \(U(w)\) 被索引 \(y\) 对应的光滑项从上支撑。该项减 \(k|w-y|^2\) 后严格凹并在 \(q_y\) 导数为零。故 \(q_y\) 是最大点，此处值正好为 \(F(y)\)。

## 3　光滑化及对称性

在 \(\mathbb E\) 用支于半径 \(0<s\le\sigma\) 球内的光滑径向概率作一次卷积，再限制到 \(G^3\)，记为 \(a\)。由 (1496)
\[
 \begin{split}
 \|a\|_\infty+\|\nabla a\|_\infty&\le CM,\qquad
                        \|\operatorname{Hess}a\|_\infty\le CM/\sigma,\\
 |a(y)-F(y)|&\le CM s^2/\sigma,\qquad
       |\nabla a(y)-B_y|\le CM s/\sigma
                                            \qquad (y\in{\cal C}).
 \end{split}                                                       \tag{1497}
\]
第一行由 \(G^3\) 有界、卷积的一阶导数界和 Lipschitz 梯度界，限制到群时二次基本形式只多付 \(CM\)。第二行用径向核一阶矩为零及切向投影。也可以不卷积，直接得到精确 (1496) 的 \(C^{1,1}\) 版本。

从 (1492) 到 (1497) 的每一步都保持共同共轭不变性。若另一族数据是正交变换下的搬运，且该变换保持 \({\cal C}\)，函数和梯度便按同一变换搬运，条件是两边取相同的 \(M,P_0,\sigma,s\)。对三轴中心乘法，这正是后页 [DISTANCE](DISTANCE.md) 需要的协变性。
