# 条件静荷核和连续多步的损失

令 \(t_a\) 为基本表示中的三个单位虚四元数矩阵。把 \(2\times2\) 复矩阵
视作 \(\mathbb C^2\otimes\overline{\mathbb C^2}\)，取
\[
 \mathcal U(q)=q_x\otimes\overline{q_y},\qquad
 M=M_{xy}(X,Y)=E_*\mathcal U(q).
\]
这是一个收缩。由条件独立，
\[
 MM^*=E_*(r_x\otimes\overline{r_y}),\qquad
                  \tfrac14\operatorname{Tr}MM^*=E_*s_xs_y .        \tag{25}
\]
以下用 [README (1)](README.md) 的条件。令 \(z\) 为 \(y-x\) 的最短代表，
\(\gamma\) 为一条相应的坐标折路。

## 1　四个奇异值

交换 \(q,q'\) 使 \(v\) 变号，\(s\) 不变，故混合一次项消失。由 (23)、(24)，
\[
 E|(1-s_xs_y)v_x v_y^{\mathsf T}|=o(\epsilon^2).
\]
确实同号时 \(1-s_xs_y\le |v_x|^2+|v_y|^2\)，异号用概率上端。
把两个 \(sv\) 分别换成 \(\zeta_t\)，再由 [GREEN (7)](GREEN.md) 得
\[
 MM^*=(1-6g_3/\beta)I+
       \frac{2g(z)}{\beta}
               \sum_{a,b}R(X_\gamma)_{ab}t_a\otimes\overline{t_b}
                        +o_{L^1}(\beta^{-1}) .                     \tag{26}
\]
误差对 \(x,y\) 一致，但上确界在期望外。去掉第一因子的酉共轭，
上述和在矩阵 \(F\) 上作用为
\(\sum_a t_a F t_a^*=2\operatorname{Tr}(F)I-F\)，本征值为 \(3,-1,-1,-1\)。
故奇异值平方的损失乘 \(\beta\) 依次为
\[
                6(g_3-g(z)),\qquad 6g_3+2g(z)\ \text{三重},
                                                                    \tag{27}
\]
误差 \(o_{L^1}(1)\)。\(x=y\) 时第一项逐场为零，对应矩阵单位方向，
余下三维是伴随表示。若两点相邻，第一项为 \(1\)，因 \(6(g_3-g(e_1))=1\)。

## 2　给定所有空间片后的双线

取连续 \(\ell\) 条各不相同的时间缝，给定全空间片历史
\(\mathcal X\)，时间键分层条件独立。因而对应按序两条时间线的条件矩阵为
\[
 \mathcal M=
 E\left[
    (q_{0,x}\cdots q_{\ell-1,x})\otimes
        \overline{(q_{0,y}\cdots q_{\ell-1,y})}\ \middle|\ \mathcal X
    \right]=M_0\cdots M_{\ell-1}.
\]
若空间格距 \(|z|\to\infty\)，则 \(g(z)\to0\)。由 (26) 和逐项望远镜，
令 \(b_\beta=1-6g_3/\beta\)，有
\[
   E\|\mathcal M\mathcal M^*-b_\beta^\ell I\|_{\rm op}
       \le \ell\sup_i E\|M_iM_i^*-b_\beta I\|_{\rm op}
       =o(\ell/\beta).
\]
每个外部乘子都是收缩，此处不要求相邻片独立。于是
\[
      \ell/\beta\to\tau<\infty
      \quad\Longrightarrow\quad
      \tfrac14\operatorname{Tr}\mathcal M\mathcal M^*
                       \to e^{-6g_3\tau}\quad\text{于 }L^1.        \tag{28}
\]
若 \(\ell/\beta\to\infty\)，先保留任意固定 \(\lfloor T\beta\rfloor\)
步再由收缩让 \(T\to\infty\)，得极限零。\(x=y\) 的纯伴随三维块同理，
指数为 \(8g_3\)，矩阵迹改为除三。固定非零格距的两种本征空间在不同步之间
会相对转动，不能把四个数直接各自做幂。
[LINES §2](LINES.md) 补入真矩形下界后解决了这一点。

## 3　和物理时间的关系

普通核 \(T(X,Y)\) 乘以 \(M(X,Y)\) 给两点静荷核 \(T_c\)。
(25)–(28) 只描述保留全空间片、再条件平均的时间线。
积分掉中间空间片还会有额外抵消，也不能先把典型矩阵误差对任意长圆取幂。
[真正的首根](STATIC.md) 对这个问题另用整个圆上的联合指数矩及变分。
两项结果都在带外源的通道上。十月裸轨道上 \(a\beta\to0\)，
故 (28) 的过渡在物理时间趋零处。静荷的裸能量含发散自能，
无从据此推出普通 Gauss 转移的中性谱隙、去自能后线性禁闭或冷端热迹判据。
