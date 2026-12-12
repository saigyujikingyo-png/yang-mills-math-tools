# 离散轨道端距与真平坦商动能

用 [COMPONENT (1474)–(1478)](../small-shape81/COMPONENT.md) 和 [SPEED (1479)–(1485)](../small-shape81/SPEED.md) 的任一平坦分支。它由 \(G^3\) 中的交换三元组同时共轭取商，且等于 \(K^3/\Gamma_A\)。\(K\) 为 \(Z_G(A)^\circ\) 的极大环面，\(\mathfrak a=\operatorname{Lie}K\)，\(A\) 为该分支固定的一份交换三元组。三轴权
\[
 a_i=\sqrt V/L_i,\quad a_-=\min_i a_i,\quad
       |x|_a^2=\sum_i a_i^2|x_i|^2
\]
同时用于三份李代数和三份群距。记 \(B(x)_i=A_i e^{x_i}\)，\(x\in\mathfrak a^3\)。用 \(q=[B]\) 表规商点，写
\[
 \rho(q,q')=\min_{g\in G}\left(\sum_i a_i^2
                  d_G(B_i,gB_i'g^{-1})^2\right)^{1/2}.
\]
由 (1480) 有 \(\rho\le d_Q\)，\(d_Q\) 是仿射环面商的长度距。下面只在**离散作用的全局极小多边形**上把 \(\rho\) 换回 \(d_Q\)。不使用两组任意交换三元组的最近共轭能由共同 Weyl 元实现这一断言。

## 1　结论与最近一边

设 \(4\le L_i\le L=h^{-o(1)}\)，时长 \(\tau,\tau^{-1}\le P_*\)，\(P_*\) 允许为 \(L,1+|\log h|\) 的固定多项式。整数 \(J\) 个时间间隔 \(t_j\in[b,2b]\)，\(\sum t_j=\tau\)，
\(h^{1/3}/P_*\le b\le P_* h^{1/3}\)。固定扭转 \(\zeta\in Z(G)^3\) 保持本分支，令 \(q_J=\zeta q_0\)。则
\[
 \boxed{\quad
 \inf_{q_0,\ldots,q_{J-1}}
 \sum_{j=0}^{J-1}\left\{\frac{\rho(q_j,q_{j+1})^2}{2t_j}
                   +\frac{t_j}{2}(D(q_j)+D(q_{j+1}))\right\}
       \ \ge\ \mathcal I_{A,\zeta}(\tau)-O_*(b^2).
 \quad}                                                             \tag{U5}
\]
势 \(D\) 与 [POTENTIAL (1504)–(1506)](../small-shape81/POTENTIAL.md) 相同，\(\mathcal I_{A,\zeta}\) 为本分支用真商速率的定时作用下确界。只用势在实提升上有多项式的振幅、Lipschitz 与半凸常数。

极小值因紧性达到。用一条满足端点条件的实匀速路采样，得极小值至多 \(P_*\)，故每边 \(\rho\le P_*\sqrt b=o(a_-)\)。将极小多边形以 \(q_{j+J}=\zeta q_j,\ t_{j+J}=t_j\) 延长。固定其中一边，允许向前或向后。首端取任意 \(B=B(x)\) 代表，末端在自身共轭类中取最近代表 \(B'\)。令
\[
  B'_i=e^{u_i}B_i,\qquad U_i=\operatorname{Ad}_{B_i},\quad
         D_i=I-U_i,\qquad |u|_a=\rho .
\]
取短对数合法。沿起点共同共轭作一阶变分，以及用两端的交换性，有
\[
 \sum_i a_i^2D_i^*u_i=0,\qquad
 D_j u_i-D_i u_j
  =R(u_j,U_j u_i)-R(u_i,U_i u_j),\qquad
 R(v,w)=\log(e^v e^w)-v-w .                                        \tag{U6}
\]
这里的 \(i,j\) 是轴指标。对任意同时被 \(U_i\) 保持的正交分量 \(w\)（投影与各 \(U_i\) 对易），仍有 \(\sum a_i^2D_i^*w_i=0\)。由 [SLICE (1443)](../small-shape80/SLICE.md)，
\[
 \sum_{i<j}a_i^2a_j^2|D_j w_i-D_i w_j|^2
       =\sum_{i,j}a_i^2a_j^2|D_i w_j|^2 .
\]

在 \(\mathfrak g_{\mathbb C}\) 上取固定共同正交单位本征基 \(e_\nu\)，同时对角化 \(\operatorname{Ad}K\) 和 \(\operatorname{Ad}_{A_i}\)。相应实权和相位为 \(\lambda_\nu,\theta_{\nu i}\)，即 \(U_i\) 的本征值为
\(e^{\mathrm i(\theta_{\nu i}+\lambda_\nu(x_i))}\)。可使 \(\mathfrak a\) 的实正交基也在其中。置
\[
 g_\nu(x)=
  \left(\sum_i a_i^2 |1-e^{\mathrm i(\theta_{\nu i}+
                                            \lambda_\nu(x_i))}|^2\right)^{1/2},
 \qquad m_\nu(u)=\left(\sum_i a_i^2|[u_i,e_\nu]|^2\right)^{1/2}.
\]
上式的旋度平方等于
\(\mathcal L_x(w)^2=\sum_\nu g_\nu(x)^2|w_\nu|_a^2\)，\(w_\nu\) 是三份 \(e_\nu\) 坐标。取小常数 \(\epsilon>0\)，下文只依群确定。定义
\[
 M=\max\{m_\nu(u):\ m_\nu(u)\ge\epsilon g_\nu(x)\},
 \qquad
       m_\nu(u)\le \epsilon g_\nu(x)+M.                              \tag{U7}
\]
最大值取遍延长多边形的全部有向边、全部上述起点代表与最近末代表及全部 \(\nu\)。空集取零。因中心有限、代表可在紧环面上选、短对数连续且最近性为闭条件，最大值达到。显然 \(M\le C\max \rho=o(a_-)\)。目标是 \(M\le P_* b^2\)。

## 2　非对角分量的相对间隙

以下常数 \(C\) 只依赖群及固定有限份分支资料，不依赖权的比值。写 \(p_i\) 为 \(u_i\) 在 \(\mathfrak a\) 上的正交投影。首先，
\[
         |u-p|_a\le C M,\qquad
         |\lambda_\nu(p)|_a\le\epsilon g_\nu(x)+C M .
\]
确实，对起点环面 \(\mathfrak a\) 的每个基向量，(U7) 中 \(g_\nu=0\)。将对应 \(m_\nu^2\) 求和，控制了 \(u\) 在全部非零权上的平方范数，因为有限个非零权有固定正的模下端。零权中不在 \(\mathfrak a_{\mathbb C}\) 的方向至少一个固定相位非平凡，由 (1475) 可知它们的 \(g_\nu\ge c a_-\)。在 (U6) 中，\(|R(v,w)|\le C|v|\,|w|\)，而两输入都在 \(\mathfrak a\) 时为零。用 [SLICE (1444)](../small-shape80/SLICE.md) 的交叉权估计，或分别减去 \(R(p_i,p_j)\) 并对两个变量用 \(|\partial_vR|\le C|w|,\ |\partial_wR|\le C|v|\)，得
\(\mathcal L_x(u-p)\le C|u|_a|u-p|_a\)。故余下零权的范数至多 \(C|u|_a|u-p|_a/a_-\)，可吸收。第二式由三角不等式及 (U7) 即得。若 \(M=0\)，每边均有 \(u=p\)，直接在 \(\mathfrak a\) 接线段，\(d_Q\le\rho\)。以下设 \(M>0\)。

固定任一 \(x_*\in\mathfrak a^3\)，令
\[
 H=Z_G(B(x_*))^\circ,\qquad
 \mathfrak h=\operatorname{Lie}H,\quad
 \mathfrak z=Z(\mathfrak h),\quad
 \mathfrak s=[\mathfrak h,\mathfrak h].
\]
\(\mathfrak h\) 含 \(\mathfrak a\)，复化后正是 \(g_\nu(x_*)=0\) 各方向的和。它及其正交补对全部 \(U_i\) 不变。存在固定 \(K_0\) 使
\[
 \boxed{\quad
  g_\nu(x)>K_0 M\quad\text{对所有 }e_\nu\in\mathfrak h_{\mathbb C}^\perp
       \quad\Longrightarrow\quad u_i\in\mathfrak h\quad(1\le i\le3).
 \quad}                                                             \tag{U8}
\]
这里 \(x\) 是该边当前首端，\(x_*\) 可与之不同。

为证 (U8)，写 \(u=p+v+w\)，其中 \(v\in(\mathfrak h\ominus\mathfrak a)^3\)，\(w\in(\mathfrak h^\perp)^3\)。有 \(|v|_a+|w|_a\le C M\)。需要在 (U6) 中保留 \(p\) 对不同本征方向的实际交换速度。小图内
\[
             R(a,b)=\mathcal T(a,b)[a,b]
\]
且 \(\mathcal T\) 为有界光滑的矩阵空间线性算子族。对
\(e^{(1-t)(a+b)}e^{ta}e^{tb}\) 求导，得到
\(e^{(1-t)(a+b)}[e^{ta},b]e^{tb}\)，再用
\([e^{ta},b]=\int_0^t e^{sa}[a,b]e^{(t-s)a}ds\)。
对 \(e^ae^b\) 与 \(e^{a+b}\) 之间的线段积分矩阵对数微分，便得此表示。

从 \(R(u_i,U_i u_j)\) 减去把 \(w\) 去掉时的值，后者在 \(\mathfrak h\) 内。按 \(\big(\sum_{i,j}a_i^2a_j^2|\cdot|^2\big)^{1/2}\) 估差。改变 \(\mathcal T\) 而保留原先无 \(w\) 的交换子，至多付
\(C(|w|_a/a_-)|u|_a |v|_a\)，因为 \(p_i,p_j\) 互相交换。改变交换子时，含 \(w\) 与 \(v\) 或另一个 \(w\) 的项至多付 \(C M |w|_a\)。其余项的上端为常数乘
\[
       \left(\sum_\nu|\lambda_\nu(p)|_a^2|w_\nu|_a^2\right)^{1/2}
             \le \epsilon\mathcal L_x(w)+C M|w|_a.
\]
这里用到 \(U_i\) 在每个本征轴上为模一乘子，且固定 \(p_j\)。将 (U6) 投到 \(\mathfrak h^\perp\) 并用 (1443)，得
\(\mathcal L_x(w)\le C\epsilon\mathcal L_x(w)+C M|w|_a\)。
先固定 \(\epsilon\) 使首项可吸收，再取 \(K_0\) 充分大，(U8) 即得。

## 3　共同中心化子内的分解

对固定 \(R\ge K_0\)，把满足 \(g_\nu(x)\le R M\) 的方向收集起来。存在 \(x_*\)，使这些方向同时有 \(g_\nu(x_*)=0\)，且
\[
                         |x-x_*|_a\le C R M .
\]
确实，先将 \(x_i\) 取入固定有界基本域。上述各方向的
\(\theta_{\nu i}+\lambda_\nu(x_i)\) 与适当 \(2\pi k_{\nu i}\) 相差至多 \(C R M/a_i\)。对每个轴只有有限份可能的实仿射方程组。无解者的残差有固定正下端，因 \(R M/a_-\to0\) 被排除。对可解者正交投影到解集，线性逆的范数在有限族上一致有界。逐轴乘回 \(a_i\) 得所需估计。任何新增的 \(g_\nu(x_*)=0\) 方向在原点 \(x\) 也有 \(g_\nu(x)\le C R M\)。投影还使 \(x_i-x_{*,i}\) 落入所选权的实对偶向量张成空间中。

仍取 (U8) 的 \(H,\mathfrak h,\mathfrak z,\mathfrak s\)。由 (1475)，\(\mathfrak a\) 是 \(\mathfrak h\) 的 Cartan 子代数，\(\mathfrak z\subset\mathfrak a\)，且 \(\mathfrak a\cap\mathfrak s\) 是 \(g_\nu(x_*)=0\) 所有权的实对偶向量张成空间。用同一个 \(x_*\)，考虑当前起点写成
\[
        x=x_*+c+z,\qquad c\in\mathfrak z^3,\quad
                                  z\in(\mathfrak a\cap\mathfrak s)^3.
\]
在上段初始点可取 \(c=0\)，其后 \(c\) 允许变动。设 \(|z|_a\le D_0 M\)，\(D_0\) 为固定常数，且 (U8) 的间隙条件仍成立。将 \(u\) 分为中心部分 \(u^0\) 与半单部分 \(u^s\)。有
\[
 \begin{split}
  |u^s|_a&\le C(1+D_0)M,\qquad
    \rho^2=|u^0|_a^2+|u^s|_a^2,\\
  x'&=x_*+c'+z',\qquad c'=c+u^0,\quad
        z'\in(\mathfrak a\cap\mathfrak s)^3,\quad
        \big||z'|_a-|z|_a\big|\le |u^s|_a,\\
  g_\nu(x')&\ge (1-\epsilon)g_\nu(x)-C(1+D_0)M
                                  \qquad(\text{所有 }\nu).
 \end{split}                                                       \tag{U9}
\]
其中 \(B(x')\) 是该边末点的一个代表。

第一式由 §2 的 \(|u-p|_a\le C M\) 和
\(|\lambda_\nu(p)|_a\le\epsilon g_\nu(x)+C M\) 得到，因为 \(\mathfrak h\) 内的权在 \(x\) 的间隙至多 \(C |z|_a\)，且有限份权系对 \(\mathfrak a\cap\mathfrak s\) 的张成有统一常数。最近末点的三份群元为
\[
        B'_i=B(x_*)_i\,e^{c_i+u_i^0}\,
                                    (e^{u_i^s}e^{z_i}).
\]
最右边的三份小因子互相交换，因为其余因子均与 \(H\) 交换且彼此交换。它们的短对数在 \(\mathfrak s\) 内并互相交换，能由同一个 \(H\) 元送入 \(\mathfrak a\cap\mathfrak s\)。取此后得到的三个对数为 \(z'_i\)。由双不变群距的三角不等式，
\(\big||z'_i|-|z_i|\big|\le |u_i^s|\)，给第二行。最后，\(x'-x=u^0+z'-z\)，而 \(u^0-p\) 的带权模至多 \(|u^s|_a\)。将 §2 对 \(\lambda_\nu(p)\) 的估计代入间隙函数的 Lipschitz 界即得第三行。

对单独一边只需在上面取 \(R=K_0\)。用 \(x\) 到 \(x'\) 的 Cartan 直线和中心正交分解，得到
\[
                    d_Q(q,q')^2\le \rho(q,q')^2+C M^2.             \tag{U10}
\]
接下来要证明对极小多边形 \(M\) 小到足以在逐边求和后仍保二次误差。

## 4　有限邻窗排除大的交换速度

选实现 (U7) 中 \(M>0\) 的有向边，记起点为第零点，末点为第一点，相应方向为 \(e_{\nu_0}\)，于是 \(g_{\nu_0}(x_0)\le M/\epsilon\)。若取反向，反向排列整条时间列，扭转取逆，仍可作下文的局部变分。

下面说明可选定**固定常数** \(R,k\)，在 \(-k,\ldots,k\) 上反复使用 (U9)，使中心化子相同。令 \(R\ge\max(K_0,1/\epsilon,1)\)，设 \(k=k(R)=\lceil C_1 R^2\rceil\)，\(C_1\) 为 §5 中取定的群常数。若在 \(x_0\) 的所有间隙中都没有
\[
                       R M< g_\nu(x_0)\le T(R) M
\]
这一档，\(T(R)\) 充分大，则从 \(x_0\) 按 §3 构造的 \(x_*\) 包含全部小间隙方向，并且不含任何大间隙方向。起点 \(|z_0|_a\le C R M\)。沿两个方向取最近末代表，用 (U9) 逐次调整到 \(B(x_j)\)。得到
\[
   x_j=x_*+c_j+z_j,\quad |z_j|_a\le C_R M
       \quad(-k\le j\le k),\qquad
     |u^s_{0\to 1}|_a\ge c M .                                    \tag{U11}
\]
确实，起始 \(D_0=C R\)，随后 (U9) 允许用 \(D_{j+1}=C'(1+D_j)\) 逐步增长。取 \(C_R\) 为 \(k\) 步的最大值。再取 \(T(R)\) 使从 \(T(R)\) 开始的迭代 \(t\mapsto(1-\epsilon)t-C(1+C_R)\) 在 \(k\) 步内始终大于 \(K_0\)，并大于 §3 首段排除新增大间隙所需的门槛。这样每步均满足 (U8)。第一边取原来实现最大值的末代表再作 (U9) 中的共轭，\(e_{\nu_0}\in\mathfrak h_{\mathbb C}\) 与中心部分交换，故 \(M\le C|u^s_{0\to 1}|_a\)。

保证存在上述空档，只要从初始 \(R\) 起递推取严格递增的 \(R_{l+1}=T(R_l)\)，考察 \(\dim G+1\) 个不交档即可。常数可能很大，却只有固定有限种，和 \(h,L\) 及多边形无关。所有短对数与小间隙条件可对这些常数同时满足，且 \(J>2k+1\)。选 \(C_1\) 只需 (U11) 中绝对下端的常数及 \(|z_0|_a\le C R M\)，与 \(C_R,T(R)\) 无关。

## 5　只改半单部分的局部比较

记 \(r_j=|z_j|_a\)，\(T_-=\sum_{j=-k}^{-1}t_j,\ T_+=\sum_{j=0}^{k-1}t_j\)。对左半窗可按从零往左的方向取边速度，右半窗从零往右。写
\[
       S=\sum_{j=-k}^{k-1}\frac{|u_{\{j,j+1\}}^s|_a^2}{t_j},
\]
其中标号指该边选定的上述定向。由 (U9)、(U11) 与 Cauchy，
\[
 S\ge c M^2/b,\qquad
 S\ge\frac{(r_{-k}-r_0)^2}{T_-}+
                  \frac{(r_k-r_0)^2}{T_+}.
\]
另一方面，\(H\) 的 Weyl 群在 \(\mathfrak a\cap\mathfrak s\) 上的平均为零，因该半单部分的根张满。可选同一 Weyl 元使它在三坐标上作用后的 \(z_k\) 与 \(z_{-k}\) 带权内积非负。此改变不动末轨道，因为它由 \(H\) 内的共同共轭实现，保持 \(B(x_*)\) 和 \(c_k\)。将所有 \(z_j\) 改成这两个端值之间按实际时间匀速插值的 \(\widetilde z_j\)，保留各自 \(c_j\)。新的轨道端距平方至多
\[
             |c_{j+1}-c_j|_a^2+
                           |\widetilde z_{j+1}-\widetilde z_j|_a^2.
\]
首项就是原边中心能量的分子，由 (U9) 精确抵消。势的单点变化至多 \(P_* C_R M\)，由 (1506) 和 (U11) 即得。即使窗口跨时缝，也可同时在扭转延长中逐周期作此替换，因窗长小于一周且端轨道未动。由多边形极小性，
\[
        S\le\frac{r_{-k}^2+r_k^2}{T_-+T_+}+C_R' P_* b M .
\]
因 \(kb\le T_\pm\le2kb\)，有 \(1/(T_-+T_+)\le (2/3)/T_\pm\)。径向下端采用
\((x-y)^2\ge(5/6)x^2-5y^2\)，与刚得的上端合并即有
\[
    c M^2/b\le S
          \le C r_0^2/(kb)+C_R''P_* b M
          \le C' R^2 M^2/(kb)+C_R'' P_* b M .
\]
取 \(C_1>2 C'/c\) 即可吸收中间的尺度项，得到
\[
                             M\le P_* b^2 .                         \tag{U12}
\]
选定 \(C_1\) 后可把有限组 \(C_R''\) 的最大值放进 \(P_*\)。

## 6　回到真商路

由 (U10)–(U12)，将每边换成真商距离的匀速最短路，只增加动能至多 \(C M^2\sum_j t_j^{-1}=O_*(b^2)\)。按 (1485) 该路满足原扭转条件。每段可用两个合适实代表间的直线作提升。由 (1506) 的半凸性，势积分至多为两端梯形和加 \(C t_j d_Q(q_j,q_{j+1})^2\)。后者全程求和为 \(O_*(b^2)\)，因为此时真商总动能仍为 \(O_*(1)\)。这证明 (U5)。
