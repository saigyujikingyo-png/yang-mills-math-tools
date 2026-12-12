# 一种紧单群正例、一次丢失与一个斜环反检

以下三项核对不同的推论。第一项是真实的二维紧单群 Wilson 作用，第二项是只保留电核和时间转移的模型，第三项是单个分辨率的四边张量。均不把它们外推到四维弱裸耦合构造。

## 1　二维 \(SU(2)\) 上的真实单片

固定空间周长 \(L>0\)，时间长 \(R\)。取 \(L/a,R/a\) 为整数，\(\beta=\beta_0/a^2,\ \beta_0>0\)。每个面用 \(e^{\beta(\Re\operatorname{Tr} U/2-1)}\)。单片为 \(N=L/a\) 条空间边，读数
\[
                 f(X)=\tfrac12\Re\operatorname{Tr}\prod_{j=1}^N X_j.
\]
将 \(SU(2)\) 视为单位四元数，\(f\) 是积的实部。对 [POSTERIOR (9)](POSTERIOR.md) 的观测 \(W_j=X_j+\xi_j/\sqrt\beta\) 取未截断的 \(g(W)=\Re\prod W_j\)，每边四个实高斯独立。它只用于单次最小二乘上界。给定 \(X\) 时，四元数积的期望为原积，模平方的期望为 \((1+4/\beta)^N\)，所以
\[
       \langle f,(1-P)f\rangle_\pi
       \le E|f(X)-g(W)|^2
       \le (1+4/\beta)^N-1\le C_{L,\beta_0}a.                       \tag{34}
\]
首项就是给定 \(W\) 后的 \(f\) 条件方差平均。该证明对单片先验无需任何假设。令 \(n=\lfloor c/a\rfloor\)，由
\((1-p^{n+1})^2\le(n+1)(1-p)\)，
\[
                 \|P^{n+1}f-f\|_\pi^2\le C_{L,\beta_0}(c+a).
\]
真正代入 [SEAM (8)](SEAM.md) 的是有界的 \(C^*P^n f\)，故此处未截断的估计器不影响该式的幅度条件。

为独立确认这里有正的物理时间窗，在生成树上规到恒等后，片的规范不变空间是绕圈积的类函数。该空间的正交归一基为
\(\chi_k(\theta)=\sin((k+1)\theta)/\sin\theta,\ k\ge0\)，
Haar 角密度 \(2\sin^2\theta/\pi\)。密度由单位三球面积元得到，类函数正交完备性由乘 \(\sin\theta\) 后的普通正弦基得到。具体地，两个变量的 \(k\) 次齐次多项式表示在对角圆群下有 \(k+1\) 个互异的单项式权，升降算子 \(z_1\partial_{z_2},z_2\partial_{z_1}\) 连通全部权，故不可约。其迹为 \(\chi_k\)。单步没有磁面，时间规的每一边独立卷积同一中心核，完整投影保留类函数。由中心卷积对不可约矩阵元是标量，绕圈每边贡献一次，故首值归一后
\[
          T\chi_k=\left(\frac{I_{k+1}(\beta)}{I_1(\beta)}\right)^N\chi_k,
     \quad I_j(\beta)=\frac1\pi\int_0^\pi e^{\beta\cos\theta}
                                                \cos(j\theta)\,d\theta .
                                                                        \tag{35}
\]
直接对角积分，将 \(\sin\theta\,e^{\beta\cos\theta}\) 分部积分即得单边系数。对 \(k=1\)，单边比也是加权 \(\cos\theta\) 的期望，角权为
\(e^{-\beta(1-\cos\theta)}\sin^2\theta\)。作 \(z=\sqrt\beta\,\theta\)，以 \(1-\cos\theta\ge2\theta^2/\pi^2\) 支配，得
\(\beta E(1-\cos\theta)\to3/2\)。因此
\[
                  E_1=-a^{-1}\log T_1\ \longrightarrow\
                              m=3L/(2\beta_0)>0.
\]
此外 \(I_j\) 在整数轴上对数凹。展开 \(e^{\beta(t+1/t)/2}\) 可见它是两个序列 \((\beta/2)^j/j!\) 在非负半轴及其反向的卷积。各自的双边 Toeplitz 矩阵所有二阶小行列式非负，这是相邻比单调且支撑无洞的直接结果。两矩阵相乘时按列对展开二阶小行列式，先截断中间指标再取极限，符号保留。故 \(I_{k+1}/I_1\le(I_2/I_1)^k\)，并且
\[
                          Z_R\le(1-e^{-R E_1})^{-1}.
\]
在 \([\tfrac12 m,2m]\) 的正向跃迁中，\(f=\chi_1/2\) 的真空到第一态一项是 \(1/(4Z_R)\)，对所有充分大 \(R\) 有严格正的共同下端。在同一组矩阵元上，热加权的平方范数小于等于 \(\|\cdot\|_\pi^2\)，见 [POSTERIOR (13)](POSTERIOR.md)。故固定充分小的 \(c>0\)，(34) 使 \(P^{n+1}f\) 在这个正窗上也有统一正权。

这验证了非交换紧单群、完整投影、真实热圆中反复后验观测仍能留下物理窗。空间周长固定，绕圈读数占整个空间。它没有给出可装入三维多个互不相交块的四维低能词。原四维构造中 \(\beta\) 仅按对数增长时，(34) 的末端估计失效。另见[裸长路的私有边衰减](../temporal-tilt/PRIVATE.md)，不能把这里的绕圈直接当作四维见证。

## 2　两份电特征能保留后验重抽丢掉的时间模

在每个位置独立取 \(X=\pm1\)，一步电核和转移为
\[
 q(X,X')=e^{-\beta|X-X'|^2/2},\quad
 T=\frac1{1+r}\begin{pmatrix}1&r\\r&1\end{pmatrix},
 \qquad r=e^{-2\beta}=\tanh(Ea/2),\quad E>0 .
\]
没有空间相互作用。取真实的有限时间圆及 \(M_0\) 份独立张量积。首值为一，另一特征值为 \(e^{-Ea}\)。一张片上 \(X\) 公平，\(f(X)=X\)，有
\[
 Q_l(f)=\frac{e^{-El}+e^{-E(R-l)}}{1+e^{-ER}},
 \qquad J_R(t)=M_0\log
         \frac{(1+e^{-Et})(1+e^{-E(2R-t)})}{(1+e^{-ER})^2}.        \tag{36}
\]
\(f\) 的一步真均方增量是 \(O(a)\)，正窗权至少 \(1/2\)。

给 \(W=X+\xi/\sqrt\beta\)，后验均值为 \(\tanh(\beta W)\)。在奇函数一维空间上 \(P\) 的特征值 \(p\) 满足
\[
       1-p=E\operatorname{sech}^2(\beta W)
        =\frac{e^{-\beta/2}}{\sqrt{2\pi\beta}}
          \int_{\mathbb R}\frac{e^{-z^2/(2\beta)}}{\cosh z}\,dz
         \asymp \frac{a^{1/4}}{\sqrt{|\log a|}} .
\]
换元 \(z=\beta W\) 后用可积的 \(1/\cosh z\) 支配。因此任意固定 \(c>0\) 都有 \(p^{\lfloor c/a\rfloor}\to0\)。仅知原片一步增量为 \(O(a)\) 不能推出 [POSTERIOR (14)](POSTERIOR.md)。

改用 [CURRENT (33)](CURRENT.md) 的两份，取实单位向量
\(s_+=(1,0),\ s_-=(\sqrt r,\sqrt{1-r})\)，及反自伴矩阵
\(A=\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)\)。第一份的系数恰为
\[
 r_i(X,X')=\frac12\sqrt{\frac{1-r}{r}}(X-X'),\qquad
 s_{li}=\frac12\sqrt{\frac{1-r}{r}}(Q_l-Q_{l+a}).
\]
后式在 \(l+a\le R/2\) 成立，因为给定远片的均值差就是远片符号乘上括号。于是当 \(u<v=u+1\le R/2-1\) 时
\[
      \sum_{l=u}^{v-a}s_{li}^2\ \longrightarrow\
          \frac E2\int_u^v
             \left(\frac{e^{-El}-e^{-E(R-l)}}{1+e^{-ER}}\right)^2 dl
                          \ \ge c_E e^{-2Eu}.
\]
加上 \(M_0\) 个位置，恢复 (36) 在 \(2u=t+O(1)\) 的体积及指数阶。相反，把同一个两维构造放到四份时，第一份重叠改为 \(r^{1/4}\)，任意反自伴收缩在这个二维张成空间上的分子至多一。反向和正向转移之差为 \(O(a)\)，所以单块 \(\rho_{li}=O(a^{3/4})\)，一段的平方和趋零。这个例子解释了为何同时保留两份和四份，以及为何两份只按低次矩付费。

## 3　单尺度反射结构不能直接给斜环价格

考虑只有一个方格分辨率的四边张量。每根边颜色为 \(1,\ldots,n\)，按东、北、西、南顺序记为 \(a,b,c,d\)，局部权取
\[
 A_{abcd}=\delta_{ab}\delta_{cd}+\delta_{ad}\delta_{bc}
                  + z\delta_{ac}\delta_{bd},\qquad
       z=n^{-\alpha},\quad 0<\alpha<1/4 .
\]
该权具有方形的二面体对称。令 \(S\) 交换两个张量因子，\(e=\sum_{j=1}^n e_j\otimes e_j\)。斜向相邻两边的矩阵以及普通两行的转移分别为
\[
 \begin{split}
 P_{ab,cd}=A_{abdc}&=(I+|e\rangle\langle e|+z S)_{ab,cd},\\
 G_{aj,ck}=\sum_{b,d}A_{abcd} A_{jdkb}
       &=\big[(4z+nz^2)I+2(S+|e\rangle\langle e|)\big]_{aj,ck}.
 \end{split}
\]
前者正定，后者对充分大 \(n\) 正定，另一普通方向相同。每项等式可展开 Kronecker 符号核对。方环周期 \((2,0),(0,2)\) 的裸配分为 \(\operatorname{Tr}G^2\)。同体积的斜环周期 \((1,1),(2,-2)\) 的商图是四元循环，向北一步等于向西一步。记点 \(j\) 的东、北颜色为 \(u_j,v_j\)，该点因子为 \(A_{u_j v_j u_{j-1} v_{j+1}}\)。它是从 \((u_{j-1},v_j)\) 到 \((u_j,v_{j+1})\) 的 \(PS\) 元素。故斜环配分为 \(\operatorname{Tr}(PS)^4=\operatorname{Tr}P^4\)。使用的是 \(P\) 的正性，单个 \(PS\) 不必正。

写 \(b_n=4z+n z^2\)。\(G\) 的谱为 \(b_n+2(n+1)\) 一次，
\(b_n+2\) 共 \(n(n+1)/2-1\) 次，\(b_n-2\) 共 \(n(n-1)/2\) 次。
对 \(0\le u\le4\) 一致地，
\[
 \log\operatorname{Tr}G^u=2\log n+u\log b_n+o(1).
\]
确实，第一项相对 \(n^2 b_n^u\) 至多 \(C n^{-2+8\alpha}\)，其余用 \(b_n\to\infty\)。于是
\[
 \begin{split}
 \log\frac{\operatorname{Tr}G^u\operatorname{Tr}G^{4-u}}
                   {(\operatorname{Tr}G^2)^2}&=o(1),\\
 \log\frac{\operatorname{Tr}P^4}{\operatorname{Tr}G^2}
                   &=4\alpha\log n+o(1)\longrightarrow\infty .    \tag{37}
 \end{split}
\]
第二行用 \(P\) 在 \(e\) 上的本征值 \(n+1+z\)，其余为 \(1\pm z\)。
局部权若要求严格正，可给每个元素加 \(n^{-20}\)。\(P\) 增加一个非负秩一项，\(G\) 的每个元素改变量至多 \(C n^{-18}\)，算子范数改变量至多 \(C n^{-16}\)。谱上端及正下端的相对误差因此趋零，(37) 保持。

这里普通轴的长二短一与斜轴的两步正性都在同一组局部权上成立。任意非整长度的 \(G^u\) 只是谱数。这个例子排除了只用这两种单尺度正矩阵及方格对称、以普通三圆曲率给同体积斜环费用一致上端的路线。没有构造在所有分辨率上相容的局域 Wilson 权，不能据此断言真实四维 \(\Gamma\) 会发散。
