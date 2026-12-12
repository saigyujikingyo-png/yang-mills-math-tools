# 同一物理块上后验角梯度必须经历多大放大

本页给出一个实际 Wilson 必要条件及其反向充分条件。取与 [WILSON (20)](WILSON.md) 相同的群、作用和热核。这里取**整张细格** \(N=L^4\)，所有原链接都加辅助噪声，不改动力学作用。取固定物理 \(h>0\) 和 \(b=\lfloor h/a\rfloor\)。两道切口分别在同一原周期上向外移动 \(b\) 步，两条带不相交。用 [BLOCK](../coherent-tube/BLOCK.md) 的实际归一，\(U\) 已中心化，\(f_j=E[U\mid X_j]\)，\(C_j=E|f_j|^2\)，\(D=C_0-C_b\)。先给标量式，复值取实部。假定 \(\|U\|_\infty\le M\)，固定物理周期及传播长度后 \(M\) 可任意有限。

## 1　用真实原作用给起点的全部梯度付费

令 \(F=b^{-1}\sum_{j=0}^{b-1} h_j\)，其中
\(h_j=E_\xi E[f_j\mid\sqrt\beta(X_j+Y_j)+\xi]\)，相邻片 \(Y_j\) 用两侧真实时间键搬回。[BLOCK (1)–(4)](../coherent-tube/BLOCK.md) 的有限块计算不需 \(ba\to0\)，给
\[
      EF=0,\quad |F|\le M,\quad E|F|^2\ge C_b,\qquad
          E_\mu|\nabla_{\rm 全格} F|^2\le {4\beta\over b^2}D .       \tag{23}
\]
这里最后一个常数也计入时间键。设 \(Q\) 为各 \(h_j\) 对端点和的环境梯度平方之期望总和。由一阶 Hermite 投影，\(Q\le\beta D/4\)。每个空间键属于至多两项，每个端点和产生两个空间梯度，故空间部分至多 \(4Q/b^2\)。每根真实时间键只在对应一步的六个邻接空间键中出现，单位角导数作用于任一乘积的范数至多一。用一次 Cauchy，每个端点和在两个时间键各出现一次，给时间部分至多 \(12Q/b^2\)。两部分相加得 (23)。这一步可用更紧的常数，后面只依赖 \(b^{-2}\) 和 \(\beta\) 的幂。

## 2　热噪声上的对数导数

在整格上令 \(\nu_t\) 为加噪后相对乘积 Haar 的密度，\(m_t=E[F\mid Y_t]\)。以 \(w(t)=E_{\nu_t}|m_t|^2,\ I(t)=E_{\nu_t}|\nabla m_t|^2\) 记信号及其角导数。若 \(C_b>0\)，则各有限时刻的二者均正。因为分子为 \(F\nu_0\) 的热传播，均值为零，热传播单射，群连通。定义
\[
 {\mathscr L}_t=\Delta+\nabla\log\nu_t\cdot\nabla,\quad
 H_F(t)=
 {E_{\nu_t}\operatorname{Hess}(\log\nu_t)(\nabla m_t,\nabla\overline m_t)
   \over I(t)},\qquad
 U_F(t)={E_{\nu_t}|{\mathscr L}_t m_t|^2\over I(t)}.
\]
则
\[
         -w'=I,\qquad (\log I)'=H_F-U_F,\qquad U_F\ge I/w .          \tag{24}
\]
第一式见 [ORTHOGONAL (10)](ORTHOGONAL.md)。第二式可直接从
\(\partial_t m=\Delta m/2+\nabla\log\nu_t\cdot\nabla m\)
得到。对 \(I\) 求导，把密度的 Laplace 移到梯度平方，使用 Bochner 式，得到
\[
    I'=-2E|{\mathscr L}_t m|^2+
            E(\|\nabla^2 m\|^2+\operatorname{Ric}(\nabla m,\nabla\bar m)).
\]
再把加权 Bochner 式对 \(\nu_t\) 积分，后一项等于
\(E|{\mathscr L}_t m|^2+I H_F\)。最后一式来自
\(I=-E(\bar m {\mathscr L}_t m)\) 及 Cauchy。
每个有限格的函数光滑，可直接从 \(t=0\) 积分。

对 \(t>0\)，记 \(Z=\nabla_y\log K_t(q,y)\)，其中 \(K_t\) 是各原边的群热核乘积。直接求导给
\[
    \operatorname{Hess}\log\nu_t
       =E[\operatorname{Hess}\log K_t\mid Y_t]
                                    +\operatorname{Cov}(Z\mid Y_t).
\]
第一项按边分块，第二项含全部后验交叉。上界不能只取第一项。加权方向 \(\nabla m_t\) 也是同一后验的 \(\operatorname{Cov}(F,Z\mid Y_t)\)。

## 3　真实先验强制的累计放大

选定 \(0<\eta<1/80\)，取
\[
     T={4\log L-(2+\eta)\log\beta\over4c},\qquad
     B_F(t)=\int_0^t(H_F-U_F)(s)\,ds .
\]
由 (20)、(23)、(24)，任意上述真实块都满足
\[
 C_b\le o_R(1)M^2+
             {4\beta D\over b^2}\int_0^T e^{B_F(t)}\,dt .          \tag{25}
\]
特别沿 \(C_b\ge c_0>0\) 的原述序列，\(D\le M^2\) 且
\[
 \boxed{\quad
 \max_{0\le t\le T}\int_0^t (H_F-U_F-2c)(s)\,ds
 \ \ge\ {\eta\over2}\log\beta-O_{G,h,R,M,c_0}(1).\quad}             \tag{26}
\]
确实若左端为 \(B_*\)，积分至多为
\(e^{B_*} L^2\beta^{-1-\eta/2}/(2c)\)，而 \(b/L\to h/R\)。
同理，\(\max_t I(t)/I(0)\) 至少为常数乘 \(b^2/(\beta T)\)。
对真实低窗代理，[原谱到支撑相](../two-cut-gap/SOURCE.md)和[低窗表](../coherent-tube/DENSITY.md)已在每个固定物理长度给 \(c_0\)。由此，在此源类上试证 \(H_F\le 2c\)，甚至 \(B_F(t)\le 2ct+O_R(1)\) 都会失败。这个反向检验在有隙且保留非零有限能量读数时同样成立。

## 4　必须在固定比例的损失处停止

先检查一个会失败的假设。若不减 \(U_F\)，而把 (25) 的积分一直做到 \(T\)，由于 \(U_F\ge I/w\)，便有
\[
 {\beta\over b^2}\int_0^T e^{\int_0^t H_F}\,dt
    \ge {\beta w(0)\over b^2 I(0)}
                   \log{w(0)\over w(T)}
    \ge {C_b\over 4D}\log{w(0)\over w(T)} .
\]
右端在每条 \(C_b\ge c_0\) 的序列上发散。一个与截止无关的常数上界在有隙模型上同样失败。

改取第一个满足 \(w(t_*)=w(0)/2\) 的 \(t_*\)。这由同一原作用和读数唯一确定。在上述低窗序列中，(20) 保证最终有 \(t_*\le T\)。式 (26) 的上时限也可改成 \(t_*\)，证明中只需以 \(w(0)/2\) 代替 \(w(0)-w(T)\)。

设对同一可数局部谱窗构造，所有长度 \(A\) 内不交物理 \(h\) 块有共同的 \(K<\infty\)，使
\[
        \limsup_{a\to0}{\beta\over b^2}
          \int_0^{t_*}\exp\left(\int_0^t H_F(s)\,ds\right)\,dt\le K .   \tag{27}
\]
常数可依赖群和固定 \(h\)，不依赖 \(A,R\)、被选中的低窗及其读数。也可在指数中减去独立证明的 \(U_F\) 下界。对一个候选低窗，先固定全部物理参数。每块的末端范数都有正下界，由 \(C_b/2\le I(0)\int_0^{t_*}\exp(B_F(t))\,dt\) 和 (23) 得 \(C_0/C_b\) 的下极限至少为 \(1+1/(8K)\)。取正确顺序细化、扩盒、增长物理长度，真实预测方差乘积与原反射配对的下界给
\[
                         \Delta_\xi\ge {1\over2h}\log(1+1/(8K)).
\]
若采用 \(l\) 簇表，对归一方向逐一使用，最后除以 \(l\)。只在一共同无界物理长度子列成立亦可。还可对各块所得 \(\log(1+1/(8K_i))\) 取时间平均。这里用了起端及末端同一原构型的有界估计，没有要求整个圆上所有函数的 Poincaré 常数。

**(27) 尚未证明。** 把 \(H_F-U_F\) 全部代回只会重现 \(I(t)/I(0)\)，故真正的候选输入应来自独立的后验协方差及加权生成元估计。只用不加权的单边角模或稀疏典型事件概率，还未控制按 \(|\nabla m_t|^2\) 加权的放大。
