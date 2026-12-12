# 接到两片熵的不等式

## 1　同源、同分母的直接读法

沿 [POSTERIOR](POSTERIOR.md) 的实际布局，原有界源 \(U_i\) 的端点归一预测为 \(f_i=\Pi_E U_i/\sqrt D\)。令
\[
       Y_i=f_i+\tau G_i,\qquad
       \nu=M^{-1}\sum_i E\,{\rm Var}(f_i\mid Y_{<i}).
\]
噪声 \(G_i\) 独立标准高斯，且与全部原场独立。取 (9) 中
\(m_i=E[U_i\mid Y_{<i}]=\sqrt D\,E[f_i\mid Y_{<i}]\)。
于是
\(q=D(1-\nu)\)，\({\cal I}/M\le1/(2\tau^2)\)。
这解释了即使 \(D\) 很小，为何用于倾斜的 \(m_i\) 仍在 \([-1,1]\)。试词 \(H_i\) 自身不必有单位上界。

对 \(0\le x<3\)，由 \(n!\ge2\cdot3^{n-2}\) 对 \(n\ge2\) 有 \(\Phi(x)\le1/[2(1-x/3)]\)。故 (9) 在同一端点给
\[
 \boxed{\quad q\le e\sqrt q+
              {\sqrt{\chi{\cal C}}\over\tau}
             +{\chi L\over6\tau^2} .\quad}                         \tag{13}
\]
这是先以 \(v=u/(1-uL/3)\) 换元，再极小化
\(\chi/(2\tau^2 v)+v{\cal C}/2\)。零成本按极限解释。对一般信息上端 \(J={\cal I}/M\)，后两项为 \(\sqrt{2\chi{\cal C}J}+\chi LJ/3\)。

**为什么允许观测选系数。** 每份 \(y\) 对应的指数比较都在未倾斜的普通圆上成立，允许系数为 \(y\) 的函数。应用熵变分时改用给定 \(y\) 的同一原场条件律，并支付这个后验相对原律的全部熵。若在原场里直接插入依赖当前原场的系数，(4) 一般不成立。

## 2　所有空间边重叠时

以下用 \(C^2\) 环境延拓，按原坐标度量求导。允许每个位置依赖全部边。记
\[
 B={1\over\beta}\sup_{j,z,\,|s_i|\le1}
              \left\|\nabla^2\sum_i s_i g_{ij}(z)\right\|_{\rm op},
 \quad
 H_j(X)_{il}={1\over\beta}E_X
                 \langle\nabla g_{ij},\nabla g_{lj}\rangle ,
 \quad
 {\cal E}={1\over M}\sum_j E\max_{\sigma\in\{\pm1\}^M}
                             \sigma^\top H_j(X_j)\sigma .
\]
\(B<\infty\) 时有
\[
 \boxed{\qquad q\le e\sqrt q + {\sqrt{\mathcal E}\over\tau}
                                  +{B\over2\tau^2} .\qquad}          \tag{14}
\]
这里 \(B\) 是环境上界，\({\cal E}\) 允许在真实原边上先给条件梯度内积再取最大。对角块小不足以给出后者。

证明取任意 \(s\in[-1,1]^M\)，给定 \(X\)，令
\(h(\xi)=\sum_i s_i g_{ij}(X+\xi/\sqrt\beta)\)。对标准高斯 \(\gamma\) 和任意有限相对熵的 \(\nu'\)，[Talagrand 输运不等式](https://arxiv.org/pdf/1806.06389#page=1) 给
\(W_2^2(\nu',\gamma)\le2D_{\rm KL}(\nu'\Vert\gamma)\)。
按最小平方距离耦合 \((\xi,\xi')\)，有
\[
 u E[h(\xi')-h(\xi)]-D_{\rm KL}(\nu'\Vert\gamma)
 \le E\left[u\nabla h(\xi)\cdot(\xi'-\xi)
       -\tfrac{1-uB}2|\xi'-\xi|^2\right]
 \le {u^2 s^\top H_j(X)s\over2(1-uB)}.
\]
取 \(0<u,\ uB<1\)，由熵对偶得 (5) 的两个中心对数指数矩上端。二次增长和 \(uB<1\) 保证可积。去掉 \(J_g\)，对 \(s_i=m_i(y)\) 用原后验。因 \(H_j\succeq0\)，在立方体上最大值可取顶点。用未倾斜原律积分并沿时间相加，得到
\(q\le e\sqrt q+J/u+u{\cal E}/[2(1-uB)]\)。
优化给 \(\sqrt{2J{\cal E}}+BJ\)，即 (14)。上述两式可分别优化再取小。

**免枚举的认证。** 给定 \(H\succeq0\)，任一满足 \(\operatorname{diag}(d)\succeq H\) 的向量有
\[
 \max_\sigma \sigma^\top H\sigma\ \le\
 \min_d \sum_i d_i\ \le\
 {\pi\over2}\max_\sigma \sigma^\top H\sigma .                       \tag{15}
\]
中项的对偶在 \(W\succeq0,\ W_{ii}=1\) 上最大化 \({\rm tr}(HW)\)，两边有严格可行点。以协方差 \(W\) 抽高斯取符号，平面夹角给二阶矩 \((2/\pi)\arcsin[W]\)，方括号表示逐元操作。幂级数与 Schur 乘积定理给 \(\arcsin[W]\succeq W\)。因此符号目标期望至少为对偶值的 \(2/\pi\)。这只是 SDP 最优代价与符号上界的比例，任意可行 \(d\) 未必达此比例。简单备选 \(d_i=\sum_l|H_{il}|\)。例如密集正交混合的 \(M\) 个读数可共用全部边而 \(H=I\)，此时 (15) 正好付 \(M\)。若 \(H={\bf1}{\bf1}^\top\)，则必须付 \(M^2\)。

## 3　条件性的物理结论

对每个给定群采用[原热熵方法](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/af18cdde175647541ebc8c4ebacf5e808d2e5ec9/research/entropy-innovation-2026-12-12/math_tools/handoffs/2026-12-12/entropy-innovation/PROOF.md)的原周期、原轨迹，以及 [PREDICTION (12)–(16)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/ed01b0baa4f0f59ee65014c831713ccef650ee56/research/temporal-tilt-2026-12-12/math_tools/handoffs/2026-12-12/temporal-tilt/PREDICTION.md) 的初始对跖几何。对每个所需有界低能见证、每个固定精度，若试词表同源且满足
\[
 \limsup_R\limsup_{a\to0} e\le\varepsilon,\qquad
 \limsup_{a\to0}
       \min\{\chi({\cal C}+L),\ {\cal E}+B\}
                              \le R^{\rho+o(1)},                   \tag{16}
\]
可用 (13) 或 (14)。只对可证明的版本取小，各自须连同其自己的 \(e\)。令 \(\tau^2=R^{\rho+\kappa}\)。在固定 \(A\) 给出 \(D\ge q_*^2e^{-2gA}>0\) 后取小的 \(\varepsilon\)，两式使 \(\nu\) 一致接近 1。对 (10) 的平方可积版本，也可直接选择 \(u\) 使该式右端除 \(e\sqrt q\) 外均趋零。

若同一子列的 \(t\sim C\log R\) 满足
\(\liminf_R\liminf_{a\to0}\log(1+S_2(t))/\log R\le\delta<3-\rho\)，
而有支撑相 \(0<\Delta_\xi<g<(3-\rho-\delta)/C\) 或有正谱趋零，则取
\(Cg+\rho+\kappa<\gamma<3-\delta\)。按上游熵式 (11) 取寄存器角度平方 \(R^{-\gamma}\)。首项系数趋 \(\gamma-\rho-\kappa\)，费用经小截断和足够大的固定 \(A\) 可压到接近 \(Cg\)。高能尾先固定 \(R\) 细化后消失，故 \(\log Z(t)\ge c R^{3-\gamma}\log R\)。与 \(S_2(t)\ge\log Z(t)\) 矛盾。沿用原有界代理与逐相支撑条件，给
\[
                       \Delta_\xi\ge (3-\rho-\delta)/C .           \tag{17}
\]
(16) 及热熵幂仍为实质前提。固定微观词、纯电单步、短圈或稀疏数据都没有支付它们。
