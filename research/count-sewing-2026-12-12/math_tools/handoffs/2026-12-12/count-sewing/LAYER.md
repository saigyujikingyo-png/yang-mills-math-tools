# 逐边得分与两个空距的独立复核

固定 [layer-score 84789753](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/84789753a0978fc522e1a8b06570307b96e4d38a/research/layer-score-2026-12-12) 及 [arc-pressure62](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/6576f23080367b3cecdab90da945de5d6f28359a/research/arc-pressure62-2026-12-12)。这两套推导都保留共同的完整端片和原 Gauss 投影。下文的步距符号分节使用。

## 1　BOUNDED (1)–(10)

把从前片到中片的顶点时间键 \(v\) 吸收到中片，下一段的时间键换成 \(vw\)。在改动时段内部，这是 Haar 保持双射。取 \(s\in(0,1]\)，\(\lambda=\beta/s\)。除以 \(Z_\lambda^m\) 的修正使得分电项为 \((\lambda^2/\beta)(V-\bar V_\lambda)\)，其中 \(m\) 为中片正空间边数。中片每张磁面只分四份，磁项导数为 \(-\beta M_e\)。对另一臂以及共同两端的任何函数，按当前边条件化仍给原配对。不同边的条件域可以不同。把两臂的参数先取定再用两份独立圆作半差交乘，恰给同一参数对的协方差，随后才在单位正方形上积分。

对 \(\nu\propto e^{-\lambda V+H}\)，分别将 \(\nabla V,\nabla H\) 乘真密度积分散度，得到
\[
 \lambda E|\nabla V|^2=E[\Delta V+\langle\nabla V,\nabla H\rangle],
 \quad
 \lambda E\langle\nabla V,\nabla H\rangle=E[\Delta H+|\nabla H|^2].
\]
两式组合正好给 (6)，符号为正。像群上的唯一零点和单位邻域二次价给 \(E_\mu V^p=O(\lambda^{-p})\)。扣除 \(H(I)\) 后，偶部 \(O(\beta V)\) 使分母至少 \(e^{-C\beta/\lambda}\)，另一侧以 \(|H-H(I)|\le C\beta\sqrt V\) 在 \(V\ge4C^2\beta^2/\lambda^2\) 上吸收一半指数。故 \(\|V\|_{L^p(\nu)}\le C_p(\lambda^{-1}+\beta^2/\lambda^2)\)。在 (6) 减掉共同 \(\lambda D/2\) 后，各项的 \(L^p\) 代价分别至多
\[
 C_p\{\lambda^2(\lambda^{-1}+\beta^2/\lambda^2)^2+
       \lambda(\lambda^{-1}+\beta^2/\lambda^2)+\beta+\beta^2\}
      =O_p(\beta^2).
\]
这里 \(D\) 为像群维数，\(\lambda\ge\beta\ge1\)。除以 \(\beta\) 便得到所需逐边界。在固定格、先固定 \(\beta\) 再令 \(s\downarrow0\) 时，扣常数后的前两项有共同二矩，倾斜密度比在 \(L^2(\mu)\) 趋一。其差消去，仅余
\((\Delta H_0(I)+|\nabla H_0(I)|^2)/(2\beta)\)。对基本 \(SU(2)\) 的 \(u=a\cdot b\) 就是
\(\beta(1-u^2)/2-3u/2\)。未把端值当成全积分。

### 四色消去同色交叉

记 \(\epsilon_e=P_e-\Lambda_e\) 为 (8) 的逐边残差。它关于除本边之外的全场均值为零，另一根不与本边共磁面的残差也不读本边。故两者给定两端后正交。对偶周期立方格，在二位异或群中取
\[
 d_{12}=1,\quad d_{13}=2,\quad d_{23}=3,\quad
 d_{ij}=d_{ji},\qquad v=(0,2,3),\quad
 c_i(x)=v_i\oplus\bigoplus_{j\ne i}(x_j\bmod2)d_{ij}.
\]
一个 \(ij\) 面内，两组对边各自颜色相差 \(d_{ij}\)。对第三轴 \(k\)，有 \(d_{ik}\oplus d_{jk}=d_{ij}\)，故 \(c_i(x)\oplus c_j(x)\) 在模 \(\{0,d_{ij}\}\) 下恒等于非零陪集 \(v_i\oplus v_j\)。每张面恰有四种颜色。按各色合计后只需四项 Cauchy，
\[
 E\!\left[\left|\sum_e a_e\epsilon_e\right|^2\middle|\mathcal E\right]
 \le 4\sum_e|a_e|^2 E[|\epsilon_e|^2\mid\mathcal E].                \tag{48}
\]
系数可读共同端片 \(\mathcal E\)。奇周期时对每个坐标圈各用一个相邻不同的三色顶点函数，按方向及其余两坐标颜色和模三分组，系数九足够。此处没有把 \(\sum\Lambda_e\) 的真实远距方差也按四或九计算。原有 (10) 的最坏上界仍按 \(m^2\beta^2\) 计。

## 2　MOTION (14)–(16)

本节 \(s\) 为近侧起距。采用原 \(W_l,f_l,N,Z_*,p_l,\omega_l,A_l,B\) 的定义。边际 \(p_l,p_{l+a}\) 由 \(W_l C_a=W_{l+a}\) 给出。给定 \(x,y'\) 的均值是 \(f_{l+a}(x,y')\)。在**同坐标**上换 \(f_l\) 的误差 \(m_j\) 要另计。两真实带、近远空距 \(l,d\) 的代价为 \(A_l+A_d-2B\)，因为混合分子的交乘正好是
\([z(\sigma)-2+z(-\sigma)]/(\sigma^2N)\)。实际均值差的归一是 \(\sigma N\)。不能改用只含一条带的平方作为两带成本。

写 \(w_j=A_{s+ja}-B,\ r_j=ja\)，令位置数为 \(m\)，并沿用 \(X=\sum_{j<m}ar_j w_j,\ Y=\sum_{j<m}ar_j w_m\)。近侧未越中点时 \(w_j\) 非负非增。有限和恒等式为
\[
 \sum_{j<m}r_j^2(w_j-w_{j+1})
     =2(X-Y)-a^2\sum_{j=1}^{m-1}(w_j-w_m).
\]
末项符号为负。用 F13 及上游 \(\mathcal E\) 取回
\(X\le\mathcal E+\sqrt{\mathcal D}\sqrt{2(X-Y)}\)。保留远侧 \(A_d\le A_{s+ma}\)，便有
\(\sum ar_j G_j\le X+Y\le2\mathcal D+2\mathcal E\)。这一步完全是有限格比较。

细化部分另需固定 \(R\)、\(t<2s\) 留足正余宽，并在同一细化分支有 \(J_R(t)\) 的共同有限上端。四个真长度分支为 \(R+(i+j-1)\sigma\)，权 \(z((i+j-1)\sigma)/(4N)\)。独立于 \(l\) 才能先用联合凸性，再按分支望远镜。用每个长度自己的切线才可丢 ARC 的线性扣项。改回公共切线的两核乘积与 \(xy\log(x/y)\) 可用共同 Hilbert–Schmidt 包络，余项 \(O_R(\sigma(1+|\log\sigma|))\)。最后
\[
 g_s=D(\nu_R\Vert\nu_{2s})-D(p_s^0\Vert\rho_{2s})\le J_R(t)
\]
按上游 (15) 的相对熵方向成立。此处的第二项是两片真实律对平方核的相对熵。没有假设单独的短圆上限能控制全部长圆导数。

### 不等长两段的共同系数

取 \(b=s+h,\ d\ge b+\ell,\ h>0,\ \ell\ge0\)，其中 \(b+\ell\) 在中点之前并留出混合余宽。用上游的先细化再缩 \(\sigma\) 的次序。令 \(D_1,D_2\) 分别为两段上的 \(\sum H_l^2\)，\(x=A_b-B,\ y=A_{b+\ell}-B\)。得到
\[
 A_b+A_d-2B\le
 \frac{\kappa(\ell/h)}{2h^2}\,[g_s-g_{b+\ell}]+o(1),\quad
 \kappa(z)=\frac{2}{1+\sqrt{1-(1-z^2)_+^2}} .                        \tag{49}
\]
也可单独用 \(J_R(t)\) 作方括号的上端，或直接保留两段 \(2(D_1+D_2)\)。这里 \(g_{b+\ell}\) 可在 (15) 的同一假设下按该格的实际端点取值，不要求它有独立极限。

推导。先看任意极限子列。由 F15 已知 \(x,y\) 有界，\(0\le y\le x\)。第一段有 \(D_1\ge h^2x\) 至消失余项。第二段在 F14 中**保留起点倒数**。若极限 \(y>0,\ell>0\)，得
\(\ell^2\le D_2(1/y-1/x)\)，故 \(y<x\)。极限 \(y=0\) 时第一段已经足够。令 \(u=y/x\)。非退化时
\[
     \frac{h^2(x+y)}{D_1+D_2}\le
          \frac{1-u^2}{1+((\ell/h)^2-1)u}\le\kappa(\ell/h).
\]
最后对 \(0\le u<1\) 求最大。若 \(\ell/h\ge1\)，最大在零点。若 \(0<\ell/h<1\)，令 \(B_0=1-(\ell/h)^2\)，取
\(u=B_0/(1+\sqrt{1-B_0^2})\)。\(\ell=0\) 时直接用 \(x+y\le2x\)。两段总和用同一固定盒的 ARC 端点界，即得 (49)。等长时恢复原 (16) 的 \(1/2\)。方括号改用 \(J_R(t)\) 时需 \(b+\ell\le R/2\)，已由布局保证。

[layer.py](layer.py) 核验基本 \(SU(2)\) 在球面条件律的两个分部积分项、四面分摊、通用零点极限及一维空间圈的两参数积分，另核全部有符号离散余项。未测四维弱耦合压力上限。
