# 把第 105 轮的原作用换成六步环的正系数多项式

仍取四维基本 \(SU(2)\) 的原 Wilson 律。采用 [LOCAL (8)–(12)](../physical-masslower105/LOCAL.md) 的普通圆，空间 \((2n)^3\)，\(V=(2n)^3\)，时间 \(tn\)，\(t=1,3/2,2\)。原格距 \(a\)，\(na\to u_0/2\)，同一裸位移 \(\beta=B_{N,p}-c_G x,\ c_G=11/(3\pi^2),\ x=\log(u/u_0)\)。固定任意紧 \(x\) 段。下文余量在该段上一致。

对原边 \(e\)，沿其方向的六条旁路记为 \(p_i\)，定义
\[
    r_e=\left|\sum_i p_i\right|,\qquad
    W_e=1-r_e^2/36=\tfrac1{18}\sum_{i<j}(1-\Re(p_i p_j^{-1})).
                                                                    \tag{46}
\]
\(0\le W_e\le1\)，不含 \(e\) 自身。十五个六步环包含三只平面矩形和十二只折起的环。全部保留各自的有序非交换乘积。顶点规变只在同一旁路对上作共同端点换基。

**有限次结果。** 取 \(M=\lceil49\beta\rceil\)，令 \(L_j\) 是短臂中点一个顶点四根正向出边 \(W_e^j\) 的平均。存在只依赖 \(\beta\) 的系数 \(d_j\ge0,\ \sum_{j\ge1}d_j\le6,\ d_1\to3\)，使
\[
 \begin{split}
 P_M&=\sum_{j=1}^M d_j L_j,\\
 \left|C_t-c_G nV(\mathbb E_t P_M-\mathbb E_1 P_M)\right|
            &\le a^{\zeta+o(1)},\\
 \left\|\Psi-c_GnV\left(\mathbb E_1[P_M\mid Y,Z]-\mathbb E_1 P_M\right)\right\|_2
            &\le a^{\zeta+o(1)},\qquad
      \zeta=39.6/\pi^2-4>0.012 .
 \end{split}                                                       \tag{47}
\]
\(Y,Z\) 为真实短圆的两个对径端片，\(C_t,\Psi\) 的定义同 LOCAL。可同时对整片取空间平均。特别是用 \(P_M\) 计算的 \(\sqrt I\) 有同一绝对误差，即使没有 \(I\) 的先验一致上端。这是乘过 \(nV\) 后的量。若从未条件化的原点方差起算则没有这样的结论。

## 1　条件积分及力的方向

令 \(S\) 为全面价和，\(A_d=Z_d'/Z_d\) 见 [STAR (4)](STAR.md)。在给定其余边后，把 \(e\) 的第一轴沿六旁路合力。若用 \(z\) 表示第一坐标，\(L^{(e)}\) 是该边的六面总价，则
\[
 L^{(e)}=6-r_e z,\quad |\nabla_e S|^2=r_e^2(1-z^2),\quad
 d\nu(z)\propto e^{\beta r_e z}\sqrt{1-z^2}\,dz .
\]
由 \((e^{\beta r_e z}(1-z^2)^{3/2})'\) 积分为零，得
\[
  \mathbb E[L^{(e)}\mid U_{\ne e}]
    =6-r_e A_4(\beta r_e)
    =6-\tfrac\beta3\mathbb E[|\nabla_e S|^2\mid U_{\ne e}].          \tag{48}
\]
合力为零时直接成立。因短臂内部更新不涉及两端，逐边取条件期望、再给定两端得到同一等式。因此 \(C_t\) 的面价取长圆减短圆，力平方取短圆减长圆，系数为 \(c_G\beta nV/12\) 乘四根出边之和。这里独立复核了 [LOCAL (11)–(12)](../physical-masslower105/LOCAL.md) 在单位三球度量下的归一，未把它推广到多 Casimir 表示。

## 2　正系数及有限截断

置 \(G_\beta(v)=\sqrt v\,A_4(\beta\sqrt v)\)。从 \(Z_d\) 的幂级数直接错位得到
\[
 A_d(t)=t/[d+t A_{d+2}(t)].
\]
令 \(D\) 在非负整数上为对角 \(4,6,8,\ldots\)，\(J\) 的上副对角为 1、下副对角为 \(-1\)，其余为零。\(K=D^{-1/2}JD^{-1/2}\) 有界反自伴，\(F=-K^2\succeq0\)。有限首段的 \(D+tJ\) 逐次 Schur 补在首位给上述连分数的截断。固定 \(t\) 时余项趋零，因为函数 \(y\mapsto t/(d+ty)\) 在正轴的 Lipschitz 常数至多 \(t^2/d^2\)，且 \(0\le A_d(t)\le1\)。同时 \(K\) 的首段截断按范数收敛，逆算子 \((1+tK)^{-1}\) 范数至多一。首位元可取其对称部分 \((1+t^2 F)^{-1}\)，从而
\[
 G_\beta(v)=\frac{\beta v}{4}
        \left\langle e_0,(1+\beta^2 v F)^{-1}e_0\right\rangle.
\]
令 \(Q_*=36\beta^2F/(1+36\beta^2 F)\)。它正且范数严格小于一。对 \(0\le W\le1\)，展开
\[
 \begin{split}
  G_\beta(36)-G_\beta(36(1-W))
       &=\sum_{j\ge1}d_j W^j,\\
   d_j&=9\beta\langle e_0,(1+36\beta^2F)^{-2} Q_*^{j-1} e_0\rangle
       \ \ge0,\qquad \sum_{j\ge1}d_j=G_\beta(36)\le6 .
 \end{split}                                                       \tag{49}
\]
可直接用有限阶 \(Z_4\) 导数求任一 \(d_j\)，无需截断无穷矩阵。\(d_1=3A_4(6\beta)+18\beta A_4'(6\beta)\to3\)，因三球角密度中 \(t(1-z)\) 的前二矩一致有界。确实换此变量后密度正比于 \(e^{-v}\sqrt v\sqrt{2-v/t}\) 于 \([0,2t]\)，而 \(A_4'(t)=\operatorname{Var}(z)\)。

## 3　为什么只取 \(49\beta\) 阶

由 [SECOND (32)](SECOND.md)，令 \(S_e\) 表示固定 312 张面的总价，有
\[
   S_e+\frac{49}{36}r_e^2
       \ \ge\ 11.169-r_e+(49/36-0.681)r_e^2
       \ >\ 10.80 .                                               \tag{50}
\]
末式在实轴上配方即可。因此
\[
   W_e^M\le e^{-49\beta r_e^2/36}
      \le e^{-10.80(\beta-1)}e^{(\beta-1)S_e}\qquad(\beta\ge1).
\]
用 [RING (14)](RING.md)，对任一预定的这类边，有
\[
 \mathbb E_t W_e^M\le a^{4+\zeta+o(1)}.
\]
对一条臂中的任一测试边 \(e\)，及反射后另一臂中的任一测试边 \(f\)，在充分细原格上两处的 312 面集不相交。对其并集使用相同估计得到
\[
 \mathbb E_1(W_e^M W_f^M)\le a^{8+2\zeta+o(1)} .                    \tag{51}
\]
未把两处概率相乘。由 (48)–(49)，六面条件作用在去常数和有限截断后，余项 \(T_e\) 介于零和 \(6 W_e^M\) 之间。取四份或四份再加空间平均记 \(T\)，则
\[
 \|\mathbb E_1[T\mid Y,Z]\|_2^2
       =\mathbb E_1[T\,\vartheta T]\le a^{8+2\zeta+o(1)}
\]
来自给定两片后两条臂条件独立且互为时间反射。扣均值只会更小。由 \(nV=O(a^{-4})\) 得 (47)。此处对两臂的平方误差保留了完整的体积抵消。

## 4　只测六步环矩时的冷端条件

沿用 [CURVATURE (75)–(80)](../physical-masslower105/CURVATURE.md) 的**该轮** \(Q,\delta=1-Q\)，与第 107 轮的 \(Q_n\) 不同。在原格上记
\[
   D_j=2\mathbb E_{3/2}L_j-\mathbb E_1 L_j-\mathbb E_2 L_j .
\]
由 (47)，\(c_G nV\sum_{j=1}^M d_j D_j=2C_{3/2}-C_2+o(1)\)，固定物理紧段上一致。实际也可以用短圆的 \(R_t\) 重权求各 \(D_j\)，见 [LOCAL (8)](../physical-masslower105/LOCAL.md)。因此若从某处起存在局部可积 \(z\ge0,\ \int^\infty z=\infty\)，对该半轴内任意非负紧支撑光滑 \(\phi\) 有
\[
   \underline{\lim}_{\rm orig}
   \int \phi\,c_G nV\sum_{j=1}^M d_j D_j\,dx
       \ \ge\ \int \phi\, z\,\delta/Q\,dx ,                       \tag{52}
\]
则在第 105 轮的原表前提下得到共同正隙。确实对
\(H_*=\log X-4\log Q\) 有 \(H_*'=-6(2C_{3/2}-C_2)\)，先在原格对 \(\phi\) 分部再传到同一实表，故实表 \(\eta_0\ge z\) 几乎处处，应用该页 §4。此处取 \(Q,\delta\) 在右侧的实表值，无需把裸导数乘以可能振荡的裸系数求极限。

(47) 还可把 [LOCAL (15)](../physical-masslower105/LOCAL.md) 的平方误差检验原封不动改用 \(P_M\) 的条件均值。固定 \(Y_0<\infty\)，权重 \(w\) 在 \([0,Y_0]\) 上有正下端。若两个正部积分之一沿某列有界，则该列对应残差的积分平方范数有界，因为 \(D\) 在紧段有界。由 (47) 和 Cauchy，另一积分与它相差 \(o(1)\)。分别在趋向两个下极限的列上使用，即得下极限相同，也包括正无穷。

没有从 \(d_j\ge0\) 推出 \(D_j\ge0\)。真实六步环矩的时间二差能否通过 (52)，或对应的条件平方残差能否通过 LOCAL (15)，仍需动力学输入。
