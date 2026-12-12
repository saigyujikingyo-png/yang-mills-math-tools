# 电缝终端读数的先验矩公式

固定 [HEAT (21)–(24)](../strip-tilt59/HEAT.md) 的一条电缝和一个标签值，也可直接用未发标签的原先验。令 \(S=X+X'\in\mathbb R^d\) 有界，\(Z_s=S+B_s,\ s\ge s_0=1/\beta\)，\(B_s\) 是标准 Brownian 运动，\(\nu_s=\mathcal L(Z_s)\)。读出 \(V\) 是任意固定有限维实向量。记
\[
     R_s u=E[u(Z_{s_0})\mid Z_s],\quad
     Q=\int_{s_0}^\infty R_s^*R_s\,\frac{ds}{s^2},\qquad
     \mathcal E(V)=\sup_u\{2\langle u,V\rangle-\langle u,Qu\rangle\}.
\]
内积使用真实终端律 \(\nu_{s_0}\)，允许 \(\mathcal E(V)=\infty\)。本页把 \(\mathcal E(V)=\|Q^{-1/2}V\|^2\) 对多项式的计算化为只用真实先验矩的一维矩阵积分，并证明有限列公式的极限恰为逆费用。

## 1　任意有限多项式列

取线性无关的向量多项式 \(P_1,\ldots,P_k\)，按列拼成 \(P\)，最大总次数 \(d_0\)。令
\[
  P_s=e^{-(s-s_0)\Delta/2}P,\qquad
  G_s=E_{\nu_s}P_s^*P_s
       =\sum_{j=0}^{d_0}\frac{(s-s_0)^j}{j!}
                 E_{\nu_{s_0}}(\nabla^jP)^*\nabla^jP .              \tag{1}
\]
指数只取有限项，所有导数指标按有序坐标取内积。因为 \(\mathcal A P_s=(\partial_s+\Delta/2)P_s=0\)，每一阶矩阵的导数正好是下一阶矩阵，这证明 (1)。各 \(G_s\) 都正定，且 \(G_s\succeq G_{s_0}\)。因此
\[
      J_P=\int_{s_0}^\infty G_s^{-1}\frac{ds}{s^2}
\]
存在且正定。对任何系数 \(v\) 有
\[
 \boxed{\quad
       s_0 E|Pv|^2+s_0^2 E|\nabla(Pv)|^2
               \le\mathcal E(Pv)\le v^*J_P^{-1}v .
       \quad}                                                       \tag{2}
\]
这里两项初值取 \(\nu_{s_0}\) 平均。下界将由第 3 节的精确性证明。

令 \(b(s)=G_s^{-1}J_P^{-1}v,\ V_s=P_s\int_s^\infty b(u)\,du/u^2\)。直接有 \(V_{s_0}=Pv\)，
\(\mathcal A V_s=-P_s b(s)/s^2\)，所以
\[
       \mathcal C(V_\cdot)
       =\int_{s_0}^\infty s^2 E_{\nu_s}|\mathcal A V_s|^2ds
       =v^*J_P^{-1}v.                                               \tag{3}
\]
若先把上限换成任一 \(T>s_0\)，将 \(J_P\) 的上限也换成 \(T\)，则 \(V_T=0\)。故可只在有限时段使用 HEAT 的分部积分，最后送 \(T\to\infty\)。有限时段的光滑端点截断也可在 \(L^2\) 中实现。每个时刻 \(\mathcal A V_s\) 的输出支持仍在所选列的共同输出坐标中。对 [BUDGET (25)](../strip-tilt59/BUDGET.md)，若要保留输出重叠数，可以先限定所有列只在目标的允许坐标上非零。

## 2　马上可用的次数和导数界

将 (1) 从时间零的给定 \(S\) 开始，令 \(P_0=e^{s_0\Delta/2}P\)，得
\[
             G_s=\sum_{j=0}^{d_0}\frac{s^j}{j!}
                     E(\nabla^j P_0(S))^*\nabla^jP_0(S).
\]
各项都是正半定。因此 \(G_s\preceq(s/s_0)^{d_0}G_{s_0}\)，即
\[
       \mathcal E(V)\le(d_0+1)s_0 E|V|^2
                       \qquad(\deg V\le d_0).                     \tag{4}
\]
该上界不要求后验有任意点态曲率上端。先验确定且 \(V\) 在第 \(d_0\) 个纯高斯 Hermite 层时取等号。

若只取一列 \(P=V\)，令 \(a=s_0 E|\nabla V|^2/E|V|^2\)，则 \(0\le a\le d_0\)。上式在 \(s=s_0\) 的各项除以 \(G_{s_0}\) 是一份分布，平均次数就是 \(a\)。对 \(z=s/s_0\ge1\)，\(z^j\) 关于 \(j\) 为凸。故 \(d_0\ge1\) 时
\[
   \mathcal E(V)\le
       \frac{s_0 E|V|^2}
             {\displaystyle\int_0^1
                 \frac{x^{d_0}\,dx}{a/d_0+(1-a/d_0)x^{d_0}}}.      \tag{5}
\]
常量读数单独用 \(\mathcal E(V)=s_0 E|V|^2\)。如已知全部终端导数矩，则直接用 (1) 的单列积分更紧。

## 3　有限列上界单调降到真值

在每个总次数 \(n\ge\deg V\) 取全体向量多项式的一组基 \(P^{(n)}\)，以 \(v_n\) 表示 \(V\) 的系数。则
\[
       v_n^*J_{P^{(n)}}^{-1}v_n\ \downarrow\ \mathcal E(V).          \tag{6}
\]
下文给出证明，避免将强算子收敛直接当成无界逆的收敛。

令 \(d\eta(s)=ds/s^2\)，\(\mathcal H=L^2(d\eta(s)\nu_s(dz))\) 保留同一输出向量空间，定义有界算子 \((Ru)_s=R_su\)。则
\[
    \mathcal E(V)=\inf_{R^*g=V}\|g\|_{\mathcal H}^2 .
\]
确实对每个这样的 \(g\)，定义式中内积为 \(\langle Ru,g\rangle\)，最小解是任一解到 \(\overline{\operatorname{Ran}R}\) 的投影，优化 \(Ru\) 后得到该投影的平方范数。对多项式 \(V\) 至少有一解，由第 1 节的 \(g_s=P_s b(s)\) 给出，因为 \(R_s^*P_s=P\)。在形式 \(g_s=P_s b(s)\) 的有限列解中，约束就是 \(\int b\,d\eta=v\)，最小范数由 (3) 精确达到。可直接把任意可行 \(b\) 减掉第 1 节的解，交叉项为零。故加入更多多项式时右端非增。

只须证明有限列的零约束解的并，在 \(\ker R^*\) 中稠密。设 \(h\in\mathcal H\) 与所有这样的解正交。对每个多项式向量 \(\psi\)，取 \(Q_s^\psi=e^{-s\Delta/2}\psi\)。在任一有界时间区间用 \(g_s=Q_s^\psi b(s)\) 测试，其中标量 \(b\) 有界、支撑于该区间且 \(\int b\,d\eta=0\)。可知
\[
             \langle h_s,Q_s^\psi\rangle_{\nu_s}
                \text{ 在几乎所有 }s\text{ 上为同一常量}.
\]
对可数单项式基取共同满测时间集 \(E\)。若 \(s>u\) 同在 \(E\)，则
\[
           h_s(z)=E[h_u(Z_u)\mid Z_s=z] .                           \tag{7}
\]
因为将两边配任意 \(Q_s^\psi\)，由高斯增量的卷积得到同一常量。多项式在各 \(\nu_s\) 下稠密。若 \(f\in L^2(\nu_s)\) 与所有多项式正交，\(f\,d\nu_s\) 因 \(S\) 有界和高斯尾有所有线性指数矩，其 Fourier 变换整延拓且在零点各导数消失，故为零。

为把 (7) 延到初始时间，只需构造一列起点读数。平移坐标令 \(ES=0\)，设 \(|S|\le M\)。取 \(0<c<1,\ s_0/c^2\in E\)，以 \(T_c(z)=cz\) 定义
\[
      u_c\,d\nu_{s_0}=(T_c)_\#(h_{s_0/c^2}\,d\nu_{s_0/c^2}).
\]
对所有 \(s\ge s_0\) 均有
\[
      \frac{d(T_c)_\#\nu_{s/c^2}}{d\nu_s}
                    \le \exp\big((1-c^2)M^2/(2s)\big).              \tag{8}
\]
除以同一中心方差 \(s\) 高斯密度后，分母为
\(A=E\exp(z\cdot S/s-|S|^2/(2s))\ge e^{-M^2/(2s)}\)，分子将 \(S\) 换成 \(cS\)。由幂 \(c\) 的凹性，分子至多 \(e^{(c-c^2)M^2/(2s)}A^c\)，给 (8)。

因此 \(u_c\in L^2(\nu_{s_0})\)。按 (7) 及缩放高斯增量，
\[
     (R_su_c)\,d\nu_s=(T_c)_\#(h_{s/c^2}\,d\nu_{s/c^2})
               \quad\text{对几乎所有 }s,
       \qquad
     \|Ru_c\|^2_{\mathcal H}
          \le c^{-2} e^{(1-c^2)M^2/(2s_0)}\|h\|^2_{\mathcal H}.
\]
若 \(\psi\) 是次数 \(j\) 的齐次单项式，则
\(Q_s^\psi(cz)=c^j Q_{s/c^2}^\psi(z)\)。
所以 \(R_su_c\) 配 \(Q_s^\psi\) 的内积为 \(c^j\) 乘 \(h_s\) 的相应内积。取 \(c\uparrow1\) 且满足上述满测条件，在有界时间支撑的多项式测试和上式的共同范数界下，得 \(Ru_c\rightharpoonup h\)。这类测试稠密，可逐时用前述多项式稠密性和可数基验证。于是 \(h\in\overline{\operatorname{Ran}R}\)，证明零约束解稠密。将其加到某个固定多项式解，所有次数的上端便降到最小范数，完成 (6)。

最后，有限时段上 (3) 的延拓末端为零，HEAT (23) 给费用至少为 (2) 左端。先令 \(T\to\infty\)，再用 (6)，得到 (2) 的下界。这样在多项式输入上同时得到精确对偶和额外非负费用。常量 \(M\) 在 (8) 中只用于固定有限格时的闭包论证，不是最终费用上界中的体积因子。

## 4　一次函数的尖锐上端

令 \(V(z)=Az+b\)，\(m=ES,\ C=\operatorname{Cov}(S)\)。取常量和全部线性坐标 \(z-m\) 的列，对每个输出分别计算 (2)。因协方差为 \(C+sI\)，得
\[
 \mathcal E(V)\le s_0|Am+b|^2+
      \operatorname{tr}\left[A
      \left(\int_{s_0}^\infty (C+sI)^{-1}\frac{ds}{s^2}\right)^{-1}A^*\right].
                                                                    \tag{9}
\]
对给定 \(m,C\)，若允许高斯先验，该上端精确达到。此时条件预测保持各线性方向，在 \(C\) 的本征基中每方向的 \(R_s^*R_s\) 本征值为 \((c+s_0)/(c+s)\)。这也直接复核了 [HEAT 第 3 节](../strip-tilt59/HEAT.md) 的 \(c=s_0=1\) 示例。

在本征值 \(c\ge0\) 方向，令 \(x=c/s_0\)。括号内逆矩阵的本征值为 \(s_0^2 x^2/(x-\log(1+x))\)，零点连续延拓为 \(2s_0^2\)。由于
\[
    \frac d{dx}\left(x-\frac{8x^2}{9(x+2)}-\log(1+x)\right)
                       =\frac{x(x-2)^2}{9(x+1)(x+2)^2}\ge0 ,
\]
故对所有固定标签的先验都有
\[
        \mathcal E(V)\le \tfrac98
                \big[s_0 E_{\nu_{s_0}}|V|^2+s_0^2\|A\|_{\rm HS}^2\big].
                                                                    \tag{10}
\]
若要保留常数项的系数一，可直接用 (9)。[PARITY](PARITY.md) 说明 (10) 无法推广成所有光滑终端读数的统一有限常数。
