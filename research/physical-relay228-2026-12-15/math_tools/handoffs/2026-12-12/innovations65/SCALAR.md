# 不按全片字母数求和的条件方差上端

保留 [PHYSICAL §2](PHYSICAL.md) 的普通原圆、两极 \(C\)、正弧和反弧。正弧的 \(U\) 可以取实 Hilbert 单位球值，只读 \([0,h]\) 上的原场，\(h<t\le L=R/2\)。写
\[
    f_t(z,x)=E[U\mid X_0=z,X_t=x],\qquad
    4u_t=E\|f_t(X_0,X_t)-E[U\mid C]\|^2 .
\]
这是 (B3) 的相同归一。条件在 \(X_0,X_t\) 后，\(U\) 的均值不再依赖 \(X_L\)。由两臂对称和给两极后的独立性，置 \(z=X_0,x=X_t,y=X_{-t}\)，有
\[
                4u_t=\tfrac12 E\|f_t(z,x)-f_t(z,y)\|^2 .            \tag{G1}
\]
积分核 \(K_s\) 如 [INFORMATION](INFORMATION.md)。对任一 \(\lambda>0\)，设
\[
  D_b=K_{R-2t+b}-\lambda K_b,\quad
  \|D_b\|_{\rm HS}^2=Z(2R-4t+2b)-2\lambda Z(R-2t+2b)+\lambda^2 Z(2b).
\]
则
\[
  \boxed{\quad
   4u_t\le
  \frac{\sqrt{Z(2t)}\|D_t\|_{\rm HS}
            +\sqrt{Z(2t+2h)}\|D_{t-h}\|_{\rm HS}}{Z(R)} .\quad}       \tag{G2}
\]
没有取 \(U\) 所在空间的维数倍数。\(t=L\) 时左边为零，可直接处理。以下取 \(t<L\)。

**证明。** 约定核的第一指标是起点。令 \(B\) 为 \([0,h]\) 带上的向量插入，故 \(\|B(z,i)\|\le K_h(z,i)\)。记
\(v=K_t,\ H=BK_{t-h}\)，有 \(H(z,x)=v(z,x) f_t(z,x)\)。在 (G1) 展开，用
\((z,x,y)\) 的联合密度 \(v(z,x)K_{R-2t}(x,y)v(z,y)/Z(R)\)。两项中同时用 \(K_{R-2t}-\lambda I\) 取代 \(K_{R-2t}\)，因 \(H=vf_t\) 而点态抵消，得
\[
  4Z(R)u_t=\int v(z,x)\left[
      \|f_t(z,x)\|^2D_t(z,x)
      -\left\langle f_t(z,x),(B D_{t-h})(z,x)\right\rangle\right]dz\,dx .
\]
第一项的绝对值至多 \(\int K_t |D_t|\)。第二项先用核支配，再把正核 \(K_h\) 移到另一侧，得
\[
      \int K_t(z,x)K_h(z,i)|D_{t-h}(i,x)|\,dz\,dx\,di
                     =\int K_{t+h}(i,x)|D_{t-h}(i,x)|\,di\,dx .
\]
两次 Cauchy 得 (G2)。这一步不单独支付插入带的算子范数，故下一式可以消去任意共同的真空斜率。

写 \(S(r)=\log Z(r)\)，\(m=-S'(R)\)，
\(L_R(r)=S(r)-S(R)+(r-R)m\)，
\(J= S(2t-2h)+S(2R-2t+2h)-2S(R)\)。取
\(\lambda=e^{-m(R-2t)}\)。在 (G2) 两个根号中把 \(S\) 写成 \(S(R)-(r-R)m+L_R(r)\)，每项的仿射部分完全消掉。所有出现的长度在 \([2t-2h,2R-2t+2h]\) 内，故 \(0\le L_R\le J\)。因此
\[
                        4u_t\le2e^{J/2}\sqrt{2(e^J-1)} .            \tag{G3}
\]
可在 (G2) 中直接优化 \(\lambda\)。本页对单一正窗所给的指数下端弱于 [BAND (19)](../arc-pressure62/BAND.md)。其用途是同时控制任一单位球值读数在两极已给后的**方差**。例如 \(U\) 可取任一有限分箱的单位坐标向量，(G1) 此时计条件预测向量的欧氏距离。该界不能无代价改成总变差或条件熵。[LIMITS](LIMITS.md) 的正转移反例排除用同一压力差上控全条件互信息。
