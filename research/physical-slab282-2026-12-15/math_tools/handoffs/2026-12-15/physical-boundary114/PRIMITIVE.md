# 同面积方形差的原始绕向展开

本页取 [C15–C35](../physical-cusp114/README.md) 的同一聚点，固定 \(Y,Z>0\)。以下写 \(G^\theta(t;x)\) 表示时间 \(t\)、空间 \((x,Y,Z)\)、沿 \(x\) 平移 \(\theta\) 圈，另两空间方向不加缝。所有长度均在同一张已提取的表上。记
\[
  A=tx,\quad
  F_A(r)=G(A/r;r)-G(\sqrt A;\sqrt A),\quad
  M(u;r)=\sum_{m_i\ne0}e^{-uE_i(r)}.
\]
按 [#108 (67)](../../2026-12-14/physical-cusp108/REAL.md)，\(F_A(r)\ge0\)，\(F_A(A/r)=F_A(r)\)。为了避免在两个相等的原始方向上重复计费，只截取
\[
        \Phi_A(r)={\bf1}_{r\le\sqrt A}\, F_A(r).
\]
这里 \(F_A(\sqrt A)=0\)。用小写 \(d\) 作为整数分母；热谱极限 \(d(t,Y,Z)\) 在此页写作 \(d_G(t)\)。

## 1　指数精度的全角公式

只要 \(A\ge 1\)，就有
\[
 \boxed{\displaystyle
 G^\theta(t;x)-G(\sqrt A;\sqrt A)
 =\Phi_A(x)+\sum_{\substack{d\ge1,\ a\in\mathbb Z\\(a,d)=1}}
            \Phi_A\!\left(\sqrt{d^2t^2+x^2(d\theta-a)^2}\right)
                  +O(e^{-c\sqrt A}).}                              \tag{B16}
\]
误差不依赖 \(t,x,\theta\) 的比值。每一点右侧至多一项严格为正。若非零纵标记不空，固定表上可用任意 \(0<c<\sqrt{\sqrt3/2}\,\gamma\)，其中 \(\gamma\) 是 (C25) 的极限。在 C34 的整族条件下，若只要求某个 \(c>0\)，对全聚点族以及 \(Y,Z\) 位于任意正紧段可以统一。

**证明。** 在面积 \(A\) 的时间纵向二维格上，两个线性无关向量张成的面积至少是 \(A\)，故长度均严格小于 \(\sqrt A\) 者平行。取原始向量，模去同时变号后只有一条。最短长度 \(r\) 满足 \(r\le \sqrt{2/\sqrt3}\sqrt A\)，因以最短向量补基，另一列沿它的分量可约到绝对值至多 \(r/2\)。按 [K49](../physical-cone110/EXACT.md) 和整换基，把最短向量转为空间，余高 \(U=A/r\) 作时间。于是
\[
   |G^\theta(t;x)-G(U;r)|\le 2M(U;r).
\]
当 \(r\le\sqrt A\)，\(U\ge\sqrt A\)。在 \(r\ge R_0\) 时由 C25 取 \(e_*(r)>c'>c\)，再用
\(M(U;r)\le e^{-c'(U-1)}M(1;r)\)，以及 \(M(1;r)=O(1+r^2)\)。当 \(r<R_0\)，用 \(E_i(r)\ge2\pi/r\) 和固定短时多项式界，见下段。此时 \(U/r=A/r^2\)，仍为指数小。

具体地，\(r<1\) 时 K7 给 \(M(r;r)\le M(r^2;1)\le C r^{-12}\)，\(1\le r<R_0\) 用 \(M(1;1)\)。因此
\(M(U;r)\le C(1+r^{-12})\exp[-2\pi(A/r^2-1)]\)，足以吸收任何固定幂。全族的一致版本也可直接用 C34 以及 \(M(1;r)=O(1+r^2)\) 于 \(r\ge1\)，这两个上端均来自同一族的紧形状界。若非零纵标记为空，则按 C17 所有方形差均为零。

当 \(\sqrt A<r\le\sqrt{2/\sqrt3}\sqrt A\) 时，\(U<r\)。此时 \(U\ge\sqrt{\sqrt3/2}\sqrt A\)，C17 给
\(F_A(r)\le2M(U;r)\)，全角误差仍为 \(O(e^{-c\sqrt A})\)。这里 \(\sqrt{\sqrt3/2}\) 来自最短向量与其补列的高度比。

## 2　每个整数动量的公式

令
\[
      K_m(t;x)=\int_0^1 G^\theta(t;x)e^{-2\pi i m\theta}\,d\theta ,
      \qquad p_m=2\pi m/x,\qquad c_d(m)=\sum_{(a,d)=1\bmod d} e^{-2\pi i ma/d}.
\]
当 \(m\ne0\) 时，\(K_m=\sum_{m_i=m}e^{-tE_i(x)}\) 是有整数重数的正热和，含全部旁观标记。令
\[
  \mathcal R_A(b,p)=
         \int_{\mathbb R}\Phi_A(\sqrt{b^2+v^2})e^{-ipv}\,dv .
\]
按 \(a\bmod d\) 分组，将 \(\theta\) 的积分展到实线并取 \(v=x(d\theta-a)\)。对所有 \(m\in\mathbb Z\)
\[
 \boxed{\displaystyle
 K_m(t;x)-{\bf1}_{m=0}\big[G(\sqrt A;\sqrt A)+\Phi_A(x)\big]
      =\frac1x \sum_{1\le d\le\sqrt A/t}
           \frac{c_d(m)}{d}\,\mathcal R_A(dt,p_m/d)
         +O(e^{-c\sqrt A}).}                                      \tag{B17}
\]
平方误差在全部 \(m\) 上的和仍为 \(O(e^{-2c\sqrt A})\)。这是 (B16) 的 Parseval 直接推论，不随截取的动量数增加。特别当 \(x<t\) 时，和式为空，常数项已按实际最短向量计入。当 \(t=x\) 时所有 \(\Phi_A\) 项为零。不能在 (B17) 中省掉零角项后再宣称每个非零动量的主项都严格正。

## 3　将原始绕向系数拆成两笔

定义 \(\mathfrak d(r)=d_G(r)/r^2\)。对 \(0<r\le\sqrt A\)，将 (67) 施于长度 \(r\)、伸长倍率 \(\sqrt A/r\) 和时间 \(A/r\)。当 \(r=\sqrt A\) 用连续延拓。于是
\[
 \begin{split}
 \Phi_A(r)={}& A^2(1-r/\sqrt A)
                [\mathfrak d(r)-\mathfrak d(\sqrt A)]\\
    &+\frac A r \int_0^\infty(e^{-\sqrt A u}-e^{-(A/r)u})
                                      N_{r,\sqrt A/r}(u)\,du .
 \end{split}                                                       \tag{B18}
\]
\(N\) 是按整数重数配对的非负的弦覆盖函数，含全零标记。两笔都非负。第二笔的差号不能扔掉，否则在零点有无穷多个正根时可能发散。式子还允许将 \(d_G\) 换为热权的非负上、下界，但在 (B17) 中这些代换只给绝对误差，因 Fourier 因子可能变号。下一节给出不用未知根距的替代。

固定 \(r>0\)，以 \(\mathcal D(A;r)=G(A/r;r)-G(\sqrt A;\sqrt A)\) 记未截断函数。\(r\le\sqrt A\) 时，先把时间方向读成 \(r\)，在 \(U=A/r\) 空间加缝，再用 K49 匹配面积方形，得
\(0\le\Phi_A(r)\le2M(r;U)\)。对 \(r\ge1,\ U\ge r\)，C34 和固定时间二次界给
\[
                0\le \Phi_A(r)\le C(1+U^2)e^{-c_1 r}.
                                                                     \tag{B19}
\]
故在固定 \(t\ge1\) 的 (B17) 中可于 \(r\le R\) 截断，\(R\ge t\)，增加的误差至多 \(C x t^2 \exp(-c_2 R)\)，这里 \(x\ge t\)。例如 \(\sqrt{d^2t^2+v^2}\ge(dt+|v|)/2\)，用一半指数付 \(R\)，余下一半可对整数 \(d\) 和实 \(v\) 直接相加。这个误差随 \(x\) 的一次因子是整表保留下来的代价。

## 4　固定面积的伸长费用

以下只用非零纵标记的热和。对 \(x\ge 2r\) 有
\[
             F_{rx}(r)\ge M(r;x/2)-2M(x/2;r).                    \tag{B20}
\]
令 \(s=x/(2r)\)。在 (67) 中以长边 \(x\) 为时间，短边 \(r\) 为原空间，换成 \(2r,x/2\)。所得差不超过左边。保留任一纵标记非零的弦，写 \(z=r E_i(x/2)\)，\(z'=(x/2)E_i(r)\)，贡献为 \(f(z)-f(z')\)，其中 \(f(z)=2e^{-z}-e^{-2z}\)。\(e^{-z}\le f(z)\le2e^{-z}\)，且末斜率非负。求和即得 (B20)。这是[全标记版 X1](../physical-extend114/README.md)中只保留纵标记的情形，\(x=2r\) 时也成立。

设纵标记非空。由 (C25)，固定 \(0<b_0<b_1<1/\sqrt2\) 后
\[
       \log\Phi_A(r)=-\gamma r+o(\sqrt A)
       \quad (b_0\sqrt A\le r\le b_1\sqrt A,\quad A\to\infty).     \tag{B21}
\]
上端用 \(2M(r;A/r)\)，其最小能量趋于 \(\gamma\)，留一个单位热时长支付 \(O(1+A)\)。下端 (B20) 第一项保留一个最小根，第二项的时间 \(A/(2r)\) 与 \(r\) 的比至少为 \(1/(2b_1^2)>1\)，故指数小于第一项。上端在每个 \(b_1\le1\) 仍成立，此时只写 \(\Phi_A(r)\le e^{-\gamma r+o(\sqrt A)}\)，允许为零。

为了对所有半径作积分，另记两个粗界。在 \(A\ge1,\ 0<r<1\) 上，
\[
          0\le \Phi_A(r)\le C(1+A^2)r^{-12}.                       \tag{B22}
\]
确实先对 \(r\) 作二进层移使之在 \([1,2)\)，另一轴与 \(A/r^2\) 同阶，两根旁观边都放大到 \(O(1/r)\)。由固定时间、长空间的三点热权上端和 [#108 §2](../../2026-12-14/physical-cusp108/README.md) 的逐轴二次上端，\(M(r;A/r)\lesssim (1+A^2/r^4)(1+r^{-2})^2\lesssim A^2r^{-8}\)，已足够。若只取一张表，也可用 K7 将 \(A/r\) 缩到一，再用 \(M(r^2/A;1)\lesssim(A/r^2)^6\)，此时 (B22) 的 \(A^2\) 改为 \(A^6\)，下文仍适用。另在 \(1\le r\le\sqrt A\) 可将 (B19) 写成
\[
             \Phi_A(r)\le C_\epsilon(1+A^2)e^{-(\gamma-\epsilon)r} \tag{B23}
\]
对任意 \(0<\epsilon<\gamma\) 成立。因为 \(A/r\ge\sqrt A\)，空间最低能量在整个范围里同时趋于 \(\gamma\)。
