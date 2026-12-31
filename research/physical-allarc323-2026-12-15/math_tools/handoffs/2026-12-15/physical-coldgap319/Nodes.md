# 全部正倍长的有理真缝与反向非零标记

2026-12-31。沿 [Spectrum §§1–5](Spectrum.md)、[Angle A1–A4](Angle.md) 的 Wilson 同史、整数、实际四体积减法与原格限序。先固定充分大的 \(m\)，再取晚层。采用 [#318 B1–4](../physical-peaklaw318/Below.md)。记
\[
 Y=\tau T,\quad \tau\in[\tau_0,M]\Subset(0,\infty),\quad
 x=1+v/T,\quad |v|\le V_0,\qquad \Delta=a-b,\quad a\to a_*=1/m.
\]
记 \(Z(z,S)=\sum_i e^{z\mu_i(S)}=Z(S,z)\)，两旁观轴为一。\(k_i\) 为长向真实整数，\(e(u)=e^{2\pi i u}\)。沿用
\[
 G_\theta(Y)=e^{-aY}\left[\sum_i e^{x\mu_i(Y)}e(\theta k_i)-h\right].
\]
这里先只作标量减法。

**结论。** 对固定 \(\epsilon>0\)，在每个最简分数 \(p/q\) 上有
\[
 \boxed{\quad |G_{p/q}(Y)|\le C e^{-c\Delta Y},
       \qquad 2\le q\le Y/(1+\epsilon).\quad}                       \tag{R1}
\]
这个上端不需要 \(Y\ge T\)、\(\Delta Y\gg\log Y\) 或 E1。若 \(T\Delta\to D<\infty\)，在 [Spectrum (4)、(12)](Spectrum.md) 的同一子列上，整个分母段一致有
\[
 G_{p/q}(Y)=e^{v\tau a_*}E(\tau)+o(1),\qquad
 E(\tau)=\sum_j e^{-\tau(D+u_j)}.                                  \tag{R2}
\]
若 \(D=\infty\)，R1 给 R2，其中 \(E=0\)。

## 1　从去平台长方形上端控制真非零标记

任意固定 \(\eta>0\)。设 \(z,S\ge1+\eta,\ L=zS\to\infty\)。则
\[
 \boxed{\quad
 |Z(z,S)-h|+\sum_{k_i(S)\ne0}e^{z\mu_i(S)}
                 \le C_\eta e^{(a-\kappa\Delta)L}.\quad}            \tag{R3}
\]
绝对值一项即 [Angle A4](Angle.md)。在其证明里只用 \(a=A(1)\to a_*>0\)、P3 和实紧盒，面积变量只须趋无穷，故可对所有上述 \(L\) 使用。取 A4 在 \(1+\eta/2\) 的常数为 \(\kappa\)，缩至至多 \(1/4\)。写 \(A_0=a-\kappa\Delta\)，则 \(A_0\ge 3a_*/8\) 于晚层。只需证第二项。

取 \(d=z/(2\lceil L\rceil)\)。由 [#313 O1](../physical-plateau313/Odd.md) 的 \(c=1\) 和 \(dS\le1/2\)，
\[
 \sum_{k_i\ne0}e^{z\mu_i}\le C L^4 e^{A_0L}.
\]
此处三项的 \(h\) 精确消去。为去掉 \(L^4\)，在 \(\mu_i\ge a_*S/8\) 上，\((e^{d\mu_i}-1)^2\ge c_m>0\)，直接用正二差
\[
 \sum_i e^{z\mu_i}(e^{d\mu_i}-1)^2
  =Z(z,S)-2Z(z+d,S)+Z(z+2d,S)\le C e^{A_0L}.
\]
在 \(\mu_i<a_*S/8\) 上，取固定 \(\delta>0\) 小到 \(z'=(1-\delta)z\ge1+\eta/2\)，在 \(z'\) 用上面的 O1 粗界，回到 \(z\) 后只付 \(e^{\delta a_*L/8}\)，所得
\[
 CL^4 \exp[A_0(1-\delta)L+\delta a_*L/8]\le C' e^{A_0 L}.
\]
这证明 R3。也可在任一真实非零标记或三坐标并集上使用。

## 2　逆元缝和实际零整数

用 [#307 Twist](../physical-axialband307/Twist.md) 的整换基，换后热时 \(z=Y/q\)，空间 \(S=qx\)，余缝为逆元缝，无缝与有缝之差至多 R3 的非零项两倍。两边都至少 \(1+\eta\)，\(L=xY\)。除以 \(e^{aY}\)，只多付常数 \(e^{a(x-1)Y}\)，得 R1。没有把未扣平台的有缝迹用普通全迹上控后再减 \(h\)。当 \(D<\infty\) 时，[Spectrum (16)](Spectrum.md) 使余缝误差趋零，用同页半缝二分至短边属于固定紧段。全程只需 \(Y/T\) 在正紧段，故得 R2。

按 [#318 Window (1)–(4)](../physical-peaklaw318/Window.md) 删 \(I_Y=\{|\mu_i|\le1,\ \mathbf k_i=0\}\)，所有周数上的变换从 \(G_\theta\) 到真实正余谱只差 \(O(Y^{-1/2})\)。该误差在零整数一项，与 \(\theta\) 无关。若 \(D<\infty\)，再删 [Spectrum (4)](Spectrum.md) 的实际有限能量根，这些根的 \(\mu_i\sim a_*Y\)，与 \(I_Y\) 不重叠。由 R2 取任意固定模数 Fourier 反演，再送模数无穷，即可把 Spectrum (18) 推到所有正倍数的紧段。对 \(\mu/T\) 的实指数偏置结论相同。

有一条定量推论不需先取 \(D\) 的极限。对任一模 \(Q\) 和 \(r\not\equiv0\bmod Q\)，有
\[
 e^{-aY}\sum_{k_i\equiv r\bmod Q}e^{x\mu_i}
             = G_0(Y)/Q+O(e^{-c\Delta Y}),
             \qquad 2\le Q\le Y/(1+\epsilon).                    \tag{R4}
\]
平凡类左边须减 \(e^{-aY}h\) 才有同样公式。真非零类的右边没有中心窗误差。由 [#318 B1](../physical-peaklaw318/Below.md) 的二阶矩，\(|k|>Y^2\) 的归一总权为 \(O(Y^{-1})\)。对 \(0<|k|\le Y^2\)，取 \(\lfloor Y/(1+\epsilon)\rfloor\) 及其前两只相邻分母。三者的最小公倍数至少为乘积的一半，故至少有一只分母不整除 \(k\)。R4 因此给
\[
 \sup_{k\ne0} e^{-aY}\sum_{k_i=k}e^{x\mu_i}
            \le C(Y^{-1}+e^{-c\Delta Y}).                        \tag{R5}
\]
平凡类公式和正性也给零整数权减 \(e^{-aY}h\) 的同阶单侧上端。改为删真实固定窗后，零整数的上端须另加 \(O(Y^{-1/2})\)。

固定分母下加入动量偏置并同时消去全部固定阶动量矩的证明见 [Moments](Fractions.md)。R1 与 R2 本身仅在有理节点上使用。
