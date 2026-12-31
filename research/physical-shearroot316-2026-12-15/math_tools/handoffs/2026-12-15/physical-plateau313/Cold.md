# 两根长边上的低温反向上端，代价为多项式

沿 [同一实表和原限序](Angle.md)。本页不要求下穿、平台与长边之间的大小关系或单根无碰撞。两根旁观边 \(y,z\) 在固定正紧段。令 \(T\ge2\) 为空间长边，\(s\) 为热时间，\(w_i(T)=A(T)-\mu_i(T)\ge0\)，\(A(T)=\max\mu_i(T)\)。记
\[
 b=yzP_{\rm unit}(\infty,\infty,y,z),\qquad
 \mathcal P(T)=(2+T)^C .
\]
\(C\) 可逐式放大，均独立于 \(h_n,T\)。\(P=(k,\ell_1,\ell_2)\) 为真整数，\(k\) 对应长边。以下只对普通切口作最终陈述。

## 1　结论

在 \(1\le s\le T\) 有
\[
 \begin{split}
 \left|K(s;T)-h_n e^{-s A(T)}\right|+
       \sum_{P_i\ne0} e^{-s w_i}
    &\le \mathcal P(T)e^{C T/s},\\
 \left|K_{P=0}(s;T)-h_n e^{-s A(T)}\right|
    &\le \mathcal P(T)e^{C T/s}.
 \end{split}                                                      \tag{C1}
\]
\(K=\sum_i e^{-s w_i}\)。\(K\) 改成任意真实三维平移的扭迹，同样有首项绝对差上端。特别在 \(s=T\)，扣除共同平台后只付多项式。\(s\ge T\) 的全部非零整数热权由 \(T\) 时的上端继续控制。总迹此时至多 \(h_n e^{-T A(T)}+\mathcal P(T)\)。

对 \(0\le W\le T,\ 0<\epsilon\le1\)，有
\[
 \begin{split}
 \#\{w_i\le W,\quad P_i\ne0\ \text{或}\ |\mu_i|\ge\epsilon\}
     &\le \mathcal P(T)\epsilon^{-2}e^{C\sqrt{TW}},\\
             \max_{w_i\le W}\log(2+|k_i|)
     &\le C\{\log(2+T)+\sqrt{TW}\}.
 \end{split}                                                      \tag{C2}
\]
第二行及第一行中的非零标记部分，将 [#310 A2](../physical-longangle310/Axis.md) 的 \(T^{1/3}\) 项改为 \(\log(2+T)\)。例如 \(W=O((\log T)^2/T)\) 时，所有这些纵整数和非零标记计重都至多为多项式。没有给 \(W\asymp T\) 的次指数上端。

对任意 \(s\in[1,T]\) 还可保留未优化的上端
\[
 \#\{w_i\le W,\quad P_i\ne0\ \text{或}\ |\mu_i|\ge\epsilon\}
     \le \mathcal P(T)\epsilon^{-2}e^{C T/s+sW}.                  \tag{C3}
\]
因 \(A(T)\in[bT,bT+C/T]\)，若 \(bT-W\) 有固定正下端，此式是**包括全零在内的总低能计重上端**。当 \(W=o(T)\)，任何 \(\exp(\gamma T)\) 份的群体扣去 \(\exp((\gamma/2+o(1))T)\) 份后，都只能落在 \(P=0,\ |\mu|<e^{-\gamma T/4}\) 内。这条判断允许 \(b\) 随层变化。与 [U1](Return.md) 联用时，须分别核对 \(W\) 与 \(bT\) 的位置。

## 2　长方形递推只花对数层数

同时处理普通矩形 \(F=Z\) 和斜矩形 \(F=D\)。后者用 \(u=t+\xi,v=\xi-t\)，普通面积为斜坐标面积的一半。令 \(b_Z=b,\ b_D=b/2\)。固定两根旁观边，设 \(F(u,v)\) 是无缝迹，\(u,v\) 可交换。两者在每一坐标上都是正整数热迹。斜切保留两步。记 \(A_F(v)\) 为沿 \(u\) 的首指数。由 [#310 L1](../physical-longangle310/Pressure.md) 和两轴交换，
\[
              0\le A_F(v)-b_F v\le C/v,\qquad v\ge1.
 \tag{C4}
\]
允许把 \(v\) 的固定下端降至任意预定正常数，因其余紧段有首值上端。正紧方盒上 \(|F-h_n|\le C\)，斜切见 [#106 (13)](../../2026-12-14/physical-additive106/README.md)。

令
\[
              B_F(u,v)=e^{-b_Fuv}|F(u,v)-h_n|.
\]
当 \(u\ge v\) 时，取 \(r=u/4\)，写 \(F_j=F(jr,v)\)。正热谱逐项给
\[
 0\le F_4-2F_3+F_2\le e^{r A_F(v)}(F_3-2F_2+F_1).
\]
常数 \(h_n\) 在二差里恰好消失。减去 \(h_n\) 后写
\(
 F_4-h_n=2(F_3-h_n)-(F_2-h_n)+(F_4-2F_3+F_2)
\)。
因此
\[
 B_F(u,v)\le (3+4e^{Cu/(4v)})
      \max_{1\le j\le3} B_F(ju/4,v).
 \tag{C5}
\]
关键是 \(e^{r A_F(v)}\) 中 \(e^{b_Frv}\) 与第三个点和目标点的面积差精确抵消。对第一、二点只更有利。

每步缩长边到原来的 \(1/4,1/2,3/4\) 之一。若原长宽比不超过四，操作后也不超过四。若原比值 \(R>4\)，则在首次回到四以内之前，长宽比至多以 \(3/4\) 逐次下降，尚不交换大小。到最大边不超过四即停，沿全部路径的长宽比之和至多
\(C(R+\log(2+\max(u,v)))\)，因面积每步至多乘 \(3/4\)，最短边始终有固定正下端。故对 \(\min(u,v)\ge1\) 或预定的稍小正下端，
\[
 \boxed{\quad
 |F(u,v)-h_n|\le (2+\max(u,v))^C
               \exp\{b_Fuv+C\max(u/v,v/u)\}.
 \quad}                                                           \tag{C6}
\]
这里递推的是沿任一路径取最大值的上端，未把 \(e^{C u/v}\) 在高长宽比时重复支付对数层数。

## 3　把实际平移也压到同一量级

以下 \(V\asymp T,\ U\asymp s,\ 1\le s\le T\)，有限倍率可固定略宽。取 \(r=\lceil1+UV\rceil,\ d=U/(2r)\)，则 \(d\asymp1/T\)。用 [O1](Odd.md) 取其中的标量 \(c=1\)，在 \(U,U+d,U+2d\) 用 C6，三点的 \(b_F\) 面积指数只差 \(O(1)\)。因 \(r=O(T^2)\)，得到
\[
 \begin{split}
 E&=\mathcal P(T)e^{C T/s},\\
 e^{-b_F UV}\bigg(|F(U,V)-h_n|+\sum_{\rm marked}e^{U\lambda_j(V)}
              +\sum_j \lambda_j(V)^2e^{U\lambda_j(V)}\bigg)&\le E.
 \end{split}                                                       \tag{C7}
\]
普通切口的 marked 为任一三整数非零，斜切只需长向非零。末项用 \(U-d,U,U+d\) 的中心二差和 \(e^z+e^{-z}-2\ge z^2\)。斜切能用 O1 的有限格条件见 [#106 (14)](../../2026-12-14/physical-additive106/README.md)，两步正核、半面高斯、保测平移和真实有限群均保留。普通切口乘回 \(e^{-s(A(T)-bT)}\le1\) 即得 C1，任意缝只损失两倍非零总量。

在 \(|\mu|\ge\epsilon\) 的能窗，每份在 C7 末项至少贡献 \(\epsilon^2 e^{-sW}\)，给 C3。取 \(s=\min(T,\sqrt{T/W})\)，\(W=0\) 时取 \(T\)，得 C2 首行。只要计重，不需要下节的斜切。由 C6 的稍外割线，两个一阶导数也有
\[
          e^{-b_F UV}(|U\partial_U F|+|V\partial_V F|)\le E .      \tag{C8}
\]
用相对步长 \(1/(4+4UV)\)，两旁点 \(b_F\) 费用只多常数，割线付多项式即可。绝对值在求导后取。

## 4　单个大整数需保留斜缝的振荡

照 [#310 Axis A5](../physical-longangle310/Axis.md) 的真缝换基，现取 \(\tau\in[1,T]\)，\(q=\lceil T/\tau\rceil,\ t=T/q\asymp\tau\)，\(0\le v\le1/4\)，
\[
       s=t(1+v),\quad V=2T(1+v),\quad
       \phi=\frac1{2q(1+v)}-\frac1q .
\]
[两向实换基 L2–3](../physical-longangle310/Pressure.md) 给 \(bTs=b_D tV\)。设斜谱 \(\Lambda_j(V)\) 的纵整数为 \(l_j\)，则
\[
 \begin{split}
 \sum_{k_i\ne0}e^{-s w_i}e^{-2\pi i k_i v/q}
   ={}&\sum_{k_i\ne0}e^{-s w_i}
       +e^{-s A(T)}[D(t,V)-h_n-(Z(s,T)-h_n)]\\
    &+\sum_{l_j\ne0} e^{-s A(T)+t\Lambda_j(V)}
                    [e^{2\pi i l_j\phi}-1] .
 \end{split}                                                       \tag{C9}
\]
所有非振荡幅度的上确界与总变差之和均至多 \(E=\mathcal P(T)e^{C T/\tau}\)。第一项单调，用 C7。第二项用 C6–8 及 \(sA(T)=O(T^2)\)。

为核对末项，按 [#87 SECOND (9)](../../2026-12-13/physical-shift87/SECOND.md) 和 [#310 A4](../physical-longangle310/Axis.md) 的同一斜长边实支，取半径 \(cT\)，用 C4 上端给
\[
                 T|\partial_V\Lambda_j|\le C(C_0T-\Lambda_j).
\]
这里支上界只用固定旁观边、沿斜时间的首指数，故 \(C_0\) 与斜热时 \(t\) 无关。可先用斜时间一构造实支，再用正实热时 \(t\) 计重，纵整数沿实支保持。由 C7 及 Cauchy，
\[
 e^{-b_D tV}\sum_{l_j\ne0}
 \big(1+|\Lambda_j|+T|\partial_V\Lambda_j|\big)e^{t\Lambda_j}\le E.
\]
与 \(e^{-s A(T)}\le e^{-b_DtV}\) 合并，逐项求导后在 \(v\) 积分，所有 \(t,T\) 因子可用多项式支付。由起点加总变差得逐支上确界和。此处不用半时再补 \(e^{b_D tV/2}\)，避免引入面积级损失。

对 C9 乘 \((1-4v)e^{2\pi i k v/q}\) 积分取实部，\(k\ne0\)。左边各项非负，因线性截断乘非增指数延至半轴为非增凸函数，余弦变换非负。保留 \(k_i=k\) 的项，在前半段积分。右边用同一 A5 的一阶、二阶振荡积分界，\(|l_j|<|k|\) 时相位导数绝对值至少 \(|k|/(2q)\)，其余二阶绝对值至少 \(64|k|/(125q)\)，相位按周计。因此
\[
 \frac1{16}\sum_{k_i=k}e^{-9t w_i/8}
             \le E(q/|k|)^{1/2}.
\]
取一项，便有 \(\log |k_i|\le C\{\log(2+T)+T/\tau+\tau w_i\}\)。同前选 \(\tau=\min(T,\sqrt{T/W})\) 即得 C2。该式在 \(w_i\asymp T\) 处仍允许指数大整数，不足以排除 #309 的速度分支。
