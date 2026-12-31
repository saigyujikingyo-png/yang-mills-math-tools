# 同时满足正项增员、普通双向热谱和指数截断的检验表

这是 [F1–10](Moment.md) 的反查。它检验舍掉 [#312 (6)](../physical-angleshift312/Threshold.md) 有符号相位后的推论。保留两口全部正热时间、各自的无缝换轴、普通和斜口的两向正项增员、整数重数、B1 和 C5 的阶，仍可有 \(E k^2\asymp T^6\)。它在完整的 (6) 处失败，没有原 Wilson 的真实缝关系。

## 1　双向热迹与纵整数

用 [#310 Spectator (S2)](../physical-longangle310/Spectator.md) 已核算的高斯恒等式。令 \(P_r\) 为拆分数，\(P_0=1\)，
\[
 c_n=\sum_{m^2+2r=n}P_r,\quad m\in\mathbb Z,\ r\ge0,\qquad
 Z(t,T)=\sum_{n\ge0} c_n e^{-\pi(t/T)(n-1/12)}=Z(T,t).
\]
两口用同一张表，\(b_F=0\)，\(d_n(T)=\pi(n-1/12)/T\)，首指数 \(\pi/(12T)\)。\(c_n\) 沿实长不变，\(T|d_n'|=|d_n|\)，归首能为 \(\pi n/T\)。有
\[
 \log c_n=(\gamma+o(1))\sqrt n,\qquad \gamma=\pi/\sqrt3.          \tag{M1}
\]
以下给简证以固定增长常数。S2 的乘积变换给 \(G(\beta)=\sum P_r e^{-\beta r}\) 满足 \(\log G(\beta)=A/\beta+O(1+|\log\beta|)\)，\(A=\pi^2/6\)，\(\beta\downarrow0\)。故 \(P_r\le G(\sqrt{A/r})e^{\sqrt{Ar}}\)。反向，在归一权 \(P_l e^{-\beta l}/G(\beta)\) 下，\(l\) 在 \((1\pm\varepsilon)A/\beta^2\) 内的概率为 \(1-O_\varepsilon(e^{-c_\varepsilon/\beta})\)。确实对上尾用 \(G((1-v)\beta)/G(\beta)\) 与指数 Markov，主指数为 \((A/\beta)[v/(1-v)-v(1+\varepsilon)]\)，小固定 \(v>0\) 使其为负。下尾换成 \(1+v\) 同理。取 \(A/\beta^2=(1-\varepsilon)r\)，上述区间包含在 \([(1-2\varepsilon)r,r]\) 内。由 \(P_l\le P_r\) 得 \((r+1)P_r\ge G(\beta)e^{\beta(1-2\varepsilon)r}/2\)。先 \(r\to\infty\) 后 \(\varepsilon\downarrow0\) 得 \(\log P_r\sim2\sqrt{Ar}\)。夹在 \(P_{\lfloor n/2\rfloor}\) 与 \((2\sqrt n+1)P_{\lfloor n/2\rfloor}\) 之间即得 M1。

令
\[
 \kappa_0=\log2/5,\quad M_n=2^{\lfloor\sqrt n/5\rfloor},\quad
 A_n=\left\lfloor\frac{n^3 c_n}{2^{24}(M_n+1)^4}\right\rfloor .
\]
每个 \(k\in\mathbb Z\) 放 \(A_n(M_n+1-|k|)_+\) 份，余下 \(c_n-A_n(M_n+1)^2\) 份放零。余量非负，因为
\[
 n^3/(M_n+1)^2\le4(\sqrt n)^6e^{-2\kappa_0\sqrt n}
       \le4(3/(e\kappa_0))^6 <2^{24}.
\]
各层实角迹非负，因三角形权的 Fourier 和是 \(A_n|\sum_{r=0}^{M_n} e^{2\pi i r\theta}|^2\)。所有固定阶热矩在正紧时段至多 \(e^{C(1+p)^2T}\)，由 M1 配方即可。对 \(0<t\le1,T\ge1\)，同样以 \(e^{C(1+p)^2T/t}\) 上控，且 \(\log(2+|k|)\le C(1+\sqrt{Tw})\)，\(w\) 是归首能量。

## 2　指数截断与完整热矩

三角形权有精确二阶和
\[
 \sum_{|k|\le M} k^2(M+1-|k|)=M(M+1)^2(M+2)/6 .
\]
由 \(\gamma>4\kappa_0\)，取整对充分大 \(n\) 至多损失一半，故第 \(n\) 层的二阶总量与 \(n^3 c_n\) 相差固定倍率。在固定热时正紧段，\(Z(t,T)\asymp e^{\pi T/(12t)}\)。按 \(c_n e^{-t d_n(T)}\) 归一后，\(n\) 落在 \([c T^2,C T^2]\) 的概率至少 \(1-e^{-c'T}\)，且外面即使乘 \(1+n^3\) 也只有指数小量。可用 M1 对小 \(n\) 取 \(c\) 充分小，对大 \(n\) 取 \(C\) 充分大再保留半时衰减。于是
\[
 E k^2\asymp T^6.
\]
另一方面，\(n\) 大时非零标记数至多 \(c_n n^3 2^{-24}/(M_n+1)^2\)，一阶绝对和至多 \(c_n n^3 2^{-24}/(M_n+1)\)。在上述集中段两者都相对 \(c_n\) 指数小。故 \(\Pr(k\ne0)+E|k|\le e^{-bT}\) 对某个 \(b>0\) 成立。由 \(1-\cos v\le 2|v|\) 及 Markov，B1 的角亏、概率尾、一阶尾都成立，且对 \(0<a<b/2\)，\(E\min(k^2,e^{2aT})\le e^{-(b-2a)T}\)。因此 C5 与 B1 不能在该表上自动给出无损端点。

## 3　任意温度下的两向正项增员

令共同的翻转参数为 \(S=2\kappa T,\ t'=\kappa t\)，\(\kappa=1,1/2\)。取任意充分大实数 \(B\)，源正向尾 \(W_F(B)\) 按 \(k\ge B\) 计。对每个贡献壳 \(n\) 有 \(M_n\ge B\)。取
\[
 N_-(n)=\lfloor16n/9\rfloor,\qquad N_+(n)=\lfloor49n/25\rfloor.
\]
两组映射各自单射，\(N_+>N_-\)，充分大时 \(N_+ -1/12\le 2(n-1/12)\)。所以对**每个** \(t,T>0\)，\(t'd_{N_\pm}(S)\le t d_n(T)\)。对每个 \(|l|\le4B\)，两只目标壳都有 \(M_{N_\pm}\ge 8B\)，每只在该整数的重数至少
\[
 \exp\{[(4/3)(\gamma-3\kappa_0)-o(1)]\sqrt n\}.
\]
源壳所有非零标记总数至多 \(\exp\{(\gamma-2\kappa_0+o(1))\sqrt n\}\)。指数差为 \(\gamma/3-2\kappa_0>2\kappa_0\)。因 \(\log B\le\kappa_0\sqrt n\)，逐壳比较再按各自单射求和，得
\[
 \sum_{N\in\{N_\pm(n):M_n\ge B\}}\!
   \#\{\text{第 }N\text{ 层标记 }l\}\, e^{-t'd_N(S)}
        \ge B^2 W_F(B),\qquad |l|\le4B.                         \tag{M2}
\]
两种符号分别成立。没有把两组间可重叠的壳重复相加。M2 足以逐次支付 F4，包括使用改变后的热时间、任意预定轮数。它也能支付 [#312 Tilt (4)](../physical-angleshift312/Tilt.md) 中的正项局部增员，用比源中心略小的阈值即可。

再取 \(t=T/q\asymp1\)，\(B\ge e^{\delta T}\)。先在源删掉 \(n>D T^2\)，按 M1 选 \(D\) 充分大只损 \(e^{-AT}\) 的任意指定精度。若剩余为空则相应正项下端已无要求。余下 \(c_\delta T^2\le n\le D T^2\)，取热权最大的一个壳只损 \(O(T^2)\) 因子。以上两只目标壳都具线性能量且相差至少 \(c T\)。在 \(2B\) 左右 \(2q+1\) 内选 \(\sin(\pi l/q)\ge1/2\) 和 \(\le-1/2\) 的两个整数，分别取高壳和低壳，能量分界取两壳中点。每份的 \(B^2/O(T^2)\) 增益足以支付 #312 Threshold (1) 中的 \(\sqrt B\)，带距离和正弦权的正项下端也成立。两向均同。

## 4　(6) 的正弦抵消不能删

取整数 \(T\to\infty,\ t=1,\ q=T,\ B=3\cdot2^{T-2}\)。第 \(n=25T^2\) 壳有 \(M_n=2^T\)，取 \(k=2^T\) 的一份就使累计公式 (5) 左侧的 \(W\ge e^{-26\pi T}\)。然而 \(2B=3\cdot2^{T-1}\) 到任一二幂都至少相距 \(2^{T-1}\)。故在 \(|l-2B|\le2\Delta=o(B)\) 上，每个保留壳的重数关于 \(l\) 或恒零，或恰为仿射函数。

依 [#312 Envelope §3](../physical-angleshift312/Envelope.md)，写 \(w=q/(\pi\sigma)\)，\(g_z(y)=e^{-y^2/2}H(y,z)\)。保留壳的能窗给壳号 \(O(T^2)\)，\(|z|\le1\)。仿射因子延至全整数并补上高斯尾只损 \(e^{C T-cT^2}\)。对固定阶 \(p\) 差分求和，
\[
 \left|\sum_{l\in\mathbb Z}(M+1-l)g_z((2B-l)/w)e^{-\pi i l/q}\right|
 \le C_p q^p w^{1-p}(M+1+2B+w).
\]
这由 \(p\) 次前差的单位区间积分、各阶导数的高斯可积上端和 \(|1-e^{-\pi i/q}|^{-1}\le Cq\) 得到。\(q/w=\pi\sigma\) 指数小，其余项连同所有保留壳的 \(A_n\)、热权及能量因子至多 \(e^{C'T}\)。故可先选固定 \(p\) 使整个有符号和小于 \(e^{-30\pi T}\)，与 #312 (6) 矛盾。本表只是删相位的反向对照，未推翻原条件下的完整二阶矩猜测。限序与三类物理对照见 [F0 末节](Moment.md)。
