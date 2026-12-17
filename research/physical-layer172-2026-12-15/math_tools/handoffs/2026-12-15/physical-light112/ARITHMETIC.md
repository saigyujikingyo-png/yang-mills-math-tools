# 固定非零旁观整数与固定质量窗

使用 [联合极限 (L6)](MEASURE.md) 和 [#109 长轴 (D32)–(D34)](../../2026-12-14/physical-double109/WINDING.md)。固定 \(h\in\mathbb Z^2\setminus\{0\}\)，记 \(d=\gcd(h_1,h_2)>0\)。在本页只用其绝对值，允许有一个分量为零。以 \(S_r\) 表示 \(a\mapsto r^2a\) 的推前，令
\[
 \Omega_{h,m}=\sum_{r\mid(d,m)}r^{-3}S_r\omega^{\rm prim}_{h/r},
      \qquad \frac1d\sum_{m\bmod d}\Omega_{h,m}=\omega_h .          \tag{L11}
\]
全部为非负测度。后式由每个 \(r\mid d\) 的出现比例 \(1/r\) 和 (D32) 得。注意 \(\omega_h\) 依赖同一 \(G,Y,Z\)，没有把两根旁观轴放到无穷。

固定 \(0<c<C<\infty,\ B>0\)，\(u_m=2\pi m/S\in[c,C]\)。
令 \(v_{m,i}=S D_i(x)/(2x)\) 如 (L6)，按每个整数含重数求和，置
\[
 H_m(B)=\frac1S\sum_{i:(m_i,h_i)=(m,h)} e^{-B v_{m,i}},
 \qquad
 L_m(B)=4\pi u_m\int e^{-Ba/(4u_m)}d\Omega_{h,m}(a).
\]
有
\[
 \boxed{\begin{split}
  &\max_{c\le u_m\le C}[H_m(B)-L_m(B)]_+ \longrightarrow0,\\
  &\frac1S\sum_{c\le u_m\le C}|H_m(B)-L_m(B)|\longrightarrow0 .
 \end{split}}                                                     \tag{L12}
\]
首式允许 \(H_m\) 偏低。第二式可同时对所有 \(B\) 于正紧段取上确界后再求和。与 [#111 (N36)](../physical-thin111/LONG.md) 不同，这里**质量平方窗口及旁观格子都不增长**，纵向动量区间取固定正比例。本页不给单个任意整数的下极限。

## 1　逐项上端

取 \(X=S/b\ge x\)，先固定 \(b\ge2\)，按 (K52) 把每根伸长后，\(H_m\) 只增不减。取任一 \(S\to\infty\) 的列，上取 \(u_m\to u\in[c,C]\) 及余类稳定。此时 \(P_m(X)=bu_m\)，在 (D33) 取时间 \(Bb/2\)，有
\[
 \limsup H_m(B)\le
   \frac{4\pi}{b}\int\left(R+\frac{2}{Bb}\right)
                  e^{-Bb(R-bu)/2}\,d\Omega_{h,m}(a),
 \quad R=\sqrt{b^2u^2+a}.
\]
送 \(b\to\infty\)，如 (L8)–(L9) 由指数尾支配，恰得 \(L_m(B)\) 的极限。这给第一行一致性，也给相对量 \(H_m\) 的一致有界性。此处先固定 \(b\) 取长轴极限，允许常数依赖 \(b\)，不能直接把 \(b\) 换成增长序列。

## 2　平均误差的绝对值

由 (L6)，
\[
 \frac1S\sum_{c\le u_m\le C}H_m(B)
 \longrightarrow 2\int_c^C u\,du\int e^{-Ba/(4u)}\,d\omega_h(a).
\]
对 \(L_m\) 用 (L11) 分余类作 Riemann 和，格点密度 \(S/(2\pi)\) 恰好得到同一值。第一行已使正偏差的平均趋零，因此负偏差的平均也趋零。两族关于 \(B\) 在每个正紧段一致 Lipschitz，因一阶导数用半时间正上端控制。先作有限网格再送网宽到零得到所称一致版本。

对任一 \(0<\alpha<\beta\) 且 \(\omega_h(\{\alpha,\beta\})=0\)，还有
\[
 \frac1S\sum_{c\le u_m\le C}\left|
 \frac{\#\{i:(m_i,h_i)=(m,h),\ \alpha\le a_i\le\beta\}}S
       -4\pi u_m\Omega_{h,m}([\alpha,\beta])\right|\ \longrightarrow0 .
                                                                    \tag{L13}
\]
若有正比例的误差超出某个正常数，可从这些坏整数中取列，使全部正整数 \(B\) 的偏差趋零，再取余类和 \(u_m\) 的收敛子列。对 \(e^{-v}\) 的多项式应用矩唯一性，得到乘 \(e^{-v}\) 后的弱极限。由 (L11)，各个 \(\Omega_{h,m}\) 也不给这两个端点质量，所以 (L6) 的 \(a_i\) 恒等式给矛盾。固定窗的计数除以 \(S\) 有一致上界，故比例结论足以推出平均式。

若某个 \(\omega_{h}^{\rm prim}\) 在此窗有正质量，则每个固定正比例区间内，除 \(o(S)\) 个整数外，计数都至少为 \(c' S\)。这还需要质量测度在所用窗中的信息。下端不能仅据 \(\omega_h\ne0\) 分配给所有共同除数为一的行。
