# 平滑前的标记只要由另一份支付二阶矩

2026-12-17，TD74–84。沿 [TD57–73](PAIR.md)、[ZR29–41](../physical-zero173/WEIGHT.md) 和 [ZR42–52](../physical-zero173/MARK.md)。给定两套任意公平符号的实现，两边各自有 [ZR2](../physical-zero173/CURRENT.md) 的
\[
 b_i=\sigma^{(i)}_{A(X_i)},\quad
 W_i=\sqrt m D P_1(1+mH)^{-1} b_i,\quad m=m_A .
 \tag{TD74}
\]
本页先固定符号，不要求两边符号不同。右边所用空间费用仍是**未标记**的 \(\mathcal G(W_i)\)。下文 \(d_i\) 专指 TD60 的单份散度。

## 1　将一只小的额外权留在本份

取 \(\bar y=\sqrt B\,\vartheta(Y/B)\)，\(\vartheta\) 在 \(0\le z\le A_0+1\) 为恒等，至 \(A_0+2\) 后常值，正阶导数有界。用 \(P_s^{(1)}\) 表示一形式热流。任给常数 \(1\le A<\infty\)、任意固定阶、任意实中心 \(a\)，可取固定小的 \(\varepsilon,s>0\) 使
\[
 \begin{split}
 &\sum_{j\le d'} E e^{A(\bar y-a)^2+\varepsilon d^2}
            |D^j B_s F|^2
 \le C E e^{2A(\bar y-a)^2+2\varepsilon d^2}|F|^2,\\
 & E e^{A(\bar y-a)^2+\varepsilon d^2}
   \left|K_* a_{\rm cell}\big(P_s^{(1)}(\eta W)\big)\right|^2\\
 &\qquad\le C E e^{C(\bar y-a)^2}
          |\eta|^2\left[\nu+
                  e^{C'\varepsilon d^2}\mathscr G(W)\right],\\
 &E\nu+ E e^{C'\varepsilon d^2}\mathscr G(W)
                    \le C(1+\mathcal G(W)).
 \end{split}\tag{TD75}
\]
第一行 \(B_s=P_s\) 或 \(P_s^{(1)}\)，也可用乘积空间的一份热流，其他份不动。\(a_{\rm cell}(W)\) 指 TD8 的 \(a(W)\)，这里改名以区别标量中心。函数 \(\nu\) 只依赖本份和给定的 \(W\)，与 \(\eta,a\) 无关。常数 \(C'\) 可先固定。小权 \(\varepsilon\) 只需满足一个与 \(A\) **无关**的绝对上端。然后取 \(s\) 依赖两者。这个顺序是为在 TD73 中先定 \(\varepsilon\) 再取 \(A=C_\varepsilon\)。

下面把新增权的论证写清。第一行在 ZR31 的积分中把指数改为 \(A(t)(\bar y-a)^2+e(t)d^2\)，正阶梯度由 TD60 和 \(|D\bar y|\le C\) 支付，交叉项至多一份导数平方及 \(C A(t)^2(\bar y-a)^2+C e(t)^2 d^2\)。取两个系数分别满足同一标量方程 \(u'=-Cu^2\) 即得。

令 \(F_t=\bar y-P_t\bar y,\ 0\le t\le s\)。对下述固定有限个指数项，取 \(D\) 充分大，\(e\) 充分小，写
\[
  z^2=D(|F_t|^2+|F_u|^2)+e d^2,\qquad w=e^{z^2}.
 \tag{TD76}
\]
这里 \(D\) 只在本式和下一段表示数值。每个未加权分量均为有界速度的散度，前两个对应的速度上确界 \(Cs\)，末个 \(C\)，它们的梯度均有界。为防前面的指数系数影响末项的吸收，先说明交叉项怎样估计。对任意张量 \(v\)，记
\[
 J=\int w |v|^2,\quad N=\int w|\nabla v|^2,\quad
 I=\int w (|F_t|^2+|F_u|^2)|v|^2,\quad
 K=\int w d^2 |v|^2 .
\]
\(\nabla\) 为缩放协变导数。按 ZR33 逐项分部，并在不同分量间用 Cauchy 得
\[
 I\le Cs(J+D I+e\sqrt{IK}+\sqrt{IN}),\qquad
 K\le C(J+D\sqrt{IK}+eK+\sqrt{KN}) .
 \tag{TD77}
\]
常数不含 \(D,e,s\)。先使 \(e\) 足够小，得 \(K\le C(J+D^2 I+N)\)，再取 \(s\) 充分小吸收第一式的 \(I\)。于是
\[
 I\le C sJ+C s^2 N,\qquad
 K\le C(J+N),\qquad
 J\le C\|v\|^2+C(Ds^2+e)N .
 \tag{TD78}
\]
末式按 \(z^2\le1\) 与其补集分开，用 \(Ds+e\) 小。并有
\(\int w |\nabla\log w|^2|v|^2\le C[(D^2s+e^2)J+(D^2s^2+e^2)N]\)。
故 ZR34、37、38、40 逐项成立。具体在 \(W\) 及 \(\ell\nabla W\) 的能量式先控制权导数，再用 TD78 把未带小系数的 \(J\) 换为无权及小份 \(N\)。高阶同理。零阶 \(v=1\) 得 \(Ew\le C\)。在 \(K_*a_{\rm cell}(W)\) 上用 TD78 末式及 ZR40 的 \(\mathscr G(Da)\) 项，得到 TD75 最后一项的上端。以上只要 \(e\) 小于固定阈值，并把 \(s\) 取得依赖 \(D\) 足够小。

在 ZR43–49 的换位子里，逐项用同样新增的小权。为核对 ZR48 的改动，\(d-P_v d=\delta\int_0^v D P_r d\,dr\)，该速度上确界 \(Cv\)，标量差梯度有界。由 ZR32 同样的鞅论证，
\[
 P_v e^{e d^2}\le C\exp\{4 e d^2+
                                      4 e |d-P_v d|^2\}. \tag{TD79}
\]
若需 Cauchy 分配给局部力和 \(\bar y\) 的权，只将右端系数放大固定倍。TD76–78 可容纳有限个新增的 \(d-P_v d\)，将这些量也并入 \(I\)，因为它们同样有 \(Cs\) 的速度上端。ZR44、49 的共同上端因此为
\[
 C\int_0^s (1+t^{-1/2})\,dt
 \int e^{C(\bar y-a)^2+D\sum |F|^2+C'e_0 d^2}\,
                   K_W P_t|\eta|^2\,d\rho .\tag{TD80}
\]
\(F\) 表示上述有限个短时差，\(e_0\) 为 TD75 的输入小权 \(\varepsilon\)，\(K_W\) 见 ZR39。按 ZR50 换回 \(\eta\) 的原点，把中心平方拆成原点平方和短时差平方，后者留在核内。所得 \(\nu\) 的一范用可逆性、ZR32、TD79、TD78 加权后的 ZR40 即有常数上端。这证明了 TD75 对换位差的估计。对未换位的 \(P_s(\eta K_*a_{\rm cell}(W))\) 直接用第一行。所有新增 \(d^2\) 的放大次数和倍数只依固定阶数，不用 \(A\) 倍乘 \(d^2\)。故不会要求 \(\varepsilon C_\varepsilon\) 小。

## 2　弱标记

现给有限个整数层 \(l\)，个数至多 \(C\sqrt B\)，给叠在两份上的标量 \(\eta_{i,l},q_l\)。设
\[
 \begin{gathered}
 A_l=(\eta_{1,l} W_1,\eta_{2,l}W_2),\quad
 \sqrt m\,\delta A_l=q_l\quad\text{弱等式},\\
 \operatorname{supp}(\eta_{i,l},q_l)\subset
       \{|\bar y_1+\bar y_2-l|\le K_0\},\\
 \sum_l|\eta_{1,l}|\le a_2(X_2),\quad
 \sum_l|\eta_{2,l}|\le a_1(X_1),\quad
 \sum_l |q_l|\le a_1(X_1)+a_2(X_2),\\
 \|a_i\|\le K_0,\qquad
 \|a_i\|_\infty\le K_0\,m^2(1+\beta)^2 .
 \end{gathered}\tag{TD81}
\]
最后一个上端只为指数小的截断损失，任意一致 \(e^{o(B)}\) 也可。层与标记可同时依赖两份全部场。给 \(b=b_1(X_1),\ b^\circ=b\,{\bf1}_{A(X_1)\ne A(X_2)}\)，有
\[
 \boxed{\quad
 \left|\sum_l\langle b,q_l\rangle\right|
 \le C_{K_0}\left[
 \sqrt{\mathcal D_m(b^\circ)\,[1+\mathcal G(W_1)+\mathcal G(W_2)]}
                   +\sqrt{p_{b_1}(1)}+M^{-1/2}+e^{-cB}\right].
 \quad}\tag{TD82}
\]
这里 \(\mathcal D_m(b^\circ)\) 用真实双份核，\(p_{b_1}\) 用单份辅助扩散。

**证明。** 先对两份作共同小时间 \(s\) 的乘积热流，用一形式热流于速度和标量热流于源，记为 \(A_l^s,q_l^s\)。交织保留弱等式。固定 TD73 所需的 \(\varepsilon\) 足够小，并预留四倍权后才取 \(s\)。以
\[
 w_l=\exp\{C_\varepsilon(\bar y_1+\bar y_2-l)^2+
                          \varepsilon\min_i d_i^2\}
\]
计，有
\[
 \sum_l E w_l^2\left[
 |q_l^s|^2+\sum_{j\le d'} |D^j A_l^s|^2+
                   |K_*a_\Sigma(A_l^s)|^2\right]
     \le C_{K_0}(1+\mathcal G(W_1)+\mathcal G(W_2)).
 \tag{TD83}
\]
例如第一侧空间项先将小权按 \(d_1^2\) 计，在第二份上用 TD75 第一行移去标量热流，它与第一侧的力及空间算子对易。此后固定第二份，以 \(l-\bar y_2\) 为中心，在第一份上用 TD75 第二行。输入中心偏差有界，对 \(l\) 的和留下 \(a_2^2\)，只读第二份。故一侧只用 \(E a_2^2\)，另一侧用 TD75 末行。导数项用第一行在两份依次做，混合槽可保持未动一侧的张量指标。源项用 \(|q_l|\) 的上端时，将 \(q_l\) 按 \(a_1:a_2\) 分成两份，分母为零处取零。含 \(a_i\) 的那份用 \(d_{3-i}^2\) 支付小权。这里恰需 TD63 的分摊，否则可能要在同一份上控制 \(a_i^2 e^{\varepsilon d_i^2}\)。

最后用光滑截断 \(\chi_l\) 取得 TD68 的支撑。在
\(Y_i\le A_0B/2,\ c_{0i}\ge3/4,\ |\bar y_1+\bar y_2-l|\le\alpha\sqrt B\)
时为一，正阶导数一致有界。可在各自的高作用截断内才用 \(c_{0i}\)。置
\[
 \tilde A_l=\chi_l A_l^s,\qquad
 \tilde q_l=\chi_l q_l^s-\sqrt m\,D\chi_l\cdot A_l^s .
 \tag{TD84}
\]
在层距过大的区域，TD83 多留一份权，故用 \(w_l\) 计的平方费用有 \(e^{-cB}\) 因子。另两类例外由 TD61 有指数小概率。在这些区域用 Cauchy，一项取 TD83，另一项不加权，取 ZR30、35 和 TD81 的 \(e^{o(B)}\) 逐场上端乘该概率。这里 \(m=e^{o(B)}\)，空间费用也至多 \(C L^2\)，整数层数按多项式计。这样既控制了 TD84 第二项的带权平方，又给出 \(\sum_l\|\tilde q_l-q_l^s\|_1\le C e^{-cB}\)。TD73 作用于截断后各层，在其支撑上 \(\bar y_i=y_i\)。接 TD12，并用 TD72 恢复 \(\langle b^\circ,\sum_l\tilde q_l\rangle\)。去掉截断后，\(\|\sum_l q_l^s\|\le C_{K_0}\)，把 \(b^\circ\) 换回 \(b\) 至多损失 \(C_{K_0}/\sqrt M\)。最后 \(\|\sum_l q_l\|\le C_{K_0}\)，移去热流损失至多 \(C_{K_0}\|(1-P_s)b_1\|\le C_{K_0}\sqrt{p_{b_1}(1)}\)。这就证明 TD82。
