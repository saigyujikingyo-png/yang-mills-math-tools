# 改号段同时要求低格动量和低辅助谱

2026-12-17，TD112–121。沿 [TD102–108](PORTION.md)。把局部费用再投影到原场标量 \(H\) 的低谱。这里不能直接在指数权下使用无权谱序。先在一形式低谱上取得一只与体积无关的加权范数上端。

## 1　任意低谱列的指数乘法

单份 \(R,d\) 用 [TD60](PAIR.md)，\(w=\exp(e d^2)\)。本节的 \(e>0\) 为足够小的常数。令 \(H_1\) 为原一形式算子。对任意带 Hilbert 指标的
\(u={\bf1}_{[0,1]}(H_1)u\)，有
\[
       E w (|u|^2+|D u|^2)\le C\|u\|^2 .
       \tag{TD112}
\]
固定有限格先算，令 \(J=E w|u|^2,\ N=E w |D u|^2\)。由 [TD77–78](MARK.md) 不带短时差的分部，
\[
 E w d^2|u|^2\le C(J+N),\qquad
 J\le C\|u\|^2+C e N .\tag{TD113}
\]
以 \(w u\) 测试 \(H_1 u\)。矩阵势有一致下端，交叉项由
\(|D\log w|\le C e |d|\) 及 TD113 控制。得
\[
 N\le C(J+ E w |H_1 u|^2),\qquad
 J\le C\|u\|^2+C e E w |H_1 u|^2 .
 \tag{TD114}
\]
关键是对整段低谱一起取上端。记
\(\Lambda=\sup_{u\ne0} E w|u|^2/\|u\|^2\)，只取该谱，空窗取零。固定格 \(w\) 有界，故 \(\Lambda<\infty\)。\(H_1 u\) 仍在同窗且无权范数不增，故
\[
                 \Lambda\le C+C e\Lambda\le C+\Lambda/2 .
 \tag{TD115}
\]
先得一致的 \(J\)，再回 TD114 得 \(N\)。这一论证不需要正 Ricci 或场谱的固定正隙。

## 2　投影后的局部上端

沿用 TD85 的 \(W\)。记 \(F=K_* a(W)\)，格与场投影分别为
\(\Pi_r={\bf1}_{0<\omega_\theta\le r}\)，
\(\Lambda_r={\bf1}_{[0,r]}(H)\)，各自按列作用，彼此交换。对 \(0<r\le1\) 有
\[
 E e^{e d^2}|F-\Pi_r\Lambda_r F|^2\le C/r .
 \tag{TD116}
\]
先在无权下，高格动量用 \(\|a(W)\|^2/r\)，高标量谱用 \(\|D F\|^2/r\)，均为 \(O(1/r)\)，见 [JC103](../physical-current174/EARLY.md)。带权的 \(D F\) 用 TD78 之后的 ZR40 加权版。对投影项，
\[
 D\Pi_r\Lambda_r F=\Pi_r {\bf1}_{[0,r]}(H_1)D F .
 \tag{TD117}
\]
交织可先在有限格标量本征基上作，常列导数为零。故投影后的导数带权平方范数由 TD112 支付至多 \(C\|D F\|^2\le C\)。对差值用 TD113 第二式即得 TD116。没有把乘法权同谱投影交换。

因此 TD102、103、108、111 可全部把 \(Z_r\) 改成
\[
       Z'_r(X)= e^{a_0 d(X)^2}
                      |(\Pi_r\Lambda_r K_*a(W))(X)|^2 .
       \tag{TD118}
\]
TD106 先拆投影和余项，余项用 \(b_*\le C u\) 及 TD116，投影项逐段保留。两投影都只在**给定符号的单份原律**上取。TD111 中的 \(C_1\mathcal L_m\) 也可同时用作两只截止。若希望分开截止 \(r_1,r_2\)，同证把 \(u^2/r\) 改为 \(u^2(r_1^{-1}+r_2^{-1})\)。

## 3　去掉散度读数时的精度

任意固定 \(p>1\)，取 \(a_0\) 够小，使 TD112 可用 \(e=p a_0\)。定义
\[
             C_r^0(I)=|I|\int_I |(\Pi_r\Lambda_r F)(X_v)|^2\,dv .
             \tag{TD119}
\]
令 \(\mathcal I\) 为 TD103 第一行的可行族，费用条件改成 \(C_r^0(I)\le H_0'\)。则
\[
 \boxed{\quad
 E_\gamma|\bigcup_{I\in\mathcal I} I|
 \le C_{a,K,p}\tau^{-1/2}
 \left[\mathcal L_m\left\{1+u^2/r+
         (H_0')^{1-1/p}[u^2(1+G_h)]^{1/p}\right\}
          +X^{-1}\right]^{1/4}.
 \quad}\tag{TD120}
\]
确实 TD106 的投影部分对权用 Hölder。无权的部分由 TD105 至多 \(C H_0'\)。另一项用 \(b_*\le C u\)，在 \(p a_0\) 的权下应用 TD113、117、112，至多 \(C u^2(1+\mathcal G(W))\)。对符号平均后仍成立。TD75 的小权可随 \(p\) 预先缩小，TD73 的常数及固定短时随之选定。

特别地，在 \(1+G_h\le C\mathcal L_m^{-b}\) 的任意固定幂次支上，若 \(\mathcal L_m\to0\)，给任意小 \(\delta>0\)，取固定 \(p>1\) 使 \(p\delta>b-1+\delta\)。TD120 在 \(u=1,\ r=\mathcal L_m^{1-\delta}\) 给
\[
 E_\gamma\left|\bigcup_{\substack{I:\ B_I\ge\tau,\ R_a(I)\le K\\
                           C_r^0(I)\le \mathcal L_m^{-1+\delta}}} I\right|
 \longrightarrow0,\qquad 0<\delta<1 .
 \tag{TD121}
\]
这时单份线连 \(d\) 也不必读。若亏损相对 \(G_h^{-1}\) 缓慢到超出一切上述幂次，仍保留 TD118。场谱窗和格动量窗均非物理热谱窗。
