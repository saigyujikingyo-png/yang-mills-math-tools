# 第 112 轮　三向无限压强与单层热秩的移动立方检验

沿用[第 107 轮 (3)–(6)](../../2026-12-14/physical-mark107/README.md)和[原接口](../../2026-12-14/physical-roofaudit100/BRIDGE.md)的同一张 Wilson 实表、全部 Gauss 谱、整数重数、平移标记和共同四体积减法。假设 \(X_nJ_n=O(1)\) 且无严格初值。先在原历史逐个固定物理前缀、形状和精度，加细、扩盒，随后只在形成的表上取移动时间和长度。所有结论均以这些纸面输入为条件。

以 \(u_n=2^n u_0\) 作单位，记
\[
 \mathcal P_n(\ell)=u_n^4 P(u_n\ell),\quad
 p_n^{(x)}=\mathcal P_n(\infty,\infty,\infty,x),\quad
 p_n=p_n^{(1)},\quad q_n=\mathcal P_n(\infty,\infty,1,1),\quad
 b_n=\mathcal P_n(\infty,1,1,1).
\]
在固定正紧空间盒中允许 \(S=S_n\) 移动，\(a=a_n(S)=V_S\mathcal P_n(\infty,S)\)，\(\lambda_i=a-w_i,\ w_1=0\)，
\(Z_n(t;S)=\sum_i e^{t\lambda_i}\)，\(K_n(t;S)=e^{-ta}Z_n(t;S)\)。
\(h_n,X_n,J_n\) 仍在 \((4,8,32)\) 上按第 107 轮读取。另记
\[
 H=X_S(1),\qquad X_S(t)=K_n(t;S)^2/K_n(2t;S),\qquad
 R(T)=H-X_S(T).
\]

## 1　压强检验

任取固定 \(x>0\)。沿任意 \(n\to\infty,\ T=T_n\ge2\) 的列，若
\[
                 R(T)=o(\min\{T^2,H\}),
\]
可将时间降至 \(T_0=\min(T,\sqrt H)\)，写 \(R_0=R(T_0)\)。令
\[
 \pi_i=e^{-w_i}/K_n(1;S),\qquad d_i=H\pi_i-1,\qquad
 U=H\sum_i\pi_i(d_i)_-\min(1,T_0(d_i)_-).
\]
则 \(U\to\infty,\ U\le C\sqrt{R_0}\)，且
\[
 \boxed{\quad
 \lim_{k\to\infty}\liminf_n
          \sqrt U\sum_{j=0}^{k}2^{-j}\sqrt{p_{n+j}^{(x)}}
                      =+\infty .
 \quad}                                                        \tag{B1}
\]
因此只用普通热迹时可将 \(\sqrt U\) 换为 \(R(T)^{1/4}\)。同一个 \(x\) 在每层按该层的单位读取。此普通热迹版有等价的有限前缀表述。令
\(Q_{n,k}(x)=(\sum_{j=0}^k2^{-j}\sqrt{p_{n+j}^{(x)}})^2\)，则对任意固定 \(0<A<\infty\)，存在有限 \(k\)、\(c>0\)，使充分晚的所有层、空间和时间都有
\[
 \boxed{\qquad R(T)\ge
      \min\{cH,\ cT^2,\ A/Q_{n,k}(x)^2\} .\qquad}                 \tag{B2}
\]
零分母按无穷取。若 B2 失败，取 \(k\to\infty,\ c\downarrow0\) 的反例列，B1 对每个固定前缀均受同一上端，矛盾。反向在小下降列上可令 \(A\) 任意大，得到 B1 的普通热迹版。B2 可把 \(Q_{n,k}\) 换为全和。

例如，同一列若对每个固定 \(j\ge0\) 有
\[
       \limsup_n \frac{p_{n+j}^{(x)}}{p_n^{(x)}}\le C\gamma^j,
                           \qquad 0<\gamma<4 ,
\]
在这列 \(R=o(\min(H,T^2))\) 就强制
\[
               U p_n^{(x)}\to\infty,\qquad
               R(T)(p_n^{(x)})^2\to\infty .                       \tag{B3}
\]
分母最终为正，见[第 111 轮 A4](../physical-atomaudit111/MOVING.md)。这些条件只涉及未来固定层移，且不用 \(b_n\to0\)、\(b_{n-d}\to0\) 或 \(a=O(p_n^{(x)})\)。对比 [A4–A5](../physical-atomaudit111/MOVING.md) 的常数下端和 [A17](../physical-atomaudit111/SECTOR.md) 中须覆盖起点 \(a/V_S\) 的尺度，本轮直接在按 **\(U\)** 选取的移动立方上取极限。即使 \(aU\) 发散，这个窗口仍可用。

**连续区间。** [相邻层 B19–B21](WINDOWS.md) 取 \(T_m=\sqrt{H_m}\)。任给 \(\epsilon>0,\ K<\infty\)，存在 \(\delta>0\)，使整段 \([l,l+N)\) 若各层同时有 \(R_m\le\delta H_m,\ R_m(p_m^{(x)})^2\le K\)，必有 \(N\le(1/2+\epsilon)\log_2\log(2H_l)+O(1)\)。第二条件还可放宽为 \(U_m p_m^{(x)}\le K\)。

**限制。** B1 允许每个固定 \(x\) 都有 \(U p_n^{(x)}\to\infty\)。若 \(U p_n^{(x)}\) 有界，也还允许未来的 \(4^{-j}U p_{n+j}^{(x)}\) 留有不可和的平方根尾。未取得无附加条件的 \(R\gtrsim\min(H,T^2)\)，未排除 \(\sqrt H p_n^{(x)}\to\infty\)。本页和分稿没有检验原运行中的费用假设。

## 2　从小下降得到所有固定倍时长上的线性上端

[第 111 轮 N13](../physical-noatom111/TIME.md) 和单调性给 \(T_0,H\to\infty,\ R_0=o(T_0^2)\)。本节暂写 \(T=T_0,\ R=R_0\)。用 [A9–A10](../physical-atomaudit111/TIME.md) 和 [N1、N11](../physical-noatom111/README.md) 有
\[
 H\mathbb E_\pi d^2=O(1),\quad H\mathbb E_\pi d_+^2=o(1),\quad
 H\mathbb E_\pi\!\left[((1+d)^{T-1}-1)^2\right]\le C R,\quad
 H\mathbb E_\pi\min(1,T^2d_-^2)\le C R .
\]
故 Cauchy 给 \(U\lesssim\sqrt R\)。由 [N16–N18](../physical-noatom111/TIME.md)，
\(Ta\to\infty,\ a\lesssim\log(2T)/T\)。N1 给 \(|d|\le C a\) 的负侧二阶矩乘 \(H\) 至少为正常数，在此窗 \(\min(1,Td_-)\ge c d_-/a\)，从而
\[
        T/\log(2T)\lesssim a^{-1}\lesssim U
             \lesssim \sqrt R=o(T).                               \tag{B4}
\]

固定 \(s>0\)，取 \(z=sU,\ r=z-1,\ N=T-1\)，最终 \(1\le r\le N\)。令 \(u=1+d\)。在 \(d\le0\) 上
\[
 0\le u^r-1-rd\le r d_-(1-u^r)
                       \le r d_-\min(1,Td_-).
\]
在 \(d>0\) 上用 \(u^r-1\le(r/N)(u^N-1)\) 及 \(N d\le u^N-1\)，得
\[
 0\le u^r-1-rd\le r d(u^r-1)\le(r/N)^2 (u^N-1)^2 .
\]
中间两处余项上端均可由从一积分幂函数的导数得到。利用 \(\mathbb E_\pi d=0\)，
\[
 H(\mathbb E_\pi u^r-1)\le rU+O((r/N)^2R).
\]
另由同一余项式和 \(1-u^r\le r d_-\)，负侧也至多付 \(C r^2\)。用
\(Z_n(z;S)=H\mathbb E_\pi u^r[Z_n(1;S)/H]^z\)、
\(Z_n(1;S)=h_n+O(1)=H+O(1)\) 以及 \(U=o(\sqrt H)\)，得到
\[
 \boxed{\quad \limsup_n
 \frac{Z_n(sU;S)-h_n}{U^2}\le C\min(s^2,s)
                       \quad(s>0).\quad}                          \tag{B5}
\]
这里 \(C\) 不随固定 \(s\) 改变，层号门槛可依赖 \(s\)。由同一空间的凸性，\(s_n\to s>0\) 也可用此上端。

## 3　更一般的原迹版本

[移动立方](MOVING.md)和[支撑与压强](SUPPORT.md)只需沿所选列有 \(U\to\infty\) 和 B5，即可推出 B1。实际只须 B5 右端为 \(Cs\)。确实在时间一作 [N4](../physical-noatom111/README.md) 的非负余项展开。用 \(s=1\) 的上端，正根余项中保留首根，得到 \(e^{Ua}\lesssim U^2+1+Ua\)，故
\[
                           a=O(\log U/U).                          \tag{B6}
\]
对 \(0<s<1\) 用同一展开。正根余项除以 \((sU-1)^2\) 后不超过时间 \(U\) 处的相应值，负根余项除以该平方后用时间一的二阶热和上端。于是 B5 的 \(Cs^2\) 也成立。

因此还有仅测一次长原迹的读法。设 \(T\to\infty\)，若
\[
 U=1+\frac{[Z_n(T;S)-h_n]_+}{T}=o(T),
\]
则 \(U\to\infty\) 且同样有 B1。由 N4 首根先得 \(a\to0\)。由 [N10](../physical-noatom111/README.md) 的原指数窗和 \(f(-v)\gtrsim(1+v)^{-1}\) 于 \(v\ge0\)，
\[
 \frac{Z_n(T;S)-h_n}{T}\ge c\, T/(1+Ta)-C\longrightarrow\infty .
\]
再从时间一和 \(T\) 的原迹凸插值到 \(sU\)，得到 B5 的 \(Cs\) 版本。此检验使用共同四体积减法后的原迹，不能拿去首根的 \(K_n(T;S)\) 直接代替。

## 4　复算

从项目根运行

~~~sh
python3 -B math_tools/handoffs/2026-12-15/physical-pdouble112/check.py
~~~

脚本只用标准库，核对两侧幂余项、换层、移动立方与二阶差的系数、支撑递推和压强级数。它不验证 Wilson 原历史、无严格初值反设、弱收敛或复分析引理。
