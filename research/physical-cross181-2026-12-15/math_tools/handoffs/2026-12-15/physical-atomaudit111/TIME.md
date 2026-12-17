# 逆纯度的双侧谱窗和例外层

用[审计正文](README.md)的假设与记号。令 \(r=T-1,\ V=(1+d)^r,\ \mu=\mathbb E_p V\)，下文 \(R(T)=H-X_S(T)\) 简写为 \(R\)，\(d_\pm=\max(\pm d,0)\)。先给比 N17 更直接的双向比较。

## 1　时间不超过 \(\sqrt H\) 时的等价判据

有
\[
 \boxed{\quad
 R(T)\asymp \min\{H,\ H\,\mathbb E_p[(V-1)^2]\},
       \qquad 2\le T\le\sqrt H .
 \quad} \tag{A9}
\]
上端对所有 \(T\ge2\) 成立。事实上
\[
 \frac RH=1-\frac{\mu^2}{\mathbb E_p[(1+d)V^2]}
       \ge\frac{\operatorname{Var}_p V}{\mathbb E_p V^2}.
\]
等号来自普通热概率的幂和，不等号由 \(1+d,V^2\) 同向。分母至少一，而
\[
 \mathbb E_p[(1+d)V^2]-\mu^2
  =\operatorname{Var}_p V+\mathbb E_p[d(V-1)^2]+2\mathbb E_p[d(V-1)]
  \le(3+\delta)\mathbb E_p[(V-1)^2],
\]
这里用 \(r\ge1\) 时 \(|d|\le|V-1|\)。下端也有全时长的显式形式。记 \(P=\mathbb E_p[(V-1)^2],\ M=\mathbb E_p d^2\)，由[移动立方 §1](MOVING.md)中的积分不等式，
\[
 0\le\mu-1\le r\,\operatorname{Cov}_p(d,V)
     \le r\sqrt{M\operatorname{Var}_p V},\qquad
 P\le(1+r^2M)\operatorname{Var}_p V.
\]
因而 \(\mathbb E_p V^2\le2(1+P)\) 给
\[
 \frac{\min(1,P)}{4(1+r^2M)}\le\frac RH\le\min(1,(3+\delta)P)
                     \qquad (T\ge2).
\]
在 \(T\le\sqrt H\) 时 \(r^2 M=O(1)\)，即得 A9。此时若 \(R/H\to0\)，还有
\[
 (1+\delta)^{T-1}-1\ \lesssim\ \sqrt R .
\]
最后一式只保留首根，首根概率至少 \(1/H\)。例如 \(T\to\infty,\ T\le\sqrt H,\ R\le K T^2/\log^2(2T)\) 强制 \(T a\le\log T-\log\log T+O_K(1)\)，因为 \(\log(1+\delta)=a+O(H^{-1})\)。

对所有 \(T\ge2\)，还可分正负侧写出
\[
 \boxed{\quad
 H\mathbb E_p\min(1,T^2d_-^2)
   +H\min(T^2,H)\mathbb E_p d_+^2\ \lesssim\ R(T).
 \quad} \tag{A10}
\]
负侧在 \(R\le H/2\) 时用 \(\mu\ge1\) 和
\[
 1-V/\mu\ge1-V\ge r d_-/(1+r d_-)
       \qquad(d\le0).
\]
左边平方的期望至多 \(2R/H\)。若 \(R>H/2\) 直接用一。正侧在 \(2\le T\le\sqrt H\) 时用 A9 及 \(V-1\ge r d_+\) 于 \(d\ge0\) 上，若 \(R\gtrsim H\) 则直接用 N11。\(T>\sqrt H\) 时，对 \(H\ge4\) 用 \(R(T)\ge R(\sqrt H)\)，对 \(H<4\) 用 N13 的固定常数下端。只用负侧及 \(\mathbb E_p d_-=D/2\)，在 \(T d_-\le1\) 和其余部分各作一次 Cauchy，得
\[
 D\lesssim \sqrt{R/H}\,(T^{-1}+H^{-1/2}). \tag{A11}
\]
特别地，\(H\mathbb E_p d_+^2\) 有严格正下端就能得到 \(R(T)\gtrsim\min(H,T^2)\)。A9 也表明在 \(2\le T\le\sqrt H\) 上，\(R=o(T^2)\) 等价于
\[
 H\mathbb E_p[(V-1)^2\mathbf1_{d>0}]=o(T^2),\qquad
 H\mathbb E_p\min(1,T^2d_-^2)=o(T^2).
\]
因为 \(1-(1-d_-)^r\) 在负侧与 \(\min(1,Td_-)\) 可比。N11 只给总二阶矩的上端，尚不能排除这里两个小量同时成立。

## 2　N13–N18 的独立复核

N1 的截窗内 \(H\mathbb E_p d^2\) 有正下端。逐点
\[
 d(V-1)\ge r d^2/(1+r|d|).
\]
因此 N11 及 Cauchy 给 \(\operatorname{Var}_p V\gtrsim r^2/(H(1+rM\delta)^2)\)。在 \(T\delta=O(1)\) 时，\(\mathbb E_p V^2=O(1)\)，而上端由 \(|V-1|\le r e^{r\delta}|d|\) 和 A9 的全时上端得到。故 N14 成立。时间单调来自 \(\log K\) 凸性，取 \(T'=\min(T,2+1/\delta)\) 即得 N15。\(R=o(T^2)\) 时 \(Ta\to\infty\)，再由 N15 得 N16。

为检查所有长时间，在 \(d\le\delta/2\) 上 \(V\le L=(1+\delta/2)^r\)。此事件的概率至少 \(\delta^2/(\delta^2+4\mathbb E_p d^2)\gtrsim1\)，用一侧二阶矩不等式和 \(H\delta^2\gtrsim1\)。首根 \(V=B=(1+\delta)^r\) 的概率至少 \(1/H\)。故独立两抽样给 \(\operatorname{Var}V\gtrsim(B-L)^2/H\)。若 \(\mu\le2L\)，分母用 \(\operatorname{Var}V+4L^2\)，若 \(\mu>2L\)，该事件直接给 \(\operatorname{Var}V\gtrsim\mu^2\)，两种都给 N18。因为 \(\log(B/L)\gtrsim T\delta\)，在 \(T\delta\) 大于 \(\log(2T)\) 的充分大倍数时由 N18 得 N13，其余由 N15 得出。这个证明不把 A9 的时长限制带入 N13。

## 3　N30、N31 可放开时间上限

采用[扇形核查 §3–5](SECTOR.md) 中任一有效未来上端 \(B_n\)，包括局部的 N44 读法。若
\[
        T B_n\to\infty,\qquad R(T)=o(H),
 \quad\text{则}\quad B_n^2R(T)\to\infty . \tag{A12}
\]
反设 \(B_n^2R=O(1)\)，于是 \(R=o(T^2)\) 且 \(H\to\infty\)。A10 迫使 \(H\mathbb E_p d_+^2\to0\)。因 \(a\to0\)，在 \(\lambda_i>0\) 上 \(H p_i\to1\) 一致，根数为 \(O(H)\)，由 N11 的换元误差得 \(\sum_{\lambda_i>0}\lambda_i^2\to0\)。故 N38 在每个固定小 \(\epsilon>0\) 上可用。另一方面，将 \(\{|d|\le\epsilon B_n\}\) 按正侧、负侧且 \(T d_-\le1\)、负侧且 \(T d_->1\) 分开，A10 给
\[
 H\mathbb E_p[d^2\mathbf1_{|d|\le\epsilon B_n}]
     \le o(1)+C R/T^2+C\epsilon^2 B_n^2 R .
\]
先取上极限，再送 \(\epsilon\downarrow0\)，与 N38 冲突。原 N30 未要求 \(R=o(H)\)，但其反设和 \(T\le\sqrt H,\ TB_n\to\infty\) 已经蕴含该项。

若 \(B_n=O(a)\)，则对任意 \(T\to\infty\)，
\[
 R(T)=o(H)\quad\Longrightarrow\quad
 \frac{R(T)\log^2(2T)}{T^2}\to\infty . \tag{A13}
\]
否则沿反例列 N15 给 \(Ta\to\infty\)，N18 给 \(Ta=O(\log T)\)，与 A12 矛盾。因而 N31 和 N45 的结论也适用于 \(T=o(\sqrt H\log(2H))\) 的时间列。若结论在这种时间列失败，反例列自动满足 \(R(T)=o(H)\)，因为 \(T/\log(2T)=o(\sqrt H)\)。后一式可按 \(T\le\sqrt H\) 及 \(T>\sqrt H\) 分开核对。

## 4　折扣、密度和固定偏移

N39 的正项上确界有界并趋零，因 \(p_{n+j}^{(x)}\le b_{n+j}\to0\)，权重有界。N42 在 \(j=\lfloor\log_2(t/x)\rfloor\) 时直接由 \(t16^{-j}4^j\le4x^2/t\) 得出。原文取 \(\ell=\log_2(t/x)\ge4,\ M=2+2/\ell,\ r=2+1/(\ell-1)\) 时
\[
 1-r/M=(\ell-2)/(2(\ell-1)(\ell+1))\ge1/(4\ell).
\]
故 \(k(t)=1024x^2/(t\ell)\) 乘该余量大于 \(64x^2/(t\ell^2)\) 的费用，固定步数可如[扇形核查 §4](SECTOR.md) 取限。N40 中最大化 \(2^{-\gamma j}a_{n+j}(S)\) 给 \(j\le(\log_2 X_n)/(2\gamma)+O(1)\)，因为 \(a_n(S)\gtrsim X_n^{-1/2}\) 且全尾有上界。选 \(\gamma<2\) 充分接近 2，即得 N40，且在最大点 \(m\) 上 \(B_m/a_m(S)\) 受 \(\sup_{k\ge0}(1+k)^3 2^{-(2-\gamma)k}\) 控制。用 A13 可将 N41 的时间条件放宽至 \(T_m\to\infty,\ T_m=o(\sqrt{H_m}\log(2H_m))\)。

原 N43 也有下述放宽。保持区间与时间条件 \(l_j,N_j,\min T_m\to\infty,\ T_{m+1}\ge T_m/r,\ 1\le r<4\)。任取 \(\epsilon_j\downarrow0,\ K<\infty\)，有
\[
 \frac1{N_j}\#\{m\in I_j:\ 
 R_m(T_m)\le \min(\epsilon_j H_m,K T_m^2/\log^2(2T_m))\}\to0. \tag{A14}
\]
原稿 \(T_m\le\sqrt{H_m}\) 时集合里的 \(R_m/H_m\le K/\log^2(2\min T_m)\)，故是特例。若 \(H_m\to\infty\)，则例如 \(T_m=\sqrt{H_m}\log^\beta(2H_m)\)、任意固定 \(0\le\beta<1\)，均可使用例外层上端 \(K T_m^2/\log^2(2T_m)\)，无须另查 \(\epsilon_j H_m\)。此时 \(H_{m+1}/H_m\to1\)，因 \(H_m=h_m+O(1)\) 且 \(h_m\) 的层增量有界。

证明 A14。若所计层有正比例，记这些层为 1，区间外填 0，取区间中均匀中心的有限字分布的共同子列极限。移动一步只改变两个端点，故极限律平稳，原点有正概率是 1。最后一个 1 落在某个指定位置的概率为零，因所有这种事件互斥且等概率，首个 1 同理。记 \(g_d\) 为原点是 1 且下一次 1 在 \(d\) 的概率，按相邻两个 1 构成的左闭右开区间覆盖原点的事件，\(\sum_d d g_d\le1\)。对任意 \(\zeta>0\)，从 \(i\ge L\) 的位置 1 开始长至少 \(\zeta i\) 的间隔，出现任一次的概率至多
\(\sum_{d\ge\zeta L}(1+d/\zeta)g_d\to0\)。取可数个 \(\zeta\downarrow0\)，得到一条原点为 1、过去有任意远的 1、未来上个 1 的位置 \(i(k)\) 满足 \(k-i(k)=o(k)\) 的序列。去掉零概率的有限字后，其每个有限中心字都可在原区间内部实现。对角取中心 \(m\)，恢复每个固定偏移的标记。这里给 N46–N47 的是一次存在性证明，不需任何遍历假设。

标 1 的每个位置都满足 N48，因为其 \(R/T^2\to0\) 及 \(R/H\to0\)，可用 N15 与 N18。更强地，[A4](MOVING.md) 给
\[
 c_K\,\frac{\log(2T_m)}{T_m}
     \le p_m^{(x)}\le a_m(S)/V_S
     \le C_K\,\frac{\log(2T_m)}{T_m}. \tag{A15}
\]
对任意固定 \(d\) 选足够早的标 1 处 \(i<d\)，使 \(2^{d-i}\ge x\)，压强单调给 \(b_{m+d}\le16^{d-i}a_{m+i}(S)/V_S\to0\)。对每个固定 \(k\ge0\)，[P3](../../2026-12-12/physical-thermal85/PRESSURE.md) 实际给 \(p^{(x)}_{m+k}\le4^{k-i(k)}p^{(x)}_{m+i(k)}\)。又 \(T_{m+i(k)}\ge T_m/r^{i(k)}\)，\(\log(2T)/T\) 在 \(T\ge2\) 非增，故
\[
 \limsup_m p^{(x)}_{m+k}/(a_m(S)/V_S)
       \le C'_K\,4^{k-i(k)}r^{i(k)}
       \le C_\omega\gamma^k
\]
对任意 \(r<\gamma<4\) 成立，后一常数吸收有限初段。原稿的 \(16^{k-i(k)}\) 也足够。以上每步都只在固定偏移取上极限。取 \(B_m=C_*a_m(S)/V_S\)，其中 \(C_*\) 吸收 \(\sup_{k\ge0}(1+k)^3(\gamma/4)^k\) 和原常数，故每个固定 \(t\) 及每次固定步数的 N42、N36 成立。A13 与中心标 1 矛盾，A14 得证。

**N49–N50 的可用版本。** [审计正文 §1](README.md) 说明原两项热读数在反设下不相容。若第二项只改为在所计层的每条无界子列上 \(\sum_{\lambda_i>0}\lambda_i^2\to0\)，仍保留 \(H_m\to\infty,\ D_m=O(H_m^{-\alpha})\)，则可作独立的密度推导。标 1 处 \(X_m b_m\le K X_m^\alpha\) 和 N2 迫使 \(a_m(S)\asymp H_m^{\alpha-1}\)。同样取中心。每个固定 \(i\) 有 \(H_{m+i}/H_m\to1\)，故上段的 \(r^{i(k)}\) 可换成一。局部折扣成立，N29 给 \(H_m a_m(S)D_m\to\infty\)，与上端 \(O(1)\) 冲突。此版不要求 \(X_S(\sqrt H)/H\to1\)。

## 5　以更短热时间替代 N49 的第二读数

仍取 \(H_m\to\infty,\ D_m=O(H_m^{-\alpha}),\ 1/2<\alpha<1\)。任取 \(\ell_m\to\infty,\ \ell_m=o(\log H_m)\)，令 \(L_m=H_m^{1-\alpha},\ T_m=L_m\ell_m\)。则对任意固定 \(K<\infty\) 和任意 \(\epsilon_j\downarrow0\)，
\[
 \boxed{\quad
 \frac{1}{N_j}\#\{m\in I_j:\ X_m b_m\le K X_m^\alpha,\quad
   R_m(T_m)\le T_m^2\exp(\epsilon_j\ell_m)\}\to0 .
 \quad} \tag{A16}
\]
本式没有相邻时间的倍率限制。若 \(R_m(T_m)=O(T_m^2)\)，可得原 N50 的密度结论。例如可选 \(\ell_m=\log\log(3+H_m)\)，此时时间比 \(\sqrt H\) 短一个正幂再乘双对数。若只沿候选层核实 \(D_m\) 的上界，以下证明也够用。

确实，沿任一所计层序列省略下标，\(T^2 e^{\epsilon_j\ell}=o(H)\)，A9 给 \(H\mathbb E_p[(V-1)^2]\lesssim T^2 e^{\epsilon_j\ell}\)。对固定 \(\eta>0\)，先看 \(0<d<\eta/L\)。在这部分
\[
 H\mathbb E_p[d^2\mathbf1_{0<d<\eta/L}]\le\eta HD/L\lesssim\eta.
\]
在 \(d\ge\eta/L\) 上 \(Td\ge\eta\ell\to\infty\)，因 \(\delta\) 有统一上端，存在固定 \(c>0\) 使 \(V\ge e^{cTd}\)。故
\[
 d^2\le C T^{-2}e^{-c\eta\ell}(V-1)^2
\]
于所有充分晚的层成立。乘 \(H\) 取期望，费用为 \(O(\exp[-(c\eta-\epsilon_j)\ell])\to0\)。再送 \(\eta\downarrow0\)，得到 \(H\mathbb E_p d_+^2\to0\)。由所计层的 \(a_m(S)\to0\) 恢复正原指数平方和消失，遂可用 §4 最后一段的密度证明。

**单空间反向对照。** 取 \(N=k^4,\ m=N-k^2-1\)，时间一的未归一热权各为一份 \(1+1/k\)、\(k^2\) 份 \(1-1/k\) 和 \(m\) 份 \(1+(k-1/k)/m\)。总和 \(N\)，\(H=N-1+o(1)\)，\(D\sim2/k^3\)，\(\delta\sim1/k\)。正原指数平方和为 \(O(k^{-2})\)，但 \(X_S(\sqrt H)\to1\)，因为首根热权增长为 \(\exp(k+O(1))\)，其余项总和只有 \(O(N)\)。在 \(T=H^{1/4}\log\log(3+H)\) 上，\(R(T)=O(k^2)=O(T^2)\)。最后一式由 A9 上端直接核对。负根的 \(H\mathbb E_p[(V-1)^2]\) 至多 \(O(k^2)\)，首根至多 \(O(\log^2 H)\)，其余至多 \(O((\log\log H)^2)\)。因此 A16 需要的较短热时间条件和单形状矩界可以共存。此例缺少四轴换基与物理来源，不是相容 Wilson 实表。
