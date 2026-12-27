# 有界费用下，逆纯度随热时间的必要下降量

用[主稿 (N1)–(N2)](README.md)的假设和记号。只在相容实表上变热时间，首根归零与共同四体积减法在逆纯度中完全相消。设 \(X_nJ_n=O(1)\) 且无严格初值。在任意固定正紧空间盒，令
\[
 H=X_S(1),\qquad X_S(T)=K_n(T;S)^2/K_n(2T;S),\qquad
 R(T)=H-X_S(T),\qquad a=a_n(S).
\]
则以下结论对所有充分晚的 \(n\)、全部上述空间和全部实数 \(T\ge2\) 一致，允许 \(T=T_n\)。
\[
\boxed{\quad R(T)\gtrsim \min\{H,T^2/\log^2(2T)\}.\quad}             \tag{N13}
\]
\[
 R(T)\asymp_K T^2\qquad (T a\le K,\ K<\infty\text{ 固定}).          \tag{N14}
\]
\[
 R(T)\gtrsim \min\{T^2,a^{-2}\}.                                   \tag{N15}
\]
因此给出一个只需 \(1,2,T,2T\) 四个普通热迹的判据。若有一列 \(R(T)=o(\min\{H,T^2/\log^2(2T)\})\)，则有严格初值。比如 \(H\to\infty\) 时取 \(T=\sqrt H\log(2H)\)，逆纯度必须至少损失一个固定比例。在更短的时间段，若仅知 \(R(T)=o(T^2)\)，也有
\[
      T a\to\infty,\qquad H a\gtrsim H/\sqrt{R(T)} .               \tag{N16}
\]
当 \(S_j\ge1\) 时左侧两处 \(a\) 均可换为 \(b_n\)，\(H\) 可比 \(X_n\)。例如 \(T=\log X_n\) 且 \(R=o(\log^2 X_n)\) 时，\(X_n b_n\) 必须比 \(X_n/\log X_n\) 增长得快。各判据均保留有界费用前提。

## 1　从小偏差的方差得到二次下降

用热概率 \(p_i\) 作期望，写 \(u_i=H p_i=1+d_i>0\)，均值一、最大值 \(1+\delta\)，设 \(G=u^{T-1}\)。则
\[
 \frac{R(T)}{H}=1-\frac{(\mathbb E G)^2}{\mathbb E(u G^2)}
                   \ \ge\ \frac{\operatorname{Var}G}{\mathbb E G^2}.
                                                                    \tag{N17}
\]
等式由热概率的幂和直接化简。不等式用 \(u,G^2\) 同向，即 \(\mathbb E(uG^2)\ge\mathbb E u\,\mathbb E G^2\)。另由 \(\log K_n\) 凸性，\(X_S(T)\) 非增，故 \(R(T)\) 非减。

由 (N1)、(N11)，有 \(H\mathbb E d^2\le C\)，且 \(|d|\le M\delta\) 内至少保留 \(c/H\) 的二阶矩。对 \(r=T-1\ge1\)，
\[
 d[(1+d)^r-1]\ge \frac{r d^2}{1+r|d|} .
\]
正侧用 Bernoulli 不等式，负侧用 \((1-|d|)^r\le e^{-r|d|}\le(1+r|d|)^{-1}\)。所以
\[
 \operatorname{Cov}(u,G)=\mathbb E[d(G-1)]
       \ge\frac{cr}{H(1+rM\delta)},\qquad
 \operatorname{Var}G\ge\frac{c' r^2}{H(1+rM\delta)^2}.
\]
当 \(T\delta\le K'\) 时，\(\mathbb E G^2\le e^{2K'}\)。代入 (N17) 得 \(R(T)\gtrsim_{K'} T^2\)。反向用 \(\mathbb E G\ge1\) 及 Taylor 公式，
\[
  0\le\mathbb E u^{2T-1}-1
        \le 2 T^2 e^{2K'}\mathbb E d^2 .
\]
确实整个 \(0\le u\le1+\delta\) 上该幂的二阶导数至多 \(4T^2 e^{2K'}\)，一次项在期望中消失。用 (N17) 等式得上端。由 \(\delta\asymp a\) 得 (N14)。在 \(T'=\min\{T,2+1/\delta\}\) 上 \(T'\delta\le1+2\sup\delta\)，用 (N14) 和单调性得 (N15)。若 \(R(T)=o(T^2)\)，任一 \(Ta\) 有界子列均与 (N14) 矛盾，再由 (N15) 得 (N16)。

## 2　较长时间由首根支付

本节使用的第二条独立下端为
\[
 \boxed{\qquad
 R(T)\gtrsim\min\left\{H,\left[
    \left(\frac{1+\delta}{1+\delta/2}\right)^{T-1}-1\right]^2\right\}.
 \qquad}                                                         \tag{N18}
\]
由 (N1)，\(H\delta^2\gtrsim1\)。故 \(p\{d\le\delta/2\}\ge c_0>0\)。例如令 \(V=\mathbb E d^2\)，对 \((d+2V/\delta)^2\) 作 Markov 估计得此概率至少 \(\delta^2/(\delta^2+4V)\)。在此集合 \(G\le L=(1+\delta/2)^{T-1}\)，首根处 \(G=B=(1+\delta)^{T-1}\)，其概率至少 \(1/H\)。两份独立抽样的平方差除以二给
\[
                 \operatorname{Var}G\ge c_0(B-L)^2/H .
\]
若 \(\mathbb E G\le2L\)，用 \(\mathbb E G^2\le\operatorname{Var}G+4L^2\) 代入 (N17) 得 (N18)。若 \(\mathbb E G>2L\)，则 \(\operatorname{Var}G\ge c_0(\mathbb E G)^2/4\)，所以 \(R(T)\gtrsim H\)。

因为 \(\delta\) 一致有界，\(\log[(1+\delta)/(1+\delta/2)]\ge c_3\delta\)。当 \(T\delta\ge(4/c_3)\log(2T)\)，(N18) 已足以给 (N13)。剩余情形 (N15) 给 \(R(T)\gtrsim T^2/\log^2(2T)\)。合并即证。

## 3　仅靠 (N1) 难以去掉对数

取整数 \(k\ge2\)，令 \(N=k^4\)，用一根原指数 \(1/k\)、\(k^2\) 根 \(-1/k\) 和其余 \(m=N-k^2-1\) 根 \(\gamma=(k-1/k)/m\)。原指数和为零，二阶和趋一，故 \(H=N+O(1)\)，\(\delta\sim 1/k\)。全部 \(|d_i|\le 2\delta\) 对大 \(k\) 成立，且 \(H\sum p_i d_i^2\to1\)。在 \(T=k\log k\) 有 \(v=e^{T\gamma}=1+O(\log k/k^2)\)。直接算出
\[
             X_S(T)=\frac{(m+2k/v)^2}{m+(k^2+1)/v^2}
                           = N-2k^2+O(k+\log k).
\]
故 \(R(T)\sim2k^2\asymp T^2/\log^2(2T)\)。这个单空间模型满足 (N1) 的量级与单空间有界费用，未给出四维换轴和带标记的真实谱，不能据此判断原物理表的最优常数或对数幂。
