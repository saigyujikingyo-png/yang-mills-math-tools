# 逐真空原像的凸信息函数

沿 [TOWER](TOWER.md)、[SCREEN](SCREEN.md) 记号。设 \(s>0\)。在同一层 \(k\) 的两条全空间有限时间带之间，取实际起点间的最小时间间距，减去 \(2\epsilon_k\)，称为所留空距。定义
\[
 i_\lambda(s)=
   \sup_{k,A,B:\ \mathrm{所留空距}>s} I_*^\lambda(A:B),\qquad
 d_\lambda(s)=i_\lambda(s)-i_\lambda(s+1).                         \tag{B11}
\]
带宽有限但没有共同上限。允许以连续时间参数 \(s\) 选格带，不对场作格外插值。由 [T40](../../2026-12-12/physical-tail85/PHASES.md) 和 [COOL (8)–(9)](../../2026-12-12/physical-cooling85/COOL.md)，\(i_\lambda\) 非增、右连续、\(0\le i_\lambda(s)\le e_P(2s)\)。右连续因为每个候选要求严格大于。热迹上端在正紧时间有界，\(s\ge1\) 时至多 \(C/s\)。

## 1　薄带收敛与凸性

令 \(u^\lambda_m(t)=I_*^\lambda(W_m(0):W_m(t))\)，用 [B10](SCREEN.md) 的带。任意第 \(m\) 层格步对齐的 \(t_m\to t>0\)，有
\[
 i_\lambda(t)\ \le\ \liminf_m u^\lambda_m(t_m)
        \le\limsup_m u^\lambda_m(t_m)\ \le\ i_\lambda(t-).         \tag{B12}
\]
上界由空距趋于 \(t\)。下界先固定 (B11) 的候选 \(k,A,B\)。两带由 \(m\ge k\) 层上的两条全空间输入带通过分开的局部核与独立随机数生成。物理信息率的数据处理可先对有限空间盒作，给两侧加有限读取余量，再令盒宽增大。其输入空隙能在充分大的 \(m\) 上放入相隔 \(t_m\) 的两条 \(W_m\)，尚有严格正的余量，位置可取 \(m\) 层格点。把两输入带各按 (B10) 换到中间相应的 \(W_m\)，两次的误差趋零。带和间距先固定，因此 \(H\) 的限制自动满足。取候选上确界即得。

令四个同形薄带 \(A,C,B,D\) 依次在 \(0,h,s+h,s+2h\)，其中 \(s,h>0\) 固定，按本层格点作相同步长的取整。按条件信息链
\[
 \begin{split}
 I_*(C:B)-I_*(A:B)
        &= I_*(C:B\mid A)-I_*(A:B\mid C),\\
 I_*(C:D)-I_*(A:D)
        &= I_*(C:D\mid A)-I_*(A:D\mid C).
 \end{split}
\]
相减至少为 \(-I_*(A,C:D\mid B)-I_*(A:B\mid C)\)，由 (B10) 趋零。用 (B12) 先在 \(s,s+h,s+2h\) 均是连续点时得到中点凸性。单调函数至多有可数个跳点，给 \(s\) 加趋零的正偏移避开它们，再用右连续。局部有界的中点凸函数连续且凸，故 (B12) 三个端点相等。特别
\[
 \boxed{\quad
     0\le d_\lambda(s)\le C/s^2\quad(s\ge2),\qquad
     d_\lambda(s)\ \text{非增}.
       \quad}                                                      \tag{B13}
\]
常数只取 [T40](../../2026-12-12/physical-tail85/PHASES.md) 及热压，用 \((s/2)d_\lambda(s)\le i_\lambda(s/2)\)。单有 (B13) 没有给正指数。

## 2　换带后保留整数差分的量

\(r_m=\lceil K b_m^{550}\rceil/d_m\) 的 \(K\) 取得足够大，使从 \(j\) 到 \(j-1\) 的扩带半宽增量加 \(r_j\) 不超过 \(r_{j-1}\)。这是 \(d_j/d_{j-1}\ge3,\ b_j/b_{j-1}\to1\) 的直接结果。取 \(t\ge1/2\) 对齐 \(m\) 层，任意 \(j>m\) 也对齐。逐层用 (B8)，最后 \(j\to\infty\) 用 (B12)，得
\[
                   i_\lambda(t)\le u^\lambda_m(t)+E_m,\qquad
            E_m=C e^{-c b_m^2}.                                   \tag{B14}
\]
误差可求和因为 \(b_j-b_m\ge c_G(j-m)\log3\)。这里 (B8) 只用于宽度 \(<1\) 的薄带，不为 (B11) 中任意宽的候选付统一换带费。

取 \(s\ge3\) 为整数，置
\[
  W=W_m(-r_m-\epsilon_m),\quad Y_s=W_m(s+r_m+\epsilon_m),\quad
  \eta_m=2(r_m+\epsilon_m).
\]
由 (B11) 的连续性及 (B14)，有
\[
 i_\lambda(s+\eta_m)-E_m
       \le b^\lambda_m(s):= I_*^\lambda(W:Y_s)
       \le I_*^\lambda(W:Y_s,Y_{s+1})\le i_\lambda(s).              \tag{B15}
\]
对最后一项，填满两条远带之间的空隙，保留给定空距即可。由三带信息差，及 [T10–T11](../../2026-12-12/physical-tail85/LOCAL.md) 的逐列展开，对每个空间字典序
\[
 \begin{split}
 D^\lambda_m(s)
   &=d_m^3 I_{\lambda_m}(W_0:\mathcal Y_s\mid
                                  \mathcal W_-\vee\mathcal Y_{s+1}),\\
 (1-\eta_m)d_\lambda(s+1)-E_m
   &\le D^\lambda_m(s)\le (1+\eta_m)d_\lambda(s)+E_m .
 \end{split}                                                       \tag{B16}
\]
下端还可用 \(d_\lambda(s)-\eta_m d_\lambda(s-1)-E_m\)。和第 85 轮取
\(m(s)\) 为首次满足 \(b_m\ge\sqrt{s}\log(2+s)\) 的充分大层，即得
\[
   D^\lambda_{m(s)}(s)\le C/s^2,\qquad
   \limsup_s\frac{-\log D^\lambda_{m(s)}(s)}{2s}
       =\limsup_s\frac{-\log d_\lambda(s)}{2s}.                    \tag{B17}
\]
上下极限可同时改用下极限。证明时先截断指数到任意给定正数，再用移位一位和超指数误差不改变该值。

## 3　连续性、平均与截断

固定 \(m\) 和带宽，\(\lambda\mapsto I_*^\lambda(A:B)\) 连续。确切地说，[TILTS §3](../../2026-12-12/physical-tail85/TILTS.md) 的 (T16) 改律版和 [T40](../../2026-12-12/physical-tail85/PHASES.md) 给出对所有 \(\lambda_m\) 共同的有限盒熵近似。按 [T12](../../2026-12-12/physical-tail85/LOCAL.md) 取上层及空距 \(\lfloor\sqrt L\rfloor\)，边长 \(L\) 物理单位时每体积误差 \(O_{m,w}(L^{-1/2+o(1)})\)。有限盒熵由 [TOWER §1](TOWER.md) 连续。用 (B14) 及 \(u_m^\lambda(t)\le i_\lambda(t-\eta_m)\)，在任意正紧时间上可将 \(1/2\) 的起点改成该区间下端的一半，取足够大 \(m\)。凸性和共同的热迹上端给同一局部 Lipschitz 常数。故 \(i_\lambda(s),d_\lambda(s)\) 对 \(\lambda\) 连续。

空间熵率对分量混合仿射。有限混合的误差至多是混合指标熵除以盒体积。一般混合先给一个有限分区，再逐渐细化这个分区。每个有限分区内的平均律在有限窗上保留密度界。可用有限盒熵的上界取下确界，再按有界收敛得到混合熵率的上界，反向由熵凹性。具体地，对分区 \(P_n\) 的各胞条件混合律 \(\rho_n\)，其熵率的平均等于原混合熵率。对固定物理整数盒 \(B\)，这一平均至多 \(E h_{\rho_n}(W_B)/|B|_{\rm phys}\)。令 \(P_n\) 区分所有分量，取 \(n\to\infty\) 再放大 \(B\)。上述有限窗密度界及条件鞅收敛保证熵积分收敛。条件互信息用有限个熵率之差。

在 \(\mu\) 上由[第 85 轮 (T24)](../../2026-12-12/physical-tail85/ORIGINAL.md) 有 \(\lim_m b_m^\mu(s)=i(s)\)，其中 \(i(s)\) 是完整原片的互信息每物理三体积的两重极限。新选的半宽和读锥常数只需足够大，(T22) 的证明不变。用 (B15) 得
\[
          \int i_\lambda(s)\,d\alpha=i(s),\qquad
          \int d_\lambda(s)\,d\alpha=d(s).                        \tag{B18}
\]
特别，这给条件相权下的识别留下了**总量相等**，见 [WEIGHT](WEIGHT.md)。

(B16) 的两个单列条件熵均可截在物理空间半宽 \(L=\lceil e^{A s}\rceil\) 的有限窗，按[第 85 轮 (T27)–(T28)](../../2026-12-12/physical-tail85/WINDOWS.md) 及同一 (T16) 改律版，误差至多 \(L^{-1/2}e^{o(s)}\)，对 \(\lambda\) 一致。若取 \(L=\lceil e^{s\log(2+s)}\rceil\) 则误差超指数。更短的带钉边证书也可逐 \(\lambda\) 使用 (B9)、(B15) 代替对应上端。这里仍保留真实 \(\lambda_m\) 的分布，并未给任意局域测度套入原片下界。
