# 扩大总倍率后的原场信息下端和非零信号

采用 [SIGNAL (358)](SIGNAL.md)，\(T\le\sqrt\beta\,\ell^{-6}\)，\(W=U_{N-r}\)，原场 \(U=U_N\)。本页给两个独立用途的结果。其一是
\[
 \frac{I([U];[W])}{n_r^4}\ge c\frac{\log^3 K}{K^2}.                \tag{365}
\]
其二是对 \(w=\lfloor c_0\sqrt K\rfloor\)，任意给定的角点有
\[
             \Pr\{|{\cal Y}(W)|\ge c\sqrt K\}\ge c'>0 .             \tag{366}
\]
\({\cal Y}\) 取 (362) 之前的实际树读数，\(\kappa=b_0\beta_{r-1}\)。下端对 \(r\) 一致。两项都在原条件切片上用确定方向微分，允许预测的原始幅度很大。这里未把 (343) 的全轨道上端推广至 (358)。

## 1　沿固定原方向的雅可比

先证 (365)。继续使用 [READOUT §3–4](READOUT.md) 的 \(S,h,w,q,M,H_j,j_i\) 及 (349)，此节的 \(w=\lfloor K^{17/48}\rfloor\)。所有确定方向的 (324)–(325) 只用 (333)、(336)、(339)，因而仍成立。原条件切片坚持使用 \(U=e^A\) 对数坐标。由 (358)，\(S=O(KT)=o(\sqrt\beta\,\ell^{-21/4})\)，且
\(\alpha S\log(2+S)=o(1)\)，所以 [SETUP (311)](SETUP.md) 的切片曲率和裕度概率不变。\(B\) 取足够大的固定常数使整份局部读取区位于原盒内。取定原代表后，所读各步噪声在当前代表按球限制的乘积律抽取。令
\[
       Z_l(A)= \frac{K\sqrt\beta}{m_w\sqrt\kappa}\,
                  E\big[{\cal Y}_l(W)\mid A,\text{球限制}\big],
        \qquad
       \widehat z_l(W)=\frac{K\sqrt\beta}{m_w\sqrt\kappa}
                                                        |{\cal Y}_l(W)|.
\]
期望中的向量始终在 [SIGNAL §1](SIGNAL.md) 无共同左乘的逐级代表计算。对各中心分别取上述期望即可，它们作为函数都用同一份 \(A\)。积分域和噪声分布不依 \(A\)，可对 (362) 取条件期望。

在原切片沿
\(A=A^\perp+\sum_j H_j y_j/\sqrt\beta\)
分解。令 \(T^0_{lj}=K\langle j_l,H_j\rangle\)。因
\(\langle b_w,{\cal A}_{r:1}H_j\rangle=m_w\langle j_l,H_j\rangle\)
对相应平移成立，按 (362) 和 \(\|H_j\|_2\le C h\)，有
\[
    \left\|\partial_{y_j} Z_l-T^0_{lj} I_g\right\|
          \le C\frac{K}{m_w}\,\delta_N h/T
          \le C K^{-1/16}\sqrt{K/\log K}\,\delta_N .              \tag{367}
\]
其中从 \(y_j\) 到源 \(X_0\) 的 \(\sqrt{\kappa/\beta}\) 已与前因子相消。\(\|H_j\|_2\) 由支撑半宽 \(h/8\) 及 (324) 的逐点上界得到。按 \(q=O(K^2\log^2 K)\) 乘 (367) 仍为 \(o(K^{-2})\)，故 [CAPACITY (327)–(330)](CAPACITY.md) 的雅可比、移动球心和条件密度证明全部适用。

给定可行原切片点，由 (363)、\(K/m_w=O(K^{-1/16})\) 及小球失败上界，在真历史中有
\[
  \Pr\!\left\{\max_l|\widehat z_l(W)-|Z_l(A)||>K^{-1/32}
                       \,\middle|\, U\right\}
         \le Ce^{-c\ell^2}+C q e^{-c K^{1/16}} .
\]
此处绝对值的内层是标量模，测得的 \(\widehat z_l\) 在不同当前代表下不变。结合 (330) 和 [CAPACITY §4](CAPACITY.md) 的给定墙独立对照即得 (365)，并有同一指数级可分事件。真实联合律中只用各盒的单独通过概率，无跨盒成功事件假定。

## 2　单个较大测试盒的参考模

现取 \(w=\lfloor c_0\sqrt K\rfloor\)，\(h=T\lceil D\sqrt K\rceil\)，\(D\) 足够大，只用原盒中央一个中心。仍按 (349) 取 \(H\)，\(j\) 为其对应试验的流。此时
\[
                K\langle j,H\rangle\ge c_D>0,\qquad
       \|H\|_2\le C h,\qquad  \|dH\|_2\le C .                      \tag{368}
\]
前式用 (325) 的同一非负 Fourier 权。取 \(D\) 使 \((w+3)T/h\) 小于固定充分小常数，故在 \(\Theta\) 上 \(\gamma^\uparrow\) 的模至少 \(1/2\)，其余各概率因子在同一低频盒有正下界，得到
\(c K T^2 h^{-2} e^{-C KT^2/h^2}\ge c_D\)。最后两个确定上端由 (324) 的支撑与差分。该中心可预先指定，墙盒取为围绕它的平移。

对整份当前代表中的噪声先限制在所需球内，逐个固定它们。因原切片上的局部最优标签不影响预测，它们在此不作为输入。令 \(u\) 是任意固定单位颜色，按
\(A=A^\perp+H u\,y/\sqrt\beta\)
分解，仅保留一个实参数。则由 (362)、(368)，在允许的整个开区间上
\[
   \frac{d}{dy}\langle u,{\cal Y}(W)\rangle
        \ge \sqrt{\kappa/\beta}
        \left[m_w\langle j,H\rangle-C \delta_N h/T\right]
                                             \ge c\sqrt K .         \tag{369}
\]
下端随 \(c_0,D\) 固定，因 \(m_w\asymp K^{3/2}\)。由 (311)、(368)，给定墙、切片及 \(A^\perp\) 后，负对数条件密度沿 \(y\) 的二阶导数至多常数。若该点有裕度，增减一仍在切片内。因此按 [CAPACITY §3](CAPACITY.md) 的整区间积分，条件密度在有裕度点至多 \(C\)。给定的球内噪声与 \(y\) 独立，保持此上端。

由 (369)，\(|{\cal Y}(W)|\le b\sqrt K\) 蕴含实投影落入长度 \(2b\sqrt K\) 的区间，其 \(y\) 原像长至多 \(C b\)。故在有裕度事件上该概率至多 \(C' b\)。恢复原条件域、原外边缘和中间各层及末层噪声，另付 \(Ce^{-c\ell^2}\)。取固定充分小的 \(b>0\)，即得 (366)。实际上对充分小 \(b\) 有
\(\Pr\{|{\cal Y}(W)|\le b\sqrt K\}\le C'b+Ce^{-c\ell^2}\)。
这里参考模的下界来自原条件密度，未用真空起步或把中间层假定为独立 Wilson 样本。
