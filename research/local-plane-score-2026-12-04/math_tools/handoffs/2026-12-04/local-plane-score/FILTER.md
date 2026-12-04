# 第 47 轮的时间滤子与原弱源的归一误差

主控给出 \(n=123\)、\(r(x)=(1-x)U_{n-1}(1-2x)/n\)、\(v=1-r^2\) 和 \(F_k(x)=\Phi_k(v(x))\)，其中 \(\Phi_k(s)=\Pr\{\operatorname{Bin}(2k-1,s)\ge k\}\)。独立改动每个时间矩时，该行的系数绝对和大于 \(6000^k\)。若所有近似都由**同一正自伴转移**给出，则误差可按 \(k\) 线性计；若保持原 \(f_\star\) 的第一段真实缓冲，其三项时间组合的逼近常数还可以与格步数无关。[第 47 轮原滤子、支持和原依赖](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/bc4eca8a41cca57acf4e9f939fb79034199f2051/research/mirror-response-2026-12-04/math_tools/handoffs/2026-12-04/mirror-response/PROOF.md)

## 同一转移上的非对易扰动

令 \(P,Q\) 是同一 Hilbert 空间上的正自伴收缩。记 \(D_k=(2k-1)\binom{2k-2}{k-1}/4^{k-1}\)。逐项有
\[
 \|\Phi_k(V)-\Phi_k(W)\|\le D_k^2\|V-W\|,\qquad D_k^2\le 2k-1,
\]
\[
 \boxed{\ \|F_k(P)-F_k(Q)\|\le
   \frac{2(2n^2+1)}3 D_k^2\,\|P-Q\|.\ }                                      \tag{1}
\]
这个估计允许 \(P,Q\) 不对易。

第一步，若 \(X,Y\) 是自伴收缩，第一类 Chebyshev 递推的差为
\[
 T_j(X)-T_j(Y)=U_{j-1}(X)(X-Y)+
  2\sum_{i=1}^{j-1}U_{j-i-1}(X)(X-Y)T_i(Y).
\]
右侧范数至多 \(j^2\|X-Y\|\)。第二步，令 \(x=\cos\theta\)，有
\(\frac{d}{d\theta}\Phi_k((1+\cos\theta)/2)=-(D_k/2)\sin^{2k-1}\theta\)。
展开正弦奇次幂再积分，得 \(\Phi_k((1+x)/2)=1/2+\sum_{j=0}^{k-1}a_jT_{2j+1}(x)\)，其中
\[
 a_j=\frac{(-1)^jD_k}{2\cdot 4^{k-1}(2j+1)}
             {2k-1\choose k-1-j}.
\]
用 \((N-2s){N\choose s}=N[{N-1\choose s}-{N-1\choose s-1}]\) 求和，得到 \(\sum_j|a_j|(2j+1)^2=D_k^2/2\)。把自变量换成 \(2V-I,2W-I\) 便得到第一个界。中央二项式乘积满足 \(\big[\binom{2s}{s}/4^s\big]^2\le1/(2s+1)\)，逐个因子可由 \((2i-1)(2i+1)\le(2i)^2\) 核对。

最后 \(U_{n-1}(x)/n\) 是 \(T_{|n-1-2j|}(x)\)、\(0\le j<n\) 的平均，次数平方的平均为 \((n^2-1)/3\)。乘以 \(I-P\) 给 \(r\) 的算子扰动常数 \((2n^2+1)/3\)。对 \(r^2\) 再乘二，即得 (1)。[84 个二项式等式、64 个精确系数和、56 个非对易矩阵递推](filter47.py)

**原格的一个确定性应用。** 上游真实高斯中点分箱给同一空间 \(0\le P-Q\le\epsilon(I-P)\)，具体分箱参数 \(m>2\) 给 \(\epsilon\le1/(m-2)\)。取
\[
        m\ \ge\ 2+145243200(2k-1).
\]
在第 47 轮的同一镜奇局域 \(O\) 上，原估计 \(\|F_k(P)O-O\|\le\|O\|/2\)。由 (1)，\(\|(F_k(P)-F_k(Q))O\|\le\|F_k(P)O\|/3600\)。令 \(\Delta\) 仍为**原 Wilson 路径律**下两个嵌套条件期望的差，由原 \(\|\Delta F_k(P)O\|\ge\|F_k(P)O\|/1800\) 得
\[
       \|\Delta F_k(Q)O\|\ \ge\ \|F_k(P)O\|/3600
                         \ \ge\ \|F_k(Q)O\|/3601 .
\]
因此 \(k=\lceil b/a\rceil\) 时，所需算子误差可取 \(O(a)\)。分箱标签总数随空间链接数迅速增长，真实 \(Q=A^*A\) 的系数及真实条件律仍需取得。独立时间矩有噪声时，原 \(6000^k\) 界继续适用。[原格分箱 (1)、(5)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/ab9e667290387d81f5742f636cb7df0c87d11117/research/propagated-inner-arms-2026-12-03/scalar/shear_midpoint_cells.md)

## 固定物理时间，直接保留原 \(f_\star\)

令 \(d\) 是同一物理时距的格步数，\(w=P^dM\)，\(p(x)=x^2-11x/64+1/256\)，\(f=p(P^d)w\)。保留这段真实缓冲，令 \(\tilde f=p(Q^d)w\)。设 \(\delta=\epsilon/\sqrt{1+\epsilon}\)。对任意 \(j\ge1\)，把 \(P^j-Q^j\) 写成 \(\sum_iP^{j-i-1}(P-Q)Q^i\)。因为 \(P-Q\le\epsilon(I-P)\)、\(P-Q\le\epsilon(I-Q)/(1+\epsilon)\)，在两侧取 Cauchy 及 \(\sum_{i<j}P^{2i}(I-P)\le I\)，得 \(\|P^j-Q^j\|\le\delta\)。因而
\[
 \xi=\frac{\|\tilde f-f\|}{\sqrt{A_f}}
      \le \frac{75}{64}\delta\sqrt{\frac{\|P^d M\|^2}{A_f}} .                 \tag{2}
\]
若原真场配对中能对 \(\tilde R_i=\langle\tilde f,g_i\rangle\) 给出下端，则本卡的净份额可用
\[
 \left(\frac{\|\tilde R\|_{C^{-1}}}{\sqrt{A_f}}-\xi-\sqrt{k_{\rm old}}\right)_+^2.
\tag{3}
\]
这里的原分母、原条件投影与原局域成本 \(C\) 都维持不变。式 (3) 用归一信号的上界误差付一次 \(\xi\)，由读者到其线性张成空间的正交投影收缩得到。

**已有四格输入。** 在上游同一 .036 频带工作事件中重算 \(G=\|h_0\|^2<.722181,\ W=\|PM\|^2<.000264809,\ H=\langle f_\star,h_0\rangle>.0000879067\)。于是 \(A_f\ge H^2/G>1.070034\,10^{-8}\)，(2) 的系数小于 \(184.353\)。对该四格、一格布局取 \(m=20002\)，就有 \(\xi<.009218\)。这是能够对真实弱源预付的分箱误差预算。本文没有计算该高维 \(Q\) 的有符号新层响应。该 .036 事件与本卡两批统计区间分别列账；若把 (3) 的数值同用，可按并集另计。[原三项签名、频带及误差事件](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/bc4eca8a41cca57acf4e9f939fb79034199f2051/research/mirror-response-2026-12-04/math_tools/handoffs/2026-12-04/mirror-response/BAND.md)

还可在纸面上对**原** \(f\) 施同一多数滤子。对 \(x\ge1/2\)，\(r^2\le(1-x)/(4n^2x)\le1/(4n^2)\)，用 \(k\) 个失败的并集得 \(1-F_k(x)\le n^{-2k}\)。在另一半谱上用 \(P^d=P^{d-\lfloor d/2\rfloor}P^{\lfloor d/2\rfloor}\) 与 \(\max_{[0,1]}|p|=213/256\)。由两投影正交，
\[
 \frac{\|(I-F_k(P))f\|^2}{A_f}
 \le n^{-4k}
 +\left(\frac{213}{256}\right)^2
 4^{-(d-\lfloor d/2\rfloor)}
 \frac{\|P^{\lfloor d/2\rfloor}M\|^2}{A_f}.                                \tag{4}
\]
固定两物理时间 \(ad\to h>0,ak\to b>0\)，若最后的半缓冲平方与同源分母之比为 \(\exp(o(d))\) 或有界，(4) 的归一误差趋零。该条件只含同一母源的分离时间矩，可在每个指定布局检查。此处的两个生产盒只有一个格距。若 \(P^d\) 在 \(w\) 上集中到 \(p\) 的根 \((11\pm\sqrt{57})/128\)，(2) 的范数比可任意放大。给出跨细化的分母是独立工作。

镜奇的 \(O\) 在全空间求和为零。时间滤子与空间平移对易，所以它对零动量弱母波没有普通内积响应。给定空间旧层可改变对称分解，新增条件响应要用原作用读出。取两独立公平符号 \(s,t\) 并令两者的传播本征值相同。旧域读 \(s+t\)，新域另读 \(s\)，则 \(s-t\) 新增平方取满，而 \(q(P)(s+t)\) 的新增恰为零。第 47 轮严格的镜奇份额和四格的旧层带内份额各自保持原来的源、谱窗及分母。

**上游两种绕圈的交叉复算。** 若在第 47 轮冻结的两条绕圈原行仅换入独立四格分母上端 \(5.101674\,10^{-6}\)，按原有符号扣项加回，\(Q(1,2)-h_0/2\)、\(Q(0,1)-h_0/2\) 的旧预测上端分别为 .000129698、.000365049，仍高于两条原行的 .000020 门槛。对应独立分母的残余旧预测平方若分别不超过 .00070616、.00036023 即充分。此处使用上游同矩的 .046 工作事件，并为独立分母另付 .025；两把局域短矩形的读数另列。本次没有将回溯分母作为验收输入。[冻结绕圈报告](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/bc4eca8a41cca57acf4e9f939fb79034199f2051/research/mirror-response-2026-12-04/math_tools/handoffs/2026-12-04/signed47/report.json)
