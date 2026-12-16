# 把余缝的全部原像留在正谱内

在 (N8) 中若逐个原角去缝，会丢掉两根旁观缝共同提供的 \(d^{-2}\)。本页加强 (N13)、(N15)，下页再处理扇形边界。仍只用原矩形接口和固定有理空间斜缝。符号 \(R=T/M,\ N=T^2M^2,\ \mathcal Z,\ L,w,u,v,s,W\) 同[换轴页](ROTATION.md)。假设
\[
        R\to\infty,\qquad R\le T^{1/3}.
\]
下述上端均不需要无严格初值。

## 1　有理时间缝的投影

固定最简 \(a/d\) 及 \(ab+d\ell=1\)。把 \(\beta\) 取遍一圈的积分写为
\(\beta=(c+j)/d,\ c\in[0,1)^2,\ j\in(\mathbb Z/d)^2\) 的分支平均，空间斜缝 \(d\beta\) 对全部分支都等于 \(c\) 模整圈。先对有理 \(c\) 计算。右侧时间平移的旁观部分为 \(bc/d+bj/d\)。故先乘 \(e(-h\cdot j/d)\) 再对 \(j\) 平均，是对平移 \(bj/d\) 的有限群角色作投影。若该子群的整数余类为 \(k\)，恰留下 \(b k\equiv h\pmod d\)。无需把倾斜空间全部旁观角色预先识别成连续角的整数。

记 \(I_0=\mathbf1_{d\mid h}\)，\(\sigma=\Re W=\gamma_s u\)。令 \(\mathcal P_c\) 是这次分支平均在 (N8) 右边的结果，暂略外面模一的 \(e(-h\cdot c/d)\)。定义
\[
 H_c=\frac1{d^2}\sum_{j\bmod d}e(-h\cdot j/d)
          P_c(\sigma,v;-i\lambda_s u,bj/d).
\]
这里 \(\sigma,\lambda_s u\) 都是实参数。令 \(A_c\) 为时间 \(\sigma\) 的普通热权中，纯纵圆群、两根旁观 \(1/d\) 平移及 \(bc/d\) 平移至少一个非平凡的部分。则
\[
    |\mathcal P_c|
       \le |H_c|+I_0\big[|F_c(v;W)|+|F_c(v;\sigma)|+2 A_c\big].
 \tag{N37}
\]
证明在这些平移全平凡的部分记剩余为 \(K_0(w)\)，包含共同减法、仿射和零原子。其余部分按热谱求和，有限旁观平移同纯纵平移交换。每个留下的编号在 \(\mathcal P_c\) 的模恰为 \(e^{-\sigma E+\lambda_s u p'}\)，其中 \(p'\) 是真实纯纵频率。实正和等于 \(H_c-I_0 K_0(\sigma)\)，这使用同一个投影且只去掉余下的模一相位。因此
\[
 |\mathcal P_c|\le I_0 |K_0(W)|+|H_c|+I_0|K_0(\sigma)|.
\]
在 \(W,\sigma\) 各有 \(|K_0(w)-F_c(v;w)|\le A_c\)，即得 (N37)。没有对单个非零余类假定点乘增秩，也没有要求 \(p'=0\) 的根一律对旁观平移平凡。

## 2　把投影再换回去

以下处理 \(v\ge u\)，此时需要 \(u\le v_*\)，若 \(v>v_*\) 则另要求 \(\sigma\le v_*,\ L\lesssim_I1\)。若 \(v<u\)，原 (N9) 已经足够。在 \(H_c\) 逐项用交换两列的实旋转，随后如 (N8) 延拓到实 \(s\)，得
\[
  P_c(\sigma,v;-i\lambda_s u,bj/d)
       = P_{bj/d}(\gamma_s v,u;-i\lambda_s v,c).
\]
旧时间和空间两根旁观缝也刚好交换。右侧与 \(F_{bj/d}(u;\gamma_s v)\) 之差由 (N9) 前两段的同一正谱证明上控为 \(C s^2/(u^2v^2)\)。这里若 \(v\) 很大，核对 (N9) 第一段可知仍成立。两旁观边缩小后同短纵长 \(u\) 的比为 \(\asymp\sqrt T\)，且 \(u\gtrsim_I T^{-1}\) 于本页所用 \(w\lesssim_I T\)，所以加性对数至多 \(O_I(1+\log T)\)，由 \(s^2/(u^2v^2)=T^2/x^2\) 支付。第二段不需要时间上界。余缝 \(c\) 在这一差中按有限群非平凡角色保留。

此处 \(bj/d\) 遍历完整 \(d\times d\) 网格。用 (N6) 实轴证明，逐角上端为
\[
       C\big[(\gamma_s v)^2 u^{-6}\mathcal R^{-8}
                             +u^2(\gamma_s v)^{-6}\big].
\]
在网格上 \(\mathcal R\le K\) 要求每个坐标都有 \(1\le l\le K\) 使 \(\|l\theta_j\|\le C u K\)。固定 \(l\) 时单坐标比例至多 \(C uK+\gcd(l,d)/d\)。因 \(u=x/(dL)\lesssim_I1/d\)，两坐标的并集与交集估计给比例至多 \(C_I K^4/d^2\)。分档求和即得
\[
 \boxed{\quad
    |H_c|\lesssim_I
      \frac{s^2}{u^2v^2}+\frac{s^2 v^2}{d^2 u^6}.
 \quad} \tag{N38}
\]
其中 \(u^2(\gamma_s v)^{-6}\) 由第一项支付。此处的 \(d^{-2}\) 来自完整的两维投影，只对一个旁观角平均会少一幂。

在 (N37) 余下的三项，若 \(v\le v_*\)，前两个按 (N6) 对 \(c\) 积分。对 \(A_c\)，当 \(\sigma\ge v\) 用时间 \(v\) 的 W46 给 \(O(v^{-4})\)，由 \(v\ge u\) 知这至多 \(C s^2/(u^2v^2)\)。当 \(\sigma<v\) 时 W46 直接给 \(O(v^2\sigma^{-6})\)，因为 \(\sigma\le v_*\)。若 \(v>v_*\)，本节另要求 \(\sigma\le v_*, L\lesssim_I1\)，此时 \(|W|\lesssim_I\sigma\)，三个读数全由 (N7)、W46 给 \(O_I(v^2\sigma^{-6})\)。这些界在有理 \(c\) 成立，分支平均的原矩形读数和普通 \(F_c\) 可按角连续性恢复全角的积分。

## 3　两条射线上的新误差

沿用 [N13–N14](INVERSION.md) 的第一、第二个有理中心。第一中心 \(w\le C_I\sqrt T\)，第二中心 \(w'\asymp_I T/w,\ L'\asymp_I1\)。可先取 \(0<\rho\le T^{1/4}\)。第一中心 \(v\lesssim_I T^{-1/24}\)，故 \(v\ge u\) 时本页 §2 适用。第二中心 \(u'\lesssim_I T^{-1/2}\)，且 \(\sigma'\lesssim_I T^{-1/24}\)，若 \(v'<u'\) 也有 \(v'\le v_*\)。当 \(\rho>T^{1/4}\)，(N11) 中 \(b_*^{-1}\le2T^{2/3}\)，可以 \(P_C(\rho)\) 补足任何下列固定幂，常数不随 \(T\) 变动。

对两条射线分别应用上文。略去 \(P_C(\rho)\) 后，归一化的各项为
\[
 d^{-6}L^{-3},\qquad
 M^{-2},\qquad M^{-2}\frac{s^4w^8}{d^2T^4},
       \qquad M^{-2}\frac{w^8}{s^4T^4}.
\]
最后一项是 \(v^2\sigma^{-6}/N\) 的上端。若 \(v<u\)，直接用 (N6)、(N9) 给前两项。第一中心有 \(s^4\lesssim P_C(\rho)(1+R^4/L^2)\)，第二中心另有 \((s')^{-4}\lesssim_I P_C(\rho)R^{-4}\)。由于 \(w=dL\)，在 (N12) 可取
\[
 \begin{split}
 H_1&=C_I\big[d^{-6}L^{-3}+g_0+g_1\big],\\
 H_2&=C_I b_w,\qquad
 g_0=M^{-2},\quad g_1=(w/M)^6,\\
 b_w&=\min\left\{1,\ M^{-2}+(R/w)^6+M^2/w^8\right\}.
 \end{split} \tag{N39}
\]
特别 \(g_0+g_1\lesssim_I b_w\)，第二侧的截顶仍用 (N11)。这一步单独配合 (N12) 已可用在 \(R\le T^{1/3-\epsilon}\)。[下一页](SMOOTH.md) 用一个可去掉的实热参数平滑达到 \(R^6/T^2\to0\)，同时扩大短区间的范围。
