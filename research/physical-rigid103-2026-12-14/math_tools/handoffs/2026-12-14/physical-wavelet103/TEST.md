# 三个障碍与一条尺度恒等式

保留 [PAIR](PAIR.md) 的圆、指数核和 \(U_s,V_s\)。以下输入全部非负。反例针对简化步骤，各自保留了哪些假设在相应段落给出。

## 1　任意固定尺度的支撑比例可以趋零

令 \(G=[0,\varepsilon]\)，\(g=1_G\)。固定 \(s>0\)，指数核的周期化有界，故 \(|V_s|\le C_s\varepsilon\)，从而
\(\int_G V_s^2=O_s(\varepsilon^3)\)。另一方面 \(|\widehat g(1)|=\sin(\varepsilon/2)/\pi\)，只取第一频率就有
\(\int V_s^2\gtrsim_s\varepsilon^2\)。因此不存在对所有非负输入都成立的
\(\int_G V_s^2\ge c\int V_s^2\) 正常数，甚至允许常数依赖这个固定尺度也不行。

若选有限个固定尺度，或任意一组固定正尺度和总和有限的非负权，以 \(g=1+\cos(mx)\) 令 \(m\to\infty\)，则方差恒为 \(1/2\)，但集成能量趋零。因为每个乘子模为 \(ms/(1+m^2s^2)\le1/2\)，逐个趋零。反例没有排除依赖输入选择尺度，也没有排除双向无穷的几何级数尺度族。

## 2　完整奇核的大权估计不能直接取 \(p=2\)

仍取上述窄脉冲，\(0<\varepsilon<1/8,\ 0\le x\le\varepsilon/4,\ 4\varepsilon\le s\le1/2\)。把各质量统一除以 \(\varepsilon/(2s)\)。源点在 \(x\) 右边的主周期质量至少 \(3e^{-1/4}/4\ge9/16\)，左边至多 \(1/4\)。其他周期像总质量至多
\(2e^{1/4}e^{-4\pi}/(1-e^{-4\pi})<1/64\)。于是
\[
 |V_s|/U_s\ge\frac{9/16-1/4-1/64}{1+1/64}>1/5,\qquad
 \iint(g/U_s)^2 V_s^2\ge\frac{\varepsilon}{200\pi}
       \log\frac1{8\varepsilon}.
\]
而 \(\mathcal V(g)\le\varepsilon/(2\pi)\)。这只反驳完整 \(V_s\) 的平方权估计，不能替代对 (W2) 中两尺度差的分析。

## 3　单独的 Hilbert 变换也不能替代平方函数

令 \(0<\beta<1/2\)，在单位圆盘取
\[
 F_\beta(z)=e^{-i\pi\beta/2}\left(\frac{1+z}{1-z}\right)^\beta
\]
的右半平面主支。它在圆周的边界值为
\[
 F_\beta(e^{ix})=|\cot(x/2)|^\beta
 \begin{cases}
 1,&0<x<\pi,\\
 e^{-i\pi\beta},&-\pi<x<0 .
 \end{cases}
\]
径向极限在 \(L^2\) 成立。事实上半径大于 \(1/2\) 时模平方受 \(C|x|^{-2\beta}\) 控制。故 \(f=\Re F_\beta\ge0\)，若 \(\mathcal H\) 乘子为 \(-i\,\operatorname{sgn} m\)，则
\(\mathcal Hf=\Im F_\beta-\Im F_\beta(0)\)，可直接逐 Fourier 模检验。

令 \(G=(0,\pi)\)。其上 \(\mathcal Hf=\sin(\pi\beta/2)\) 为常数。写 \(I_\beta=\int_G|\cot(x/2)|^{2\beta}\)，则 \(I_\beta\asymp(1-2\beta)^{-1}\) 当 \(\beta\uparrow1/2\)，由 \(x\downarrow0\) 处与 \(x^{-2\beta}\) 比较可知。\(\bar f=\cos(\pi\beta/2)\) 有界，而 \(\|1_{G^c}f\|_2^2=\cos^2(\pi\beta)I_\beta\to0\)。故
\[
 \mathcal V(f)\to\infty,\qquad
 \int\min(f^2,|\mathcal Hf|^2)\le\int_G|\mathcal Hf|^2+\int_{G^c} f^2=O(1).
\]
再取 \(g=f1_G\)，其方差仍发散且
\(\|1_G\mathcal Hg\|_2\le\|1_G\mathcal Hf\|_2+\|f1_{G^c}\|_2\) 有界。因此连支撑集版本也失败。用有界截断可保留发散序列，用正 Fejér 核逼近可把重叠反例换成非负三角多项式。这个构造没有保持 Fourier 幂等条件，也没有反驳带尺度的 Poisson 水平导数。

## 4　另一个可检验的配对

对有界非负非零 \(g\) 有
\[
 \iint\frac{g}{U_s}\, V_s Q_s V_s
     =\frac12\iint \frac{g}{U_s}\, V_s^2
                       \frac{Q_sU_s}{U_s}
     \ \ge\ \frac14\iint\frac{g}{U_s}V_s^2 .                         \tag{W10}
\]
因为 \(s\partial_s V_s=2 Q_s V_s-V_s\)，\(s\partial_s U_s=2(Q_sU_s-U_s)\)。把第一式乘 \(g V_s/U_s\) 后在尺度上分部积分，用第二式即得等号。边界项为 \(\int g V_s^2/U_s\)，两端由 \(|V_s|\le U_s\) 和 \(V_s\to0\) 在 \(L^2\) 中成立而趋零。最后用 \(q_s*q_s=(1+|x|/s)q_s/2\)。若要检验左侧绝对可积性，从 \(|V_s|\le U_s\) 得
\[
 \iint\frac g{U_s}|V_s Q_s V_s|
 \le \left(\iint \frac g{U_s} V_s^2\,\frac{Q_sU_s}{U_s}\right)^{1/2}
      \left(\iint g \frac{|Q_sV_s|^2}{Q_sU_s}\right)^{1/2}.
\]
第二个因子平方由带权 Jensen 至多
\(\iint g Q_s(V_s^2/U_s)=\iint V_s^2=\mathcal V/2\)。因此先在有限尺度区间使用等号和上述 Cauchy 可得第一个积分一致有界，再放开区间。(W10) 没有用于 (W1) 的常数回代。
