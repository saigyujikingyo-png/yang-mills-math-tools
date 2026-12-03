# 不分热端动量的传递定理

取普通格族及原先的极限顺序。令 \(L=1+P,\ N=P/a\)，\(Z_j=\operatorname{Tr}T^j\) 使用相同 \(N^3\) 空间的完整正时间转移。选偶数 t 使 \(at/\log L\to C>0\)。记
\[
 X=\frac{Z_t Z_{2N-t}}{Z_N^2},\qquad
 D=1-\frac{Z_{(N+t)/2}^2}{Z_N Z_t},\qquad
 W=\left(\frac{Z(1/4,2)^4 Z(3,1)}{Z(1,1)^5}\right)^{1/6}.              \tag{11}
\]
最后一项的几何见[矩形引理](RECTANGLE.md)。写 \(\Lambda=1+\limsup_{a\to0}\log W\)。所有增长条件按原提取，也可取保留同一局域矩表的进一步提取。

**条件定理。** 若存在 \(0\le\rho<1\)，使 \(\Lambda\le L^{\rho+o(1)}\)，并满足以下任一条

* \(X\le L^{b+o(1)}\)，某个固定有限 b；
* 在 \(p_i=\lambda_i^N/Z_N,\ q_i=\lambda_i^t/Z_t\) 下，\(p\{p_i>L^b q_i\}=o(1)\)，某个固定有限 b；

则每个原支撑相中，原局域场生成空间的质量隙满足
\[
                          \Delta\ge 3(1-\rho)/C .                     \tag{12}
\]
第一条由 Markov 推出第二条（增大 b）。另一个充分条件为 \(D=o(1)\)，它推出第二条取任意固定 \(b>0\)。若更有 \(D\le L^{-d+o(1)}\)，\(d>0\)，则
\[
                          \Delta\ge[3(1-\rho)+d]/C.                  \tag{13}
\]
整个结论不要求平移接缝的近恒等或热迹主要集中在少数动量。可以只用同裸参数的普通矩形配分。两种热圆条件仍未对指定 Wilson 族证出。

## 1　空间反射放大固定词

固定 \(k=2^l,\ j=3k+1\)，先对正时间严格分离的一个局域词 F 作
\[
        Y=\prod_{\alpha=1}^3\prod_{\pm}
        (I-\tau_{\sigma(e_0\pm e_\alpha)})^{2j} F .
\]
物理步长 \(\sigma>0\) 固定，细格取共同可用格步。时间全部向前。保留两端正缓冲，带宽 r 满足 \(ar=O_{k,F}(1)\)。时间反射与空间反射后的词均保留每条斜法向的高阶差，反向差可用前向差及平移表示。

沿[重复反射构造](../../../../scalar/thermal_multicluster_rank.md)从一小盒内平均的反射对开始，沿第一空间轴作 l 次带共轭的站点反射。每次已有组与镜像隔一个正比例间距，取初盒边长 \(P/(128k)\) 即可。常量 1 与已有组用反射 Cauchy–Schwarz，给原时间读数
\[
       |C_Y(s)|^k\le {\mathbb E}_{x} C_{A_x}(s).                       \tag{14}
\]
x 含 k 个独立均匀的盒内位置，固定物理网距。\(A_x\) 是同一时间带内的 k 个词或其空间镜像的乘积核。相邻空间组在第一轴始终隔开。s 为在原有缓冲外增加的中央正空弧，以缩短外弧支付。沿原提取考察每个固定物理 s。可以在只做 (14) 时将 s 放大至总圆的一个小比例，但不得藉此先交换极限。\(C_{A_x}(0)\) 与固定 s 的读数一致有界。

## 2　四分之一圆的几何

定义 \(h=N/2-2r,\ R_b=Z_N^{-1/2}{\mathbb E}_x A_x T^b A_x^*\)，取
\[
         {\cal K}=\operatorname{Tr} R_h^2,\qquad
         {\cal F}=Z_N^{-1}{\mathbb E}_x\operatorname{Tr}
                          T^{N-4r}(A_x^*A_x)^2=O_k(1).
\]
缓冲在每个词内，所以即便两个带邻接，场插入之间仍有正距离。固定 k 最终有 \(h>N/4\)。由 x,y 可交换，逐项算术几何平均给
\[
 \begin{split}
 {\cal K}&=Z_N^{-1}{\mathbb E}_{x,y}\sum_{i,l}
            (\lambda_i\lambda_l)^h |(A_x^* A_y)_{il}|^2\\
 &\le\operatorname{Tr} R_{h-N/4}R_{h+N/4}.                            \tag{15}
 \end{split}
\]
两边指数和相等。不能在任意给定 i,l 上只留偏置的一侧。右侧的两时间组相距正好四分之一周期（以组中心计），各组内 2k 个位置的词属于 x 与 y。展开其余差，选择[孤立词及森林计数](DIAGONAL.md)给出的那个位置及轴。第一组与第二组在斜坐标分开，不再需要同一个粗字符投影。由 (10)
\[
                   \limsup_{a\to0}{\cal K}
                               \le C_k(\Lambda/L)^{3k}.               \tag{16}
\]
时间方向的代价与场数无关。反射范数与分离矩的常数则只在每个固定 k 下使用。

## 3　热权与原场

令 \(\nu_{il}=Z_N^{-1}\lambda_i^{N-2r}{\mathbb E}_x|(A_x)_{li}|^2\)，
\(\omega_{il}=a^{-1}\log(\lambda_i/\lambda_l)\)。零特征值方向由正缓冲消去。在 \(\nu\) 下增加中央格步 s/a 的读数为 \(\int e^{-s\omega}d\nu\)。\(p_i=\lambda_i^N/Z_N,\ q_i=\lambda_i^t/Z_t\)。先平均模平方，行和的平方用 Jensen，有
\[
       \sum_i(\textstyle\sum_l\nu_{il})^2/p_i\le{\cal F},\quad
       \sum_{il}\nu_{il} e^{-at\omega_{il}/2}\sqrt{q_i/p_i}
             =\operatorname{Tr}(T^{t/2}R_h)/\sqrt{Z_t}
             \le\sqrt{\cal K}.
\]
故对任意 \(B>0\) 和固定能量 E，
\[
        \nu(\omega\le E)\le\sqrt{{\cal F}p\{p_i>Bq_i\}}
                              + e^{atE/2}\sqrt{B{\cal K}}.            \tag{17}
\]
取 \(B=L^b\)，在 \(CE<3k(1-\rho)-b\) 时趋零。若直接用 X，行内 Cauchy 与外层 Hölder 指数 4,4,2 给
\(\nu(\omega\le E)^4\le e^{atE}{\cal F} X{\cal K}\)，代价相同。

固定 s>0，负跃迁也包含在 (17) 第一低能集，靠 \(\int e^{-2s\omega}d\nu=O_{k,s}(1)\) 与 Cauchy 将其对固定 s 的贡献压至零。余部至多 \(C_k e^{-sE}\)。用 (14) 并按细化、扩盒取限，得该差词的混合谱阈值至少 \(E/k\)。固定正缓冲若造成共同时间平滑，它在有限正能量上严格非零。每个相的时空平移联合谱上，六个差的因子为 \(1-e^{-\sigma H}e^{\pm i\sigma P_\alpha}\)，模至少 \(1-e^{-\sigma H}\)。因此对 \(H>0\) 不丢任何谱，真空被消去。混合正性给每个低开窗质量为零，固定平移读数对相的连续性及支撑性将同一阈值传给各指定相。对[稠密局域词](../../../../scalar/local_word_density.md)及[支撑相传递](../../../../scalar/phase_support.md)逐一应用，最后才让 \(k=2^l\to\infty\)。无需在 k 上一致控制场的阶数或常数，得到 (12)。

## 4　相对端片与反向必要条件

\(D=1-H^2,\ H=\sum_i\sqrt{p_iq_i}\)。取 \(\phi_i=1-H\sqrt{q_i/p_i}\)，则 \(E_p|\phi|^2=D\)。当 \(p_i>4q_i\) 有 \(\phi_i\ge1/2\)，所以 (17) 用 B=4 即证 \(D=o(1)\) 的情形。还可以使 B 的支付趋零。令 \(b_0=a(N-t)/2\)，有
\(\phi_i-e^{-b_0\omega_{il}}\phi_l=1-e^{-b_0\omega_{il}}\)。沿用[端片恒等式](../thermal-return/AFFINITY.md)，此处对角量已在 \(\nu\) 和 \(R_h\) 中平均。对 \(0<\epsilon<E\)，
\[
 \nu\{\epsilon\le\omega\le E\}
 \le\frac{\sqrt D}{1-e^{-b_0\epsilon}}
       (\sqrt{\cal F}+e^{atE/2}\sqrt{\cal K}).                         \tag{18}
\]
取 k=1，不需 (14) 的开根。对 \(\nu\) 的正负两尾分别用两侧稍改固定缓冲的分离矩，得弱相对紧与零附近双边 Laplace 变换的极限。唯一性使极限为该固定词的真空谱，故所有严格低于 (13) 的紧正能带无权。不能把 (18) 直接当成 \(\omega\le E\) 的估计。

若某支撑相的谱阈值严格低于 (12)，满足热权紧性时，任何保留该相读数的进一步提取均不能满足给定的形状幂率。特别地，若存在无隙支撑相，而 \(\Lambda\le L^{\rho+o(1)}\) 且 \(\rho<1\)，则每个 C>0 均有 \(\liminf_P\liminf_{a\to0}\log X/\log L=+\infty\)，D 也不能有趋零子列。否则沿共同提取重做上面的证明即矛盾。这是原作用量可受检验的二择条件。
