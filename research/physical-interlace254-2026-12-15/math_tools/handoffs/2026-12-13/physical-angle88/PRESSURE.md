# 热力学压力的指数和普通谱阈值

使用 [THRESHOLD](THRESHOLD.md) 的输入，\(\lambda=\lambda_*<\infty\)。
令 \(e_P(t)=tP(t,\infty,\infty,\infty)\)。存在 \(J,C>0\)，
对充分大的 \(t\) 有
\[
    C^{-1}t^{-J} e^{-\lambda t}\le e_P(t)
      \le C t^J
        \begin{cases}
           e^{-\lambda t},&k_0=1,\\
           e^{-\lambda t/2},&k_0>1 .
        \end{cases}                                              \tag{P1}
\]
所以当 \(k_0=1\) 时，\(-t^{-1}\log e_P(t)\to\lambda\)。
当 \(k_0>1\) 时，只得到极限下、上端都在
\([\lambda/2,\lambda]\)。前述 \(k_0\) 是大盒近零态数，
有限盒首根严格单重本身不足以令它为一。

## 一　把另外两边放到无限

取 \(Y=B_0 t,\ B_0\ge2\) 固定。存在**独立于 \(B_0\)** 的 \(\eta>0\)，使
\[
      0\le B(t,Y,Y)-Y^2 e_P(t)=O_{B_0}(e^{-\eta Y}).            \tag{P2}
\]
首先在 \((Y,t,Y)\) 上用 [PLATEAU (62)](../physical-scale88/PLATEAU.md)
取 \(A_{B_0}\log Y\) 的短时间，使真空归一迹至多 \(K_0=2k_0\)。
取固定 \(0<\beta<\lambda\)，并令
\(a>0\) 满足 \(K_0^9 e^{-\beta a}\le k_0\)。
选 \(n=\lfloor Y/(4a)\rfloor\)，从上述起点开始加倍一根或两根长度为
\(Y\) 的边，每步后追加 \(a\) 热时间。时长始终不超过 \(Y/2\)。
在 [逐轴 (X2)](../../2026-12-12/physical-thermal85/RECTANGLES.md)
中，只需两根被加倍的边足够长。**保持不动的边 \(t\) 可以更短**。
同 [LONG §2](LONG.md)，加倍后普通归一迹至多 \(K_0^9\)，
由全范围的 \(d\ge\beta\) 追加时长后至多 \(K_0\)。
令 \(U=2^nY\)，再增时间至 \(Y\) 便有
\[
          S_{U,t,Y}(Y),\ S_{U,U,t}(Y)\le\log K_0.
\]
用 (X2) 向无限继续放开相关轴，记
\(b=tY P(\infty,\infty,t,Y)\)。有
\[
 \begin{aligned}
  0\le B(t,Y,Y)-Y b
    &=\lim_{u\to\infty}S_{u,t,Y}(Y)/u
       \le\log K_0/(U-Y),\\
  0\le b-Y e_P(t)
    &=\lim_{u,v\to\infty} S_{u,v,t}(Y)/(uv)
       \le\log K_0/(U-Y)^2 .
 \end{aligned}
\]
于是可取 \(\eta=(\log2)/(8a)\)。这个步骤不能只凭相当长宽比上的
\(S=O(1)\) 把 \(\log k_0\) 当作指数小误差。

## 二　同一张谱表的两种读法

对 \(j=1,2\)，记 \(H_j=H(t;jY,Y,Y)\)。由
[THRESHOLD (T1)](THRESHOLD.md) 及 \(A\log Y\) 时长的有界短迹，
存在 \(J_1>0\) 使
\[
      C^{-1} t^{-J_1}e^{-\lambda t}
                      \le H_j\le C t^{J_1} e^{-\lambda t} .
\]
一侧只保留第 \(k_0+1\) 项，另一侧先取短迹再支付同一能量下端。
按 \(t\) 时间读，(61) 或 [RATES (R1)](RATES.md) 给
\[
             Z(t;jY,Y,Y)=k_0+H_j+O(e^{-cY}),
\]
其中 \(c>0\) 可在选 \(B_0\) 前确定，因为空间全部在 \([Y,2Y]\)。
按 \(jY\) 时间读，置 \(w_i=\exp\{Y[B(t,Y,Y)-E_i(t,Y,Y)]\}\)。
由 \(d(t,Y,Y)\ge\beta\) 和 \(Y/2\) 时长短迹有界，
\[
             Z(t;jY,Y,Y)=\sum_{i\le k_0} w_i^j
                                   +O_{B_0}(e^{-\beta Y/2}).
\]
这里 \(Y B(t,Y,Y)\to0\) 由 (61) 即可，不需提前调用 (P1)。
把 \(B_0\) 固定到足够大，使
\(\min(c,\eta,\beta/2)B_0>2\lambda\)。于是误差均为 \(o(H_j)\)。

一方面 \(k_0w_1\ge\sum_{i\le k_0}w_i\ge k_0+H_1/2\)，
得到 \(Y B(t,Y,Y)\ge c' H_1\)。再用 (P2)，
\(Y^3e_P(t)\ge c'' H_1\)，即 (P1) 下端。
另一方面
\[
        (w_1-1)^2\le\sum_{i\le k_0}(w_i-1)^2
                 =H_2-2H_1+o(H_1+H_2)\le C(H_1+H_2).
\]
故 \(Y^3e_P(t)\le Y B(t,Y,Y)\le w_1-1\)
至多为 \(C t^{J_1/2}e^{-\lambda t/2}\)。若 \(k_0=1\)，直接用
\(w_1-1=H_1+o(H_1)\)。调整多项式指数即得 (P1)。

若 \(\lambda_*=\infty\)，[RATES (R2)](RATES.md)
给出每个固定指数的上端，本页的压力下端不适用。
目前没有将 (P1) 中的热力学指数反推为某个指定支撑相**恰有**
能量 \(\lambda\) 的正谱。
