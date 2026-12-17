# 两片互信息、对径散度及正生成的首项

固定 [LAW](LAW.md) 中的正维紧矩阵群和忠实表示。
沿 [BRIDGE (23)](BRIDGE.md)，
\(b\to\infty,\ b^{20}\log^9(2+\beta)=o(\beta)\)，
\(q=\lceil b\sqrt{\log(2+\beta)}\rceil,\ T=2q+b,\ h=T^4,\ L>T,\ \min_i n_i\ge 2h\)。
记 \(N=V/b^3\to\infty\)。所有费用均按整张两片表一次计，不取重复样本率。
这包括在十月每个固定物理盒加细时选取相应的紫外时距。
此时 \(ab\to0\)。这里 \(a\) 是格距。

## 1　同一笔热迹的两半

对 \(0<s<1\)，设 \(r=e^{-|k|},\ t=\min(r,s)\)，写
\[
 \begin{split}
 \mathcal A_s&= 2d\int_{\mathbb R^3}
          [\operatorname{atanh}r-\operatorname{atanh}t]\,
                                     \frac{d^3k}{(2\pi)^3},\\
 \mathcal B_s&= 2d\int_{\mathbb R^3}
           -\tfrac12\log(1-t^2)\,\frac{d^3k}{(2\pi)^3},\qquad
 \mathcal F_s=\mathcal A_s+\mathcal B_s/s .
 \end{split}
\]
按连续极限记 \(\mathcal A_0=d\pi^2/48,\ \mathcal B_0=0,\quad
\mathcal A_1=0,\ \mathcal B_1=d\pi^2/720\)。
具体地 \(\operatorname{atanh}r=-\log(1-r)+\tfrac12\log(1-r^2)\)，
用 [TRACE 第 5 节](TRACE.md) 的积分即可。
并且 \(\mathcal B_s/s\to0\) 于 \(s\downarrow0\)，因为在 \(s<1/2\) 时
\(-\log(1-t^2)/s\le C r\)，可用支配收敛。

[BRIDGE (22)](BRIDGE.md) 有 \(0\le r_p\le e^{-b\omega(p)}\)，
在缩放 \(k=bp\ne0\) 后收敛到 \(e^{-|k|}\)，由 \(q/b\to\infty\)。
各胞网距同阶于 \(b/h\to0\)。沿 TRACE 的二分壳估计，
加权 \(i(r_p),c(r_p)\) 和上面的截断函数均可作 Riemann 和。
坐标平面项可略，剩余空间重数二。各胞的误差除以 \(H_1H_2H_3/b^3\)
一致趋零。故 [TRADE](TRADE.md) 的 \(A_s^{\rm all}/N,B_s^{\rm all}/N\)
分别趋于 \(\mathcal A_s,\mathcal B_s\)，完整高斯参考互信息除以 \(N\)
趋于 \(\mathcal B_1\)。失败胞的平均损失由 (16) 为 \(o(N)\)。

由 [TRADE (27)](TRADE.md)、[TRACE (13)](TRACE.md) 及 [LAW (1)](LAW.md)，得到
\[
  \boxed{\quad
    I_b\sim D_b\sim \frac{d\pi^2}{720}N,\qquad
    S_{2b}\sim\frac{d\pi^2}{360}N .
         \quad}                                                     \tag{33}
\]
最后一步用 \(L-b>2q\)，故 (1) 的误差至多 \(2S_q=o(N)\)。
这里 \(D_b\) 是长圆两片对 \(2b\) 短圆对径律的散度。
各自上端均有二倍误差的粗估计，精确拆开两份必须另估端点。
(33) 由一只原场的条件律得到，不依赖抽象高斯场可替代整只原圆的假设。

## 2　真实双中片的共享信息恰好达到首项

在两弧上各按最接近一半的整数格步切一刀，标号 \(J\) 报这两张完整中片。
给定后两端严格独立。[LAW (5)](LAW.md) 给
\[
            I_P(J:X,Y)=I_{\lfloor b/2\rfloor}
                       +I_{\lceil b/2\rceil}-I_b+o(N)
                \sim \frac{d\pi^2}{48}N=\mathcal A_0 N.             \tag{34}
\]
前两项在同一个 \(L\) 圆上分别用 (33)，每项都是 \(8\mathcal B_1 N+o(N)\)。
这解释常数 \(15\)，并未把两个中片假定独立。
相对 [TRACE (13)](TRACE.md) 的 \(S_b\)，(34) 的极限比为 \(15/16\)。

设任意 \(L'_{JXY}\) 满足 \(L'_{XY}\le C_* P_{XY}\)，
\(C_*<\infty\) 固定，且 \(I_{L'}(X:Y|J)=o(N)\)。
由 [TRADE (29)](TRADE.md)，先对每个固定 \(s\) 取下极限，再令 \(s\downarrow0\)，有
\[
                 \liminf I_{L'}(J:X,Y)/N\ \ge\ \mathcal A_0.      \tag{35}
\]
特别地，原两片的 Wyner 共同信息，即对所有给定后条件独立的
连续或离散 \(J\) 取 \(I(J:X,Y)\) 下确界，首项恰为 (34)。

**从均值到一份有限字典。** 令 \(j=\log(dP_{JXY}/d(P_J P_{XY}))\)，
这里 \(J\) 为 (34) 的真中片。若对于某固定 \(\delta>0\)，
\(\{j\le(\mathcal A_0-\delta)N\}\) 的概率沿子列至少为 \(\eta>0\)，
按此事件条件化，得 \(L'\)。
此时 \(I_{L'}(X:Y|J)\le D(L'\Vert P)\le\log(1/\eta)\)，
因为原来给 \(J\) 后条件独立。
又 \(I_{L'}(J:X,Y)\le D(L'\Vert P_J P_{XY})\le\log(1/\eta)+E_{L'}j\)，
违背 (35)。故低尾趋零。由于 \(E_P j_-\le1/\exp(1)\)，
均值 (34) 进而给 \(j/N\to\mathcal A_0\) 于一范。
对真中片的独立标号按 [TRADE 第 4 节](TRADE.md) 的截断二阶矩抽字典，
即可用 \(r\) 个真实条件乘积把总变差做到趋零，其中 \(\log r\le\mathcal A_0N+o(N)\)。
字典可能很大，抽条件场的算法成本未估。

## 3　任意总变差容限及允许的剩余相关

设 \(0\le\epsilon<1\) 固定，近似律 \(Q_{JXY}\) 满足
\(\mathrm{TV}(Q_{XY},P_{XY})\le\epsilon\)。写
\(H_Q=I_Q(J:X,Y),\ D_Q=I_Q(X:Y|J)\)。
这里的 \(D_Q\) 与对径散度 \(D_b\) 用不同下标。
由 [TRADE (32)](TRADE.md)，每个 \(0<s<1\) 均有
\[
 \begin{split}
  \liminf\frac{H_Q+D_Q/s}{N}
                  &\ge (1-\epsilon)\mathcal F_s,\\
  \liminf\frac{\log r+D_Q/[(1-\epsilon)s]}{N}
                  &\ge \mathcal F_s\quad (|\operatorname{supp}J|\le r).
 \end{split}                                                       \tag{36}
\]
给定 \(s\)，在第一行的两项上分别可达
\(H_Q/N\to (1-\epsilon)\mathcal A_s,\quad
 D_Q/N\to (1-\epsilon)\mathcal B_s\)。
在第二行且 \(\epsilon>0\) 时，可达
\(\log r/N\to\mathcal A_s,\ D_Q/N\to (1-\epsilon)\mathcal B_s\)。
由 (30)–(32) 的构造先得上极限，代 (36) 两项必同时取等。
\(\mathcal B_s\) 从零到 \(\mathcal B_1\) 连续严格增加，
故这也给出每个内部剩余预算的最小首项。
给定严格的总预算 \(D_Q\le(1-\epsilon)\mathcal B_s N\)，
可以先用略小的 \(s'\) 承担有限误差，再使 \(s'\uparrow s\)。
\(\mathcal B_1\) 处可同样逼近，超过它时允许单分量直接保留全部剩余相关。
单分量在 \(\epsilon>0\) 时若需要压到恰好 \((1-\epsilon)\mathcal B_1\) 的首项，
可合并混合分支，互信息至多多一位的熵。

在零剩余预算端，用 (34) 及有限字典而非仅靠 (26) 的小 KL 残差。
因此 \(0<\epsilon<1\) 时真实非负乘积混合最小项数满足
\[
   \boxed{\quad
        \log r_\epsilon(P_{XY})\sim\frac{d\pi^2}{48}\frac{V}{b^3},
        \qquad
        \inf_{\substack{{\rm TV}\le\epsilon\\ D_Q=0}} H_Q
                     \sim(1-\epsilon)\frac{d\pi^2}{48}\frac{V}{b^3}.
          \quad}                                                    \tag{37}
\]
正秩和按互信息计费在固定总变差下确实相差一个系数。
令 \(\epsilon=0\) 时第二式仍成立。
第一式没有断言连续两片可由有限标号无误差合成。

## 4　能排除的构造

若某个近似在这条真实紫外列上给 \(H_Q=o(V/b^3)\) 且
\(D_Q=o(V/b^3)\)，由 (36) 它的总变差只能趋于一。
只在输入和输出端各作本地随机化，并在中间保留 \(r\) 个共同标签的生成器，
若 \(\log r=o(V/b^3)\)，也服从这一结论。
例如固定物理空间边长 \(R\)，\(V=(R/a)^3\)，取 \(b=\lfloor\beta^{1/25}\rfloor\)，
\(\beta\asymp\log(1/a)\)。此时必须支付
\(\log r\sim(d\pi^2/48)(R/(ab))^3\) 才达到最小固定误差字典的首项。
因此不能把在短格段先截成有界物理预算、再把截断精度沿时间反复使用，
当作一种对每段完整两片都保持固定总变差余量的方法。
仅要求长总时距末端准确的构造没有受到这个反例的限制。
