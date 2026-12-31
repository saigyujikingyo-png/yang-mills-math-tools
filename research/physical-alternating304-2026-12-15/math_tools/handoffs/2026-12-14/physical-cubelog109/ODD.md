# 用一份四体积减法去掉中段的热秩上端

这里继续采用 [本页上游条件](README.md)，特别是 [POWER](../physical-winaudit107/POWER.md) 所用的实际半移、有序根和保标记实支。令 \(W(x)\) 为等长空间上至少一位整动量为奇的最低无量纲能量。以下都在无严格初值的反设下，奇谱非空由 [WINDOW §5](../physical-propagate107/WINDOW.md) 的空缺论证得到，那里沿两层只用 P3 和精确半移即可迫使压强为零。

**结论。** 写 \(t=s+N\ell,\ E=1+\log(1+b(s-2\ell))+\int_s^t\log(1+Q)\)，同 [L1](README.md)。则
\[
      N\le C\left[E+\log(1+Y(s))+\log(1+W(t))\right].                \tag{O1}
\]
特别是如果仅从等长立方的左端和对数积分无法按 (24) 估计，那么任何反例列上，最后八分之一段内必有
\[
       W(v)\ge e^{cN},\qquad b(v)\le e^{-cN}
            \quad (t-N\ell/8\le v\le t),                            \tag{O2}
\]
其中 \(c>0\) 固定。实际上 (O2) 只要求 \(E+\log(1+Y(s))=o(N)\)。此处允许 \(Y\) 远大于 \(N\)。仍需补充论证才能把 (O1) 的末项删去。

## 1　同一网格上的绝对误差

取 \(E+\log(1+Y(s))=o(N)\) 的段列。由 [L6](README.md) 和 [REAL (28)](../physical-cube109/REAL.md) 在全段积分，
\[
          \max_{[s,t]}Y\le e^{o(N)} .
\]
由 [L5 的证明](README.md)，最后一次舍块在 \(o(N)\) 处结束。其后 \(b_n\le B_0+1+H_n\)。退三格仍在余块时使用 (32)，有
\[
 b_n\le C\int_{x_n-2\ell}^{x_n+\ell}\alpha
                 +C G_n(1+B_0+H_{n-3}) .
\]
由 (L7) 和 \(\sum H_n=o(N)\)，在 \(n\ge\lceil N/8\rceil\) 上有 \(\sum b_n=o(N)\)。任意右移 \(\delta\in[0,\ell)\) 的网格上此估计仍真，因 \(b(x_n+\delta)\le16 b_n\)。用平均取一个 \(\delta\)，使同一网格上 \(\sum D=o(N)\)，由 \(\alpha\le C(\sqrt D+D)\) 亦有 \(\sum\alpha=o(N)\)。各段可用不同右移，以下比较均用固定数值倍率和同一实表的点态式。

把这段网格从零重新编号。用 \(u_j\) 为各层单位，在[立方稿 §4](../physical-cube109/README.md) 的盒 \(1/2\le v\le3,\ S\in[1,32]^3\) 上令
\[
 h_j=X_j,\quad c_j=b_j-\alpha_j,\quad
 R_j=\sup|e^{-c_j v V_S}Z_j(v;S)-h_j|,\qquad V_S=\prod_i S_i .
\]
有
\[
 R_j\le C e^{C(b_{j-4}+\alpha_{j-1}+\alpha_j)}
       (Q_j+Q_j^{1/9}R_{j-1}^{8/9})\qquad (j\ge4).                 \tag{O3}
\]
核对 [RATIO (18)](../physical-bulk108/RATIO.md) 在 \(\tau=1\) 的用法。保留首指数，不用该页的 (17)。令 \(z_i=e^{\alpha_j-w_i}\)，在 \(z_i\ge1/2,\ 1/3\le v\le11/5\) 上，\(z_i^v-(2-v)z_i-(v-1)z_i^2\) 的绝对和至多 \(C e^{C\alpha_j} Q_j\)。小于 \(1/2\) 部分的 \(\sum z_i\le4Q_j\)。若 \(w_i>b_j+16|c_{j-1}|+4\log2\)，旧层三点差给这些项的 \(\sum e^{-w_i/4}\le16 e^{4|c_{j-1}|}R_{j-1}\)。插值到 \(1/3\) 时新层指数 \(1/9\)，更长时间用单调性。其余小 \(z_i\) 项按 \(w_i\) 的上端直接估计。于是单位立方在整个时间段上有 (O3) 的误差。按[立方稿 (12) 之后](../physical-cube109/README.md) 用 T9，继用两套半缝伸长和固定次右方延长，乘子至多 \(C e^{C(b_{j-4}+\alpha_j)}\)。这就得到 (O3)。

置 \(L_j=\log(1+R_j)\)。由
\(1+CQ^{1/9}R^{8/9}\le(1+C^9Q)^{1/9}(1+R)^{8/9}\) 得
\[
 L_j\le(8/9)L_{j-1}+C(b_{j-4}+\alpha_j+\alpha_{j-1}+D_j).
\]
初始 \(L_3\le e^{o(N)}\)，因为该盒均可用零层立方的逐轴压强单调及固定体积比上控 \(\log Z\)。舍去 \(O(1+\log(1+L_3))=o(N)\) 个初点即可使起始项的剩余几何和有界。重新编号为 \(0,\ldots,m-1\)，\(m=(7/8+o(1))N\)，于是
\[
          k_j=L_j+D_j+b_j+\alpha_j,\qquad \sum_{j<m} k_j=o(N).
                                                                         \tag{O4}
\]

## 2　保留末点的斜率

对稍后选取的固定 \(0<\sigma\le1\)，令
\[
 \Lambda_j=1+\max_{0\le i<m}(k_i-\sigma|i-j|).
\]
其最大值为 \(o(N)\)，且 \(|\Lambda_{j+1}-\Lambda_j|\le\sigma\)。相邻两层在 \(Z_j(v;2,2,2)=Z_{j+1}(v/2;1,1,1)\) 的 \(v=1,2\) 两处重合。故
\[
 |h_j e^{8v c_j}-h_{j+1}e^{v c_{j+1}/2}|\le e^{C\Lambda_j}.
\]
以第二式减第一式乘 \(e^{c_{j+1}/2}\)，用实指数的导数下端，再代回得
\[
 |h_{j+1}-h_j|+h_j|c_j-c_{j+1}/16|\le e^{C_0\Lambda_j}.             \tag{O5}
\]
本式的常数对 \(\sigma\le1\) 一致。令
\[
       c_j^*=16^{j-m+1}c_{m-1},\qquad
       \mathcal Z_j(v;S)=e^{-c_j^*vV_S}Z_j(v;S),\qquad
       \lambda_{ji}^*=a_j(S)-w_{ji}(S)-c_j^*V_S .
\]
所有扭迹和半移亏量一同作此减法。因为 \(c_{j+1}^*=16c_j^*\)，所减的物理体积密度在整段上恰好相同。它只用于有限盒上的指数和，所有首指数、压强和保标记能量比较仍使用原实表。

有 \(|c_j^*|\le C\Lambda_j\)，以及
\[
                      h_j|c_j-c_j^*|\le e^{C\Lambda_j}.             \tag{O6}
\]
确实把 \(c_j-c_j^*\) 写成 \(\sum_{i=j}^{m-2}16^{j-i}(c_i-c_{i+1}/16)\)，把各项的 \(h_j\) 换成 \(h_i\)，所增误差至多
\(\sum_{l=j}^{i-1} e^{C_0\Lambda_l}C\Lambda_i\)。用 \(\Lambda_l\le\Lambda_j+\sigma(i-j)\)，取固定 \(\sigma_0>0\) 充分小使几何和收敛。以后先用 \(0<\sigma\le\sigma_0\) 下统一的常数。本式不含 \(16^{j-m} h_{m-1}\) 的截尾费。

由 (O6) 及 \(R_j\) 的定义，\(|\mathcal Z_j-h_j|\le e^{C\Lambda_j}\) 在原盒成立。在任何预定正紧盒，向前退固定层以使物理长度在旧单位下均至少一，再由[右方伸长 (3)](../physical-hotrisk106/README.md) 逐轴延长。首指数用 \(b_j\) 及固定早移，额外斜率用 \(|c_j^*|\)，常数项 \(h_j\) 的改变由 (O5) 支付。用固定步长二阶差及 [T9](../physical-flataudit103/TRIANGLE.md)，得
\[
 |\mathcal Z_j(v;S)-h_j|+
 \sum_i(\lambda_{ji}^*)^2e^{v\lambda_{ji}^*}+
 \sum_{\mathbf m_i\ne0}e^{v\lambda_{ji}^*}\le e^{C_I\Lambda_j}.     \tag{O7}
\]
只需 \(j\) 距左端超过固定常数，无需离开右端。对固定正紧空间，若 \(0<v\le1,\ 2^jv\ge C_I\)，则前两项至多
\[
                \exp\{C_I v^{-3}(\Lambda_j+\log(1/v))\}.           \tag{O8}
\]
选择 \(p=\lceil\log_2(C'_I/v)\rceil\)，\(C'_I\) 足够大并把 \(C_I\) 放宽。在 \(j-p\) 层先把时间伸至固定范围的 \(2^p v\)，再伸三边至 \(2^p S\)。后面三步至多已有两根长边作旁观轴，故每次首指数的上端至多 \(C_I4^p(\Lambda_j+p)\)，长度至多 \(C_I2^p\)。用三次 (3) 并合并常数项的变化，得第一项。以 \(v/2,v,3v/2\) 二阶差得第二项。

## 3　只在已经达到指数高度之前执行几何增长

固定 \(\varepsilon=10^{-3}\)。按 [POWER §§3–4](../physical-winaudit107/POWER.md) 两个固定相对窗选定 \(D_0\) 充分大，令 \(\sigma=1/(2D_0)\le\sigma_0,\ B_j^\circ=e^{D_0(\Lambda_j-1)}\)。则
\[
 \begin{split}
 &m/5\le j<m-1,\qquad C_* B_j^\circ\le W_j\le e^{\varepsilon m}\\
 &\hspace{12mm}\Longrightarrow\qquad
 W_{j+1}\ge (6859/4000)W_j,\qquad B_{j+1}^\circ\le e^{1/2}B_j^\circ .
 \end{split}                                                        \tag{O9}
\]
给出使用该稿的三处改动，避免暗用其全尾前提。

1. 实支比较 (P7)–(P8) 只要原首指数 \(a_j(S)\le C_I\Lambda_j\) 及短端 \(a_j(\tau,Y,Z)\le C\tau^{-3}(\Lambda_j+\log(1/\tau))\)。两式用 \(b_j\) 的固定早移或退 \(\lceil\log_2(1/\tau)\rceil+O(1)\) 层即得。每次从 \(S=(1,Y,Z)\), \(Y,Z\in\{1,2\}\) 做单轴伸长。由固定紧盒双向 (R2)，本步 \(W_j(S)\) 在 \(cW_j-C\Lambda_j,\ CW_j+C\Lambda_j\) 之间。两窗中的 \(q\le W_j(S)\le e^{2\varepsilon m}\) 于充分大 \(m\) 成立。取 \(Q_i=16^{i-j}q,\ r_i=Q_i/\Lambda_i\)。至 \(r_*\le r_i<32r_*\) 的停止层只退至多 \(\log_{16}q+O(1)\) 层，所用 \(i\ge m/6\)。移动短端 \(r_i^{-1/5}\ge e^{-2\varepsilon m/5}\)，所以 (O8) 的长度限制及所有固定层移均有余量。没有假设事先已有全段的 \(W\) 上端。
2. (P9)–(P11) 的两张表均用 \(\mathcal Z\)。相邻体积相同，实际半缝比较原式仍成立。其余空间的时间指数上端用 \(a_i-c_i^*V\le C_I\Lambda_i\)，下端无需非负。以 (O7)、(O8) 代 (P5)、(P6)，频率改用 \(-\lambda^*\)。因此 (P9) 的三行和 (P10) 的平方二项式比较不变，停止层的计数仍为 \(C e^{C_{\rm win}\Lambda_i}\)，其中 \(C_{\rm win}\) 在选择 \(D_0\) 前已经固定。由 \(\Lambda_i\le\Lambda_j+\sigma\log_{16}q+O(1)\)，取 \(D_0\ge4C_{\rm win}\) 并增大固定门槛，两窗根数仍为 \(O(W_j(S)^{1/2})\)。
3. (P11) 后的近零泰勒余量使用 (O7) 的平方权，常数项和一次项原样保留。半移差的各个等式仍比较同一个体积，故外推相同。最后保留一根奇标记的下界变为 \(2\exp[-w/2-C\Lambda_j]\)，因 \(\Lambda_j\le1+D_0^{-1}\log W_j\)，而该稿给出的指数严格优于 \(-19W_j(S)/40\)，仍能得到每轴 \(19/20\) 保留率。三次伸长后换时间单位得到 (O9)。

## 4　启动、到达门槛和末端

由 (O4)，指标 \(j\) 满足 \(B_j^\circ>2\) 的总数是 \(o(m)\)。确实每个 \(k_i>(\log2)/D_0\) 的影响距离至多 \(2D_0 k_i\)。在 \(m/4\le j\le m/3\) 选一点 \(B_j^\circ\le2,\ Q_j\to0\)。由 (T9) 取 \(c_{\rm test}=e^{\alpha_j/2}\)，非零动量热和至多 \(C Q_j\)，保留一根奇根知 \(W_j\to\infty\)。若未超过 (O9) 的上端即能启动，因为 \(6859/4000>e^{1/2}\)，一直增长到首次超过 \(e^{\varepsilon m}\)，最晚在 \(m/2\) 之前。

此后不需要再向前追踪更大的窗口。由固定三轴 (R2) 有 \(W_{j+1}\ge c_0 W_j-C\Lambda_j\)，其中 \(0<c_0<1\)。从上端之上走一步至少保留 \(c_0 e^{\varepsilon m}/2\)，因为 \(\max\Lambda_j=o(m)\)。在此下界与上端之间又可用 (O9)，因 \(\max B_j^\circ=e^{o(m)}\)。归纳得 \(j\ge m/2\) 时全体 \(W_j\ge c_0 e^{\varepsilon m}/2\)。同一双向比较伸长不超过两倍，故一直到实端点 \(t\) 都有指数下端。由反证列即得 (O1)。

再用 **原** \(Z\)，不再用任何 \(c_j^*\)。对 \(j\ge m/2\)，正紧盒的对数迹上端 \(K_*=e^{o(N)}\) 来自固定早移、\(Y\le e^{o(N)}\) 及压强单调。按 [WINDOW (12)](../physical-propagate107/WINDOW.md) 的三次半移，取 \(T=W_j^{1/3}\)，有
\[
 |Z_j(T;1,1,1)-Z_j(T/8;2,2,2)|
       \le C\exp(K_*+C T(1+\Lambda_j)-cW_j/T)=o(1).
\]
长轴 \(T/2^i\) 作空间时，(R2) 只付固定左端的 \(O(\Lambda_j)\) 及 \(O(T)\) 倍率，剩余半单位时间换回原长时间后用首指数和 \(K_*\) 支付。另一方面第一项至少 \(e^{Tb_j}\)，第二项由 P3 至多 \(e^{K_*+3Tb_j/4}\)。若 \(Tb_j\ge 4(K_*+1)\) 即矛盾，故 \(b_j\le4(K_*+1)/T\)。再用逐轴压强单调搬到相邻实尺度，证明 (O2)。

这个论证用有限段的一份体积减法替代了旧式 \(h_j|\gamma_j|\) 的末项估计。它只为得到很大的 \(W\) 启动，未在 \(W>e^{\varepsilon m}\) 上假设还能持续增长。
