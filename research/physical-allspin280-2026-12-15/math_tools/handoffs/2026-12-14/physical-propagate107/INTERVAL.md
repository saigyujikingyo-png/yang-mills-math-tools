# 任意一段上的读数和没有对数除数的级数

取 [PREFIX](PREFIX.md) 和 [WINDOW](WINDOW.md) 的同一上游实表、普通 \(S_*=(4,8,32)\) 与 \(u_n=2^n u_0\)。本页均在**没有严格初值**的反设下给出必要条件。记 \(Y_i=\log X_i\)。常数与整段的位置和长度无关。

## 1　局部上端

存在常数 \(C\)，使每段 \(I=\{a,\dots,b-1\}\) 都有
\[
             |I|\le C\left(1+\max_{i\in I} Y_i+
                              \sum_{i\in I}\log U_i\right),
                        \qquad U_i=1+X_iJ_i.                       \tag{24}
\]
若段内只读 \(u_i^\circ\) 或 \(v_i\)，按 [PREFIX (23)](PREFIX.md) 可在末项将 \(U_i\) 换为 \(1+u_i^\circ\) 或 \(1+v_i\)。\(Y_i\) 仍用原短圆四次迹。

**证明。** 若不存在这样的常数，取段长 \(N=b-a\to\infty\)，使
\[
       \max_{i\in I}Y_i+\sum_{i\in I}\log U_i=o(N).
\]
按段内下标 \(j=i-a\) 重编号为 \(0\le j<N\)，长度单位仍是原 \(u_{a+j}\)。下文只在本段用下标 \(j\)。所有 \(0\le j<N\) 上 \(\log h_j\le Y_j=o(N)\)，\(d_j\le C+\log U_j=o(N)\)。令
\[
 L_j=1+\max_{i\in I}\{\log U_i-\sigma|i-j|\},\quad
 R_j=e^{D(L_j-1)},\quad \sigma=1/(2D),
\]
这里最大值也按重编号。\(D\) 按 [PREFIX §1](PREFIX.md) 的两个固定窗选，以下用到的常数需在 \(0<\sigma\le\sigma_0\) 上一致，再决定 \(D\)。

**初端、末端和紧形状。** 由 [P3 的首根上端](../physical-winaudit107/POWER.md) 有 \(a_0(S_*)\le(81/943)Y_0=o(N)\)。[SLIT (13)](SLIT.md) 向后迭代给
\(a_j(S_*)\le 2^{-j}a_0(S_*)+C L_j\)，因为 \(L_{j-h}\le L_j+h\)。于是 \(j\ge N/40\) 时任一固定紧空间上的 \(a_j(S)\le C_I L_j\)，这里 \(C_I\) 中的 \(I\) 仅代表所选紧形状范围。每次只需一次固定的向前平移、逐轴压强单调及共同的 \(u_n^4\) 倍率。不能用第零层的压力对所有实空间先给固定上端。

按 [PREFIX §1](PREFIX.md) 的 (P4) 截尾法，利用 \(16^{-N/10}e^{o(N)}\to0\)，可在
\(N/20\le j\le 4N/5\) 上用 [POWER (P5)](../physical-winaudit107/POWER.md) 的紧盒估计。空间和时间下端移动时只需在 \(N/10\le j\le4N/5\) 上，且下端至少为 \(2^{-N/40}\)；(P6) 的证明至多退 \(N/40+O(1)\) 层，故仍可用。各处取整引起的固定层差可用已有余量吸收。

**排除过高能量。** 对 \(N/6\le j\le3N/4\) 有
\[
              \max_j\log(2+W_j)=o(N).                             \tag{25}
\]
如有奇谱在一处缺位，按 [PREFIX §1](PREFIX.md) 已有严格初值。其余情形，\(H_j=h_j+e^{C L_j}=e^{o(N)}\)。无初值的立方伸长给 \(b_j\ge c H_j^{-9}\)，长时的三次半缝给
\[
 e^{Tb_j}(1-C H_j e^{-Tb_j/4})
       \le C H_j e^{C T L_j-c' W_j/T}.
\]
这两式都只用第 \(j\) 层的紧形状和任意长轴上的真实转移，不依赖第 \(j\) 层之外已知的 \(W\)。因此 \(W_j\ge e^{\eta N}\) 在任一固定 \(\eta>0\) 下都不可能，取 \(T=W_j^{1/3}\) 即可。固定紧空间上的对应上端也有 (25)，用 (R2) 只加 \(O(L_j)\)。

**移动窗不会出段。** 对 \(N/4\le j\le3N/4\) 的两次数值 \(q\) 用 [POWER §3–4](../physical-winaudit107/POWER.md)。至停止层以前共退至多 \(\log_{16} q+O(1)=o(N)\) 层，\(r_m=16^{m-j}q/L_m\le q\)，故移动左端 \(r_m^{-1/5}\ge e^{-o(N)}\)，满足刚才的限制。原 (P7) 的三次比较只需起点及左端的压强，各自以就近的层估计。没有再用整条历史上的 \(W_j=O(16^j)\)。于是 [PREFIX §1](PREFIX.md) 在该中段的启动和向后增长逐项成立。若 \(N/4\le j\le N/2\) 上存在 \(W_j>C_1 R_j\)，至 \(3N/4\) 就违反 (25)。

故在 \(N/4\le j\le N/2\) 上有 \(X_jJ_j\ge e^{-C R_j}\)。按 [PREFIX §2](PREFIX.md) 的并集估计，\(R_j>2\) 只占 \(o(N)\) 个点。余下至少固定比例的点 \(\log U_j\) 有统一正下端，矛盾，得到 (24)。

这个证明也保留了反设下的矩形比和奇动量。若只要求
\(\max_{i\in I}(Y_i+\log U_i)=o(|I|)\)，则 (25) 及 [PREFIX (20)](PREFIX.md) 在上述中段成立，后者的 \(R\) 只看段内。以上不需要提前知道常数 \(C_1,D\)。

## 2　逆热秩逐段相加

写 \(z_i(t)=\log Z_i(t;S_*)\)，置
\[
  j_i=\tfrac12z_i(1)-\tfrac{31}{32}z_i(16)+\tfrac{15}{32}z_i(32),
                   \qquad j_i\le J_i\le16 j_i/15 .
\]
用[第 106 轮的总变差 (8)](../physical-thermalflow106/PREFIX.md)。则
\[
                  \boxed{\ \sum_{i<N} X_i^{-1}
                       \le C\left(1+\sum_{i<N} j_i\right).\ }      \tag{26}
\]
证明如下。从未读的第一个点开始，取直到 \(Y_i\) 离起点值 \(y\) 超过一之前的最长段。新段从首个超界点再起。每次重新开始前从前段起点至新起点的总变差至少一，这些步不交。因此段数至多 \(1+\sum_{i<N-1}|Y_{i+1}-Y_i|\)。在每段上用 \(Y\le y+1,\ X^{-1}\le e^{1-y},\ \log U_i\le X_iJ_i\)，(24) 给
\[
       \sum_{i\in I}X_i^{-1}
        \le C\left((2+y)e^{-y}+\sum_{i\in I} j_i\right).
\]
各 \(y\ge0\)，相加得 (26)。原[第 106 轮 (9)](../physical-thermalflow106/PREFIX.md) 的 \(1+\log X_i\) 除数已消去。若在同一前缀列上 \(\max X_i=O(N^{1-\gamma})\)，\(0<\gamma\le1\)，则 \(1+\sum j_i=o(N^\gamma)\) 足以验收。只给一个时长比而没有 \(X_i\) 时可用下一节。

## 3　精确对数界点及级数

令 \(\lambda=4784/1647\)，
\[
 \Phi(j)=\tfrac{15}{32}(e^{32j/15}-1),\qquad
 \Psi(j)=\min\{(880/287)j,\ (2591/1000)\Phi(j)\}.
\]
任取固定 \(0\le\theta\le1\)，写 \(G_N=\sum_{i<N}[(1-\theta)\lambda j_i+\theta\Psi(j_i)]\)。无严格初值要求
\[
                  \boxed{\qquad\sum_{N\ge1}e^{-G_N}<\infty .\qquad}      \tag{27}
\]
所以 \(G_N-\log N\to+\infty\)，并且在 \(G_N\le\log N+\log\log N+O(1)\) 最终成立时亦可直接验收。特别地
\[
 \liminf_{N\to\infty}\left[
       \sum_{i<N}J_i-\frac{1647}{4784}\log N\right]<\infty
                \quad\Longrightarrow\quad
           \inf_\xi\Delta_\xi>0
\]
在原相条件下成立。这里下极限可为负无穷。若 \(j_i\to0\)，还可用 \(\theta=1\) 和 \(\Phi\) 的实际费用。没有仅凭 \(j_i\to0\) 抹去 \(\sum j_i^2\)。

同一 (27) 适用于[同体积比前缀 (F1)](../physical-winaudit107/PREFIX.md) 的 \(G_N\)，即
\[
 \begin{split}
 D_{i,s}&=\log Z_{i+1}(s;S_*)-\log Z_i(16s;S_*),\\
 G_N&=\frac1{2\beta_*}\max_{0\le n\le N}\sum_{i<n}(2D_{i,1}-D_{i,2}),\\
 \beta_*&=1868/2093\ \text{或在 }J_i\to0\text{ 时为 }3313747/3536715.
 \end{split}
\]
\(\beta_*\) 是比较常数，勿与裸参数混淆。特别 \(\sum_{i<N}D_{i,1}\le\beta_* \log N+O(1)\) 在无穷多个 \(N\) 上成立也足够。

**证明。** 分别沿用[第 106 轮 PREFIX §4 至 (17)](../physical-thermalflow106/PREFIX.md) 和 [同轮另一篇 PREFIX §3](../physical-winaudit107/PREFIX.md) 的吸收步骤。这里只重述需要的输出，替换原来按整数段长度乘 \(1+k\) 的最后一步。所有量在一个有限前缀内操作。

* 以 \(k=\lfloor G_n\rfloor,\ l=\lfloor T_n\rfloor\) 切段，\(T_n\) 是相应证明中非负 \(\tau_i\) 的累加，\(l\le C(1+k)\)。矩形比还以 \(\lfloor\sum_{i<n} j_i\rfloor\le C(1+k)\) 切段。每个指标组至多一条段，大费用再切成固定有限条。所有这些结论含未结束的末段。
* 每个子段 \(I\) 舍去两端至多 \(C(1+k)^2\) 个点，剩下 \(I'\)。若非空，则
\[
 \sum_{i\in I'}e_i\le C\big(e^{-2k}+\sum_{i\in I}\tau_i\big),
 \qquad
 \sum_{i\in I'}j_i\le C\big(e^{-2k}+\sum_{i\in I}\tau_i\big).     \tag{28}
\]
  \(e_i\) 为 [GEO (7)](../physical-thermalflow106/GEO.md) 的误差。第二式直接保留原吸收迭代的 \(M_r\)，它是 \(j_i+B_i^\circ\) 的和，末步再删点只会减小。这里 \(I\) 中的求和只含分段内部的步 \([a,b)\)，不计跨界的最后一跳。
* 各 \(Y_i\) 与对应势 \(V_i\) 相差至多 \(C e_i\)，且 \(V_i\le C_0+k-l\)。由同一段 \(\sum_{a\le i<b}\tau_i\le1\) 及 (28)，有
\(Y_i\le C_2+k-l\) 于整个 \(I'\)。由于 \(Y_i\ge0\)，非空时必有 \(l\le C_2+k\)。

现在直接在 \(I'\) 使用 (24)。无需再删去 \(e_i\) 超过 \(e^{-k}\) 的位置。由
\(\log U_i\le e^{Y_i}J_i\le(16/15)e^{C_2+k-l}j_i\)，得
\[
        |I'|\le C(1+k)+C e^{k-l}\big(e^{-2k}+\sum_{i\in I}\tau_i\big).
\]
乘 \(e^{-k}\) 后，所有端部、第一项及 \(e^{-2k}\) 误差，按每个 \(k\) 至多 \(O((1+k)^2)\) 段求和均可和。对固定 \(l\)，所有这些段的内部 \(\tau_i\) 之和不超过一，因为两端 \(T\) 在同一个单位区间，且步不交。余量按 \(\sum_l e^{-l}\) 可和。得不随前缀变化的总上端，即 (27)。非减 \(G_N\) 下，\((N/2)e^{-G_N}\) 由级数后半段上控。两个界点推论分别来自此事实和 \(\sum (N\log N)^{-1}=\infty\)。

**反向检验。** 在纯标量列 \(G_N=\log(N+2)+\log\log(N+2)\) 上，旧的带 \(1+G_N\) 除数的级数收敛，(27) 发散。这仅核对检验强弱。质量结论仍以真实 Wilson 条件和 [BRIDGE](../physical-roofaudit100/BRIDGE.md) 为前提。

## 4　任意段只付左端一次

对 \(I=[a,b)\) 另有两个方便的结论
\[
 \begin{split}
      b-a&\le C(1+Y_a+\sum_{a\le i<b}\log U_i),\\
      \sum_{a\le i<b} X_i^{-1}
          &\le C\left[(1+Y_a)e^{-Y_a}+\sum_{a\le i<b}j_i\right].
 \end{split}                                                       \tag{29}
\]
第一式由[两体积比较 (T2)](../physical-winaudit107/TWO.md) 在段内逐步求和，
\(\max_I X_i\le X_a+C\sum_I X_i J_i\)。用 \(X_a\ge1\)，
\(1+C\sum s_i\le\prod(1+C s_i)\) 及 \(\log(1+Cs)\le C\log(1+s)\) 于 \(C\ge1,s\ge0\)，代入 (24)。

第二式仍按 §2 切段。第一段只付 \(C(2+Y_a)e^{-Y_a}\)。每次起新段，从前段起点 \(p\) 到新起点 \(q\) 有 \(|Y_p-Y_q|>1\)。若 \([p,q]\) 内一处 \(J_i\) 超过固定小阈值，便直接付一次常数。否则每步由[两体积 (T3) 的证明](../physical-winaudit107/TWO.md) 有
\[
           |Y_{i+1}-Y_i|\le C(J_i+J_{i+1}).
\]
这里只需局部代数，因 \(|Y_i-\log h_i|\le2J_i\) 来自 \(z_i(2)\) 的割线余量。故这段也有 \(\sum_{p\le i\le q} j_i\ge c\)。相邻段仅共用一个端点，给 (29)。注意末点 \(q\) 仍在原来的 \(I\) 中。

**从原表的一个量看两种衰减。** 令 \(B_i^{\rm emp}\) 是任意已证上端，满足 \(X_iJ_i\le B_i^{\rm emp}\) 于所选实表。第一式中替换右端仍真。若
\[
            \frac{1+\log X_{a_k}+
                 \sum_{a_k\le i<b_k}\log(1+B_i^{\rm emp})}{b_k-a_k}
                \ \longrightarrow\ 0 ,
\]
则有严格初值。位置 \(a_k\) 不要求从零开始。第二式类似，可将左边换成下端、右边换成上端。没有假设不相交的多段可以共享独立统计误差。

## 5　另外四种空间和十六倍时长

[小空间审计 (A2)–(A12)](../physical-prefixaudit107/README.md) 给出 (24) 的另四份几何。以 \(S=(2,4,c),\ c=32,16,8,4\) 为固定参考，将 \(Y_i\) 换为本空间的 \(\log X_i\)，\(U_i\) 换成 \(1+X_iJ_{i,16}\)。核对任意段的接口如下。

1. 同一 \(I\) 的反例列自动给 \(\max Y_i=o(|I|)\) 和 \(\max\log U_i=o(|I|)\)。故其 (A11) 的 \(h_i\le X_i\) 直接有上端。初层压强由该稿的 \(\zeta\le3/8\) 给 \(a_0\le(3/5)Y_0\)。该稿 §4 的收缩在 \(j\ge N/40\) 同样给固定紧盒首指数 \(O(L_j)\)。
2. 从 (A11) 末端至 \(9N/10\) 的余项按 \(16^{-N/10}e^{o(N)}\) 消失。该稿的 56 形状闭包只移固定多层，122 须加同稿已控的形状 \([2223]\)。(25) 只用了此刻已取得的立方上端，所有移动长度于是仍在 §1 允许的段内。(A12) 及并集比较给 (24)。
3. 因同一截面的 (A3)–(A6) 只改变 \(\log U_i\) 的固定倍数，(24) 也可用
\[
         U_i=1+Q_i,\qquad Q_i=\frac{s_i-r_i^2}{r_i^3},\quad
               r_i=\operatorname{Tr} A_i^4,\quad
               s_i=\operatorname{Tr} A_i^6 .                     \tag{30}
\]
   由 (A11)，若只给 \(Y_a=o(N)\) 及 \(\sum_I\log U_i=o(N)\)，则 \(\max_I h_i\le h_a+N e^{o(N)}\)，又 \(\log(X_i/h_i)\le d_{i,32}\le C L_i\)，所以 \(\max_I Y_i=o(N)\)。这也证明 (29) 第一行对这些几何成立。没有要求 \(U_i\) 的原热概率在不同空间相同。

最后，在 \(235=(4,8,32)\) 和 \(125=(2,4,32)\) 两种几何上取十六倍的对径 \(J_i\)。定义 \(G_N\) 为[第 106 轮 (61)](../physical-thermalflow106/PREFIX.md) 的实际非减和。该页在小 \(J_i\) 上有严格余量，在大 \(J_i\) 上由 \(J_i\le(8/7)j_{i,16}\) 及 \(J_i\ge j_{i,16}\) 分段，仍有 (28)。在短行 \(e_i\) 里已包括相应的 \(Y_i\)。用刚证的 (24) 替换该处整数段长度，就得到 (27)。特别在无严格初值时分别必有
\[
 \sum_{N\ge1}\exp\!\left[-\frac{208}{69}
                    \sum_{i<N}J_{i,16}(235)\right]<\infty,\qquad
 \sum_{N\ge1}\exp\!\left[-\frac{268}{175}
                    \sum_{i<N}J_{i,16}(125)\right]<\infty.        \tag{31}
\]
没有把这个常数用到 \(124,123,122\)，也没有对 \(j_{i,16}\) 与 \(J_{i,16}\) 直接取等。
