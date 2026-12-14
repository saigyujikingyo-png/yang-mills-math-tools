# 大根作为一个算子估计

采用 [WILSON](../physical-idemaudit103/WILSON.md) 及 [SHORT](../physical-idemaudit103/SHORT.md) 的热迹、保正转移、固定有限群及整数标记假设。下文不需要跨空间的热谱比较。令
\[
 c=1/4000000,\quad b_B=10+9\log(576B^2/c),\quad
 \lambda_j=\eta e^{-tw_j/2},\qquad B\ge2,\quad t,\eta>0 .
\]
本页加强为
\[
\boxed{\displaystyle
 M(t)\le\frac{256}{c^2}\sum_{\lambda_j\le B}e^{-tw_j}(1-\lambda_j)^2+
 \left(\frac{64 B^2}{c^2}+\frac{48b_B\eta}{c}\right)
       \sum_{\lambda_j>B}\frac{(\lambda_j-1)^2}{\eta^2}.}             \tag{E}
\]
对介于 \(B\) 与 \(\eta\) 之间的大根，主项按 \(\lambda_j^2/\eta\) 计费。固定 \(B\) 时[原式 (9)](../physical-idemaudit103/WILSON.md) 逐根按 \(\lambda_j\) 计费。孤立的最大根在两式中都仍付 \(O_B(\eta)\)。两种系数无须强行排序，可取优。

## 辅助圆与带符号项

记 \(R\) 为原稿辅助概率圆上的正核，\(\|R\|_{\rm op}\le\eta\)，\(S\) 为所有非零圆频率块的 Hilbert–Schmidt 范数平方和。原稿以 \(c\,v/(64WB^2\mu)\) 逐对截断 \(A_0=L f_{xy}\) 得 \(A\)，其中 \(W=9\)，\(\mu,v\) 为角均值和角方差。对称性在交换 \(x,y\) 且角差反号时成立。定义 \(X=RZ,\ Y=2A\cdot Z-R|Z|^2,\ Z=A/\max(R,|A|)\)，三个乘法均逐点，零分母取零。所需的原稿输入为
\[
 cS/2\le H=\|X\|_2^2\le\|A\|_2^2\le S/2,\qquad
 |X|\le R,\quad 0\le Y\le2|A|,\quad \||A|\|_{\rm op}\le b_B\eta .
\]
最后一项是逐点取向量模所得标量核的算子范数。它只用角度平均 \(\overline{|A|}\le b_B\mu\) 支配每个频率块，且 \(\mu\) 为 \(R\) 的角零块。

此段 \(\lambda\) 指辅助核本征值。置
\[
 P_H=1_{\{R>B\}},\quad P_L=I-P_H,\quad
 J=(R-I)P_H,\quad T=R-J,\quad p=\|J\|_2^2,\quad
 \delta_L^2=\sum_{\lambda\le B}\lambda^2(1-\lambda)^2.
\]
则 \(\|T\|_{\rm op}\le B\)，因为高谱在 \(T\) 中被替成一。由带符号三角式
\[
 H\le 2\langle X,(I-R)A\rangle+\langle R^2-R,Y\rangle .
\]
低谱两项合计至多 \(H/2+2\sqrt{2S}\delta_L\)。确实
\(\|P_L(I-R)A_0\|_2\le\delta_L/\sqrt2\)，截断代价
\(B\|A-A_0\|_2\le\sqrt{cS/32}\le\sqrt H/4\)，且 \(\|Y\|_2\le\sqrt{2S}\)。

关键在于第一项的高谱部分。用 \(|J|_{\rm pt}\) 表示逐点绝对值，乘在相邻核之间均为复合。先取绝对值后再分解 \(R\)，有
\[
 \begin{split}
 |\langle X, JA\rangle|
 &\le\langle R,|J|_{\rm pt}|A|\rangle
    =\langle |J|_{\rm pt}R,|A|\rangle\\
 &\le B\sqrt{pS/2}+ b_B\eta\,p .                                  \tag{F}
 \end{split}
\]
第一行只用 \(J\) 实对称和非负积分。第二行中 \(T\) 部分用 Hilbert–Schmidt 范数 \(\||J|_{\rm pt}T\|_2\le B\sqrt p\)，\(J\) 部分用迹范数 \(\||J|_{\rm pt}J\|_1\le p\)。无须假设 \(T,J\) 逐点保正，也没有把逐点绝对值和谱绝对值混用。第二项高谱部分至多
\[
 2b_B\eta\sum_{\lambda>B}\lambda(\lambda-1)\le4b_B\eta\,p
\]
由 \(0\le Y\le2|A|\) 得 \(\|Y\|_{\rm op}\le2b_B\eta\)，再用 \(B\ge2\)。所以
\[
 cS/4\le\sqrt{2S}(2\delta_L+B\sqrt p)+6b_B\eta\,p.
\]
用 \(\sqrt{2S}w\le cS/8+4w^2/c\)，\(w^2\le8\delta_L^2+2B^2p\)，即得 (E) 的辅助核版本。

固定方向、阶 \(q>2N\) 的平移群及 Fejér 阶数 \(N\)，按原两层收敛读出各角块。高谱阈值先避开所有极限 \(\lambda_jc_m,\lambda_j\)。对每个根，固定 \(N\) 令 \(q\) 增大读到其精确整数标记，再令 \(N\to\infty\) 使 Fejér 系数趋一。各和由固定倍数的 \(\sum\lambda_j^2\) 支配。除 \(\eta^2\)，沿 \(d=(1,k,k^2)\) 令 \(k\to\infty\) 读全体非零整三元组。最后由上方取 \(B'\downarrow B\)，使等号归入低组，证明 (E)。原格须提供固定三维模群的联合角色。只有分轴输入时逐轴用式再取并，右端乘三。

## 三次普通热迹的短时间窗

写 \(Z(s)=e^{as}K(s)\)，同一空间读 \(Z_0=Z(t),Z_1=Z(5t/4),Z_2=Z(3t/2)\)，定义
\[
 Q=Z_0-Z_1^2/Z_2,\quad U=Q(Z_1/Z_2)^4,\quad
 R_*=\max\{4,(4U)^{1/3}\},\qquad
 B=\max\{4,\sqrt{R_*(1+\log R_*)/62500}\}.
\]
则
\[
 \boxed{\quad 0\le Z(t)-\Re Z_\theta(t)
 \le 2 e^{at} M(t)\le (1152 B/c^2)\,Q.\quad}                       \tag{G}
\]
确实 \(\eta=(K(5t/4)/K(3t/2))^2\) 时 \(q_0=e^{-at}Q=\sum e^{-tw}(1-\sqrt\lambda)^2\)，而 \(U=\eta^2 q_0\ge\eta^2(1-\sqrt\eta)^2\) 由保留一份真空得到，故 \(\eta\le R_*\)。若另有 \(\eta\) 的上端 \(R_*\ge4\)，也可直接用它。

(E) 低组与 \(q_0\) 对应项的比至多 \(256(1+\sqrt B)^2/c^2\le576B/c^2\)，高组的比至多
\[
 \frac{64B^2+48c b_B\eta}{c^2}
 \frac{(1+B^{-1/2})^2}{B}
 \le \frac{9}{4}\frac{(64+187.5)B}{c^2}
 <576B/c^2.
\]
这里 \(4\le B\le R_*\)，\(b_B\le250(1+\log R_*)\)，且 \(48c\cdot250\cdot62500=187.5\)。两组不交，取较大系数即足够。短窗代价从[原式 (11)](../physical-idemaudit103/SHORT.md) 的 \(O(R_*^{2/3}(1+\log R_*)^{1/3})\) 降到 \(O(\sqrt{R_*(1+\log R_*)})\)。尚未证明可以改成绝对常数。

## 可分辨的正热核对照

取一个单点真空，加 \(D=\lfloor e^{9L/5}\rfloor\) 份扩散圆，能量 \(L+Lm^2\)，\(m\in\mathbb Z\)，令 \(t=1,a=0\)。每块都有正热核和真整动量。此时
\[
 K(1)\sim e^{4L/5},\qquad K(5/4)\sim e^{11L/20},\qquad
 K(3/2)\sim e^{3L/10},\qquad M(1)\sim 2e^{-L/5}.
\]
三读数给 \(Q/K(1)\sim e^{-3L/10},\ U\sim e^{3L/2},\ R_*\asymp e^{L/2}\)。验证 \(Q\) 的抵消可只保留 \(1+D e^{-sL}\) 先化简，分子为 \(D e^{-L}(1-e^{-L/4})^2\)，其余模式对归一差值的贡献为 \(O(e^{-L})\)。原 (11) 明示系数乘 \(Q/K(1)\) 的阶为 \(L^{1/3}e^{L/30}\)，而 (G) 的相对上端为 \(O(L^{1/2}e^{-L/20})\)，趋零。此处对比限定在以这三个 \(Z\) 代入两条明示公式。原来较长的 \(1,3/2,2\) 中心差除 \(K(1)\) 趋一。直和例仅为单截面的传递算子对照，不能提供真实 Wilson 跨形状读数。
