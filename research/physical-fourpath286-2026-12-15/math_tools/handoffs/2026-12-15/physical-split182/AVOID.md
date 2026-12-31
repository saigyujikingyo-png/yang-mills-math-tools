# 对数次观测全部未命中的概率

2026-12-17。以下使用同一普通 S1 无界支的实际正时间核。先给出一个比固定次条件近积多的结论。条件号在某个读法上有固定正的命中率时，沿一段任意短、但固定正宽的原场同时移动两张截面，放 \(O(\log X)\) 份同读。**该类号而一次未中的总原概率至多 \(X^{-1+o(1)}\)**。这是对全部该类号的原权积分。未对单个稀号给一致速率。

## 1　所用谱和正号

沿 [XL1–4](../physical-slab180/README.md) 的原历史、整步和两限。空间 \(u(4,8,32)\) 只用于给出 \(X=K(1)^2/K(2)\to\infty\) 和普通 S1 条件。下述传递沿实际工作方盒，四周长同为 \(16u\)，在本页计为一。其 [B1–3、B11、B18](../physical-bands140/README.md) 输入按 [XD 普通轴](../physical-diagonal176/CUTS.md) 取同一号表。用 \(W_s\) 表示该轴调平后的正核，\(s=1/4\)，\(W_t\) 正根为 \(\exp(t\lambda)\)。记 \(l=\log M,\ M=X+O(1)\)，\(L\) 仍指格周。用 \(P\) 表示 \(\lambda\ge-1\) 方向，允许原输入的有限删根。以下 \(\|\cdot\|_2\) 对算子为 HS 范数，未标下标的算子范数为谱范数。所需的估计是
\[
 \begin{gathered}
 \sup\lambda=O(1),\quad \operatorname{rank}P=X+O(1),\quad
 \sum_P\lambda^2=O(1),\quad
 \|W_t-P\|_2^2\le C\exp(C/t^3),\\
 H_i=W_s\circ{\bf1}_{a=i},\qquad
 P_i=f_i\otimes f_i,\quad f_i\ge0,\quad\|f_i\|_2=1,\quad
 H_i f_i=\lambda_i' f_i,\quad\lambda_i'>1/2,\\
 \sum_{\rm good}\|H_i-P_i\|_2^2+
 \sum_{\rm bad}(1+\|H_i\|_2^2)+
 \|W_s-\sum_i H_i^2\|_2^2=O(1).
 \end{gathered}                                                    \tag{SP1}
\]
\(\circ\) 为核的逐点乘积，\(H_i^2\) 为算子平方。好号即 B18 之前的秩一号，坏号总质量 \(O(1/M)\)。只在固定正时和一次 \(t\asymp l^{-1/4}\) 用第一行的 HS 界，符合 B1 的最短步要求。以下所有 \(W_t\) 均在原格实际步数取值。

设 \(G=\sum_{\rm good}P_i\)。由 \(\sum H_i^2\preceq CI\) 及 \(\lambda_i'>1/2\)，得 \(\|G\|\le C\)。前一条亦可将 \(\sum\|H_i v\|^2\) 逐点上控为 \(\|W_s|v|\|^2\)。把 \((H_i)_i,(P_i)_i\) 作为列算子，坏号的 \(P_i\) 暂置零。两列算子范数有界，列差 HS 范数有界，故两 Gram 之差 HS 范数有界。由 SP1，
\[
 \|P-G\|_2^2=O(1),\qquad
 \sum_{i\ne j}\langle f_i,f_j\rangle^2
       +2\sum_i\|(I-P)f_i\|^2=O(1),\qquad
 \sum_i\sup_{0\le t\le1}\|(W_t-I) f_i\|^2=O(1).              \tag{SP2}
\]
后两式只计好号。第二式展开 \(\|P-G\|_2^2\) 并用 \(\operatorname{rank}P-\#\mathrm{good}=O(1)\)。第三式在 \(P\) 上按谱逐点用 \(C|\lambda|\) 控制 \(e^{t\lambda}-1\)，再用 \(G\preceq CI\)。在补空间直接用第二式。零步取恒等，永久零根在正步不贡献。

## 2　短步只付一次低谱例外

取实际半步 \(b\asymp l^{-1}\)，常数任意先固定。固定 \(0<\eta<1\)。令 \(Q\perp P\) 为补空间内 \(W_b\) 根大于 \(\eta\) 的投影。其上 \(\lambda\ge-C_\eta l\)。用 SP1 的 \(t\asymp l^{-1/4}\) 得
\[
        \operatorname{rank}Q\le\exp(O_\eta(l^{3/4}))=M^{o(1)} .       \tag{SP3}
\]
对各好号独立选任意可测乘子 \(0\le h_i\le1\)。有
\[
 \sum_i|\langle v,h_i f_i\rangle|^2
    \le\langle |v|,G|v|\rangle\le C\|v\|^2,
 \qquad
 \sum_i\sup_{0\le h\le1}\|Q(h f_i)\|^2\le C\operatorname{rank}Q.       \tag{SP4}
\]
将第一式用到 \(Q\) 的一组正交基再取各号上确界。这里允许每个号、每一步都按全修正向量重新挑 \(h\)，没有对所有可能报告作并集。

因 \(f_i\ge0\)，
\[
 \|(I-P_i)P(h f_i)\|
 \le\|(P-G) h f_i\|+
        C\left(\sum_{k\ne i}\langle f_k,f_i\rangle^2\right)^{1/2}.
\]
第一项按 SP4 首式对 \(P-G\) 作 HS 求和。合并 SP2–4，存在非负 \(d_i\)，使
\[
 \begin{split}
 \sum_i d_i^2&\le\exp(O_\eta(l^{3/4})),\\
 \sup_{0\le h\le1}\|(P+Q-P_i) h f_i\|
       +\sup_{0\le t\le1}\|(W_t-I)f_i\| &\le d_i .
 \end{split}                                                       \tag{SP5}
\]
这里 \(P+Q-P_i\) 不必是投影。用 \(P_iP-P_i\) 的范数至多 \(\|(I-P)f_i\|\)。

## 3　两张同时走，保留任意联合事件

写 \(\psi_i=f_i\otimes f_i\) 为两张片的单位向量，\(\mathcal W_t=W_t\otimes W_t\)。对 \(0\le v\le\psi_i\)，有
\[
  \|((P+Q)^{\otimes2}-P_i^{\otimes2})v\|\le2d_i.                   \tag{SP6}
\]
先逐个固定第二变量，对第一变量除去 \(f_i\) 的第二因子后按 SP5；再调换，零点处取零。用两项望远镜，每项另一因子都是收缩。这里未随另一坐标的全谱重数收费。于是对 \(0\le v\le\mathcal W_t\psi_i,\ t\le1\)，
\[
 \|\mathcal W_b v\|
 \le e^{Cb}|\langle\psi_i,v\rangle|+
            C d_i+\eta e^{Cb}\|v\| .                              \tag{SP7}
\]
将 \(v\) 裁到 \(\min(v,\psi_i)\) 的误差由 SP5 至多 \(C d_i\)，故可在低谱部分用 SP6。其余至少有一因子的根至多 \(\eta\)，给末项。这个裁剪仅用于比较，不改变路径积分中的实际向量。

对逐号指定的两片事件 \(E_i\)，写
\(\theta_i=\|\mathbf1_{E_i}\psi_i\|^2\)。取固定 \(0<\delta<1\)，只看 \(\theta_i\ge\delta\) 的号。在两条同向等长开弧上，取 \(2n\) 个中心读数，首末留半步 \(b\)，相邻距 \(2b\)，全长 \(4nb\) 逼近预定正宽 \(w\)（可从下取整）。令
\[
         K_i=\mathcal W_b{\bf1}_{E_i^c}\mathcal W_b,\qquad
         u_j=K_i^j\psi_i,\quad 0\le j\le n .
\]
真短步逐点非负给 \(0\le u_j\le\mathcal W_{2jb}\psi_i\)，逐步取 \(v={\bf1}_{E_i^c}\mathcal W_b u_j\) 于 SP7。Cauchy 给
\[
 \|u_{j+1}\|\le e^{2Cb}(\sqrt{1-\delta}+\eta)\|u_j\|+Cd_i .
\]
先取 \(\eta=(1-\sqrt{1-\delta})/4\)，再令 \(n=\lceil C_\delta l\rceil\)，取 \(C_\delta\) 充分大。充分晚有固定收缩，\(n\) 步首项至多 \(M^{-1}\)。因此在开弧两端各乘 \(f_i\)，两条弧全部未中的未归一质量为
\[
          \langle\psi_i,K_i^{2n}\psi_i\rangle
              =\|u_n\|^2\le C_\delta(M^{-2}+d_i^2).               \tag{SP8}
\]
无需把这些密集读数替换为独立采样。若两片事件依赖片上的任意联合坐标，本证不变。

## 4　装回同一原圆

固定 [CR1–6](../physical-cross181/ROOT.md) 的 \(Y=a(Z_{3/8},Z_{5/8})\)。两弧在 \(-1/8,+1/8\) 各加同一小区间 \(I\subset(0,1/32)\) 得到。全长和起点按实际步微调。相应的两张原片取 \(E_i\) 时仍用同一参考坐标。对 SP8 的 \(2n\) 次检查有
\[
 \boxed{\quad
 \rho\{Y\ {\rm good},\ \theta_Y\ge\delta,\
                 \text{全部未中 }E_Y\}\le M^{-1}\exp(O_{\delta,I}(l^{3/4})).
 \quad}                                                           \tag{SP9}
\]

确实，固定分点只取这两段的端点、远号两片和为使所有间隔至多 \(1/4\) 所需的常数个额外点。保持两段内部完整，不在远号两片之间另插点。按 B18，给出号和这些分点的原联合律到好号等权、各点独立 \(f_i^2\) 的平方 Hellinger 距离为 \(O_I(1/M)\)。各段内补同一真实条件桥，距离不增，任一事件的原概率至多比较概率的两倍加 \(O_I(1/M)\)。比较律下，每一所用开段两端密度为 \(P_i(x,y)^2\)。在 \(W_w(x,y)\ge P_i(x,y)/2\) 上它至多为 \(2P_i(x,y)W_w(x,y)\)。余处两个端点的总漏量按号求和至多
\[
 4\sum_i\|W_w\circ{\bf1}_{a=i}-P_i\|_2^2=O_I(1)
\]
由 SP1 及固定正宽 \(w\) 的 HS 界。两段都保留时乘四，用 SP8 再按 SP5 求和除好号数。证毕。对坏号可另外付 \(O(1/M)\)。同一证明在常数个预定分离区间同时要求各有一次命中，取失败并集即可。

另将两张原参考片本身列入固定分点，不需任何密集读数，则
\[
 \rho\{Y\ {\rm good},\ \theta_Y<\delta,\ E_Y\text{ 在参考片发生}\}
                  \le 2\delta+O(1/M).                           \tag{SP10}
\]
本页只用原时间传递，不用辅助 \(H_0\)。正性用于逐点支配 SP4 和每轮插入后的 SP7–8。只给热谱及谱秩不足以保证这两步。在无谱分离的物理模型里，SP1 的全表 HS 误差、SP3 的补空间有效维数都要重新检验。
