# 剩余变化的秩与全部后验方向

2026-12-17。用 [LV1–8](VECTOR.md)。以下 \(a_j={\bf1}_{A=j}/\sqrt{p_j}\)，\(W(v)\) 是两端号的联合概率矩阵，\(P=\operatorname{diag}p\)，
\[
      G_v=P^{-1/2}W(v)P^{-1/2}=(\langle a_j,e^{-vH_0}a_k\rangle)_{jk},
      \qquad 0\le G_v\le I.
\]
允许以同一行 \(j\) 的固定 \(r\ge1\) 份独立报告 \(\mu_j^{\otimes r}\) 为观测 \(Y\)，记 \(\bar\nu\) 为该实验的边缘。每份可作不同后处理，也可在 \(r\) 份到齐后运算。LV4 用 \(rR\) 个有固定间隔的组，每 \(r\) 个合并取一向量即得 LV8，几何费乘固定 \(r\)。在此步不能把多个快照当作多个独立的原标签。实际取不同物理时刻且满足 TF25 时，首号和同场报告的**联合**分布也可用该积实验替代到 TV 的 \(o(1)\)。这由 CT19–21 保留同号项的外部标签并使用原短组误率得出。若遇位置重合，须先重定整组或直接取同一处的报告。

## 一　一个无须寻找坏号的压缩

取 \(\|\phi(Y)\|\le1\)，令
\[
 V e_j=\sqrt{p_j}\,V_j,\qquad V_j=E_j\phi(Y).
\]
对任意固定 \(\alpha>0\)，令 \(\Pi_\alpha\) 投至 \(VV^*\) 本征值大于 \(X^{-\alpha}\) 的部分。则 \(\operatorname{rank}\Pi_\alpha\le X^\alpha\)，且
\[
 \sup_{0\le v\le C_0v_0}
 \|(I-\Pi_\alpha)V(I-G_v)^{1/2}\|_{\rm HS}^2=o(1).
 \tag{LV15}
\]
即使保留的全部报告中有小部分行集中在同一个球内，此式也适用。特别是若
\(\|\int \phi\phi^*d\bar\nu\|_{\rm op}\le X^{-\alpha}\)，就能去掉投影。

证明。取 \(Z_j=(I-\Pi_\alpha)V_j\)。有 \(\sum p_j Z_jZ_j^*\preceq X^{-\alpha}I\)。应用 LV8 末尾的 TF16 版本于 \(Z\)，在 \(S_X^2\) 外的加权均方变化趋零。令 \(B\) 是全部例外球的代表中心的线性张成（中心同时指输出空间中的像），\(Q_B\) 为相应投影。在例外集内
\[
 \sum_{j\in S_X}p_j\|Z_j\|^2
 \le \operatorname{tr}\!\left(Q_B\sum_jp_j Z_jZ_j^*\right)+o(1)
 \le X^{-\alpha+o(1)}+o(1).
 \tag{LV16}
\]
再用平稳性及
\[
   {1\over2}\sum_{jk}W_{jk}(v)\|Z_j-Z_k\|^2
       =\|(I-\Pi_\alpha)V(I-G_v)^{1/2}\|_{\rm HS}^2 .
 \tag{LV17}
\]
不要求总例外概率趋零。LV15 的基底在运行扩散前确定，可同时用于任意多的上述时长。若要把 \(X^\alpha\) 改成 \(X^{o(1)}\)，对每个固定报告序列取对角线，未给出可预定的亚幂速率。

## 二　矩阵形式的全部后验

令 \(h_i(y)=\Pr(A=i\mid Y=y)\)，
\[
          D_{ij}=\frac{E h_i(Y)h_j(Y)}{\sqrt{p_i p_j}},
                    \qquad 0\le D\le I .
\]
取 \(\phi_i=h_i/\sqrt{2Mp_i}\)。点态范数至多一，\(V=D/\sqrt{2M}\)，二阶矩为 \(D/(2M)\)。由 LV15 和迹 Cauchy，
\[
  M^{-1}\operatorname{tr}((I-G_v)D^2)=o(1),\qquad
  M^{-1}\operatorname{tr}((I-G_v)D)=o(1).                  \tag{LV18}
\]
第二式左边介于零和第一式左边的平方根之间。第一式的权为平方，第二式消掉了平方。两矩阵无需对易。进一步，取 \(L_\theta={\bf1}_{[\theta,1]}(D)\)，每个 \(\theta>0\) 固定，及原号等距嵌入 \(\mathsf A e_j=a_j\)，
\[
 \|{\bf1}_{[\eta/v_0,\infty)}(H_0)\,\mathsf A L_\theta\|_{\rm HS}^2
 \le {\operatorname{tr}((I-G_{v_0})D)\over
                    \theta(1-e^{-\eta})}=o(M)\quad(\eta>0).
 \tag{LV19}
\]
选 \(\eta\to0\) 充分慢，由 (55) 的点规、全格平移不变及双片投影误差和有界，删 \(o(M)\) 维，余空间全部单位向量同时满足可见性与窗口集中。这里的尺度是 \(1/(XL^2\log X)\)，较 (60) 的极慢支再细一档。

相同结论用于真实联合实验，只要 \((A,Y)\) 与上述律相差 \(o(1)\) TV。事实上由 \(\int\sum_i |h_i-h'_i|\,d\bar\nu\le4\,{\rm TV}\)（零分母处任选一概率向量）及 \(\|aa^*-bb^*\|_1\le(\|a\|+\|b\|)\|a-b\|\) 的迹范数版，在共同先验下 \(\|D-D'\|_1/M=o(1)\)。若只知道去掉首号后的联合律近似，则不能仅由该误差作此步。

## 三　条件独立副本与误差

令 \(A^\flat\) 为给 \(Y\) 后独立重抽的号，\(d_Y=\Pr(A^\flat\ne A)\)。边缘近均匀给 \(1-d_Y=\operatorname{tr}D/M+o(1)\)，\(1-p(v)=\operatorname{tr}G_v/M+o(1)\)。故
\[
 d_Y-p(v)= M^{-1}\operatorname{tr}(G_v(I-D))+o(1)\ge-o(1).
 \tag{LV20}
\]
等号附近也有可验信号。若 \(d_Y-p(v)=o(1)\)，则
\[
 \frac{\|D-G_v\|_{\rm HS}^2+
     \operatorname{tr}(D-D^2)+\operatorname{tr}(G_v-G_v^2)}M=o(1).
 \tag{LV21}
\]
直接展开即得。它要求两种号链都逼近投影，并逼近同一投影。由 \(G_{2v}\succeq G_v^2\) 得 \(p(2v)-p(v)=o(1)\)。在 \(v=C_0v_0\) 下还能推出 \(p(v)=o(1)\)。一方面谱权 \(\lambda v_0\) 在紧区间内由
\(e^{-v\lambda}-e^{-2v\lambda}\) 控制 \(1-e^{-v\lambda}\)，另一方面无穷远逃逸的归一权可由 EX96 去掉。定量地，对固定 \(T>0\) 有
\[
  p(v)\le e^{C_0 T}[p(2v)-p(v)]+C/T+o(1)                  \tag{LV22}
\]
（EX96 取 \(R=\sqrt X\)，乘 \(\ell\)）。因此固定正换号概率时，不能用接近等号来放松 LV14 的后验读数。

熵也有无维读数
\[
 H(A\mid Y)\ \ge\ 2\log 2\ d_Y\ \ge\ 2\log 2\ p(v)-o(1).
 \tag{LV23}
\]
二元时用 \(h(x)\ge4x(1-x)\log2\)，可由 \(h((1+t)/2)=\log2-\sum_{j\ge1}t^{2j}/(2j(2j-1))\) 得出。一般情形拆首原子与余下两组，余下的条件熵乘余质量，碰撞亏量的余项只乘余质量平方。常数在公平二元分布达到。

## 四　对接两张有限表时的厚度

[XS3–9](../physical-sections179/README.md) 中先把 \(B\) 按与 \(A\) 的 \(O(1/X)\) 误差换回。用 XS9 证明里的两带条件乘积比较，就能在本页的 \(r=2\) 使用 \(E=(E_-,E_+)\)。对 \(B\) 给的先验可能有小于 \(1/(2X)\) 的值。按 XS3 删去 \(|Xp_j-1|>X^{-1/4}\) 的 \(o(X)\) 行列。它们在正收缩的迹中占 \(o(X)\)，将这些行列补零造成的差矩阵也只有 \(o(X)\) 秩、范数至多二。其余归一系数按相对 \(o(1)\) 改变，去归一后用上面联合 TV 的论证。故二表归一迹范数差趋零。对固定正整数 \(s\)，用
\(0\le l_s(D)=I-(I-D)^s\le sD\)，
\[
 M^{-1}\operatorname{tr}l_s(D)
   \le M^{-1}\operatorname{tr}G_v+
          (s/M)\operatorname{tr}((I-G_v)D)
   \le 1-p(v)+o(1).
\]
归一迹范数误差至多放大 \(s\) 倍。因此 XS8 中 \(D_*/(k\ell^2)\to\infty\) 可以放宽到 LV1，\(\gamma\) 仍与 \(s\) 无关。这里保留两带乘积比较，没有把 XS9 的一带 Hellinger 结论直接改成有界向量结论。若对任意两张实测表另加抽样误差，仍须按 XS 规定的分母给出误差界。
