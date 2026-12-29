# 在同一张总作用量壳上计数

2026-12-17。下文用原作用 \(S\) 及其扩散归一，见 [INPUT](../physical-stride168/INPUT.md)。全篇限 [QT31–38](../physical-quarter169/SLOW.md) 的普通 S1 无界支，四边 \(L\) 格、\(8\mid L\)，\(La_{\rm lat}=16u\)。\(X\to\infty\) 仍取自同一历史空间 \(u(4,8,32)\)。设
\[
 V=L^4,\qquad \ell=\log X,\qquad D_*=XL^2\ell,\qquad J=\{1,\ldots,M\},\quad M=X+O(1).
\]
原硬号 \(A\) 同 CF1，\(I_j=1_{\{A=j\}}\)，\(p_j\in[3/(4M),5/(4M)]\)。所有时间均指格上辅助更新。以下不改变任一原圆的周期、测度或格距，副本数可在每个有限格重新选择。

## 1　要排除的歧义

原两份核 (29) 保总作用量。QT34 在典型壳的并集上有很多慢方向。只凭那个结论，一张壳可能只见到少数号，整个空间的维数来自沿守恒参数换号。以下用额外的独立同长真圆把这个推脱空间压小。只以**总作用量**为条件，不用任何微正则正则系综等价、不用比热上端。所用事实是，给了任意对称条件，副本的顺序仍完全随机。后文还给出只取两份时需要另查的量。

取偶数 \(n\ge2\)，给 \(\rho^{\otimes n}\) 上的
\(Y=\sum_{i=1}^n S(U_i)\) 作正则条件化，记为 \(\rho_y\)，\(P_Y\) 是 \(Y\) 的真分布。固定一张非空整色 \(C\)，\(T_C=K_{\diamond,C}\)。每一步独立均匀选完美匹配 \({\cal M}\)，
\[
 T_n={1\over(n-1)!!}\sum_{\mathcal M}\ 
       \bigotimes_{\{i,k\}\in\mathcal M}(T_C)_{ik},\qquad
 T_{n,y}=T_n\ \text{在 }\rho_y\text{ 的限制}.                 \tag{XC1}
\]
每对各边仍只固定自身的两边作用和。一步成本是每份一道 (29)。用不用中间整色没有改变两边联合条件期望的归一。核正自伴、保正、与全部置换交换，且与 \(Y\) 的所有乘法投影交换。由真条件核分解，各结论可同时限到几乎每个 \(y\)。下文的高概率是对 \(P_Y\)，绝不对每个数值 \(y\) 承诺。

由 [D2](../physical-dirac168/REPLICA.md) 与正收缩张量化，
\[
 0\le I-T_n\preceq10\sum_{i=1}^n (G_{\rm hb})_i.                 \tag{XC2}
\]
\(G_{\rm hb}\) 为各正边单位速率的完整热浴生成元。右端通常不保 \(Y\)，XC2 只能先在原律用。每个固定函数都被每种匹配固定，特别被匹配内任一对的 \(T_C\) 固定。该整色核固定空间又包含在 [SC4](../physical-scales159/README.md) 的预选一根 \(e\in C\) 两边交换核的固定空间内。记 \(P_\infty\) 为 \(T_n\) 的固定投影。对任意交换 1、2 反号的有限向量表 \(B\)，有
\[
 \mathbb E\|P_\infty B\|^2\le 2e^{-cV}\sup_U\|B(U)\|^2.         \tag{XC3}
\]
这是一次收费，和列数无关。逐列投影后，固定其余所有副本，SC4 证明中的共同好集上投影恒零。其余处用马尔可夫平均的向量上确界收缩。若使用不含 \(1,2\) 这一对的固定匹配，这一步没有给出相同保证。

## 2　一个有界的单份单位向量

取 [EX115–116](../physical-press169/FOUR.md) 的好号 \(\mathcal J\)，平台 \(h_j\in[0,1]\)，不同号逐场不同时为正，异常概率 \(O(1/X)\)，\(\#(J\setminus\mathcal J)=O(X^{7/10})\)。按 QT37 令 \(v=e^{-t_0H_0}h\)，\(t_0=\max(1,2\log(1+\beta)/\tau)\)。由 [OD51](../physical-order166/README.md) 对 \(H_0\) 的固定低窗和其余部分分别用界，
\[
 \begin{split}
 v_j\ge0,\quad\sum_j v_j\le1,\qquad
 \sum_j\langle v_j,G_{\rm hb}v_j\rangle
 &\le C(1+\beta e^{-2t_0\tau})\sum_j\|\mathcal D h_j\|^2\le C/D_*,\\
 \mathbb E\|v-h\|^2&\le Ct_0/D_*.
 \end{split}                                                       \tag{XC4}
\]
取非降 Lipschitz 函数 \(\theta\) 在 \([0,2/3]\) 为零，在 \([3/4,1]\) 为 \(\pi/2\)。在 \(\mathcal J\cup\{0\}\) 上置
\[
 s_j=\sin\theta(v_j)\quad(j\ne0),\qquad
 s_0=\cos\theta(\max_j v_j).
\]
则 \(s\) 非负、逐点单位、支撑大小至多二。从 \(v\) 到 \(s\) 的欧氏 Lipschitz 常数不依赖 \(M\)，故用一次重抽差平方，
\[
 \sum_j\langle s_j,G_{\rm hb}s_j\rangle\le C/D_*,\qquad
 \Pr(s\ne e_{\bar A})\le C/X,\qquad
 \bar A=A\mathbf1_{\{A\in\mathcal J\}}.                             \tag{XC5}
\]
这里 \(e_0\) 也是一个正式字母。若 \(A\) 为异常号，\(\bar A=0\)，故上式不会多付 \(O(X^{-3/10})\)。把异常号合并的熵代价下文单计。每份 \(s\) 均点规及平移不变。记
\(q_j=\mathbb E s_j^2\)，则 \(q_j\le C/X\) 对 \(j\ne0\)，\(q_0\le C X^{-3/10}\)。

## 3　两份标号，其余副本只作储备

置 \(E_y(d)=\mathbf1_{[1-d,1)}(T_{n,y})\)，\(0<d<1\)。所有谱窗均剔除整个固定空间。以下用无序对 \(j<k\)，
\[
 B_{jk}=I_j(U_1)I_k(U_2)-I_k(U_1)I_j(U_2),\qquad
 \mu_{jk}(y)=\|B_{jk}\|_y^2,\qquad \mu_{\rm eq}(y)=1-\sum_{j<k}\mu_{jk}(y).
\]
令 \(B^s_{jk}\) 把上式 \(I\) 换成 \(s\)，先限 \(j,k\in\mathcal J\)，其余置零。逐点两表欧氏范数均至多一。XC2、XC5 和反对称化算子范数给出
\[
 \begin{split}
 \mathbb E\|B-B^s\|^2&\le C X^{-3/10},\\
 \sum_{j<k}\langle B^s_{jk},(I-T_n)B^s_{jk}\rangle&\le C/D_*,\\
 \mathbb E_Y \sum_{j<k}\|(1-E_y(d))B_{jk}\|_y^2
 &\le C[X^{-3/10}+1/(dD_*)+e^{-cV}]=:\zeta(d).                  \tag{XC6}
 \end{split}
\]
中行只对头两份收能量。用全部 \(M\) 个好坏号时首行的异常代价可以换成只在最后计被删质量。谱投影不需要保号。

设 \(R_y(d)\) 是该谱窗在反对称于前两份的空间上的维数。定义 \(N_\delta(y)\) 为收齐 \(1-\mu_{\rm eq}(y)-\delta\) 无序质量所需最少号对数，负目标按零算。由逐壳 Bessel，不为零的 \(B_{jk}/\sqrt{\mu_{jk}}\) 正交，故
\[
 \Pr_Y\{R_y(d)<N_\delta(y)\}\le\zeta(d)/\delta.                  \tag{XC7}
\]
这已直接适用于原 (29) 的 \(n=2\)。事实上计数可换成**原号在该谱窗内的像空间维数**。对任意先验分布，若各正交列投影后平方范数在 \([0,1]\)，它们的和不超过像维数，按权重新排序即得。这里没有用到每壳的最大二阶特征值，更没把它当作下界来源。

不必已知 \(N_\delta\)。令 \(m_0=\min(n,X)\)。在给了 \(Y\) 与全部原号的经验重数 \(N_j\) 后，原号次序在所有排列中均匀。对固定 \(A_0>1\) 把 \(B\) 截成 \(\widehat B\)，只在头两份的字母重数均 \(\le A_0 n/m_0\) 时保留。由
\(\mathbb E N_{A_i}=1+(n-1)\sum p_j^2\le C n/m_0\)，
\[
 \mathbb E\|B-\widehat B\|^2\le C/A_0,\qquad
 \max_{j<k}\|\widehat B_{jk}\|_y^2
 \le{2(A_0 n/m_0)^2\over n(n-1)}\le4 A_0^2/m_0^2.               \tag{XC8}
\]
后式对几乎每个 \(y\) 一致。截取只用于估算权，未用截取后的梯度。于是对任意 \(0<\epsilon<1/4\)，取 \(A_0,D\) 依赖于 \(\epsilon\) 的充分大常数，\(d=D/D_*\)，则除去概率小于 \(\epsilon\) 的壳，\(E_y(d)B\) 的像维数至少 \(c_\epsilon m_0^2\)。可直接把像投影记作 \(P\)，用
\(\|(I-P)B\|_{2,y}^2=\|(I-E_y(d))B\|_{2,y}^2\)
及 \(\|P\widehat B\|_{2,y}^2\le4 A_0^2\operatorname{rank}P/m_0^2\)。任何舍去固定比例精度的近似也有相同级别。

## 4　同一壳上的整批正交复制

把副本预分成 \(r=n/2\) 个不交的有序对 \(D_i=(2i-1,2i)\)，它们只给读数编组，与更新的随机匹配无关。给 \(a\le r\)，取任意 \(a\) 个组，各放入一张 \(B\)，读表的张量积，记为 \(B^{(a)}\)。表的每列对所用各组交换反号，其余组交换同号。因为所有谱投影与每个副本置换交换，不同组表的像彼此正交，而且**每张壳上**所有组表的 Gram 谱完全相同。因此多个坏壳概率无需相加。对固定 \(a\) 用同一证明，XC6 增加至 \(C_a\zeta(d)\)，XC8 右端换成 \(C_a(A_0/m_0)^{2a}\)，从而
\[
 \boxed{
 \operatorname{rank} E_y(D_{a,\epsilon}/D_*)\ \ge\
 c_{a,\epsilon}\binom{n/2}a\min(n,X)^{2a}
 }\qquad\text{以至少 }1-\epsilon\text{ 的 }P_Y\text{ 概率}.       \tag{XC9}
\]
计数可限制到所有上述**原硬号**列的投影。各列在每组均须原号减换号，特别不能把交换也算存活。取 \(a=1,n\asymp X\) 已有 \(c_\epsilon X^3\) 个方向，单头两份就占 \(c_\epsilon X^2\)。当 \(n\gg X^2\) 时各类对齐更接近独立，下面给出免总变差维数损失的做法。

对 \(a=1\) 任取 \(\epsilon_1>0\)。选 \(n\ge C_{\epsilon_1}X\)。给 \(Y\) 后，除去联合 \(P_Y\) 概率小于 \(\epsilon_1\) 的壳，有
\[
 \sum_{j,k}\left|\Pr(A_1=j,A_2=k\mid Y)-p_jp_k\right|\le\epsilon_1.          \tag{XC10}
\]
因为无放回两次抽样与有放回差至多 \(2/n\)（一范数），且 \(\mathbb E\|\widehat p-p\|_1\le\sqrt{M/n}\)。于是除去 \(O(\epsilon_1 X^2)\) 个号对，其余 \(\mu_{jk}\ge c/X^2\)。在这些方向用 XC6 与迹不等式，给定任意小的 \(\epsilon>0\)，先令 \(\epsilon_1\) 小、\(D\) 大，则以 \(1-\epsilon\) 的壳概率，在 \((1-\epsilon)\binom M2\) 维的条件归一号对空间上，对全部组合同时有
\[
 \|E_y(D/D_*)v\|_y^2\ge(1-\epsilon)\|v\|_y^2.                  \tag{XC11}
\]
坏方向可为线性组合。条件归一与最终子空间都允许随 \(y\) 变，整批原列和更新不依赖 \(y\)。所有预分组可用同一个子空间，再取直和。
