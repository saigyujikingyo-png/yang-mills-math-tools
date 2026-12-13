# 标签数无界时的正分解与原 Wilson 两臂

本页给 [CAPACITY](CAPACITY.md) 两个加强。标签振幅只要求
\(0<\sigma_i\le1/2\)，可以全部取 \(1/2\)，不要求平方可和。
先给实 Gram 的抽象办法，再给原条件律的办法。

## 1　两侧使用不同的条件分布

给有限个标签和实 Gram \(B\)，\(0\le B_{ii}\le1/4\)，
令 \(d_i=\sqrt{B_{ii}}\)，\(B_{ij}=d_i d_j\langle u_i,u_j\rangle\)，
零行可任选单位向量。置
\[
       c=\log(1+\sqrt2),\quad K=\pi/(2c)<2,\quad
       u_i^\pm=\bigoplus_{k\ge0}(\pm1)^k
         \sqrt{\frac{c^{2k+1}}{(2k+1)!}}\, u_i^{\otimes(2k+1)} .
\]
两组均为单位向量，因为 \(\sinh c=1\)，异侧内积是
\(\sin(c\langle u_i,u_j\rangle)\)。这是
[Krivine 舍入](https://arxiv.org/abs/1103.6161) 的显式构造，不要求其常数最优。
在这 \(2k(t)\) 个向量张成的空间中取一份标准正态 \(G\)。
角度均匀性给
\[
 E\,\operatorname{sgn}\langle G,u_i^+\rangle\,
        \operatorname{sgn}\langle G,u_j^-\rangle
                     =K^{-1}\langle u_i,u_j\rangle .
\]
左右两边各自在原标签概率下输出符号，条件均值分别取
\(\sqrt K d_i\operatorname{sgn}\langle G,u_i^+\rangle\) 与
\(\sqrt K d_j\operatorname{sgn}\langle G,u_j^-\rangle\)。
给 \(G\) 后独立，平均后**精确**得到 (C1)。

记 \(\Pi=\operatorname{diag}(\pi_i^{(t)})\)。
二点均值 \(v\) 对公平币的 KL 不超过 \((\log2)v^2\)，
按偶次幂展开后全部系数非负且和为 \(\log2\)。
由 (C5) 可直接把 (C6) 的 \(w\) 换为
\[
                    K\,\operatorname{Tr}(\Pi B).                     \tag{B1}
\]
这里的 \(w\) 只代表上界系数。因真实条件分布对独立底密度比仍不超过四，
(C5) 中的方差常数不变。热表上
\(\operatorname{Tr}(\Pi B)\le e^{-mt}/4\)，(C3) 对任意增长的有限标签表仍成立。
此时允许不对称条件分布。将正负上标强行取成相同，会把 \(\sin\) 换成
\(\sinh\)，不再重建原表。

## 2　同一条件场的两条真实臂

若有真实公共变量 \(Z\)，给定 \(Z\) 后两侧相互独立、同分布，
输出符号条件均值为 \(h_i(Z)\)，\(|h_i|\le1,\ E h_i=0\)，
则 \(B=E h h^\top\)。此时两侧可用相同的条件分布，
(B1) 中的 \(K\) 降为一。原普通 Wilson 偶时间圆可以令 \(Z\)
为两张对跖反射片的全部切向链接。两臂的规范场必须各自按条件律重生。
正侧的有界读数取真正反射像给负侧。若用有限标签作近似，
只需吸收全部标签和任何共享随机种子的实际成本。

取 \(Z\) 的任意可数值报告 \(A\)，\(a=E[h\mid A]\)，
\(B_A=E aa^\top,\ V=B-B_A=E[(h-a)(h-a)^\top]\succeq0\)。定义
\[
    \delta_A=\|\Pi^{1/2} V\Pi^{1/2}\|_{\rm F},\qquad
    \delta_A^2=E\left[\left(\sum_i\pi_i^{(t)}
                       (h_i-a_i)(h_i'-a_i')\right)^2\right],                \tag{B2}
\]
右边表示**先在括号内对标签求和，再平方，最后取期望**，
撇号是整个实验的独立副本。
仅用 \(a\) 生成两侧时，(C7) 可用真律作 KL 分母，因此即使
\(|(B_A)_{ij}|\) 接近一，也有总误差 \(\le\sqrt{2N/3}\,\delta_A\)。
替换成任意 \(A\)-可测的预测器 \(\widehat a\) 时，残差 Gram
\(E[(h-\widehat a)(h-\widehat a)^\top]\succeq V\)，可用其加权
Frobenius 范数上控同一 \(\delta_A\)。它支付的仍是用**真条件均值**生成的误差。
若直接用近似均值生成，还要再付两项交叉。

给一套冻结的报告概率模型 \(q(A)\)，若
\[
  \Pr\left\{\sum_{j=1}^N-\log q(A_j)>l\right\}\le\epsilon_0
\]
对独立真实报告成立，则可列出至多 \(e^l\) 个合格报告串。
按其真实权重给各混合项，删除的串重新分配到已有项，TV 至多
\(\epsilon_0\)。若合格表为空须另付一项。最终得到
\[
    \log r\le l,\qquad
    {\rm TV}\le\epsilon_0+\sqrt{2N/3}\,\delta_A                       \tag{B3}
\]
（取 \(\epsilon_0<1\)）。也可按多个备选精确子模型的并集计项数。
公共报告的选择本身必须计费。若 \(A\) 连续，
可先取可数分区，不能把一个实数当作一个取值。

## 3　多尺度费用及实际下一个检验

取真正嵌套的报告 \(A_j\)。其条件均值增量 \(b_j=a_j-a_{j-1}\)
两两正交，故 \(B_{A_l}-B_{A_k}=\sum_{j=k+1}^l E b_j b_j^\top\)。
对矩阵平方范数仍必须保留不同层 Gram 之间的交叉，
因为矩阵加和再平方与向量的鞅等距是两件事。
整张剩余 Gram 的上端可以用 (B2) 或者用其加权迹，后者通常更贵。

有限原格测试时可用同两端独立的两条真实内臂读数，
减同一个预测器再作交叉，取得整张残差 Gram 的期望。
对这张 Gram 再求平方时用两份独立外根。只读一条内臂的自平方
会加上内路径噪声。只对多个不同物理时间或不同盒的单项分别通过，
不能得到 (B3) 的随体积联合费用。

具体可以先取 \(M>\gamma>0\)，\(N=\lceil e^{2Mt}\rceil\)，
\(\epsilon_0=1/16,\ \delta_A\le1/(8\sqrt N)\)。
此时 (B3) 总误差小于 \(1/4\)。若
\(l\le N e^{-\gamma t+o(t)}\)，便可接 (C3) 下端。
真实固定物理几何还没有构造出这样的报告族。
同一报告若已经使 \(h\) 在均方下很小，(B1) 本身也可用，
这会直接回到需要控制的真实反射平方。
