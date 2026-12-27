# 单次读片的二次量与短谱计数

在正反射格上，两片之间的互信息可通过四分之一周期控制同一长圆的热谱熵，见 [ENTROPY (2)](../physical-cone83/ENTROPY.md)。一个看似省事的替代是直接取近片联合密度相对独立边缘的二次矩，再据此给较短时长的迹上端。下面的例子说明这一替代需要新增条件。

## 1　有限表

取有限不可约可逆正转移 \(P\)，最大本征值 1，平衡测度 \(\mu\)。长度 \(q\ge4\) 的一格联合律、边缘、条件矩阵分别为
\[
 p(i,j)=P_{ij}(P^{q-1})_{ji}/\operatorname{Tr}P^q,\quad
 \pi_i=(P^q)_{ii}/\operatorname{Tr}P^q,\quad
 N_{ij}=p(i,j)/\pi_i.
\]
则 \(N\) 对 \(\pi\) 可逆，
\[
        1+\chi^2(p\Vert\pi\otimes\pi)=\operatorname{Tr}N^2.
\]
由于非负谱且 \(P\) 的相似对称形式是收缩，每个 \((P^{q-1})_{ii}\ge (P^q)_{ii}\)，从而
\(\operatorname{Tr}N\ge\operatorname{Tr}P\)。平方时可能失效。

四态例的未混合矩阵为
\[
 P_0=\begin{pmatrix}
 1-a/w&a/w&0&0\\
 a&1-a-g&g&0\\
 0&g&1-a-g&a\\
 0&0&a/w&1-a/w
 \end{pmatrix},\qquad
 w=100,\quad a=1/2,\quad g=1/5.
\]
按 \((w,1,1,w)\) 归一得 \(\mu\)。令
\(P=(1-10^{-6})P_0+10^{-6}{\bf1}\mu^T\)。条目严格正，\(\operatorname{diag}(\mu)P\) 的顺序主子式全正。\(q=12\) 时，[有理核验](check.py) 给
\[
             \operatorname{Tr}P^2-\operatorname{Tr}N^2>0.045 .
\]

## 2　对任意固定正幂，常数也不够

设 \(r\ge2\) 个大点权重各 \(W\)，另有 \(m=r^2\) 组小点，每组 \(r\) 个权重一，按 \(1,\ldots,r\) 与大点配对。给定 \(r\) 先令 \(W\to\infty\)。取 \(\lambda=1/2,\ \eta=W^{-1/2},\ a=1-\lambda-\eta\)。每个小点以 \(a\) 转到同号大点，以 \(\eta\) 留原位，剩余 \(\lambda\) 在本组均匀重选。每个大点以 \(a/W\) 转到每个同号小点，剩余 \(1-ma/W\) 留原位。最后把所有行以 \(W^{-2}\) 的概率换为权重归一的同一 \(\mu\)。所得 \(P\) 条目严格正，可逆。混合前相似对称形式的大点块为 \((1-ma/W)I\)，跨块范数 \(a\sqrt{m/W}\)，小点块至少 \(\eta I\)。取充分大 \(W\) 时 Schur 补严格正，最后加平衡投影仍严格正。

取 \(q=4\lceil(\log W)^2\rceil\)，\(u_i=(1-\lambda)e_i+\lambda{\bf1}/r\) 为从 \(i\) 号小点首次到达大点的极限分布。对任意两组的小点 \(x,y\) 分别有号码 \(i,j\)，对 \(k=q,q-1\) 均有
\[
 \begin{split}
     (P^k)_{R_iR_i}&\longrightarrow1,\\
     (P^k)_{xR_j}&\longrightarrow u_i(j),\\
     W(P^k)_{xy}&\longrightarrow u_i^T u_j .
 \end{split}
\]
这里 \(R_i\) 为大点。证明时可先去掉概率 \(O(q/W^2)\) 的平衡重选。没有访问大点的路径总质量至多 \((\lambda+\eta)^k\)，两次从大点出发的质量 \(O((qm/W)^2)\)。余下从 \(x\) 到 \(y\) 的路径只有一次进入和一次离开大点，反转最后一段用细致平衡给 \(W^{-1}\)；两端首次进入分布乘积中间的留步因子介于 \((1-ma/W)^k\) 和 1 之间。两段截断尾由几何级数控制。

记 \(c=(1-(1-\lambda)^2)/r,\ \xi=(1-\lambda)^2+c\)。不同号有 \(u_i^Tu_j=c\)，同号为 \(\xi\)。于是 \(N\) 内小点同组的极限对角为 \(\lambda/r\)，非对角为 \(\lambda c/(r\xi)\)。不同组间的极限为零。大点行趋于相应的单位行，故任意固定 \(p>0\) 满足
\[
 \lim_{W\to\infty}\operatorname{Tr}N^2
    =r+\frac{m\lambda^2}{r}
                 \left(1+(r-1)c^2/\xi^2\right)=O(r),
 \qquad
 \lim_{W\to\infty}\operatorname{Tr}P^p=r+m\lambda^p .
\]
第二式也直接由相似对称形式的逐块极限得到。故没有对所有这类正核和周期统一的
\(\operatorname{Tr}P^p\le C_p(1+\chi^2)\)。
这个障碍只涉及直接用一把二次读数上控短谱；不含 Wilson 局部作用、共用细化轨迹或空间反射假设。
