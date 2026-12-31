# 平均误差在张量幂中的代价

问题来自 [OpenAI 公开的算术张量几何稿](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/paper.pdf)第 1 节的研究方式。先指定什么误差可忽略，再问共享同一信息的代价在张量幂上如何增长。这里的张量是普通概率表的逐元根，误差是条件相对熵。以下论证自足，不调用原文的数域或线路结论。

## 1. 带权分布的等价极小值

给定严格正有限报告表 \(p\)，令
\[
 \mathcal C(p,\delta)=-2\log\mathcal L(p,\delta),\qquad
 J_p(\pi)=D(\pi\Vert p)+I(\pi),
\]
其中 \(\mathcal L\) 见 [ENVELOPE](ENVELOPE.md)，\(\pi\) 是左右标签的任意联合概率律，\(I\) 为互信息。对真实转移，\(\log K\le\mathcal C\)。一个无需奇异值的精确表达式是
\[
 \boxed{\mathcal C(p,\delta)=
       \min_\pi\left[J_p(\pi)+\delta\max_{ij}\frac{\pi_{ij}}{p_{ij}}\right].} \tag{C1}
\]
对任意固定 \(d\)，对矩阵 \(B_{ij}=\sqrt{p_{ij}}e^{-d_{ij}/2}\) 的非负单位左右试向量 \(x,y\)，将 \(\log\sum x_i B_{ij} y_j\) 用对数和变分公式展开。给 \(\pi\) 后最优向量平方是两边缘，故
\[
 -2\log\|B\|=\min_\pi [J_p(\pi)+E_\pi d].
\]
用 \(E_p d\le\delta\) 先得 (C1) 的上端。为证取等，在 (E1) 最小点取单位首奇异向量，\(\pi_{ij}=x_iB_{ij}y_j/\|B\|\)。两边缘确为 \(x_i^2,y_j^2\)，且 (E2) 的截断关系使 \(\pi/p\) 在 \(d>0\) 处为共同最大值。故 \(E_\pi d=\delta\max\pi/p\)。零预算时同理。

可直接把 (C1) 用在**不是独立积**的整张量上。令 \(i=\log(p/(p_C p_D))\)，\(Q_\theta\) 为 \(i\) 在 \(p\) 的底部质量 \(\theta\) 上的均值，临界原子可分割。按 \(i\) 从小到大排序就有
\[
 \inf_{0<\theta\le1}(Q_\theta+\delta/\theta)
 \ \le\mathcal C\le\
 \inf_{0<\theta\le1}(Q_\theta+\delta/\theta+2\log(1/\theta)).       \tag{C2}
\]
因为
\(J_p(\pi)=E_\pi i+2D(\pi\Vert p)-D(\pi_C\Vert p_C)-D(\pi_D\Vert p_D)\)。
后面三项合计非负，若 \(\pi/p\le1/\theta\)，又不超过 \(2\log(1/\theta)\)。在这个密度帽下的最小线性费用就是底部均值。

特别地，若同一表有 \(p\{i\le\log m+A\}\ge\theta\) 且 \(\delta\le c\)，有
\[
 K\le m\,\exp(A+c/\theta)/\theta^2 .
\]
这是对第 89 轮指定物理表的一个充分输入。只需控制一段**有共同正权**的报告。对零测度的个例、独立抽错的边缘或未校准的分类器没有此结论。另可在 (C1) 直接试改变权重的 \(\pi\)，但必须支付对真实 \(p\) 的密度比。

上面这个充分条件有一个无需离散化的读法。即使报告为连续变量，只要两端边缘的积支配联合律，在 (A2) 中取真实边缘，在事件 \(E=\{i\le \log m+A\}\) 上有 \(\sqrt{R/P}\ge e^{-A/2}/\sqrt m\)。再对 \(d\) 条件 Jensen 即得
\[
 \sqrt{m/K}\ge e^{-A/2}\Pr(E)\exp[-\delta/(2\Pr(E))].
\]
所以在第 89 轮 (63) 的**无共同正隙假设**下，只要 \(\delta\) 一致有界，就强制 \(i-\log m\) 在原报告律下依概率趋于 \(+\infty\)。更精确地，若事件质量至少 \(\theta\)，则 \(\delta\ge\theta[\log(K/m)-A+2\log\theta]_+\)。后一个下界在括号非正时只用 \(\delta\ge0\)。这给出了同时检查降维及物理上端的否证条件。

例如一个报告表以概率 \(1/2\) 给出共同标签 0，余下一半等分在 \(M\) 个其余完全复制的标签上。它的互信息为 \(\log 2+(\log M)/2\)，而低半段信息密度仅为 \(\log 2\)。即使用真实联合律与两边缘乘积按固定小比例混合，使全表严格正，前一数仍随 \(M\) 发散，后一事件仍有固定正质量。用该事件可避开互信息均值的损失。该表只检验报告界。

## 2. 精度指数的分界公式

现在额外假设**报告的联合律**为 \(p^{\otimes n}\)，条件隐藏层只给合计费用 \(\delta_n>0\)。允许误差跨全部报告相关。假定 \(\delta_n/n\to0\)，\(-n^{-1}\log\delta_n\to r\in[0,\infty]\)。则
\[
 \boxed{\displaystyle
 \lim_n\frac{\mathcal C(p^{\otimes n},\delta_n)}{n}
   =\min_{D(q\Vert p)\le r} \big(D(q\Vert p)+I(q)\big).}       \tag{C3}
\]
若 \(\delta_n=0\) 恒成立，右侧无约束，直接由根核的张量乘法。若 \(\delta_n/n\to b>0\)，极限为 \(I(p)+b\)。

证明如下。设 \(\pi\) 是 (C1) 的优化律，各坐标对的平均分布为 \(q\)。条件熵的次可加和凹性给
\[
 J_{p^{\otimes n}}(\pi)
 =-E_\pi\log p^{\otimes n}
   -H(C^n\mid D^n)-H(D^n\mid C^n)\ \ge n J_p(q) .
\]
另有 \(nD(q\Vert p)\le D(\pi\Vert p^{\otimes n})
\le\log\max(\pi/p^{\otimes n})\)。用 \(p^{\otimes n}\) 作试律，上端为 \(n I(p)+\delta_n\)。代回 (C1) 限制最优密度比，紧性给所需下端。线性费用情形再用 \(\max\pi/p^{\otimes n}\ge1\)，此时必有 \(q\to p\)。

上端在 \(r=0\) 取原表即可。\(r>0\) 时先取 \(D(q\Vert p)<r\)，就近选分母 \(n\) 的频率表 \(q_n\)。对全部频率相同的长度 \(n\) 标签对序列均匀取样作为 \(\pi\)。两侧边缘各在相应单侧频率类均匀。多项式系数的阶乘界给
\[
 J_{p^{\otimes n}}(\pi)=nJ_p(q_n)+O(\log n),\qquad
 \log\max\frac{\pi}{p^{\otimes n}}=n D(q_n\Vert p)+O(\log n).
\]
末项乘 \(\delta_n\) 趋零。边界 \(D=r>0\) 用与原表的凸组合逼近。此证对每份固定有限字母表成立。

若真实联合核也已知是互相独立的乘积，应直接使用额外独立性。这里求的最坏数允许相关隐藏误差，不能据此给出真实质量的反例。真实空间体素间也**未**假设独立。若另一组整表 \(p'_n\) 已有 \(|\log(p'_n/p^{\otimes n})|\le h_n=o(n)\)，(C1) 逐项给
\[
 \mathcal C(p^{\otimes n},\delta_ne^{-h_n})-h_n
 \le\mathcal C(p'_n,\delta_n)\le
 \mathcal C(p^{\otimes n},\delta_ne^{h_n})+h_n .
\]
当 \(r>0\) 时同一指数仍适用。\(r=0\) 上端还需 \(\delta_ne^{h_n}=o(n)\) 或其它独立控制。

## 3. 计算 \(4^{1024}\) 个单元的等价小问题

取 \(p=\left(\begin{smallmatrix}9&1\\1&9\end{smallmatrix}\right)/20\)。给每份同时翻转两侧标签，再作坐标置换。凸性及对称性允许把 (E1) 的阻尼只按错位数 \(j=0,\ldots,n\) 取值。所有行列和相同，首奇异向量为常数。因此
\[
 \Pr(j)=\binom nj 9^{n-j}10^{-n},\qquad
 d_j=[(j-a)\log 9]_+,\qquad E d_j=\delta_n .
\]
若 \(l=\lfloor a\rfloor\)，则
\[
 \mathcal L=20^{-n/2}\!\left(
 \sum_{j\le l}\binom nj3^{n-j}
 +3^{l+1-n} e^{-x}\sum_{j>l}\binom nj9^{n-j}\right),\quad
 x=(l+1-a)\log 9/2 .
\]
程序从最右端累计准确的整数质量，先用对数包围锁定 \(l\)，再用费用等式解 \(x\)。\(0\le x\le\log3<2\)，指数用 29、30 阶异号 Taylor，最终对数按 [boundcore.py](boundcore.py) 的整数核。公式适用于程序中 \(l\ge0\) 的各例。用 (C3) 时，同时翻转的对称态只需一个错位概率 \(q\)，目标
\(D_{\rm bin}(q\Vert.1)+\log2-H_{\rm bin}(q)\)
的无约束最优为 \(q=1/4\)。在 \([.1,.25]\) 上按 \(D_{\rm bin}\) 定位边界即可。

| \(\delta_n\) | \(n=8\) | 64 | 256 | 1024 | 极限 |
|---|---:|---:|---:|---:|---:|
| 1 | .48013 | .34947 | .34002 | .34528 | .3680642072 |
| \((50/51)^n\) | .45657 | .31099 | .28411 | .27263 | .2657342921 |
| \((5/6)^n\) | .33536 | .22782 | .22321 | .22314 | .2231435513 |

数值为每份 \(\mathcal C/n\) 的近似值。`python3 -B capacity.py` 输出乘 \(10^{-14}\) 的向外整数区间。第一行有限次可先降后升。无误差极限为 \(\log(5/4)\)，有界正总费用在此放宽下已回到互信息率。不能只把一个局部近似做很多份，就按零误差指数支付。
