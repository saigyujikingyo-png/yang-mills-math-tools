# 只给一栏补位，分开计算共享信息与剩余相关

本页给出一个纯概率估计。它不要求共同变量离散，也不要求每个标签下仍有原来的尾界。
使用自然对数，约定 \({\rm TV}=\|\cdot\|_1/2\)。所有空间均取标准 Borel 空间。

设目标律为 \(P\)，两栏任意，读出 \(X,Y\in[-1,1]^M\)。
令 \(P_X,P_Y\) 为这两个向量的真实边缘。只假定
\[
 \max\{\log E_{P_X} e^{u\cdot X},\log E_{P_Y}e^{u\cdot Y}\}
                 \le K\|u\|^2,\qquad u\in\mathbb R^M .             \tag{1}
\]
不妨取 \(K>0\)。先给任一含共同变量 \(J\) 的概率律 \(Q\) 定义
\[
 B_X=I_Q(X:J)+{\rm KL}(Q_X\Vert P_X),\qquad
 B_Y=I_Q(Y:J)+{\rm KL}(Q_Y\Vert P_Y),\qquad
       c=I_Q(X:Y\mid J).
\]
这些量都在原来的 \(M\) 个坐标上一并计算。记 \(B=(B_X+B_Y)/2\)。

**结论。** 对任意 \(\lambda>1\)，
\[
 \boxed{\quad
     E_Q X\cdot Y\ \le\
       4K{\lambda\over\lambda-1} B+4\sqrt{\lambda K M c} .
 \quad}                                                           \tag{2}
\]
若 \(c=0\)，可令 \(\lambda\to\infty\)；若 \(B=0\)，可令它下降到一。
这里的 \(c\) 是一份整表的条件互信息，未逐位置相加。若只在 \(X\) 一栏有 (1)，
则下文的补位引理仍成立，最后一步还要另控 \(Y\) 的条件均值。

## 1　补位引理

给定历史 \(D\)，在 \(Q\) 下对每一个条件分布 \(L=Q_{X\mid D}\)
考查所有实 \(v\) 的
\[
 \log E_L e^{v\cdot(X-E_LX)}\le 4\lambda K\|v\|^2 .                 \tag{3}
\]
若本次试验的有理方向违反 (3)，令 \(L'\) 为以
\(e^{v\cdot X}\) 倾斜后的分布，记 \(\Delta=E_{L'}X-E_LX\)。
熵恒等式及平方配方给出
\[
           \|\Delta\|^2>16\lambda K\,{\rm KL}(L'\Vert L).
\]
用一位 \(B_1\) 报告。令 \(Q(B_1=1\mid X,D)=p\,dL'/dL\)，
其中 \(p\in(0,1)\) 取二进小数，使右端不超过 \(1/2\)。记阴性分支为 \(L''\)。
可再减小 \(p\) 使
\((1-p){\rm KL}(L''\Vert L)\le p\,{\rm KL}(L'\Vert L)\)，因为
\({\rm KL}(L''\Vert L)\le(p/(1-p))^2\chi^2(L'\Vert L)\)，而倾斜似然比有界。
故
\[
 E[\|E[X\mid D,B_1]-E[X\mid D]\|^2\mid D]
       \ \ge\ 8\lambda K I_{Q(\cdot\mid D)}(X:B_1).                 \tag{4}
\]
实际只需系数 \(4\lambda K\)。不能把上式的互信息直接改成这位的离散熵。
一位使用新的独立私有随机数。所有核可按上述有理次序选成可测。

为保证迭代极限满足 (3)，固定一份有理向量序列，每个向量出现无穷次。
第 \(n\) 次只试第 \(n\) 个方向。无违反时给常位。违反时取满足以上条件及 (4) 的
最大 \(p=2^{-l}\)，\(l\ge1\)。在固定的方向上，若 (3) 左端超过右端至少
\(\epsilon>0\)，则 \({\rm KL}(L'\Vert L)\) 一致远离零。这可由
\(v\cdot\Delta\ge\epsilon\) 及有界支集上的 Pinsker 直接得到。
该方向的似然比和 \(\chi^2\) 又有共同上端，故所选 \(p\) 一致远离零，
条件均值平方增量也有一致正下端。

从 \(D_0=J\) 开始，\(D_n=(J,B_1,\ldots,B_n)\)，\(D_\infty\) 取全历史。
均值为有界向量鞅，各步条件均值平方增量之和期望不超过 \(M\)。
对每个有理方向，所用一阶矩和指数矩的条件期望沿历史几乎处处收敛。
若极限在这个方向严格违反 (3)，就会有无穷多次上述一致正增量，
与增量和几乎处处有限矛盾。可数交再用连续性，极限同时满足全部实方向的 (3)。
这样排除了条件坏方向不断旋转的问题。

## 2　预算

记 \(h=I_Q(X:D_\infty\mid J)\)。逐步链式和单调收敛给
\[
 8\lambda K h\le E_Q\|E[X\mid D_\infty]\|^2
        \le 4K(B_X+h).
\]
右端由 (1) 的相对熵变分在每个后验取最优线性方向，再用链式。
故 \(h\le B_X/(2\lambda-1)\)。
每次补位给定历史及 \(X\) 后与 \(Y\) 无关，
所以 \(I_Q(Y:D_\infty\mid J)\le h\)，且
\(I_Q(X:Y\mid D_\infty)\le c\)。
两侧条件均值的配对至多
\(4K\sqrt{(B_X+h)(B_Y+h)}\le4K(B+h)\)。
由 \(B_X\le2B\)，此项小于等于 (2) 首项。

在给定 \(D_\infty,Y\) 后对 (3) 作线性熵变分，得
\[
 E_Q\|E[X\mid D_\infty,Y]-E[X\mid D_\infty]\|^2\le16\lambda K c .
\]
与 \(Y\) 配对、用 \(E_Q\|Y\|^2\le M\) 得第二项。这就证明了 (2)。

**常数的收紧。** 选择 \(B_X\le B_Y\) 的一侧补位。
在 (3) 以 \(\lambda K\) 换 \(4\lambda K\)，同样的违反给
\(\|\Delta\|^2>4\lambda K\,{\rm KL}(L'\Vert L)\)。
改为选最大二进 \(p\) 使似然率条件成立且 (4) 成立，系数换为 \(4\lambda K\)。
这存在，因 \(p\downarrow0\) 时信息除以 \(p\) 趋于 \({\rm KL}(L'\Vert L)\)。
若违反量至少 \(\epsilon\)，上式右侧还可加 \(4\lambda K\epsilon\)，
故以 \(\chi^2\) 控阴性项仍给该方向统一正的 \(p\)。
于是 \(h\le B_X/(\lambda-1)\)，得到
\[
    E_Q X\cdot Y\le4K{\lambda\over\lambda-1} B+2\sqrt{\lambda K M c}.
                                                                    \tag{5}
\]
不必对任意标签后验假设高斯尾。这里使用的是补位后满足 (3) 的真条件分布。

## 3　真事件、近似生成和固定总变差

令 \(P\{X\cdot Y\ge z\}\ge p\)，\(z>0\)。
任意近似联合律连同其共同变量记为 \(Q^0\)。
若 \({\rm TV}(P,Q^0_{XY})\le\epsilon<p\)，
取 \(P\wedge Q^0_{XY}\) 限制在该事件，按 \(Q^0(J\mid X,Y)\) 补上共同变量。
得子概率 \(D\)，总质量 \(b\ge p-\epsilon\)。记 \(Q=D/b\)。
则 \(bQ\le Q^0\)，\(bQ_{XY}\le P\)。
设 \(H=I_{Q^0}(J:X,Y)\)，\(c_0=I_{Q^0}(X:Y\mid J)\)，
有
\[
 b B_X,\ b B_Y\le H+h_2(b)+b\log(1/b),\qquad
 b c\le c_0+h_2(b) .                                               \tag{6}
\]
证明在 \(Q^0\) 下按 \(dD/dQ^0\) 抽接受位 \(A\)，使给 \(A=1\) 后的律为 \(Q\)。
由互信息链式，
\(b I_Q(J:X)\le I_{Q^0}(J:X,A)\le H+h_2(b)\)，另一栏同样。
\(Q_X\le P_X/b\) 支付边缘散度。
同样 \(b c\le I_{Q^0}(X:Y,A\mid J)\le c_0+h_2(b)\)。
这里 \(h_2(b)\) 是用自然对数的二元熵。

由 (5)，可用
\[
 (p-\epsilon)z\le
     4K{\lambda\over\lambda-1}\,(H+\log2+1/e)
          +2\sqrt{\lambda KM(c_0+\log2)} .                         \tag{7}
\]
右端首项可把 \(H\) 换成离散标号熵或对数项数。
对精确 \(r\) 项乘积混合的近似 \(Q^0\) 还有
\(B_X,B_Y\le \log r+\log(1/b)\)，因为在 \(Q\) 下 \(J\) 仍只有 \(r\) 个值。
相应地 \(bc\le h_2(b)\)。
所有版本只要求这两个读数向量的边缘过 (1)。
给完整端点或完整臂作近似时，可先推到该向量对，误差不增。
若近似可以由各自本栏再加私有随机数产生，两栏给定标号仍独立。

## 4　保留两端公共部分的首常数

可在 (5) 使用
\[
 2B=I_Q(J:X,Y)+{\rm KL}(Q_{XY}\Vert P_X\otimes P_Y)-c .              \tag{7a}
\]
这是相对熵的链式。若两栏都包含同一个记号，第二项未必小。
若 \(J\) 是有限标号，在 §3 保留的质量 \(b\) 上，
\(B_X,B_Y\le\log r+\log(1/b)\)。在原事件再限制
\(\ell=\log(dP/d(P_X\otimes P_Y))\le v\)，则
\({\rm KL}(Q_{XY}\Vert P_X\otimes P_Y)\le v+\log(1/b)\)。
故对 \(z/\sqrt M\to\infty\)，事件的目标概率减固定总变差误差有共同正下端，
且 \(Q^0\) 是 \(r\) 项乘积混合时，
\[
 \begin{array}{ll}
 P\{X\cdot Y\ge z\}>\epsilon+\eta
       &\Longrightarrow\quad \log r\ge (1-o(1))\,z/(4K),\\
 P\{X\cdot Y\ge z,\ \ell\le v\}>\epsilon+\eta,\quad v=o(z)
       &\Longrightarrow\quad \log r\ge (1-o(1))\,z/(2K).
 \end{array}                                                       \tag{7b}
\]
取 \(\lambda\to\infty\) 且 \(\lambda M=o(z^2)\)，用 \(c\le\log2/\eta\)。
这同时适用于保留事件上 \(c=o(z^2/M)\) 的其他生成器，令 \(\lambda\) 增长足够慢。
[另一个证明](../physical-source97/PROJECTION.md) 可以允许坐标无界，
并说明两常数分别为何不能提高。本页的补位法允许同时留下条件相关，
对离散标号以外的原问题使用 (6)–(7)，不许把截断后同样的 \(H\) 当成已付。

例如独立公平二态、每对相关 \(\theta\to0\)、\(M\theta^2\to\infty\)，
取 \(K=1/2,\ z=M\theta-(M\theta^2)^{1/4}\sqrt M\)。
由二阶矩，点积过线概率趋一，
\(\ell_+\) 的均值至多 \(O(M\theta^2+1)=o(z)\)，
故第二行给 \(\log r\ge(1-o(1))M\theta\)。
这与 [第 96 轮的双向首项](../physical-sheet96/BINARY.md) 相符。
