# 余类内的小偏置和有效实角区间

本页先只处理概率。记号对照 [S15](../physical-axialband307/Angular.md) 与 [S31](../physical-axialband307/Bias.md)。令 \(P=2\pi k/T\)，\(P_H=\min(|P|,H)\)，\(k\in\mathbb Z\)。只要
\[
  |E_\nu e^{2\pi i a k/p}|\le e^{-\sigma T}
   \quad (2\le p\le AT,\ (a,p)=1),\quad 1\le A\le2,\quad d=1/A.       \tag{V1}
\]
取 \(0<\gamma\le1,\ H\le T,\ \Gamma=\gamma H\) 充分大，\(1\le Q\le T/H\)，\(r\bmod Q\) 任意。写
\[
 M=E_\nu[\cosh(\gamma P_H)\mid k\equiv r\ (Q)],\quad
 \Lambda=\Gamma e^{-\pi d/(2\gamma)},\qquad
 R(y)=\begin{cases}
  y,&y\ge1,\\
  (1+\log(1/y))^{-2},&0<y<1.
 \end{cases}
\]
则有常数仅依 \(\sigma\) 的一致下端
\[
               \log M\ge c R(\Lambda).                         \tag{V2}
\]
在 \(\Lambda\to0\) 的全部列上，令
\[
      D=d-\frac{2\gamma}{\pi}\log\Gamma
       =\frac{2\gamma}{\pi}\log(1/\Lambda).
\]
有更精确的结论
\[
 \boxed{\quad
        \liminf (D/\gamma)^2\log M\ge\pi^2/2 .
       \quad}                                                    \tag{V3}
\]
不必假定 \(D\) 离零有固定距离。这里先把余类质量除去，所以能看见趋零的对数。若直接把 S31 的右端减去一，所用固定前因子会盖住它。[匹配例](Example.md) 在 V1 层面给 V2 的同阶上端及 V3 的同一常数。

## 1　将圆盘内的观察点从零移开

按有限 Fourier 反演，余类质量为 \(Q^{-1}+O(e^{-\sigma T})\)。以下概率和期望都在该余类内。对 \(Q\mid p,\ Q<p\le AT\) 有
\[
               |E e^{i(T/p)P}|\le2Q e^{-\sigma T}.
\]
因为 \(1/p+j/Q\) 仍是非平凡角色，约分后分母至多为 \(p\)。取有限和
\[
 F(s)=E[{\bf1}_{|P|<H}\cos(sP)],\quad
 \tau=\Pr(|P|\ge H)\le 2M e^{-\Gamma}.
\]
在 \(|\Im s|<\gamma\) 有 \(|F|\le M\)，且 \(F(0)=1-\tau\)。只需证明 \(\log M<\Gamma/4\) 的情形，否则 V2 直接成立，V3 的左侧趋于无穷。节点处 \(|F|\le e^{-b\Gamma}\)，其中 \(b>0\) 只依赖 \(\sigma\)，因为 \(\Gamma\le T, Q\le T\)。

对任一固定 \(B\ge 2\)，可在全部 \(0\le s\le B\) 使用
\[
 |F(s)|\le e^{-c_B\Gamma}
    +(M+e^{-c_B\Gamma})
       \exp\{-c_B\Gamma e^{-\pi (d-s)_+/(2\gamma)}\}.              \tag{V4}
\]
其中 \(c_B>0\) 还依赖 \(\sigma\)，要求 \(\Gamma\) 足够大，可依赖 \(B,\sigma\)。证法如下。取 \(u=\max(d,s)\)，在
\[
                  T/(u+\gamma/4)\le p\le T/u
\]
中等步长选 \(N=\lfloor a_B\Gamma\rfloor\) 个 \(Q\) 倍数。该区间长至少 \(c'_B\gamma T\)，且 \(\gamma T/Q\ge\Gamma\)，故可令相邻的差 \(\ge c''_B\gamma T/N\)。例如从左端后第一个倍数起，步长取区间长除以 \(2N\) 后向下取到 \(Q\) 倍数。取 \(a_B\) 小确保取整前至少有四个 \(Q\)。充分大的 \(\Gamma\) 使全部 \(p>Q\)。得到节点 \(s_i=T/p_i\in[u,u+\gamma/4]\)，间距 \(\ge c'''_B\gamma/N\)。

映射 \(z=\tanh(\pi s/(4\gamma))\)，节点写作 \(z_i\)，因子 \(D_j(z)=(z-z_j)/(1-z_j z)\)。在节点上
\[
      |D_j(z_i)|=\tanh(\pi |s_i-s_j|/(4\gamma))
                  \ge c_B' |i-j|/N.
\]
插值和 \(G(z)=\sum_i F(s_i)\prod_{j\ne i}D_j(z)/D_j(z_i)\) 的圆盘上确界至多 \(C_B^N e^{-b\Gamma}\)，用 \((i-1)!(N-i)!\) 分母即可。再减小 \(a_B\) 使之至多 \(e^{-b\Gamma/2}\)。对 \((F-G)/\prod D_j\) 用最大模，先在半径趋一的圆上比较。此时对当前实点 \(s\)
\[
    -\sum_j\log|D_j(z)|
      \ge 2N\exp[-\pi((d-s)_++\gamma/4)/(2\gamma)] .
\]
节点重合时直接用原节点估计。于是 V4 成立。整个延拓只在截断后的有限余弦和上进行。

若 \(\Lambda\ge1\)，在 V4 取 \(s=0,B=2\)，得
\[
       M\ge (1-\tau-2 e^{-c_2\Gamma}) e^{c_2\Lambda},
\]
这给 V2。若 \(\Lambda<1, M\le2\)，取
\[
           s=\frac{2\gamma}{\pi}\log(C/\Lambda)\le d
\]
其中 \(C\) 为足够大的固定数，最后取 \(\Gamma\ge C\)。此时 \(|F(s)|\le1/4\)，故
\[
      \frac12\le F(0)-F(s)
                \le (s/\gamma)^2(M-1).
\]
在 \(1\le M\le2\) 上有 \(\log M\ge(M-1)/2\)，从而得 V2。\(M>2\) 时也成立。

## 2　实角支撑给锐常数

沿任一 \(\Lambda\to0\) 的列，只需考虑 \(\log M=O((\gamma/D)^2)\)。这时 \(\gamma/D\to0,\ DH=(D/\gamma)\Gamma\to\infty\)。由
\[
       E\min(|DP|,DH)^2\le 2(D/\gamma)^2(M-1)                   \tag{V5}
\]
可知先给 \(DP\) 乘一个独立随机符号后所得律紧，且 \(\tau\to0\)。取任一弱极限，特征函数记为 \(f\)。对每个固定 \(v>1\) 有 \(f(v)=0\)。

* 若 \(\Gamma\to\infty\)，用 V4 于 \(s=Dv\)，取 \(B>v+1\)。当 \(Dv\ge d\)，指数中的量为 \(c_B\Gamma\)。当 \(Dv<d\)，为 \(c_B\exp(\pi(v-1)D/(2\gamma))\)。二者均趋无穷。
* 若 \(\Gamma\) 有界，\(D-d=o(1)\)，\(H\to\infty\)。取 \(p=Q\lfloor T/(DvQ)\rfloor\)，则 \(Q<p\le AT\)，且 \((T/p)/D=v+o(1)\)，因为 \(Q/T\le1/H\)。用节点上端和紧性即可。

其余列再取子列。由偶性与连续性，\(f(v)=0\) 于 \(|v|\ge1\)。这里是缩放后极限的支撑，单个有限层没有这样的截断。

沿用 [SH11c](../physical-shape127/README.md) 的短证明。对整数 \(n\ge2\)，\(f(j/n)\) 是次数小于 \(n\) 的非负三角多项式的系数。确实对随机变量 \(Y\) 的极限律，取 \(M_0^{-1}E|\sum_{j<M_0} e^{ij(Y/n-\theta)}|^2\) 并送 \(M_0\to\infty\)。按倒数共轭配根分解为 \(|\sum_{j<n}a_je^{ij\theta}|^2\)，单位圆上的零有偶次，\(\sum|a_j|^2=1\)。第一系数的实部至多相邻非对角元为 \(1/2\) 的实对称三对角阵的最大特征值 \(\cos(\pi/(n+1))\)，由正弦向量得出。因此
\[
          E Y^2\ge2n^2(1-f(1/n))\ge
                2n^2(1-\cos(\pi/(n+1)))\longrightarrow\pi^2 .
\]
V5 的左侧先以任意固定常数再截，取弱极限后去掉该常数，得到 V3。没有对动量二阶矩作任何先验上界。

特别在 \(\gamma=a/\log H\) 时，若 \(0<a<\pi d/2\)，有 \(D\to d-2a/\pi\)。若 \(a=\pi d/2\)，仍有 \(\Lambda=\gamma\to0\)，而
\[
        \liminf (\log\log H)^2\log M\ge\pi^4/8.                 \tag{V6}
\]
若 \(a>\pi d/2\)，V2 恢复 \(H^{1-\pi d/(2a)}/\log H\) 阶的下端。

## 3　接近锐常数时的分布检验

若 V3 左侧沿所考察列收敛到 \(\pi^2/2\)，则对 \(DP\) 作对称化后的律收敛到唯一分布，其特征函数为
\[
       f_*(v)=
       \begin{cases}
         (1-|v|)\cos(\pi v)+\sin(\pi |v|)/\pi,& |v|\le1,\\
         0,&|v|>1.
       \end{cases}                                               \tag{V6a}
\]
确实每个弱极限都有 \(EY^2=\pi^2\)。§2 中三对角阵的 Rayleigh 商 \(f(1/n)=1-\pi^2/(2n^2)+o(n^{-2})\)，与最大特征值差 \(o(n^{-2})\)。第二特征值为 \(\cos(2\pi/(n+1))\)，谱隙 \(\asymp n^{-2}\)。故每个系数向量在乘一个共同相位后，距
\[
              a^*_j=\sqrt{2/(n+1)}\sin(\pi(j+1)/(n+1)),
                           \qquad 0\le j<n
\]
的二范趋零。任一阶自相关的差至多二倍该范数。对 \(j_n/n\to v\in[0,1]\)，第 \(j_n\) 阶自相关的极限为
\(2\int_0^{1-v}\sin(\pi t)\sin(\pi(t+v))\,dt\)，即 V6a。

还可直接用未对称化的律。将 V4 的 \(F\) 换成 \(E[{\bf1}_{|P|<H}e^{isP}]\)，条带范数至多 \(2M\)，节点上端不变，故任一未对称化极限的特征函数也支撑于 \([-1,1]\)。上述三对角阵读取第一系数的实部，仍迫使全部系数等于正弦向量的相关极限。故 V6a 同样成立，甚至在不保反射的单个余类内。对 V19 和 V20 中保留同一常数的情形，V26–27 表明条件律与筛选律的 TV 差趋零。相应的锐常数取等也给出 V6a。该结论只约束达到锐常数的列。
