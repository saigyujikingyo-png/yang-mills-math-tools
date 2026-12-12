# 三个专门对照

## 1　原路径收费与平均导数可以分开

取 \(\mathbb Z_2\) 的单点花束图，有 \(m+1\) 条自环，纯电 \(\beta=4/9\)，周期时间圆。规范作用平凡，等时各变量 \(X_j=\pm1\) 独立公平。取
\[
 B_i=(1+X_i)/2,\qquad
 F=(X_0+\prod_{i=1}^m B_i)/2.
\]
这是有界的真正单片读数。天然多仿射延拓给
\[
 4d_F=\frac94+\prod_{i=1}^m(B_i+9/16)-\prod_{i=1}^m B_i,
 \quad
 4E d_F=\frac94+(17/16)^m-2^{-m}.
\]
第一个导数来自 \(X_0\)。其余任一非空求导集合 \(S\) 的代价在 \(4d_F\) 中为
\((9/16)^{|S|}\prod_{i\notin S}B_i^2\)。限制回群后 \(B_i^2=B_i\)。
然而
\[
 E\left[\prod_i(B_i+9/16)^{1/4}\right]
             =[(\sqrt5+\sqrt3)/4]^m .
\]
底数严格小于一。因 \(\min(x,1)\le x^{1/4}\)，对每个固定 \(k\)，[KERNEL (3)](KERNEL.md) 的截断局部费用期望对所有 \(m\) 一致为 \(O(k\lambda^{1/4})\)。取任意多组互不相交的花束支架，按位置平均后不变。另一方面，时间差 \(V\) 仍有第零条边贡献的非零方差。在 \(N\) 层圆和 \(1\le k<N\) 时，此项为
\[
       \frac18\left[1-\frac{r^k+r^{N-k}}{1+r^N}\right],
                   \qquad r=\tanh(4/9).
\]
其余边与之独立，不会抵消。这划开了平均导数和停用后上端，不涉及四维原格上一个物理解的构造。

## 2　四维普通 \(SU(2)\) 双面

固定前两张互不共边的 \(xz\) 面，从起点沿 \(x\) 相隔两格。记归一半迹为 \(p,q\)，取 \(F=p(1+q)/2\)。四元数环境坐标中，一面四边的非空导数平方和按阶乘加权为
\(B=[(1+4/\beta)^4-1]/4\)。见[多仿射环的导数恒等式](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/ed01b0baa4f0f59ee65014c831713ccef650ee56/research/temporal-tilt-2026-12-12/math_tools/handoffs/2026-12-12/temporal-tilt/LOOPS.md)。两面独立支架的平方展开给
\[
                 d_F=B[(1+q)^2+p^2+B]/4 .
\]
支架独立指环境导数互不涉及对方的坐标。两面在原场的统计律不必独立。

[fields.py](fields.py) 在每个相邻时距按真实时间链接对齐后片。初始矩阵 \(C=e_0e_0^\top\)，沿环的每一边以右乘矩阵 \(R\) 更新
\[
 C\longleftarrow R(X)C R(Y)^\top+
              \beta^{-1}\sum_{j=0}^3 R(e_j)C R(e_j)^\top.
\]
反向边用共轭，基变号在两份中相消。末值 \(C_{00}=p(X)p(Y)+\Gamma_p(X,Y)\) 逐项含每根边取零阶或四种一阶的 \(5^4\) 种选择。两面计算结果记为 \(C_p,C_q\)，则
\[
        \Gamma_F(X,Y)=\tfrac14 C_p(1+q(X)+q(Y)+C_q)-F(X)F(Y).
\]
用这个交叉而非两份同点范数替代同侧核，核验 (2)。实际 \(12^3\times6\) 的每张片在 \(x=0,4,8\)、\(z=0,2,\ldots,10\)、所有 \(y\) 上共取 216 把双面词，彼此不共边。时间步 \(k=1\)。脚本中计入所有时间起点。链内两份档案先平均，以八条链为单位列出标准误。

在 \(\lambda=.35\) 停用端比例 .8354070，恰一端停用的配对比例 .2710262。精确单端费用相加再除以 \(\lambda\) 的均值 1.9963183。总费用已截到一，直接用这一参数没有检出力。在 \(1/128\) 时同一均值 .0574511。真实可用门槛还要加信息项，不能单选费用最小的参数。全部读数只作有限核比较与原场构型诊断。

单条长度 \(\ell\) 的简单基本环在自然延拓下有 \(d=[(1+4/\beta)^\ell-1]/4\)。当 \(\ell/\beta\to\infty,\ \beta\to\infty\) 时，任何固定 \(\lambda>0\) 都最终处处停用，\(k\ge1\) 时 \(\widehat D_\lambda=1\)。按[同一环的切向下端 (28)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/ed01b0baa4f0f59ee65014c831713ccef650ee56/research/temporal-tilt-2026-12-12/math_tools/handoffs/2026-12-12/temporal-tilt/LOOPS.md)，只改环境延拓也无效。把细化的步数放在 \(\lambda\to0\) 之后会抹去这个失败例。

## 3　为什么轴反射自旋对照没有整行的动量界

此段单独核[第 54 轮的自旋对照](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/94234b23ef0afc8e517051a7aa1ead2fdede31cb/research/thermal-entropy-2026-12-12)。在该文单一标签版取 \(\kappa=14\)，四边长度皆 \(L\)，\(4\mid L\)，格距一。键耦合 \(\kappa/L^3\)，面不平坦时权 \(\zeta=L^{-6}\)。只为检验[整行动量 (6)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/d72a5580ae3df872cf0bd5697596c55e3fa62c4c/research/row-momentum-2026-12-12/math_tools/handoffs/2026-12-12/row-momentum/MOMENTUM.md)，不需要该对照的多标签混合结论。

**直接找负方向。** 对角镜面 \(y+z=0\) 两端点的自旋乘积若为负，跨镜面 \(yz\) 方格在另外两个相对顶点上的核是
\(\left(\begin{smallmatrix}\zeta&1\\1&\zeta\end{smallmatrix}\right)\)。
固定镜面自旋及另一切口，固定其余互相镜像的半边自旋。相对顶点沿 \(y+z=\pm1\) 各有且只有这一个跨切口方格相连。其余权给正对角合同及正常数，负特征方向仍在。有限组指标函数允许指定这些固定值。普通轴上的反射正性不排除这种情况。

**直接查频带。** 取 \(W=\sigma(z)\sigma(z+1)\)，其余坐标固定，沿 \(y\) 方向距镜像 \(L/2\)。在硬平坦律中，\(W\) 为 \(z\) 轴 Ising 圆的一条键，且与 \(y\) 无关。键独立、均值 \(r=\tanh\kappa\)，再条件一圈乘积为正。任意两条不同键的二阶矩为 \((r^2+r^{L-2})/(1+r^L)\)，相同键为一，因此半圆的 Nyquist 权为
\[
        \mu_{L/2}(\pi)=\frac{(1-r^2)(1-r^{L-2})}{L(1+r^L)} .
\]
软律与硬律的总变差为 \(O(L^{-2})\)，依据原文 (B4) 同样适用于等体积长方盒。因此软律中的权仍渐近 \((1-r^2)/L\)，不是指数小量。

等体积形状 \(L/2,2L,L,L\) 对普通立方的对数差 \(H\) 可用相同键耦合直接计算。硬平坦律上的四条轴独立，长度 \(m\) 的轴上有效键耦合为 \(\kappa L/m\)。由四个一维圆配分相乘并消去体积项，再用 (B4) 转回软律，
\[
 \lim_{L\to\infty}\frac{H}{L}
    =\tfrac12\log(1+e^{-4\kappa})+2\log(1+e^{-\kappa})
                   -2\log(1+e^{-2\kappa})
    <2.5\times10^{-6}<\pi/2^{17}.
\]
若套用整行动量的 (6)，取 \(P=\pi\) 就会给严格指数衰减，与前式冲突。这个失败可在逐点正、有限程且只有两个自旋值时看见。它说明原群斜切口所用的信息有实际作用，没有给 Wilson 本身构造反例。
