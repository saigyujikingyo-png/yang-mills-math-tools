# 四个常值低模的首项与三维简单因子的系数

令 \(\mathfrak g\) 为紧 Lie 代数，用给定不变正定内积，写
\[
 \mathfrak g=\mathfrak z\oplus\mathfrak s,\quad
 d=\dim\mathfrak g,\quad z=\dim\mathfrak z,\quad n=\dim\mathfrak s,\quad
 \gamma_{\mathfrak g}=d/2+z,\quad
 u_{\mathfrak g}=\#\{\mathfrak{su}(2)\text{ 简单理想}\}.
\]
其中 \(\mathfrak z=Z(\mathfrak g)\)，\(\mathfrak s=[\mathfrak g,\mathfrak g]\)。以下各维 Lebesgue 体积按该内积的实正交坐标计算。定义
\[
 Q(X)=\sum_{i<j}|[X_i,X_j]|^2,\qquad |X|_*=\max_{1\le i\le4}|X_i|.
\]
对每个简单理想 \(\mathfrak r\) 取
\[
 c(\mathfrak r)=
 \begin{cases}
  8\pi^6/\sigma^6,&\mathfrak r\simeq\mathfrak{su}(2),\
    [x,y]=\sigma x\times y\text{ 于定向正交标架},\quad \sigma>0,\\
  \displaystyle\int_{\mathfrak r^4} e^{-Q(Y)/2}\,dY,&\text{其余情形}.
 \end{cases}
 \qquad C_{\mathfrak s}=\prod_{\mathfrak r}c(\mathfrak r).
                                                                  \tag{C1}
\]
空积为 1。第二行有限且严格正，由 [ZERO (D2) 的分层证明](../current-audit67/ZERO.md)。这里固定矩阵的个数为四，三维简单代数的截断积分有真正的对数发散。

## 1　截断积分的精确系数

任何固定 \(a>0\)，\(b\to\infty\) 时都有
\[
  \int_{X\in\mathfrak s^4,\ |X|_*<a} e^{-b Q(X)/2}\,dX
     = (1+o(1))\, b^{-n}(\log b)^{u_{\mathfrak g}} C_{\mathfrak s}.
                                                                   \tag{C2}
\]
因此按左式归一后 \(X\to0\) 依概率成立。这对乘 \(\log b\) 的三维因子同样成立。固定包含零的开邻域和固定有界上端间的任意积分域也有相同首项，由两个这样的球夹住即可。

证明时令 \(Y=b^{1/4}X\)，Jacobian 给 \(b^{-n}\)。不同简单理想两两正交且对易，四次式相加。一个总球夹在各因子球的两份直积之间，其半径仅差固定倍数。因此只需计算 \(\mathfrak r=\mathfrak{su}(2)\) 的单因子积分
\(I(M)=\int_{|Y|_*<M}e^{-Q(Y)/2}\,dY\)。
将最大向量的指标分成四种，除零测并列外各份积分相同。在第一份写
\[
 Y_1=t e,\quad e\in S^2,\qquad
 Y_j=t q_j e+t^{-1}w_j,\quad q_j\in[-1,1],\quad
                      w_j\in e^\perp,\qquad 2\le j\le4 .
\]
限制是 \(0<t<M,\ q_j^2+t^{-4}|w_j|^2\le1\)。球面 Jacobian 为 \(t^2\)，每个余向量给 \(t^{-1}\)，故径向为 \(dt/t\)。内积被保留，指数为
\[
 -\frac{\sigma^2}{2}\left(
  \sum_j|w_j|^2+\sum_{2\le i<j\le4}|q_i w_j-q_j w_i|^2
                      +t^{-4}\sum_{2\le i<j\le4}|w_i\times w_j|^2
                    \right).
\]
在 \(t\ge1\) 可删最后一项和三个域限制，内积分误差至多 \(C t^{-4}\)。前者用 \(1-e^{-x}\le x\) 和第一项高斯的四次矩，后者对每一 \(q_j\) 漏掉的长度至多 \(2t^{-4}|w_j|^2\)。在 \(t<1\) 整份积分有界。固定 \(q\)，两个实横向分量各有同一矩阵 \((1+|q|^2)I_3-qq^*\)，其行列式为 \((1+|q|^2)^2\)。得
\[
 \begin{split}
 I(M)
 &=16\pi\,(2\pi/\sigma^2)^3
      \int_{[-1,1]^3}\frac{dq}{(1+|q|^2)^2}\,\log M+O(1)\\
 &=32\pi^6 \sigma^{-6}\log M+O(1).
 \end{split}
\]
这里积分为 \(\pi^2/4\)。映射 \(q\mapsto(1,q)/\sqrt{1+|q|^2}\) 的球面 Jacobian 正是被积函数，像为单位三球面上第一坐标正且绝对值最大的八分之一，三球面面积为 \(2\pi^2\)。取 \(M=a b^{1/4}\) 时 \(\log M=\tfrac14\log b+O(1)\)，故系数为 (C1) 第一行。对简单因子逐一相乘即得 (C2)。对两个不同固定半径的首项取比，证明所述概率收敛。

## 2　非中心图严格低一阶

设 \(\mathfrak h\) 是包含 \(\mathfrak z\) 的任意真子代数，则有严格的字典序不等式
\[
           (\gamma_{\mathfrak h},u_{\mathfrak h})
                         <(\gamma_{\mathfrak g},u_{\mathfrak g}).
                                                                   \tag{C3}
\]
确实 [ZERO (D1)](../current-audit67/ZERO.md) 给第一项不增。若相等，令 \(k=\dim\mathfrak h\)，并写
\(r=\dim Z(\mathfrak h)-z=(d-k)/2>0\)。
补空间恰是 \(r\) 个正交实二维权平面，关于 \(Z(\mathfrak h)/\mathfrak z\) 的权线性独立。\([\mathfrak h,\mathfrak h]\) 在补空间上作用为零且为 \(\mathfrak g\) 的理想。再看它和 \(\mathfrak z\) 的共同正交补。两不同平面间的括号为零，因为两权的和与差均不在权表内。同一平面取正交基 \(e,f\)，有 \([e,f]=w\in Z(\mathfrak h)\cap\mathfrak z^\perp\)。由内积不变性，\(w\) 是该权的度量对偶，按取向可差一个负号，故非零。Jacobi 给 \(w\) 在其他平面上作用为零。由此 \(e,f,w\) 所张三维空间为 \(\mathfrak g\) 的简单理想。所有这样的 \(w\) 张满 \(Z(\mathfrak h)\cap\mathfrak z^\perp\)。所以
\[
 \mathfrak g=\mathfrak z\oplus[\mathfrak h,\mathfrak h]
                       \oplus\mathfrak{su}(2)^{\oplus r},
 \qquad u_{\mathfrak h}=u_{\mathfrak g}-r .
\]
这证明 (C3)。因而在固定图、固定长宽比的上端中，即使两张图的 \(\beta\) 次数相同，每个亏去的三维因子仍损失整份 \(\log\beta\)。这一步不能只用 \(\gamma\) 的非严格不等式。

对紧连通群的任何精确交换四元组 \(a\)，其共同中心化子 Lie 代数包含 \(\mathfrak z\)。当共同中心化子 Lie 代数为全 \(\mathfrak g\) 时，四个元素均与全部指数交换，故 \(a\in Z(G)^4\)。这不要求一般交换四元组可同时共轭进同一极大环面。特别是带有其他平坦分支的商群，同样可就各自的 \(\mathfrak h\) 用 (C3)。
