# 混合偏导、共用热谱质量和稀疏尖峰系数

在 [STATIC (69)–(73)](../physical-pressure91/STATIC.md) 的同一假设下，
原来的 \(0.78245\) 可提高到
\[
                         c_*=0.78341 .
\]
也就是说，下列任意一项足以给原提取的指定支撑相共同正隙，
\[
 \begin{array}{ll}
    b(x)\to0,\quad
     &\displaystyle \liminf_{X\to\infty}
        I(X)/(1+\max_{0\le x\le X}F(x))\le c_* ,\\[4pt]
    \text{沿一列 }X\to\infty,\quad
     &\displaystyle I(X)\le(c_*+o(1))\log X,\quad
            \int_0^X b\min(1,b)=o(\log X).
 \end{array}                                                       \tag{M1}
\]
相应的热能系数为 \(c_*-1/4=.53341\)，见 [TESTS (T5)](TESTS.md)。
这里的压力上端或稀疏性仍是输入。
本页只用旧轮证明的实形状极限和正测度约束，新权重的全部数值验证已在本目录独立实现。

## 1　旧极限和新增等式

反设无共同隙。记 \(Y=\max_{[0,X]}F\)，按
[AVERAGE](../physical-pressure91/AVERAGE.md)、[WINDOW](../physical-pressure91/WINDOW.md)
和 [STATIC](../physical-pressure91/STATIC.md) 取子列，
\(Y\to\infty,\ I(X)/Y\to c\le c_*\)。
第一种假设下 \(Y\to\infty\) 用 [伸盒 (21)](../physical-seed89/THREE.md)，
第二种下用 [COST (19)](../physical-pressure91/COST.md)。
在这条子列上采用 [SHAPES (55)–(56)](../physical-entropy91/SHAPES.md)
和 [FLUX (61)](../physical-entropy91/FLUX.md) 的记号。
下面所有数值均在这个极限内，\(J_*\) 表示形状平均函数，与本册的热能积分 \(J\) 不同。
写 \(y=4c/3-1\ge0\)，
\(D_i=L_i\partial_{L_i},\ D_t=t\partial_t\)。
总正测度 \(m_L\) 在开正能轴上，三分量 \(m_{L,i}\ge0\)
之和为 \(m_L\)，等长轴可平分。置
\[
 M_L(t)=\int e^{-tE}dm_L,\qquad h_L=\lim_{t\to\infty}\partial_t J_*(t,L).
\]
此处 \(M_L(t)\) 不含零点原子。所需等式包括
\[
 \begin{split}
 &J_*(a\ell)=J_*(\ell)+4\log a,\quad
            \sum_{\alpha=1}^4D_\alpha J_*=4,\quad J_*({\bf1})=0,\\
 &\partial_t J_*(t,L)=h_L-M_L(t),\\
 &D_iJ_*(t,L)=4/3+t\left[D_iJ_*(1,L)-4/3
     +\int (e^{-E}-e^{-tE})(2dm_{L,i}-dm_L)\right].
 \end{split}                                                       \tag{M2}
\]
对第 3 行再按时间作对数导数，得
\[
  D_tD_i J_*(t,L)
   =D_iJ_*(t,L)-4/3
               +t^2\int E e^{-tE}(2dm_{L,i}-dm_L) .              \tag{M3}
\]
把 \(t,L_i\) 互换，右侧以另一根为时间的值必须相同。这是新加入的行。

这里不必假定分量测度关于 \(L\) 可微。对正紧形状，
[STATIC (72)](../physical-pressure91/STATIC.md) 及 Euler 等式给局部一致的
\(M_L(t/2)\) 上端，所以第 3 行对 \(t\) 的二次导数一致有界。
\(D_iJ_*\) 连续，见 [AVERAGE 第 1 节](../physical-pressure91/AVERAGE.md)。
故由时间差商局部一致收敛，(M3) 连续，交换后的混合偏导同样连续。
两者作为分布导数相同，遂逐点相同。整盒乘公因子不改变对数导数，
所以每一侧都可先把本侧最短空间边归一为 1。

## 2　如何复原全部约束

[rows.py](rows.py) 直接构造每个物理能量上的有理核。
以 \(r=4/3,\ n=5\) 取空间 \(L=(1,r^i,r^j)\)，\(0\le i\le j\le n\)。
普通四边的指数跨度至多 \(n\)，能量积分一直覆盖 \(0<E<\infty\)。
函数的值由
\[
 \begin{split}
 J_*(t,L)&=f_L+(t-1)k_L+\int
    \left[\frac{e^{-tE}-e^{-E}}E+(t-1)e^{-E}\right]dm_L,\\
 k_L&=\partial_t J_*(1,L),\qquad f_L=J_*(1,L)
 \end{split}
\]
恢复。\(k_{111}=1\)。三短边等长和两短边等长的情形分别用 Euler 式解
\(k_{0j},k_{ij}\)，用换轴解 \(f_{0j},f_{ij}\)，同
[SHAPES 第 43 节](../physical-entropy91/SHAPES.md)。
各次出现的 \(\log a\) 先以二的幂缩到 \([1,2]\)，再用
\(2\operatorname{artanh}((a-1)/(a+1))\) 的 32 项和正几何尾。
等号的常数取区间中点，误差单独存放；不等式只向外放宽。

随后逐项写进换轴、Euler、(56)、通量 (M2) 和
[支撑线 (73)](../physical-pressure91/STATIC.md)。
在 (73) 中，\(D_i h\) 用 (M2) 第 3 行除以 \(t\) 的极限作支撑斜率。
每个三元组沿一轴只比较指数增加或减少 1。
最后在每个四元组中对不同的两种轴长写 (M3)。
把底数、指数跨度分别设为 \(4/3,5\) 时，
上述前 563 行与第 91 轮的实际公式相同，最后 165 行为混合偏导。
生成时曾逐行把上一版的 Poisson 基底转回物理核，逐项核对 728 行及误差常数。
本目录的正式复算无需上一版程序。

从目标 \(y\) 减去 [weights.json](weights.json) 的有理权重乘各行，
每个不等式权重均非负，再扣全部等号常数的区间误差。
结果为 \(y\) 的下端，写成
\[
 c_0+c_1 y+\sum_{L,i}\int Q_{L,i}(E)\,dm_{L,i}(E),\qquad
 Q_{L,i}(E)=\sum_s(a_s/E+b_s+c_s E)e^{-sE},\quad\sum_s a_s=0.      \tag{M4}
\]
相等轴的分量在此可以合并。所有 \(s>0\)，分母 \(E\) 在零点的奇性可去。
权重来自浮点有限能窗搜索，截断、舍入和停止状态均不进入下端的证明。

## 3　所有能量上的统一核验

[bernstein.py](bernstein.py) 对 (M4) 做分段有理下界。
对同一空间先把所有分量的 \(s\) 合并确定 \(s_0=\min s,\ s_1=\max s\)。
令 \(V=\prod L_j\)，有
\[
        M_L(v)\le V(1+y)(1+3/v^4)\qquad(0<v\le1)
\]
由 [第 91 轮证书第 2 节](../physical-pressure91/CERTIFICATE.md)。
若 \(y\ge1/20\) 则 \(c\ge63/80>c_*\)，故以下可取 \(y\le1/20\)。
在 \(v=1\)，用更紧的
\[
 \frac{M_L(1)}{1+y}\le
 \begin{cases}
   1/21,&i=j=0,\\
   (4/3)(V-20/21),&0=i<j,\\
   2(V-20/21),&0<i\le j .
 \end{cases}                                                       \tag{M5}
\]
第一行来自 \(M_{111}(1)\le y\)。
由 \(h_L\le V(1+y)\)，在第二行用
\(3k_{0j}\ge4-V(1+y)\)，在第三行用 \(2k_{ij}\ge4-2V(1+y)\)。
二者来自 Euler 式中其余方向的同一首斜率上端。
因 \(1/(1+y)\ge20/21\)，得到 (M5)。

若在某一能量段各 \(Q_{L,i}\ge-\epsilon e^{-vE}\)，
所有分量只须共同支付 \(\epsilon M_L(v)\)，因为它们为正且和为 \(m_L\)。
从 \([0,4]\) 用 \(v=1\) 开始。随后每个 \([a,2a]\) 用 \(v=3/a\)，
直到末端不小于 \(320/s_0\) 且不小于 8。
对 \([4,8]\) 另验 \(v=1\)，容许同 \([0,4]\) 合并取最大费用。
无穷尾取 \(v=\min(1,s_0/2)\)。因 \(E\ge320/s_0\ge1\)，
\[
 e^{vE}|Q_{L,i}(E)|
      \le 2^{-100}\sum_s (|a_s|+|b_s|+4|c_s|/s_0)
\]
用 \(E e^{-s_0 E/4}\le4/s_0\) 和 \(e^{-80}<2^{-100}\) 即得。

在有限段中进一步等分，在每个 \([A,A+H]\) 令 \(E=A+Hz,\ 0\le z\le1\)。
核验对象是
\[
       E e^{vE} Q_{L,i}(E)
         =\sum_s (a_s+b_s E+c_s E^2)e^{(v-s)A}e^{(v-s)Hz}.
\]
右端按 \(z\) 作 13 次指数展开。
指数余项绝对值至多
\[
       e^{(v-s)A+\max(0,(v-s)H)}
              |(v-s)H|^{14} z^{14}/14! .
\]
把二次式按 \(z\) 展开后各项绝对值乘此余项并减掉，
得到次数至多 16 的多项式下端。
\(A=0\) 时常数项用 \(\sum_s a_s=0\) 精确设为零。
程序用分母 \(2^{240}\) 的定点整数向外取整。
对 \(-180\le t\le8\) 的指数值，以
\((1+t/n)^n\) 和 \((1-t/n)^{-n}\)，\(n=2^{100}\)，在初值向外舍入后
连续平方 100 次夹住 \(e^t\)。更小的 \(t\) 用 \(0\le e^t\le2^{-240}\)，因为 \(e^{.7}>2,\ .7\cdot240<180\)。

对上述下端 \(\sum_k p_k z^k\)，其 16 次 Bernstein 系数为
\(\beta_j=\sum_{k\le j}\binom jk p_k/\binom{16}k\)。
同阶 \(E\) 的系数为 \(A+Hj/16\)。
故取所有负系数的 \(-\beta_j/(A+Hj/16)\) 与零的最大值，便有
\(Q_{L,i}\ge-\epsilon e^{-vE}\)。分母为零的唯一情形是 \(A=j=0\)，此项已精确为零。
需要更紧时用 de Casteljau 在中点二分，逐次向下舍入。
无论提前停在何处，使用的都是整个区间的下端。

## 4　数值结果和复算

在本目录运行

~~~sh
python3 -B check.py
~~~

共 728 行，597 个非零权重，全部 165 个混合偏导等式均被使用。
核验 8714 个基本子段，额外的二分不计入这个数。
总损失至多 \(0.000663929336(1+y)\)。
将实际有理损失系数记为 \(\epsilon\)，程序检查 \(1+\epsilon-c_1>0\)，由 (M4) 得
\[
          c=\tfrac34(1+y)\ge
          \min\left(\frac{63}{80},
           \frac34\left[1+\frac{c_0-\epsilon}{1+\epsilon-c_1}\right]\right)
                                  >0.783413078101 .
\]
与 \(c\le.78341\) 矛盾。这里的有限有理验证只核查给定权重推出的下端，
没有核验真实 Wilson 冷端的假设，也不宣称已找出最优常数。
