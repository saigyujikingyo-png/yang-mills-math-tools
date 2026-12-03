# 指定真空的物理横差，多列、混合词和一个共同的有限位移带

这一节在同一真空相或同一正谱混合中，独立处理连续极限。取[平面零角词](../quarter-plane/DENSE.md)，包括内部标签的角平均，固定 t,x 平面的同一个中心轴。在 k 个不同正高度 \(r_j\) 各放任意有限组词。每个高度严格超过所放词的支架半径，保留反射缓冲。对一组系数，先在同一高度内合成。不同高度的词可以不同。固定每个分离布局，按原构造先细化、再提取大体积极限，随后才取角平均与空间涂抹的极限。没有用无限格结论掉换这个顺序。

记 \(\Psi\) 为以上组合，\(F_l=(1-U_x(l))\Psi\)，\(A_l=\|F_l\|^2,\ B_l(h)=\langle F_l,e^{-hH}F_l\rangle\)。平均总是先配对再平均，保留跨词、跨时全部交叉。下列式子对每个系数组合成立，故是矩阵序。\(H^{-1}\) 以正二次型理解，零能已消掉。

## 1　横差长度在 0 到 L 间均匀平均

以横线表示 \(dl/L\) 平均，定义 \(\Lambda=2\sum_{j=1}^k r_j+kL\)。则
\[
 \boxed{\quad
 \overline{\langle F_l,H^{-1}F_l\rangle}\le\Lambda\overline{A_l},
 \qquad
 \overline{B_l(h)}\le\left(\frac{\Lambda}{\Lambda+h}\right)^2\overline{A_l}.
 \quad}                                                            \tag{9}
\]
L 可为任意正数。一个高度同时放许多词只记一次。这个估计用有限位移，无需在数据中形成导数。若令 L 趋零，先除以 \(L^2/3\)，恢复一阶导数版，可同时与[原导数迹界](../diagonal-table/PHYSICAL.md)取优。

**正壳。** 由[平面快度表示](../quarter-plane/DENSE.md)和[混合词极化](../diagonal-table/PHYSICAL.md)，可逐平面质量 M 和矩阵谱平方根的输出分量验证。写
\(E=M\cosh u,\ p=\sqrt{E^2-M^2}\)，两支快度积分给共同密度常数乘 \(1_{E>M}dE/p\)。取 \(g(E)=\sum_j c_j e^{-r_jE}\)。横差平方给 \(2(1-\cos lp)\)，所以均匀平均后的能量密度正比于
\[
 |g(E)|^2\, E\,\frac pE f(Lp),\qquad
 f(t)=\frac{t-\sin t}{t^3}=\tfrac12\int_0^1(1-y)^2\cos(ty)\,dy .
\]
已省去正因子。单独的零能常量不贡献。

若 \(LM\ge2\)，直接用 \(E\ge2/L\)，\(e^{-2h/L}\le(1+h/\Lambda)^{-2}\)。其余壳上 \(e^{LE}(p/E)f(Lp)\) 非减。确实 \(p/E\) 非减，当 \(0\le t\le\sqrt{12}\)，
\[
 f(t)\ge1/6-t^2/120\ge1/15,\qquad |f'(t)|\le t/60 .
\]
因此 \(-\partial_E\log f(Lp)\le L\sqrt{t^2+(LM)^2}/4\le L\)。当 \(t\ge\sqrt{12}\)，由 \(1-\cos t\ge0\) 有 \(-f'/f\le3/t\)，故同一上端为 \(3L\sqrt{t^2+4}/t^2\le L\)。余下只需对 \(E|g(E)e^{-LE/2}|^2dE\) 验证 (9)，非减倾斜只降低递减乘子的均值。

**一维尾式。** 写 \(g_0(E)=\sum_j c_j e^{-(r_j+L/2)E}\)，\(G(y)=\int_y^\infty |g_0(x)|^2dx\)。令 R 为指数的对角阵，K 为在此积分内的指数 Gram，a 为 y 处指数列，则 \(RK+KR=aa^*\)。取 \(K^{-1}\) 的迹配对得 \(a^*K^{-1}a=2\operatorname{tr}R=\Lambda\)。所以 \(|g_0(y)|^2\le\Lambda G(y)\)，\(G(y+z)\ge e^{-\Lambda z}G(y)\)。再令
\[
 W(y)=\int_y^\infty x|g_0(x)|^2dx
     =yG(y)+\int_y^\infty G(x)dx\ge(y+1/\Lambda)G(y).
\]
在零点读出逆能量上端。由 \(-W'/W\le\Lambda^2y/(1+\Lambda y)\) 积分，
\(W(y)/W(0)\ge(1+\Lambda y)e^{-\Lambda y}\)。对 \(e^{-hy}\) 分部积分即得 (9)。该步也可直接在每一有限矩阵的系数方向实施。

## 2　仅取一个固定的物理位移 L

取 \(R_*=\max r_j,\ b=2\pi/L,\ \Gamma=k(k+4+2R_* b)/b\)。则
\[
 \boxed{\quad \langle F_L,H^{-1}F_L\rangle\le\Gamma A_L,\qquad
        A_L-B_L(h)\ge\frac h{\Gamma+h} A_L .\quad}                   \tag{10}
\]
这次没有位移平均。高能 \(E\ge b\) 的逆乘子至多 \(1/b\)。只需在 \(0<E<b\) 处理 \(M<b\)。在此窗把横差能量密度相对 \(E\,dE\) 写成常数乘
\[
 1_{E>M}\frac pE
 \left(\frac{\sin(\pi p/b)}{\pi p/b}\right)^2 |g(E)|^2.
\]
在窗上对固定壳的 \(H^{-1}\) 比值取最坏方向，用[指数排序](../corner-team/seed26-proof.md)的递增乘子版本，把全部高度向最大值合流。可先离开零再取极限，固定方向用差商基，得到次数小于 k 的多项式乘 \(e^{-R_* E}\)。令 \(x=E/b\)，\(\sigma=M/b\)。由[正弦乘积](https://dlmf.nist.gov/4.22#E1)，上述 sinc 平方的负对数导数乘 \(1-x\) 为
\[
 4x(1-x)\sum_{n\ge1}\frac1{n^2-x^2+\sigma^2}
 \le4x/(1+x)+3x(1-x)\le 3.
\]
因此去掉平方多项式后，相对 \(x(1-x)^\alpha dx,\ \alpha=3+2R_*b\) 的密度非减。这里用到 \(e^{-2R_*bx}/(1-x)^{2R_*b}\) 非减。故逆 x 上端由权 \((1-x)^\alpha\) 下乘 x 的 k 阶压缩最小根的倒数支付。它不超过全体根的倒数和 \(k(k+\alpha+1)\)，其中 Jacobi 多项式参数需保留首阶系数。按[Jacobi 展开](https://dlmf.nist.gov/18.5#E7)，常数项归一后一次项恰为 \(-k(k+\alpha+1)\)。除以 b 得所取的 \(\Gamma\)。由 \(e^{-hE}\le 1/(1+hE)\) 和 \(E^{-1}\) 上的 Jensen 得第二式。

## 3　同一高度能给出的精确门槛

一个高度、同高度任意混合词，记中心分离 \(T=2r_1\)。若平面谱底至少 a，则对 \(L>0\)
\[
 \frac{B_L(h)}{A_L}\le
 \frac{K_0(a(T+h))-K_0(a\sqrt{(T+h)^2+L^2})}
 {K_0(aT)-K_0(a\sqrt{T^2+L^2})}.
                                                                    \tag{11}
\]
a=0 时用 \(\log(1+L^2/(T+h)^2)/\log(1+L^2/T^2)\)。由 [K 的热核表示](https://dlmf.nist.gov/10.32#E10)，每壳的分母正比于
\[
 \int_0^\infty (1-e^{-L^2u})e^{-T^2u-M^2/(4u)}du/u .
\]
前进 h 只乘 \(e^{-((T+h)^2-T^2)u}\)。增大质量使 u 的倾斜非减，故比值非增。单质量壳在这个标量表示中取等，未声称每种壳都是规范理论的真谱。若同一 L、h 下在任意趋于无穷的 T 子列上满足 (11)，普通谱倾斜极限给可见的能量底至少 a。平面零角词的横差在每个非零壳上都有任意接近静止点的正质量，所以读出同一平面谱底。要传至整相需[正能开窗覆盖](../quarter-plane/DENSE.md)和[指定相支撑](../../../../scalar/phase_ir_transfer.md)。式 (9)、(10) 或 (11) 的零参数没有提供任何 a>0。
