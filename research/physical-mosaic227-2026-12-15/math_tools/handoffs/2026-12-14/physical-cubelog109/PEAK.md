# 普通四轴实表上，压强下降能在多窄的区间内显出大热秩

这里检验 [局部上行 (L9)–(L10)](README.md)。有一族真正四轴对称、每轴正热谱、重数为整数的普通矩形表，满足有序根比较和有一条无穷轴的压强比较。存在一块 \(I=[s,s+\ell]\)，旧压强量级 \(A\to\infty\)，使
\[
 \begin{split}
 Y(s)&\longrightarrow\log(16/3),\qquad Y(s+\ell)=L+o(1),\\
 \int_I D(x)\,dx
   &=\frac{\ell}{4}\log(25/9)+\frac{3 L^2}{8A}(1+o(1))+o(1),\\
 \log\left(1+\ell^{-1}\int_I Q^p\right)
   &=\tfrac32 p L-\log A+O_p(1)\qquad(p>0\text{ 固定}).
 \end{split}                                                        \tag{P1}
\]
可取 \(\log A=o(L),\ L=o(A)\)。若 \(L/\sqrt A\to\infty\)，还有
\[
 \int_I b(x-\ell)D(x)\mathbf1_{\{D(x)\ge Y(x)/2\}}\,dx
                   \sim \tfrac{17}{256} L^2 .                       \tag{P2}
\]
故 (L10) 的平方根阶可达。特别 \(L\sim\sqrt A\) 时，整块 \(\int D=O(1)\)，原来的积分外对数仍为 \(\asymp_p L\)。只给左端 \(Y(s)\)、\(\log(1+b(s-2\ell))\) 和 \(\int_I D\)，不足以用跨表统一的线性估计控制单块出口 \(Y(s+\ell)\)。

## 1　同一张表上的几组普通谱

沿用 [四轴直接和](../physical-cube109/MODEL.md) 的 \(c=\pi/12,\ Z_\oplus\) 及其对称双变量因子。记 \(U=\prod_i l_i\)。给定 \(u_*\to\infty\)，取
\[
 A=c u_*^2,\qquad a=c/u_*^2,\qquad
 H\in\mathbb N,\quad L=\log H,\qquad
 Z(\mathbf l)=H+e^{-aU}Z_\oplus(\mathbf l).
\]
每个 \(A,H\) 固定后这是一张全正形状实表。任一时间轴下第一项有 \(H\) 个静止编号，第二项给原直接和的每个指数减掉同一个 \(aV\)，\(V\) 为该横截面体积。可用原逐点非负核的直和。实解析性、正时可迹和正整数重数均保留。混合谱熵只多至多 \(\log(H+4)\) 的块标签熵，所以每张表在所有边大于固定正下端时仍达 [P1](../../2026-12-12/physical-thermal85/PRESSURE.md)。全无限密度为零，空间 \((L_1,L_2,L_3)\) 的首根压强为
\[
 P(\infty,\mathbf L)=\left[c\max(V^{-2},L_1^{-2},L_2^{-2},L_3^{-2})-a\right]_+ .
\]
因而 [R2](../../2026-12-12/physical-thermal85/ROOTS.md) 及 [P3](../../2026-12-12/physical-thermal85/PRESSURE.md) 均适用。

取 \(u_0=1,\ x=\log u,\ s=\log u_*-\ell/4\)，记 \(z=x-\log u_*\)，在所用闭区间 \(-9\ell/4\le z\le3\ell/4\) 上，充分大的 \(u_*\) 给
\[
                  b(x)=f(z)_+,\qquad f(z)=A(e^{2z}-e^{4z}) .
\]
特别 \(b(s), b(s-2\ell),\sup_{[s-2\ell,s+\ell]}b\) 都与 \(A\) 同阶。

## 2　三时长差

在空间 \(u^3\) 读实际时间 \(ju,\ j=1,2,3\) 的 \(Z_j\)。在 \(I\) 上令 \(r=e^{f(z)}\)，由 [MODEL](../physical-cube109/MODEL.md) 的双变量换向和指数衰减，存在 \(\kappa>0\) 使
\[
 Z_1=H+4r(1+O(e^{-\kappa A})),\quad
 Z_2=H+3r^2(1+O(e^{-\kappa A})),\quad
 Z_3=H+3r^3(1+O(e^{-\kappa A})).
\]
确实移位前第 \(j\) 项的非主支相对乘子为 \(e^{-c(j-1/j)u^2}\)，恰在 \(j=1\) 多保留一份。乘 \(e^{-ja u^4}\) 只作用于这四块。记三个主式为 \(U_1,U_2,U_3\)。有恒等式
\[
 U_1U_3-U_2^2=H r\bigl[3(r-1)^2+1\bigr]+3r^4 .
\]
误差至多 \(C e^{-\kappa A}(H r+H r^3+r^4)\)，原主项一致下控这个括号的固定正倍数。因此 \(Q=Z_1^2(Z_1Z_3-Z_2^2)/Z_2^3\) 用主式代替后只有 \(O(e^{-\kappa A})\) 相对误差。没有把两项 \(H^2\) 各自放宽。

当 \(r\le1\)，\(Q\asymp r\)。当 \(r\ge1\)，
\[
 Q\asymp \left(\frac{r(H+r)}{H+r^2}\right)^3 .
\]
因而在整块内有
\[
 \begin{split}
 D&=3\max(0,\min(f,L-f))+O(1),\\
 Y&=2\max(L,f)-\max(L,2f)+O(1).
 \end{split}                                                        \tag{P3}
\]
在 \(z\) 为负的固定点，\(D\to\log(25/9)\)，\(Y\to\log(16/3)\)。在 \(z\) 为正的固定点，\(D\to0,\ Y-L\to0\)。故 (P3) 第一式的余项积分趋于 (P1) 的常数项，用有界收敛即可。

在 \(I\) 上 \(f\) 严格递减，\(-f'\asymp A\)。在 \(0\le f\le L\) 上还有
\(-f'=2A(1+O(L/A))\)。于是三角形主项的积分为
\[
         \frac{1+O(L/A)}{2A}\int_0^L3\min(v,L-v)\,dv
              =\frac{3L^2}{8A}(1+O(L/A)).
\]
同一区间上 \(\int Q^p\asymp_p e^{3p L/2}/A\)，因为被积量与
\(\exp[3pL/2-3p|f-L/2|]\) 同阶。其余积分有界，得 (P1)。

在 \(f=vL,\ 0<v<1\) 处，\(b(x-\ell)/A\to3/16\) 一致，且 \(Y/L\to1\) 于 \(0<v\le1/2\)，\(Y/L\to2(1-v)\) 于 \(1/2<v<1\)。故指示函数几乎处处趋于 \(\mathbf1_{\{v>1/6\}}\)。区间外至多付 \(O(A)=o(L^2)\)，于是 (P2) 的系数为
\[
               \frac{3}{32}\int_{1/6}^1 3\min(v,1-v)\,dv
                      =\frac{17}{256}.
\]

## 3　排除两种误读

大重数不必是真空重数。可把 \(H\) 换成 \(\sum_{j=0}^{H-1}e^{-j e^{-A^2}U}\)，使在 \(z>0\) 的冷端真空单重。这个变化在 \(I\) 的三个读数上至多为 \(C H^2 A^2 e^{-A^2}\)。由 \(H=e^{o(A)}\) 且 \(|f|\le C A\)，原行列式相对误差仍趋零，(P1)–(P2) 不变。首指数不变，充分冷处第一项的其他编号都有严格负指数。

此例只给单步上行的尖障碍。随 \(A\) 增大换了实表，各表的全尾首指数甚至最终为零。它未满足 [MODEL](../physical-cube109/MODEL.md) 所指出的联合紫外输入，也没有建立全套平移、斜向转移及真实原格。因此不能用它反驳常数可依赖单一实表的 (24) 改式，不能声称它给出无严格初值的 Wilson 历史。
