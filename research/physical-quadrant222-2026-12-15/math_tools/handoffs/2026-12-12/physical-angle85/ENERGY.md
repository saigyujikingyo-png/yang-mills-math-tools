# 用一只两根长边相等的截面上控无限空间热压

适用范围是 [ANGLE](../physical-cooling85/ANGLE.md) 的共同实形状族。沿用 [COOL (8)](../physical-cooling85/COOL.md) 中的单轴冷却。对有限横截面 \({\bf L}\) 写
\[
 M_{\bf L}(v)=-S'_{\bf L}(v)
     =\frac{\sum_j E_j({\bf L})e^{-vE_j({\bf L})}}
                  {\sum_j e^{-vE_j({\bf L})}} .
\]
这是**总**热平均激发能，包含所有扇区，扣去该横截面的首能。首级重数不需事先知道。本文的能量判据在 \(S\) 多出一个与热时长无关的常数时保持不变。

## 1　同一横截面的两个温度与换轴

固定另两根周期 \(Y,Z\)，记 \(W=YZ\)。取 \(x>r>0\)，对可变周期 \(u\) 写
\[
 \begin{split}
 b&=W p(\infty,\infty,Y,Z),\quad
 g(u)=uW[p(\infty,u,Y,Z)-p(\infty,\infty,Y,Z)],\\
 F(v,u)&=vu[W p(v,u,Y,Z)-b]
        =\log\sum_j \exp(v\lambda_j(u)),\quad
 \lambda_j(u)=g(u)-E_j(u,Y,Z).
 \end{split}                                                     \tag{E1}
\]
\(F\) 对两个变量对称。\(g\) 非负、非增、凸，且 \(u g(u)\) 非增。以下 \(m(v)=M_{x,Y,Z}(v)\)，\(d=x-r\)，\(B=g(r)-g(x)\)。对任意 \(v>x\) 有
\[
 \boxed{\quad
    \left(1-\frac{x^2}{v^2}\right)g(x)
       \le\left[1+\frac{2x}{d}\{1+(v-x)B\}\right]m(x).
 \quad}                                                          \tag{E2}
\]

**证明。** 以 \(q_j(v)=e^{-vE_j(x,Y,Z)-S_{x,Y,Z}(v)}\) 记真热权。由 [ANGLE (2)](../physical-cooling85/ANGLE.md) 两边的比较，可取一列 \(h\downarrow0\)，沿该列每个有限序号的右差商同时趋于一个 \(a_j\)，满足
\[
 |a_j|\le \frac{B+E_j(x,Y,Z)}d .
\]
对 \(0<h<d\)，同一个数还上控该差商绝对值，且
\(\lambda_j(x+h)\le g(r)-(B+E_j(x,Y,Z))/2\)。
故求和后求导由正时迹的可和性控制。无穷能项始终缺席。换轴使总和的导数在每个实点都存在。于是同一批 \(a_j\) 对所有 \(v>0\) 同时给出
\[
 \Phi(v):=\frac1v\,\partial_u F(v,x)
    =\sum_j q_j(v)a_j=\frac{g(v)-M_{v,Y,Z}(x)}v.                  \tag{E3}
\]
这里不需要每个有序根或 \(g\) 在 \(x\) 可微。特别是
\(\Phi(x)=(g(x)-m(x))/x\)，而 \(v>x\) 时 \(\Phi(v)\le x g(x)/v^2\)。

另一方面，
\[
 \|q(v)-q(x)\|_1\le 2(v-x)m(x).
\]
事实上对 \(w\ge x\)，有 \(\sum_j|q'_j(w)|\le 2m(w)\le2m(x)\)。由此
\[
 |\Phi(v)-\Phi(x)|\le
   [B\|q(v)-q(x)\|_1+m(v)+m(x)]/d
       \le 2m(x)[1+(v-x)B]/d .
\]
合并两个方向即得 (E2)。证明使用有限形状的全部谱和，不对单个本征向量作跨几何配对。

## 2　一只有限盒的无加性损失测试

对任意可送到无限的真实形状，令
\[
 e(t\mid{\bf L})=t[p(t,{\bf L})-p(\infty,{\bf L})],\qquad
 e_p(t)=t p(t,\infty,\infty,\infty).
\]
这里 \(p(\infty,\infty,\infty,\infty)=0\)。对 \(y>t\)，换轴后按 (8) 有
\[
 e(t\mid y,{\bf A})=
 e(t\mid\infty,{\bf A})-\tfrac ty e(y\mid\infty,{\bf A})
                         +\tfrac ty e(y\mid t,{\bf A})
 \ge (1-t^2/y^2)e(t\mid\infty,{\bf A}).                           \tag{E4}
\]
这也见 [RECTANGLES (X4)](../physical-thermal85/RECTANGLES.md)。先后应用两次，得
\(g(x)\ge W(1-x^2/Y^2)(1-x^2/Z^2)e_p(x)\)。
设 \(C\) 使 \(g(u)\le C W/u\) 对 \(Y,Z,u\ge1\) 成立。取 \(r=x/2,\ v=2x\) 于 (E2)，得到
\[
 \boxed{\quad e_p(x)\le
 \frac{4(5/W+8C)}{3(1-x^2/Y^2)(1-x^2/Z^2)}
               M_{x,Y,Z}(x),\qquad x\ge2,\quad Y,Z>x .\quad}      \tag{E5}
\]
例如取 \(Y=Z=2x\)，右边系数一致有界。没有 \(O(1/x)\) 的加性误差。两条等长的轴须分别取时间和空间，另外两条留出正余量。(E5) 中 \(M\) 未除以 \(xW\)。除以体积时，要在右端补回这一因子。

## 3　用于实际的每一支撑相

固定原 Wilson 盒 \(R^4\) 的时钟、裸作用和提取，辅助盒只改周期。取 \(x\ge2\) 为整数，\(Y=Z=2x\)。令
\[
 M_*(x)=\liminf_R\liminf_N M_{(x,2x,2x),R,N}(x).
\]
上标或下标 \(R,N\) 在这里仅标明裸作用。由[第 84 轮 (A31)–(A33)](../physical-audit84/PROFILE.md) 和 [SCALES (A44)](../physical-audit84/SCALES.md)，每个固定 \(R,x\) 可沿任意细化子列再取一列，使 \(e_{R,N}(x)\) 与这个 \(M\) 同时收敛到同一形状族的相应量。真空归一谱和及一阶导数在正时局部一致收敛。因而
\[
 \limsup_N [ e_{R,N}(x)- C_0 M_{(x,2x,2x),R,N}(x)]\le0
\]
对每个这样的 \(R,x\) 成立，\(C_0\) 可统一选取。再用 [COOL (13)](../physical-cooling85/COOL.md)、[WINDOW (7)](../physical-audit84/WINDOW.md)，得
\[
 j_*(x)\le C_0 M_*(x),\qquad
 \boxed{\quad \Delta_\xi\ge
    \limsup_{x\to\infty,\;x\in\mathbb N}\frac{-\log M_*(x)}x .\quad} \tag{E6}
\]
若任何支撑相在 \((0,g_0)\) 中有正谱，则 \(M_*(x)\ge c_{g_0}e^{-g_0x}\) 对每个整数 \(x\ge2\) 都成立。这里不必把辅助横截面的最低正能认作该相的粒子质量。\(M_*\) 可除以 \(4x^3\)，指数不变。

还有无需另测真空能的充分检验。取整数 \(L>x\)，在同一格上对辅助空间记 \(F_0(v)\) 为普通的未减真空对数配分。由 \(M\) 递减、割线及 \(S\ge0\)，
\[
 M(x)\le F_0(x-1)-F_0(x)+[F_0(2L)-F_0(L)]/L+S(L)/L.             \tag{E7}
\]
事实上 \(F_0(v)=\alpha v+S(v)\)，右侧至少是 \(S(x-1)-S(x)\)。先固定 \(x,L,R\) 细化后，\(S(L)\le C_1 x^2\) 由 (11) 和单调性给出。每个 \(x\) 可预定 \(L_x=\lceil e^{a x}\rceil+x,\ a>0\)。将 (E7) 前三项合在一起取正部，按 (E6) 的次序取两重下极限，称为 \(D_*(x)\)。则对每一相
\[
 \Delta_\xi\ge
 \min\!\left\{a,\limsup_{x\to\infty}\frac{-\log D_*(x)}x\right\}.
\]
每个时距测试只用四个同裸作用的普通矩形，长圆代价可能很高。未把取正部移至各对数项内部。

**局限。** 本页没有证明 (E6) 右端严格为正。对 [SHARP (16)](../physical-cooling85/SHARP.md)，在 \(x,2x,2x\) 的空间上取时间 \(x\)，第一组号给 \(M(x)\sim(\pi/12)W/x\)，其它三组指数小。该例满足 (E5)，同时容许无隙。给任意形状族的 \(Z\) 乘同一正整数，\(M\) 与 \(e_p\) 不变，\(S\) 则增加该整数的对数。这是保留计重正迹的归一对照，不要求这个对照还具有严格正的唯一真空核。
