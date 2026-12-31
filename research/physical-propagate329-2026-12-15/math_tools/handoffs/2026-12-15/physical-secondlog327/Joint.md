# 任意长边、两条空间缝与半个双对数

2026-12-31。固定 [Contour](Contour.md) 的同史前件及其 \(u,a_u,b,B,K\)。采用 [Skew](Skew.md) 的斜空间三列和真实列平移角色，先有理、后实补全。令 \(S\to\infty,\ u\) 留在固定正紧段，\(a_u=A(u)/u\ge a_0>0\)，不限 \(S/T\)。设
\[
 W_S=S\sqrt{\log S},\quad d_i^\psi=a_uS-\nu_i^\psi,\quad
 w_i^\psi=\nu_1^\psi-\nu_i^\psi,\quad z_i^\psi=W_S e^{-u d_i^\psi}.
\]
顺序计重，空位的热权为零。\(M^\psi(tu,S)\) 表示所有非平凡列角色的 \(e^{-tu d_i^\psi}\) 之和，使用当前 \(a_u\) 归一。下文常数一致于两条任意横缝 \(\psi\)。

## 1　从普通根到斜根

存在层无关的 \(K,C\) 使
\[
 \boxed{u d_i^\psi\ge\log W_S-C
       \quad(i>K\ \text{或列平移角色非平凡}).}                    \tag{J1}
\]
对任一固定 \(\eta>0\)，
\[
 M^\psi(tu,S)\le C_\eta(e^C/W_S)^{t-1}\qquad(t\ge1+\eta).
                                                                    \tag{J2}
\]
还有所有空间缝共用的 \(b_S\in[3A,4A]\)，\(A>1\) 固定，使 \(z>b_S\) 的各份与普通表按重数配对，相应 \(z\) 的距离至多 \(O(e^{-cS})\)。

**普通表。** [Density 第 4 节](Density.md) 在 [Contour (A)](Contour.md) 的记号下给普通结论 \(z_i^0\le A\) 于两种位置。该步使用 [Axis (A2)](../physical-longangle310/Axis.md) 对真实纵整数的短时控制。只需在原峰 \(u=1,S\asymp T\) 使用时，可改用 Density 前三节，纵尾只读 [Full (F1)](../physical-subarc320/Full.md)。

**横缝。** 写 \(W=W_S,\ r=\lceil S\rceil,\ \delta=u/(2r)\)，引入
\[
 V(z)=\big(e^{\delta(a_uS+u^{-1}\log(z/W))}-1\big)^2,\quad V(0)=1,
 \qquad Q_n^\psi=\sum_i V(z_i^\psi)(z_i^\psi)^n .
\]
换轴 \(Z^\psi(y,S;0)=Z^0(S,y;(0,\psi))\) 给 \(\nu_1^\psi\le A(S)\le a_uS\)。在 \(u\le y\le2u\)，\(A(y)\le a_u y\)，在该固定紧段用普通表的有界二阶导数初值及非平凡角色总热权初值，从时刻一积分到 \(S\)，得
\[
               e^{-a_u yS}|Z^\psi(y,S;0)-h|\le C .
\]
若 \(y\) 有理则先沿原表进行。按 [Skew (4)–(5)](Skew.md) 以 \(nu+j\delta\) 的正二差精确消平台，及 [Three (2)](../physical-twoarc325/Three.md)，有
\[
 Q_1^\psi\le C W,\qquad
 \sum_{\nu_i^\psi\ge a_u S/2}e^{-u d_i^\psi}\le C,\qquad
 M^\psi(u,S)\le C S^4 .                                               \tag{J3}
\]
这一步在 \(S\ll\log h\) 时仍然适用。

取 \(N=\lfloor S/(2u)\rfloor,\ N\le n\le N+2K,\ y=nu+j\delta\)，\(j=0,1,2\)。换轴后的普通表空间长 \(y\asymp S\)，在这张表上同样取短时 \(u\) 及基准 \(a_u\)。从已得的普通单根界与 (J3) 直接升幂，故
\[
 |Q_n^\psi-Q_n^0|
 \le C W^n\max_j M^0(S,y)
 \le C W^n S^4(C'/W)^{S/u-1}\le e^{-cS\log S}.                      \tag{J4}
\]
这里 \(e^{a_u j\delta S}\) 一致有界。读数涉及面积约 \(S^2/2\)，只用普通单根界和同层精确换轴。

在 (J4) 组合 \(z^N\prod_{p\in P}(z-p)^2\)，\(P\) 为普通表 \(z>A\) 的多重集。系数绝对和至多 \((1+W)^{2K}\)。普通表留下的总量至多 \(C W A^{N-1}(1+W)^{2K}\)。任一斜点 \(z\ge2A\) 有 \(V(z)\ge c_0>0\)，逐项除以 \(z^N\) 得其距 \(P\) 至多 \(C e^{-cS}\)，空集时无此点。现在完全沿用 Skew 第 3–4 节。用普通点的小闭邻域连通分量取共同切点，按 \(V(z)z\) 除掉权，只对切点以上的分量连续逼近。每个固定 \(q\) 上，插入 \((1/q,v/q)\)，\(v=0,e_1,e_2\)，以及无插入，所得分量迹连续且仅取有限个值，故重数及平凡性从普通表保留。对任意实缝及实长度按 Skew 第 6 节补全，或按共同有限角色逼近并留常数余量。这证明配对和 (J1)。在 (J3) 上将高指数和其余分开，后者再乘 \(e^{-(t-1)u a_uS/2}\)，即得 (J2)。没有在热时 \(u\) 上断言所有非平凡角色总量为 \(O(1/W)\)。

## 2　真正归首与平台扣除

若 \(S B(u)=O(1)\)，则 \(0\le u d_1^0=S B(u)-uB(S)=O(1)\)，故首点在共同切点以上。由配对
\[
 |\nu_1^\psi-A(S)|\le Ce^{-cS}/W,\qquad
 u w_i^\psi\ge\log W-C\quad(i>K\ \text{或角色非平凡}).              \tag{J5}
\]
当 \(u=1,\ D=S B(1)\) 不限时，[Audit 第 2 节](Audit.md) 的短时移动同样用于 (J5)，给
\[
 w_i^\psi\ge\log W-C\log(1+D)-C,\qquad
 aS-\nu_i^\psi\ge D+\log W-C\log(1+D)-C.                            \tag{J6}
\]
确实 \(D\le S^\epsilon\) 时短时增量至多 \(C\log^+D/\log S\)，把 \(\log W\) 除以新短时至多损失 \(C\log^+D\)。余下情形放大 \(C\)，用 \(w_i^\psi\ge0\) 及 \(B(S)\le B(1)/S\)。另有 Audit (A) 的压强尾界，要求其原前提。

回到 \(Y=S\asymp T,\ u=1,\ x=1+O(1/T)\)。写 \(E^\psi=\{i:z_i^\psi>b_S\}\)。由配对、Density (1) 与 \(W^{1-x}=O(1)\)，
\[
 C_{Y,x}=\sum_{E^\psi} e^{-x d_i^\psi}+O(1/W).
                                                                    \tag{J7}
\]
\(C_{Y,x}\) 为同面积正方形扣平台读数。只在**普通表**上删 [Review (R1)](../physical-hardzero322/Review.md) 的平台批次 \(I\) 与 \(E^0\)，将其余的 \(e^{-xd_i^0}\) 按 \((k\bmod q,\ell)\) 求和为 \(p_{j,L}^\circ\)，横向边缘为 \(m_L^\circ\)。于是对固定 \(\epsilon>0,\ 2\le q\le Y/(1+\epsilon)\) 及每个 \(j\) 有
\[
 \boxed{\sum_L|q p_{j,L}^\circ-m_L^\circ|
 \le C_\epsilon Y^{-\delta}+ C\,\frac{|q{\bf1}_{j=0}-1|}{Y\sqrt{\log Y}}.}
                                                                    \tag{J8}
\]
直接在 [One (L3)](../physical-twoarc325/One.md) 扣 (J7)。高热指数的固定批次与平台无交，且全在真实三整数零位。故即使 \(q\asymp Y,\ j=0\)，行内误差也趋零。按全部 \(j\) 平均时，第二项仅付 \(O(1/W)\)。这仍允许真纵零行有 \(1/Y\) 阶余量，见 [Row](Row.md)。有限斜表的 (J7) 无需先挑出它自己的真平台。
