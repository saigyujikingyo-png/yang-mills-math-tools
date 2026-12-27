# 反对称读数的一步下界与多步的交叉项

2026-12-17。DK28–37。沿用 [DK1–2](DUAL.md)，这一页只需 \(L\ge8\) 及 \(\beta\) 足够大。一份函数 \(f\) 可为任意实 Hilbert 值平方可积函数。对任何预定的整色 \(C\)，有
\[
 \boxed{\displaystyle
 \|(I-P_{\diamond,C})Jf\|^2\asymp\|(I-P_C)f\|^2,\qquad
 P_C=\prod_{e\in C}P_e .}
 \tag{DK28}
\]
常数与格长、裸值及 \(f\) 无关。这里是原两份独立平衡场上的积分，不能直接限到每张总能壳。[SH30](../physical-shell169/SHELL.md) 对逐壳的反对称面波另给了系数归一的下端。

## 1　单对守恒热浴

先做一根 \(e\)。上端由投影嵌套。给余边 \(O\)，令 \(a=\beta|s_e|\)，\(n=s_e/|s_e|\)，
\(z=a(1-n\cdot U_e)\)。六钉为零的外部零测。给 \(O,z\) 后横向角均匀且独立于第二份。记 \(F_O(z)=E[f\mid O,z]\)，条件密度为
\[
  p_a(z)=c_a e^{-z}\sqrt{z(2a-z)}\,{\bf1}_{0<z<2a}.
\]
减去整对保和投影时，角向部分精确付 \(2\|(I-Q_e)f\|^2\)。其余损失为
\[
 {\cal E}=E\operatorname{Var}\{F_O(z)-F_{O'}(z')\mid O,O',z+z'\}.
 \tag{DK29}
\]
以下证 \({\cal E}\ge c E\operatorname{Var}_{p_a}F_O\)。因原律六面都满足 \(1-\operatorname{Re}P<1/2\) 的概率趋一，[U72](../physical-uniform147/README.md) 给 \(\Pr(a\ge4)\ge c\)。不对所有外部假设六钉均有下端。

置 \(w_a(z,r)=\min\{p_a(z),p_a(z-r)\}\)，
\(\Delta_r F_O(z)=F_O(z)-F_O(z-r)\)。对每个 \(0<r\le2\)，把两份的坐标从 \((z,y-r)\) 换到 \((z-r,y)\)，保持和。两端分布都支配
\(w_a(z,r)w_{a'}(y,r)\,dz\,dy\)。
减同一份给和后的最优均值再用平方三角，得
\[
 4{\cal E}\ \ge\
 E_{O,O'}\int w_a(z,r)w_{a'}(y,r)
        |\Delta_r F_O(z)+\Delta_r F_{O'}(y)|^2\,dz\,dy .
 \tag{DK30}
\]
这里差内是**加号**。在两份独立同律外部上积分，右边恰是
\[
 2 E\!\int w_a\, E\!\int w_a|\Delta_r F_O|^2
           +2\left|E\!\int w_a\Delta_r F_O\right|^2 .
\]
第一因子 \(E\int w_a\ge c\) 对 \(r\le2\) 一致，限制 \(a\ge4,\ z-r\in[1,2]\) 即可。

**\(a\ge1\)。** 有统一的一维界
\[
 \operatorname{Var}_{p_a}F\le
     C\int_0^1 dr\int w_a(z,r)|\Delta_r F(z)|^2 dz .
 \tag{DK31}
\]
事实上 \(p_a\) 的上端一致，\([0,1]\) 的质量下端一致，均可将 \(2a\) 的平方根先约去后直接积分。在这个区间以条件均值 \(F_*\) 为参照，成对差平方由
\(p_a(z)p_a(y)\le C\min(p_a(z),p_a(y))\)
支付。对 \(z\ge1\) 固定 \(1/4\le r\le1/2\)，向左每次移动 \(r\)，直到首次落在 \([1-r,1)\)。因
\((\log p_a)'=-1+1/(2z)-1/(2(2a-z))\)，
在 \([1/2,2a)\) 密度递减，在 \([1,2a)\) 对数导数至多 \(-1/2\)。所以每步 \(w_a(x,r)=p_a(x)\)，且对 \(x\ge1/2\) 有 \(p_a(x+jr)\le C e^{-jr/2}p_a(x)\)。望远镜后用权 \(e^{-jr/4}\) 的 Cauchy，第 \(j\) 项向左换元付至多 \(C e^{-jr/4}\) 倍该步差平方积分，末端的 \(|F-F_*|^2\) 也按同样级数收回中央区。最后对 \(r\) 平均即得 DK31。DK30 在 \(0<r<1\) 积分便控制这一批外部。

**\(0<a<1\)。** 此时 \(\|p_a\|_\infty\le C/a\)，由 \(z/a\) 换元。成对差直接给
\[
 \operatorname{Var}_{p_a}F\le
     (C/a)\int_0^{2a} dr\int w_a(z,r)|\Delta_r F(z)|^2 dz .
 \tag{DK32}
\]
在 DK30 的证明中先固定外部，只取 \(a<1,\ a'\ge4\)，按 \(dr/a,\ 0<r<2a\) 平均。左边至多 \(8{\cal E}\)。右边用
\(|u+v|^2\ge |u|^2/2-|v|^2\)。
第一份乘 \(E[{\bf1}_{a'\ge4}\int w_{a'}]\ge c\)，第二份因 \(w_{a'}\) 同时受首末密度控制，至多损失 \(C E[{\bf1}_{a'\ge4}\operatorname{Var}_{p_{a'}}F_{O'}]\)，已由上段支付。至此任意短六钉也已计入，单对下界成立。

## 2　整色不损失根数

给 \(C\) 外部后，所有同色根独立。用对易正交投影分解
\[
 f=\sum_{D\subset C} f_D,\qquad
 f_D=\prod_{e\in D}(I-P_e)\prod_{e\in C\setminus D}P_e\, f .
 \tag{DK33}
\]
双份上相应的独立坐标是同名边对。\(J f_D\) 属于同一个 \(D\) 标记的对坐标分量，\(P_{\diamond,C}\) 与每个 \(P_e\otimes P_e,\ e\in C\) 对易，故不同 \(D\) 仍正交。每个非空 \(D\) 任取一根 \(e\in D\)，则
\[
 \|(I-P_{\diamond,C})J f_D\|^2
   \ge\|(I-P_{\diamond,e})J f_D\|^2
   \ge c\|(I-P_e) f_D\|^2=c\|f_D\|^2 .
\]
合并即得 DK28。选根可依赖 \(D\)，不依赖原场。上端常数二即可。

记 \(T_C\) 为同一 \(K\) 下指定中央色的 \(T\)。由 [SH30 中间不等式](../physical-shell169/SHELL.md) 的证明和 DK28，
\[
 \langle Jf,(I-T_C)Jf\rangle\ge c\|(I-P_C)f\|^2,\qquad
 \frac14\sum_C\langle Jf,(I-T_C)Jf\rangle
               \asymp\langle f,(1-e^{-H_0})f\rangle .
 \tag{DK34}
\]
第二式下端将四个 \(P_C\) 顺序施加，用 SC17 及 [OD52](../physical-order166/README.md)。上端对每个 \(C\) 独立成立，由 [D2](../physical-dirac168/REPLICA.md) 的单根上界、正收缩上端及 OD51–52 的预解式比较。若 \(f\) 对全格平移不变，第二式对**任意固定的** \(C\) 成立。SC2 中沿两个不同空间轴各移一格，所有颜色同时异或这两轴的和，三个非零差均能达到。因此四份 \(P_C\) 损失相同。没有假定 \(T_C\) 与全部平移对易。

## 3　多步还要付什么

取单份去常数、平移不变空间，\(U f=Jf/\sqrt2\) 为等距嵌入，双份正算子 \(H=I-T_C\) 在像及正交补上的矩阵记为
\[
 H=\begin{pmatrix}D&B^*\\B&F\end{pmatrix},\qquad
 D=U^*H U\asymp 1-e^{-H_0}.
 \tag{DK35}
\]
对任意 \(m\ge1\)，令 \(D_m^{\rm eff}=D-B^*(F+m^{-1})^{-1}B\succeq0\)。由完成平方或分块求逆，
\[
 \boxed{\displaystyle
 U^* mH(I+mH)^{-1} U
      =mD_m^{\rm eff}(I+mD_m^{\rm eff})^{-1}.}
 \tag{DK36}
\]
若一直只在 \(U\) 的像内压缩，一步上端和下端用算子逆序会给所有 \(m\) 的比较。实际多步必须保留 DK36 的补偿。即使 \(m=2\)，实际留存已比两次压缩多出 \(B^*B\)。这也解释 [DK19](SHELL.md) 要另估正交补。

有限正收缩反查可取 \(U=e_1\)，\(0<\epsilon<1/2\)，\(H=\epsilon^3 I+(1-\epsilon^3)vv^\top,\ v=(\sqrt\epsilon,\sqrt{1-\epsilon})\)。则 \(D\sim\epsilon\)，全空间没有固定根。在 \(m=\lceil1/\epsilon\rceil\) 有
\[
 1-(1-D)^m\to1-e^{-1},\qquad
 \langle e_1,[I-(I-H)^m]e_1\rangle
       =\epsilon+(1-\epsilon)[1-(1-\epsilon^3)^m]\to0 .
 \tag{DK37}
\]
此例只核正算子的推论，未满足原 Wilson 条件投影。真实场上 DK28–34 无需假设传递混合，DK36 本身不给补偿的严格比例上端。
