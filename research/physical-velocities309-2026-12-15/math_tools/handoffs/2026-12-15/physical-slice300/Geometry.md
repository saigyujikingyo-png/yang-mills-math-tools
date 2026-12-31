# 先固定第三向截面的内部，再移动第二向墙

沿[首页](Slices.md)及 [SI1–7](Layers.md)。同一原场上的 \(i_P\) 使用筛选律，所有局部试验 \(S\) 用未筛选 \(\mu\) 的真条件交换和截断 \(b=L^2\)。\(W\) 允许随机，令 \(\Gamma=i_P(W:\mathcal X)\) 并要求 \(E_P(\Gamma-b)_+=o(b)\)。可先对 \(W\) 有限分箱。SI1 的任意事后掩码字均满足该要求，因为 \(\Gamma\le-\log P(W)\simeq\sum_s F_s b_s\le b V_L\)，且由 IQ48，\(E_P(V_L-1)_+=o(1)\)。由整字 \(J\) 生成的随机记录也满足，因为 \(\Gamma=i_P(W:J)\le-\log P(J)\)。

## 1　只对单个新增量截断

固定公共资料 \(H\)，有 \(k\) 组记录 \(Y_e=(U_e,(A_\alpha)_{\alpha\in e})\)。将 \(\mathbf U\) 记为所有 \(U_e\) 的并。按组和组内固定次序读各 \(A\)。给 \(\alpha\in e\)，置
\[
 C_\alpha=(H,U_e,\text{本组较早的 }A),\qquad
 C_\alpha,D_\alpha=(H,\mathbf U,\text{所有较早的 }A).
\]
记录去重。若 \(C_\alpha=(Z_\alpha,C'_\alpha)\)，有某对界面 \(B_\alpha\) 使
\[
 A_\alpha\perp (C'_\alpha,D_\alpha)\mid Z_\alpha,B_\alpha
                   \quad\text{在 }\mu\text{ 下},                  \tag{SI8}
\]
则令 \(S_\alpha=S^{[b]}(A_\alpha:B_\alpha\mid Z_\alpha)\)。其中 \(S^{[b]}\) 为 [RCY1](../physical-relay290/Column.md) 同一种分数，只改变几何和上截。满足
\[
 \boxed{\quad
 \sum_e i_P(W:H,Y_e)\ \precsim\
 \Gamma+\sum_e i_P(W:H,U_e)-i_P(W:H,\mathbf U)+\sum_\alpha S_\alpha .
 \quad}                                                           \tag{SI9}
\]
式中 \(i(W:H,\mathbf U)\) 的冒号右侧是一整组变量。

记 \(A=A_\alpha,\ C=C_\alpha,\ D=D_\alpha\)。将组内增量改为全部既往下的增量，其差恰为
\[
 i_P(W:A\mid C)-i_P(W:A\mid C,D)
       =i_P(A:D\mid C)-i_P(A:D\mid C,W).
\]
右边上端先扔掉末项的负部。首项换 \(\mu\)，按四个边缘的似然比，每一项绝对均值至多 \(-\log\mu(E)+2\)。由 SI8，
\[
 i_\mu(A:D\mid C)=i_\mu(A:B_\alpha\mid Z_\alpha)
 -i_\mu(A:C'_\alpha\mid Z_\alpha)
 -i_\mu(A:B_\alpha\mid C,D).
\]
两次负部只付常数。另一方面左边至多 \(\Gamma\) 加三个真密度负部，故可在**每次改既往的差额**上截到 \(b\)。按 [SR14 后](../physical-relay290/Grid.md) 再用重抽换成 \(S_\alpha\)，给第一份场后平均损失至多三。合并全部新既往下的增量，所得至多 \(\Gamma-i_P(W:H,\mathbf U)\) 加一次负部，证 SI9。若 \(H\) 或某组为空可直接删除。此法避免了在总相关上截到 \(k b\) 后又把每一处局部费用乘 \(k\)。

若各组内部记录的条件总相关满足
\[
 \operatorname{TC}_P((U_e)_e\mid H)=o(b),
\]
则 SI9 中间两项之差 \(\precsim(k-1)i_P(W:H)\)。因为条件总相关的实得对数减去给 \(W\) 后的版本，恰等于 \(\sum i_P(W:U_e\mid H)-i_P(W:\mathbf U\mid H)\)。以下所有小总相关都用 [FX12](../physical-flux297/Collar.md) 的真实换轴积支配。对于同一方向留固定正距的若干闭带，包含每带全部原场，联合律相对开带积概率的支配对数为 \(O(T+L)\)。给 \(E\) 多付 \(\log 3\)，各带投影和分组只会降低上端。闭带可退化为墙。固定正缝下 \(T+L=o(b)\)。

## 2　墙网与几何费用

空间坐标依次为 \(x,y,z\)。\(M\ge4\) 固定二幂，\(w=1/M\)。整网 \(G=(X_0,Y,Z)\) 各含 \(M\) 道同法向墙，间距 \(w\)。二向时删掉 \(Z\)。墙乘上全部其余轴，特别是完整时间圆，墙上读切向原边，按法向次序去重。沿用 [SR12](../physical-relay290/Grid.md) 的私边归属。所有位置事先列好。各向有 \(k_x,k_y,k_z\ge2\) 份原点，数量固定，相容二进位移。第一向使用 \(k_x\) 个等距错位网。第三向使用 \(k_z\) 个等距错位网，截墙的总间距为 \(d_z=w/k_z\)。

* 二向时，第二向用 \(k_y\) 份相容二幂等距错位网，合并后间距 \(d_y=w/k_y\)。
* 三向时，先定 \(0<\delta<w/8\)。固定一组 \(M\) 道基准 \(y\) 墙，在其正侧用 \(k_y\) 种小平移 \(0,d_y,\ldots,(k_y-1)d_y\)，基准布局先要求 \(k_y d_y<\delta/4\)。[扩展几何](Review.md) 允许 \(k_y d_y<\delta\)。合并后的墙间距至少 \(d_y\)。

**第二向收费可二选一。** 下列每项用同一份原场作为首样本。

1. 对每个 \(x\) 带及新 \(y\) 墙，给两堵完整 \(x\) 墙，只在带内交换该 \(y\) 截墙的私边与其两侧各距 \(r_y\) 的两张私截墙，取 \(0<r_y\le d_y\)。记分 \(S^{(2)}\)。二向 \(k_y=4,r_y=d_y\) 时就是原 \(s_2\) 对应的分数。每套网有 \(M^2\) 项。
2. 对每个 \(x\) 带的每一端，在该交线旁朝内取 [CF1](../physical-collar299/Rectangle.md) 的短矩形。宽 \(0<a_2<w/2\)，沿 \(y\) 从中间到两端各长 \(0<r_2<d_y/2\)。仅给两张短侧壁，交换中央窄条和两端窄条，记 \(S^{\rm rect}\)。每套网有 \(2M^2\) 项。允许各接点取预列有限菜单的逐样本最小值。

令 \(\mathcal R_2\) 为所选一种试验在每套网求和，再对所有错位网平均，除以 \(b\)。若三向，第三向取 [FX25](../physical-flux297/Exchange.md) 的贴壁试验。在每根 \(x,y\) 方柱的每张 \(z\) 截墙上，将距所有旧墙至少 \(\delta\) 的边 \(U_\delta\) 连同整圈柱壁给定。交换剩余贴壁部分与两侧各距 \(d_z\) 的两张完整私截面，记 \(S^{(3)}\)。每套网 \(M^3\) 项，求和、平均、除以 \(b\) 后为 \(\mathcal R_3\)。二向时 \(\mathcal R_3=0\)。

令
\[
 \mathcal R=\mathcal R_2+\mathcal R_3,\qquad
 \kappa=(1-1/k_y)(1-{\bf1}_{d=3}/k_z)>0,\qquad
 \kappa_x=(1-1/k_x)\kappa .
\]
有
\[
 \boxed{\quad
 \langle i_P(W:G)\rangle\precsim(1-\kappa_x)\Gamma+b\mathcal R .
 \quad}                                                           \tag{SI10}
\]
以下证明中，尖括号下标注明平均的坐标。没有下标时对所需全部空间网平移平均。\(W\) 无须平移不变。

## 3　第二向的局部化

固定第一向完整网 \(X_0\)。取 \(H'=(X_0,U)\)，其中 \(U\) 为空，或全在距每堵 \(x\) 墙至少 \(\delta/2\)、距每堵移后 \(y\) 墙至少 \(\delta/4\) 的区域。对三向的第二种情形，\(U\) 不随这 \(k_y\) 种位移改变。则
\[
 \left\langle i_P(W:Y\mid H')\right\rangle_y
 \precsim \frac{\Gamma-i_P(W:H')}{k_y}+b\mathcal R_2(X_0).        \tag{SI11}
\]
\(\mathcal R_2(X_0)\) 此处只平均第二向。

第一种收费每一组无 \(U_e\)，每个 \(A_\alpha\) 是一张带内私截墙。给该带两堵 \(x\) 墙及两张相距 \(r_y\) 的私截墙后，所有其它记录均在开柱外或所给边界上。墙恰落在端面时也可作已给边界。由原 Wilson 单面分解得 SI8，SI9 除以 \(k_y\) 即得 SI11。这里 \(U\) 跨满 \(z\) 也可以，只要避开本试验。

第二种收费先扩大每个 \(Y_e\)。在每个 \(y\) 截墙的两端截去各自窄条，另加内侧的两张短 \(x\) 墙。中间闭段和两张内侧短墙都归 \(U_e\)，每个窄条单列为 \(A_\alpha\)。给两张短侧壁和两端截面，其余记录都在矩形外，故 SI8 成立。验证小总相关时，先沿 \(x\) 分开 \(X_0\) 与 \((U,(U_e)_e)\)，再沿 \(y\) 分开 \(U\) 及所有 \(U_e\)。各向可把若干闭带合为一份，按 FX12 得 \(\operatorname{TC}_P((U_e)_e\mid H')=o(b)\)。因此 SI9 给 SI11，撤去新增墙只付真信息密度负部。菜单固定时，所有布局误差正部的有限和仍为 \(o(b)\)，可以同时取每处最小值。

## 4　第三向不单独收旧墙交会费

固定 \(X_0\) 和第二向基准网。对每个第三向错位 \(c\)，在该组所有 \(z\) 截墙上取距 \(X_0\) 和**基准** \(y\) 墙至少 \(\delta/2\) 的边，合成 \(U_c^*\)。这批读数同时满足两项要求。

* 对每个实取的 \(y\) 网，\(U_c^*\) 包含每个相应的 \(U_\delta\)，且远离所有实际 \(y\) 墙至少 \(\delta/4\)。
* 它在第二向平移时保持不变。沿 \(x\) 先分开 \(X_0\)，沿 \(z\) 再分开各 \(U_c^*\)，故 \(\operatorname{TC}_P((U_c^*)_c\mid X_0)=o(b)\)。这里尚未给任何 \(y\) 墙。

给 \(H=(X_0,Y)\)，在 SI9 取 \(U_c=U_c^*\)。每个 \(A_\alpha\) 是本柱在中截面剩余的边。将本柱四壁及本墙的 \(U^*\) 放入 SI8 的 \(Z_\alpha\)，两邻截墙距中墙 \(d_z\)。这里 \(U^*\setminus U_\delta\) 和 \(A_\alpha\) 同处中截面，必须一并放入条件，才能对其余资料使用外部分隔。先得以更大的内部为条件的真密度，再按
\[
 i_\mu(A_\delta:B\mid H_{\rm wall},U_\delta)
 =i_\mu(U^*\setminus U_\delta:B\mid H_{\rm wall},U_\delta)
     +i_\mu(A_\alpha:B\mid H_{\rm wall},U^*)
\]
换回 \(S^{(3)}\)，只损失一个负部和重抽常数。\(U^*\) 指本柱本墙部分。其余临近墙均落在该柱外或恰在给出的端面。

SI9 中 \(\mathbf U^*=\bigcup_c U_c^*\)。对同一份场有
\[
 \begin{split}
 &\sum_c i_P(W:H,U_c^*)-i_P(W:H,\mathbf U^*)\\
 &\quad\precsim
 (k_z-1)i_P(W:X_0)+\sum_c i_P(W:Y\mid X_0,U_c^*)-i_P(W:Y\mid X_0,\mathbf U^*) .                \tag{SI12}
 \end{split}
\]
将各项按 \(X_0,U^*,Y\) 的顺序分解，先保留末项，再用上面只给 \(X_0\) 时的小总相关即得。按 [SI12 配对](Review.md) 用 \(c=1\) 与末项相减，只付本套第二向费用一次。对 \(y\) 平移平均，余下每个 \(c\) 用 SI11 和 \(i_P(W:X_0,U_c^*)\ge i_P(W:X_0)\) 到一次负部。代入 SI9、除 \(k_z\) 后得到
\[
 \langle i_P(W:G)\rangle_{y,z}
   \precsim(1-\kappa)\Gamma+\kappa i_P(W:X_0)
           +b(\mathcal R_2(X_0)+\mathcal R_3(X_0)).
\]
二向时直接用 SI11 的 \(U=\varnothing\)。第一向全部错位墙的小总相关再给 \(\langle i_P(W:X_0)\rangle_x\precsim\Gamma/k_x\)，证 SI10。

SI12 只为给定目标的泄漏结算。它不推出 [FX25](../physical-flux297/Exchange.md) 的 \(r_{3,\delta}\) 消失，也不推出 \(s_3\le3e_{3,\delta}+o(b)\)。三向版改用了更短的第二向试验，不能把原 \(1/(4M)\) 的第二向上端直接移来。

## 5　由网墙到缺口

给整网后，私场 \(A_u\) 在 \(\mu\) 下相互独立，\(N=M^d\) 根。记 \(O_u=(G,A_{-u})\) 为除指定一根柱外的全份原场。按 [SR12 §3](../physical-relay290/Grid.md) 的逐项链式，
\[
 \Gamma-i_P(W:G)
 =\sum_u i_P(W:A_u\mid G,A_{<u})
 \precsim\sum_u i_P(W:A_u\mid G,A_{-u})
 =\sum_u(\Gamma-i_P(W:O_u)).
\]
中间每项的差是私场间条件信息密度，减去再给 \(W\) 后的一项。第一项在 \(P\) 下均值至多 \(\log2/\mu(E)\)，下一项负部付一。于是以平均包括 \(N\) 根柱的均值，
\[
 \boxed{\quad \langle i_P(W:O_u)\rangle
   \precsim (1-\kappa_x/N)\Gamma+b\mathcal R/N .\quad}            \tag{SI13}
\]
若对所有相容空间原点平均，先将整个错位布局作共同平移再用凸性，误差上端一致。每个实取位置保留同一次重抽，重复出现时复用。所有 \(k_x\) 得到的平均左端及 \(\mathcal R\) 相同，故可后送 \(k_x\to\infty\)，以 \(\kappa\) 代 \(\kappa_x\)。若只给墙网，则 SI10 本身即 SI2，取 \(N=1\)。若只在一向挖宽 \(w_0\in(0,1)\) 的带，直接用 [TR6–7](../physical-relay290/Traverse.md) 并平均全部空间原点，有 SI2 的 \(\rho=1-w_0,Q_0=0\)。TR6 的总相关链式对随机掩码字仍成立，端点上端 \(i_P(W:\text{原记录})\le-\log P(W)\) 也保持，插值无须更改。以上各步的误差对掩码一致。

## 6　第三向也可仅用短侧壁

可在 SI10–13 另选第三向试验。固定 \(0<r_3<d_z/2\)。在每个 \(x,y\) 方格内，令 \(D\) 为离基准 \(x,y\) 墙至少 \(\delta/2\) 的闭矩形。各实际网的方格都含对应的 \(D\)。在第三向截面的方格内，去掉 \(D\) 内部，得到一圈矩形边带。沿 \(z\) 从中央向两侧各伸长 \(r_3\)，给这圈边带的内外两层侧壁，均只给该段。中间边带与两端边带作真交换 \(S^{\rm rim}\)，只读私边，共边优先给侧壁。仍乘上整个时间圆，端面的外部补段在原律中积分。将 \(\mathcal R_3\) 的每个 \(S^{(3)}\) 替换为相应的 \(S^{\rm rim}\)。

证明时在 \(U_c^*\) 中给中央闭矩形的全部切向边，并加上 \(\partial D\) 所生的内侧短壁。它们离所有旧墙仍有同样的正距，沿 \(z\) 各组也分开，故 SI12 及 SI11 有效。旧外壁包含于 \(H\)。每个私中央边带 \(A_\alpha\) 以本段内外两壁和两端边带为分隔，故 SI8 成立。中央闭矩形和其余记录都在分隔外或已给墙上。这里 \(D\) 相对实际 \(y\) 方格有位移，不能擅自把所有短壁测试都改为同心。沿臂分解时 [CF7–13](../physical-collar299/Transfer.md) 的核秩证明逐行适用，边带内外的未知场一并积分进端面外权。
