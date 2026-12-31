# 用一只普通圆柱检查混合剪切的绝对谱费用

2026-12-31。核对 [Prism412 第 4 节](Prism.md) 与 [Mixed405 第 1 节](Mixed.md) 的原格几何。沿用两稿所列同史前件，包括 [#277 A277.2](../physical-peakrelay277/README.md) 的普通紧盒谱估计。\(h=h_n\)，\(A=(1,b), C=(b,1), L=1-b^2\)，两根旁观边均为一。以下先取 \(0<b\le b_0\) 有理，负值由反射，零点可直接读普通热谱。

以 \(A\) 为空间，沿 \(C\) 一整步的非零根记为 \(r_i(b)\)，计代数重数。下文 \(\nu_i,\mu_i\) 分别为 M3 和竖直层的半步非零根。对固定整数 \(p\ge2\)，沿用
\[
 I_p(\eta)=1+\sup_{\substack{|b|\le\eta\\ b\in\mathbb Q}}
                      \sum_i |r_i(b)|^{2p-2}(\Im r_i(b))^2 .
\]

**结论。** Prism412 (9)–(13) 的不等式和 M3 的几何成立。偶步普通圆柱的共同支撑足以在有限格直接作相似变换。(12) 可用一个实 Gram 分解证明。作为加强，固定单位普通圆柱就有一个可检验的非负数
\[
 \boxed{\quad \Gamma=\langle K_1,D_1 K_1\rangle-\operatorname{Tr}D_1^2,\qquad
    K_1=(\operatorname{Tr}_2 D_1)^{1/2}.\quad}                       \tag{W1}
\]
这里 \(D_t\) 是宽一、推进 \(t\) 的双块矩阵，矩阵 \(K_t\) 在双腿上向量化。只用同一物理层、同一有限菜单上的原格数据。若 \(\overline\Gamma_n\) 是 W1 在所用相容提取上的共同上极限，则对每个固定正紧段内的 \(s\) 和 \(sL-b\) 有
\[
 0\le \sum_i |r_i(b)|^s-Z^\mathrm{vert}(b,s)
             \le C(1+\overline\Gamma_n),\qquad
 I_p(b_0)\le C_p(1+\overline\Gamma_n) .                              \tag{W2}
\]
其中 \(Z^\mathrm{vert}(b,s)\) 是周期 \(A,(0,sL)\) 的真实原圆。第二式取 \(b_0\) 足够小。故只要 \(\overline\Gamma_n=o(T)\)，M1 即给原峰完整三次幂界。第 4 节还给出不取正部的精确余项。**尚未从 Wilson 前件证明 W1 有这样的上界。**

## 1　原格接缝和整数幂

沿 [#314 Cut 第 1 节](../physical-farangle314/Cut.md) 的实正交表示面截断及 [#315 Folds 第 2 节](../physical-fullmoment315/Folds.md) 的两块。先以格步计 \(a\ge c>0,\ e\ge d>0\)。令
\[
 E=(a,e),\qquad F=(-c,d),\qquad A=E-F,\qquad
 P=[0,a)\times[0,d),\quad Q=[-c,0)\times[d-e,d).
\]
沿 \(E\) 平移成层，按 \(A\) 取商。边上的字由左至右、由下至上写，P 的两侧为 \(l,r\)，底顶为 \((y,i),(I,Y)\)。Q 的左右边为 \((r,J),(j,l)\)，底顶为 \(z,Z\)。于是
\[
 M_{IYZJ,\,izyj}=\sum_{X=(l,r)}
        P_{l,r;\,IY,yi}\,Q_{rJ,jl;\,Z,z}.
                                                                    \tag{W3}
\]
P 右出沿 \(-A\) 落到 Q 左下段，Q 右下余段沿 \(F\) 读前层的左上段。P 顶上的右段沿 \(-E\) 读下一层 Q 的底，左段沿 \(-F\) 读下一层 P 的底部右段。P 底部左段沿 \(F\) 读前层 Q 的顶。这给出输入交换，且保留了 \(J,j\) 的两个独立位置。任意正整数 \(k\) 后按 \(kE\) 闭合，邻点封闭，面积 \(k(ad+ce)=\det(A,kE)\) 相符，故
\[
                     \operatorname{Tr}M^k=Z_M(A,kE).              \tag{W4}
\]
同一密度的减法按实际格点摊入。W4 也适用于奇数 \(k\)。

* M3 取 \(a=e=(1+b)/2,\ c=d=(1-b)/2\)，故 \(E=(A+C)/2=A+(C-A)/2\)。全部幂迹是 \(F(b,k/2)\)。按上下边对、左右边对展平时，C2 给出的两只四范数幂与 M3 相符。这里不能由 C2 推出同一展平的一次和三次 Gram 幂迹。
* 竖直层取 \(a=c=1/2,\ d=(sL-b)/2,\ e=(sL+b)/2\)，故 \(2E=A+(0,sL)\)。偶数 \(k\) 的两根周期可取 \((0,ksL/2),(1,b)\)。奇数 \(k\) 先从 \(kE\) 减去 \((k-1)A/2\) 得 \(B=(1/2,(ksL+b)/2)\)，再用 \(2B-A=(0,ksL)\)。此时两根周期是 \((0,ksL),B\)。两个改基均保留整个周期格。奇数次是时间 \(1/2\)、空间 \(ksL\)、真实平移 \(1/2+b/(2ksL)\) 周的普通角迹。
* 一般不能把 \(C\) 直接换成 \(C-bA\) 后声称原圆不变。对有理 \(s\)，取 \(q\) 使 \(qs,qsb\) 都是整数，则
\[
               2qE=qs\,C+(q-qsb)A .
\]
   故 \(\operatorname{Tr}M^{2qj}=Z_M(A,jqs\,C)\) 对每个正整数 \(j\) 成立。有限维全体幂迹确定非零根及重数，遂有
\(\{\mu_i^{2q}\}=\{r_i^{qs}\}\)，尤其 \(\sum|\mu_i|^2=\sum|r_i|^s\)。无需在两只不同的截面之间假设逐向量的酉等价。

独立的整基核对如下。设 \(A=g(x,y)\)，补 \(xt-yu=1\)。格点 \((p,q)\) 的坐标为 \((tp-uq\bmod g,xq-yp)\)。每层留 \(g\) 个点，向右边回跨 \(y\) 层，向上边前跨 \(x\) 层。保存前 \(y\) 层的左指标及前 \(x\) 层的顶指标，当前位置 \(c\) 的右指标取最早左栏 \(c+t\)，底指标取最早顶栏 \(c+u\)。这给固定有限矩阵 \(W\) 与交换的平移 \(U,\ U^g=I\)。沿 \((p,q)\) 闭合时即取 \(U^{tp-uq}W^{xq-yp}\) 的迹，\(U\) 取闭合方向。该构造同时覆盖 M6 的有理分步。

## 2　共同支撑、扭转和向量化

仅在竖直层使用下面的 \(P_X,Q_{XJj}\)，均从底向顶，定义在同一实半圆空间 \(V\) 上。矩阵按行向量化，\(\operatorname{vec}(BYC^t)=(B\otimes C)\operatorname{vec}Y\)。在相容原格上对高 \(t\) 的半宽块 \(B_\alpha\) 求遍左右两侧的所有字，取
\[
 D_t=\sum_\alpha B_\alpha\otimes B_\alpha,\qquad
 C_t=\sum_\alpha|\operatorname{vec}B_\alpha\rangle
                      \langle\operatorname{vec}B_\alpha| .
\]
\(D_t\) 表示完全正映射 \(Y\mapsto\sum B_\alpha Y B_\alpha^t\)，\(C_t\) 是其 Choi 矩阵。重排 \(\mathcal R(X)_{ij,kl}=X_{ik,jl}\) 为 HS 等距对合，\(C_t=\mathcal R D_t\)。这里的完全正性只给 \(C_t\succeq0\)。\(D_t\) 自身的半正定性还要用普通圆柱的偶步。

记 \(R\) 为半圆字反序并交换相邻两面的正交对合，\(O=I\otimes R\)。按左右反射，将第二份矩形恢复成实际的右半圆，上下端都乘 \(O\)。法向粘合是标准内积，切向变化在相邻行间消去。因此有一个与 \(t\) 无关的普通一步实对称矩阵 \(W_0\)，使
\[
                   D_t=O W_0^{t/\delta}O,\qquad D_d=D_P,\quad D_e=D_Q,
                                                                    \tag{W5}
\]
其中 \(\delta\) 是格步。特别 \((r,J),(j,l)\) 遍历所有左右边的字恰一次，\(D_e\) 的求和必须含 \(X,J,j\)。若把 \(J,j\) 留作 \(D_e\) 的端腿，W5 就失去依据。所有使用的高度及其所需分步均先取偶步。

**支撑。** 由 W5 所有 \(D_t\) 的支撑是同一子空间 \(S\)，它对两份交换 \(\Sigma\) 不变。令 \(H=\operatorname{ran}K_t,\ K_t^2=\operatorname{Tr}_2 D_t\)。对 \(u\in V\)，
\[
 u\in H^\perp\ \Longleftrightarrow\
       u\otimes V\perp S\ \Longleftrightarrow\ V\otimes u\perp S.
\]
第一步是每个对角二次型均非负，第二步用交换。故 \(H\) 与 \(t\) 无关，\(S\subseteq H\otimes H\)。再看
\[
 \sum_\alpha \langle u,B_\alpha v\rangle^2
                         =\langle u\otimes u,D_t(v\otimes v)\rangle.
\]
若 \(u\) 或 \(v\) 在 \(H^\perp\)，每项都为零。于是全部 \(P_X,Q_{XJj}\) 均在 \(H\) 上压缩。W3 在 \(H\otimes H\otimes\mathcal J\) 以外仅补零，\(\mathcal J\) 表余段字空间。非零根仍保留整重数。\(K_t\) 在 \(H\) 上严格正，允许直接取负幂。这里没有推出 \(\operatorname{vec}K_t\in S\)。

**半周扭转。** 物理半周平移在普通坐标中是交换两半圆。在双块坐标中它变成
\[
            \Theta=O\Sigma O=(R\otimes R)\Sigma .
\]
因此 \(\operatorname{Tr}\Theta D_t\) 是宽一的半周扭转真圆。\(\Sigma\) 单独一般给空间反射。由 \(\Sigma D_t=D_t\Sigma,\ \Theta D_t=D_t\Theta\) 得 \(R K_t R=K_t\)。于是 \(\operatorname{vec}K_t\) 在 \(\Theta\) 及 \(\Sigma\) 的共同正空间，这仍然允许零动量首簇。取第一份偏转置 \(T_1\)，逐元重排有
\[
 \mathcal R(\Theta D_t)=(R\otimes I) C_t^{T_1}(R\otimes I),\quad
 \|C_t-(R\otimes I) C_t^{T_1}(R\otimes I)\|_2^2
       =2\big[Z_M(2t,1)-Z_M^{1/2}(2t,1)\big].                    \tag{W6}
\]
在紧盒上右端沿原格的上极限为 \(O(1)\)，由 A277.2 的非零动量热权即可。更一般地
\(\|C_t-C_u\|_2^2=Z_M(2t,1)+Z_M(2u,1)-2Z_M(t+u,1)\)，同史上极限为 \(O((t-u)^2)\)。这些是与原圆直接相连的平方和估计。

## 3　不经过条带插值的相似变换

在 \(H\) 上对 \(D_d=\sum_j|\operatorname{vec}F_j\rangle\langle\operatorname{vec}F_j|\) 作实 Gram 展开。重排得
\[
 C_d=\sum_j F_j\otimes F_j,\qquad
 \sum_j F_jF_j^t=\sum_j F_j^t F_j=K_d^2 .
\]
后一等式只用交换。把 \(F_j\otimes I\) 和 \(I\otimes F_j^t\) 排成上下两行，取行 Gram，得到
\[
 \begin{pmatrix}K_d^2\otimes I&C_d\\ C_d&I\otimes K_d^2\end{pmatrix}
              \succeq0.
\]
令 \(A_0=K_d^2\otimes I,\ B_0=I\otimes K_d^2\)。Schur 补给
\((A_0^{-1/2}C_d A_0^{-1/2})^2\preceq A_0^{-1/2}B_0 A_0^{-1/2}\)。
两边取正平方根，用 \(C_d\succeq0\) 和 \(A_0 B_0=B_0 A_0\)，回乘即得
\[
                      0\preceq C_d\preceq K_d\otimes K_d .          \tag{W7}
\]
这证明 Prism412 (12)，且允许直接用支撑逆。另有精确等式
\(C_d\operatorname{vec}I=\operatorname{vec}K_d^2\)，故 W7 的右端差消去 \(\operatorname{vec}I\)。

以 \(S_0=K_d^{-1/2}\otimes K_d^{1/2}\otimes I_{\mathcal J}\) 左乘 W3，右乘其逆。因输入为 \(z,y,j\)，得到
\[
 P'_X=K_d^{-1/2} P_X K_d^{-1/2},\qquad
 Q'_{XJj}=K_d^{1/2} Q_{XJj} K_d^{1/2}.
\]
设 \(A'_{Yy,X}=(P'_X)_{Yy}\)，\(G'_{ZzJj,X}=(Q'_{XJj})_{Zz}\)。只有 \(X\) 是两矩阵的共同列。W7 给 \(A'A'^t\preceq I\)，等价于 \(A'^tA'\preceq I\)。由 W3 的指标置换，
\[
 \begin{aligned}
 \sum_i|\mu_i|^2&\le\|S_0 M S_0^{-1}\|_2^2
   =\|A'G'^t\|_2^2\\
 &=\|G'\|_2^2-\|G'(I-A'^tA')^{1/2}\|_2^2,\\
 \|G'\|_2^2
 &=\sum_{X,J,j}\operatorname{Tr}(K_d Q_{XJj}K_d Q_{XJj}^t)
   =\langle K_d,D_e K_d\rangle
   =\operatorname{Tr}[(K_d\otimes K_d)C_e].
 \end{aligned}                                                       \tag{W8}
\]
首步是实矩阵的复 Schur 三角化。最后两式也说明完全正映射、向量化、余段收缩在这里各用哪组腿。由 \(\|K_d\|_2^2=\operatorname{Tr}D_d\) 即回到 Prism412 (13)。再由 \(\|D_e\|_\infty\le Z_M(ke,1)^{1/k}\)，先取各固定 \(k\) 的原格极限，最后在本物理层令 \(k\to\infty\)，即得其 (9)。

## 4　把整族费用压到 W1

记
\[
 \begin{aligned}
 \Gamma_{d,e}
 &=\operatorname{Tr}[(K_d\otimes K_d-C_d)C_e]\\
 &=\langle K_d,D_e K_d\rangle-Z_M(d+e,1)\ \ge 0 .
 \end{aligned}                                                       \tag{W9}
\]
这是因为 \(\mathcal R\) 为 HS 等距，\(\operatorname{Tr}C_d C_e=\operatorname{Tr}D_dD_e\)。W7 令首行等于
\(\|(K_d\otimes K_d-C_d)^{1/2}C_e^{1/2}\|_2^2\)。W8 的精确上端等于 \(Z_M(d+e,1)+\Gamma_{d,e}\) 减去所写的非负损失。以下证在固定正紧 \(d,e\) 上
\[
             \Gamma_{d,e}\le C(1+\Gamma_{1,1})                    \tag{W10}
\]
可沿相容菜单取上极限。这里 \(C\) 与层和分母无关。

**偏迹后平方根的距离。** 共同谱基下令 \(D_d,D_t\) 的对应权为 \(x_i,y_i\)，向量投影的第二份偏迹为 \(H_i\)。\(H_i\succeq0,\ \operatorname{Tr}H_i=1\)，令
\[
 X=\sum_i x_i H_i,\quad Y=\sum_i y_i H_i,\quad
 G=\sum_i\sqrt{x_i y_i}H_i.
\]
块矩阵 \(\left(\begin{smallmatrix}X&G\\G&Y\end{smallmatrix}\right)\) 半正定，故在共同支撑 \(H\) 上 \(\|X^{-1/2}G Y^{-1/2}\|_\infty\le1\)。由 \(G\succeq0\)，
\[
 \begin{aligned}
 (\operatorname{Tr}G)^2
 &=\left|\operatorname{Tr}\big[(X^{1/4}Y^{1/4})(Y^{-1/4}G X^{-1/4})\big]\right|^2\\
 &\le \operatorname{Tr}(X^{1/2}Y^{1/2})\,
                 \operatorname{Tr}(X^{-1/2}G Y^{-1/2}G)
 \le \operatorname{Tr}(X^{1/2}Y^{1/2})\,\operatorname{Tr}G.
 \end{aligned}
\]
因此
\[
 \|K_d-K_t\|_2^2\le
       Z_M(d,1)+Z_M(t,1)-2 Z_M((d+t)/2,1).                          \tag{W11}
\]
右端沿同史的极限为 \(O((d-t)^2)\)，来自 A277.2。该式未要求 \(K_d,K_t\) 彼此交换。

**控制一次差和平方差。** 取 \(t=1\)，写 \(K=K_1,\ D=D_1,\ Z_u=Z_M(u,1)\)。在所需的有限菜单上，\(Z_u-h=O(1)\) 且 \(\|D\|_\infty\le C_0\) 的常数可预定。后一项由
\(\operatorname{Tr}(D^2-D)^2=Z_4-2Z_3+Z_2=O(1)\)
直接得到共同上端。于是
\[
 \begin{split}
 \langle K,(D-I)K\rangle &=\Gamma+Z_2-Z_1,\\
 \|(\sqrt D-I)K\|_2^2
 &=\Gamma-2\Gamma_{1,1/2}+Z_2-2 Z_{3/2}+Z_1\le\Gamma+O(1),\\
 \|(D-I)K\|_2^2&\le C(1+\Gamma).
 \end{split}                                                        \tag{W12}
\]
第二行只丢掉了 W9 的非负数，故即便 \(\operatorname{vec}K\) 在 \(S^\perp\) 有分量也成立。由 W11，\(\|K_d-K\|_2=O(1)\)。展开一次差的交叉项并用 W12 得
\[
 |\langle K_d,(D-I)K_d\rangle|+\|(D-I)K_d\|_2^2\le C(1+\Gamma).
\]
对 \(0\le x\le C_0\) 及所取正紧 \(e\)，
\[
            |x^e-1-e(x-1)|\le C(x-1)^2.
\]
在 \(x=1\) 附近用 Taylor，其余部分用有界性。由 W5，\(D_e=D^e\) 在同一原格精确成立。谱演算后代入 W9，得到 W10。因而这里只需一次普通时间的检验，且允许正负谱贡献相消。反方向可从任意 \(\Gamma_{u,v}\) 起步。在 W12 取 \(K=K_u,\ D=D_v\)，用 \(\Gamma_{u,v/2}\ge0\)。对应的三项热迹二差为 \(Z_{u+v}-2Z_{u+v/2}+Z_u\)。再以 \(e/v\) 代替 \(e\) 作相同估计。故固定正紧内任意两组 \(1+\Gamma_{d,e}\) 相互以常数倍上控。

**单位块的两个误差。** 在共同支撑的张量平方上设 \(B=K\otimes K,\ U=B^{-1/2}C_1 B^{-1/2}\)。由 W7，\(0\le U\le I\)。有精确分解
\[
 \Gamma=\operatorname{Tr}\big[(U-U^2)B^2\big]
            +\tfrac12\|UB-BU\|_2^2 .                                \tag{W13}
\]
直接展开交换子的平方，交错项是 \(-\operatorname{Tr}C_1^2\)。两项分别非负。因此可以在同一只普通块上分别检查归一化 Choi 矩阵偏离投影的加权误差及与权的交换误差。若 \(P=\mathbf1_{\{U\ge 1/2\}}\)，谱演算给 \((U-P)^2\preceq U-U^2\)，遂有
\(\|(U-P)B\|_2\le\sqrt\Gamma,\ \|PB-BP\|_2\le(2+\sqrt2)\sqrt\Gamma\)。
这里没有把对称矩阵 \(U\) 与 \(B\) 当作可同时对角化。

## 5　极限、迹类和 W2

先定物理层和有限有理菜单。每只实际有限格先取面截断，取够共同分母和所需偶步。沿原提取加细、扩盒，再扩大同一物理层上的菜单，最后才取晚峰。可在该层把所需有理参数及整数幂迹列成可数表，取能同时恢复全部固定前缀的对角列。W1 的上极限沿这一列取即可，毋须让 \(K_t\) 本身在变化的空间上收敛。若有多条这样的列，可选费用更小的一条。W8 和 \(\Gamma_{1,1}\le\|D_1\|_\infty Z_1-Z_2\) 已给每个固定物理层的有限上端。

对每个有理 \(s>b/L\)，先用同一估计在 \(b/L<s_0<s\) 的有理点得到 \(\sum|r_i|^{s_0}\le B\)。这是沿近似的共同界，\(B\) 可依赖固定物理层和 \(s_0\)。降序排列并补零，则
\[
          \sum_{i>J}|r_i|^s
           \le B\,(B/J)^{s/s_0-1}.
\]
故 M6 的子列和唯一性论证使 \(s\) 次绝对幂和也保留，没有小根流失。对固定实 \(s>b/L\)，在其稍左取同一个 \(s_0\)，所写尾界在邻域内一致，故绝对幂和连续。按普通角的同史连续性，W2 第一式也可从有理点取极限。

* 整步根 \(r_i\) 在 \(b<L\) 时为 \(\ell^1\)。M3 的半步根 \(\nu_i\) 在 \(b<L/2\) 时也为 \(\ell^1\)，因为 \(\nu_i^2=r_i\)。W4 这时保留一次及全部更高次幂迹，奇数幂固定了半步根分支。
* 竖直半步根 \(\mu_i\) 满足 \(\sum|\mu_i|^2=\sum|r_i|^s\)，在 \(sL>2b\) 时又有 \(\sum|\mu_i|=\sum|r_i|^{s/2}<\infty\)。对 \(b<sL\le2b\)，这里只主张平方可和，二次及更高次幂迹保留。
* 上述可和结论允许用对角迹类算子记账。没有构造无限维斜向原格传递的迹范数极限，也没有从特征值绝对可和推出给定非正规算子本身是迹类。M6 任意 \(q\) 的分步根有 \(\sum|\rho_i|^p=\sum|r_i|^{p/q}\)，故 \(p/q>b/L\) 足够。这个判据不保证每个大分母的一步根都是迹类。

由 W4、W8–10，在原格保持
\[
 0\le \sum_i|r_i|^s-Z_M(A,(0,sL))
       =2\sum_i(\Im\mu_i)^2
       \le \Gamma_{d,e}+Z_M(sL,1)-Z_M(A,(0,sL)).
\]
末两项之差是普通空间 \(sL\)、时间一的真角亏。紧盒上为 \(O(1)\)，用 [#310 A1](../physical-longangle310/Axis.md) 的紧盒二阶矩还可写 \(O(b^2)\)。这给 W2 第一式。另取 \(s=1\)，以 M3 实际闭合的 \(Z(A,C)=h+O(1)\) 代替上式真角迹，得
\[
        \sum_i(|r_i|-\Re r_i)\le C(1+\overline\Gamma_n).
\]
M7 和 \((\Im r)^2\le2|r|(|r|-\Re r)\) 立即给 W2 第二式。W1 只读普通圆柱。作为坏峰的必要条件，若完整二阶矩与 \(T^3\) 的比趋于无穷，则 M2 迫使每条上述相容列都有 \(\overline\Gamma_n\ge cT\) 于充分晚峰成立。

## 6　两个有限格边界检验

取整数对称非负矩阵 \(f\) 为标签重数。每个有序对 \((u,v)\) 有 \(f_{uv}\) 个不同的水平标签 \(\ell\)，单格张量在左右标签相同时给竖直矩阵 \(E_{uv}\)，其余为零。左右镜像无附加变换，上下镜像在水平标签上交换 \(u,v\)，并保留相同的副本编号。宽二的普通一步为
\[
                   D=\sum_{u,v} f_{uv} E_{uv}\otimes E_{uv}.
\]
它在 \(\operatorname{span}\{|uu\rangle\}\) 上正是 \(f\)，其余为零，空间半周平移恒等作用于其支撑。

1. 取
\[
 f=\begin{pmatrix}1&1&0\\1&2&1\\0&1&1\end{pmatrix}.
\]
   \(D^2\) 的偏迹为 \(\operatorname{diag}(2,6,2)\)。但 \(\sum_{u=1}^3(1,-1,1)_u |uu\rangle\) 在 \(D\) 的核中，和向量化的 \(K_2\) 内积为 \(2\sqrt2-\sqrt6\ne0\)。所以第 2 节的支撑结论不能加强为 \(\operatorname{vec}K_d\in S\)。
2. 取 \(f=mn I+\mathbf1\mathbf1^t\)，维数为 \(n\)，每一步除以 \(mn\)，记 \(\alpha=1+1/m\)。在这只宽二圆柱上，\(\operatorname{Tr}D^t=n-1+\alpha^t\)，半周平移热亏为零，
\[
 K_d^2=(1+(\alpha^d-1)/n)I,\qquad
 \Gamma_{d,e}=(n-1)(\alpha^e-1).
\]
   即使这一个方向的紧时段热迹误差和二阶热矩有界，W1 仍可达 \(n/m\) 阶。这个例子缺少各向同性及全套宽度、时长上的同史约束。它只检验单圆柱推法，没给出 Wilson 例子，也没有说明 W8 的收缩损失会小。

**复算。** 在本目录运行 `OPENBLAS_NUM_THREADS=1 python3 -IB window.py`。NumPy 使用 Python 对象整数，另有分母相容性与缩放的有理数检查。独立整基记忆传递检验了 6,615 组铺砌、126 组幂迹、12 组可公度幂，并换轴直接核对 21 组奇偶幂原圆。另核 C2、W5–7 的实 Gram 证书和 42 组半周扭转，其中 14 组能检出漏去 \(R\) 的错误。一只退化原格有 \(\dim V=4,\ \operatorname{rank}K=2,\ \operatorname{Tr}D_P=512\)。末两例还检查了核中分量及 96 组精确费用。单独的矩阵检验取 \(K=\operatorname{diag}(1681,900)\) 和非对易的相似变换，保留两个十值余段，通分后按整数核 W7–8，W8 的收缩损失为 \(8051013428998617141129776/378225\)。另取两只秩一实矩阵作为 Gram 列，W13 的两项精确为 4,608 和 14,400。这些矩阵例只检验线性代数。有限复算不验证同史极限、普通 S1、指定相质量隙或无条件三次幂。
