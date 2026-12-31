# 第 214 轮　方框内两口的开积分和第二臂

2026-12-26，狄拉克 DB。[本轮分工](../physical-windowcut214/INPUT.md) · [有限复算](check.py) · [Lean 审计](Audit.lean)。接 [PA1、30](../physical-path213/README.md) 与 [PA34–46](../physical-path213/Rows.md)。

**只算一张表。** 在 \(4,4,8,32\) 普通圆上，用 \(S\) 表长二的普通 \(x\) 传递，\(Z_2=\operatorname{Tr}S,\ Z_4=\operatorname{Tr}S^2,\ C=Z_2/\sqrt{Z_4}\)。在 \(x=0,2\) 两头各放同一端列
\[
       u_\Delta(X)=\sqrt{S(X,X)/Z_2}.
\]
在这两墙中间照常积分，给 \(t=0,2\) 两底，只读 \(0<t<2\) 一侧的私墙。**对面臂仍要积分**。所得未归一框密度 \(F=F_{u_\Delta}\) 见 DB3。按 PA45 把它排成 \(F_z(l,r)\)，两私口 \(l,r\) 在同一条底边，其余框边为 \(z\)。根号逐元取。一个足够反查的数是
\[
 \boxed{\quad
  \mathcal D_2(F)=\int\big(\|\sqrt{F_z}\|_{\rm HS}^2-
                                 \|\sqrt{F_z}\|_{\rm op}^2\big)\,dz .
       \quad}                                                     \tag{DB1}
\]
不用求两口的条件边缘。沿 PA45 指定消失支，
\(\liminf_* \mathcal D_2(F)\ge p_{\rm vis}(4)/8\)，甚至
\(\liminf_* 8 C^2\mathcal D_2(F)\ge1\)。因此反向上端只要严格低于后一条的门槛就够。DB1 用单个最大奇异值，允许逐 \(z\) 只给一对试向量来下估它。**尚未证明原 Wilson 的这个上端。**

要判上尾紧性，改用一族范数。对固定整数 \(s\ge2\)，在 DB7 换一个正核的算子范数。先取物理极限，最后增 \(s\)。所得数趋零等价于 PA45 的上尾紧。用一次外墙报告还可使所得数等于真正逃向无穷的质量，且任意精度只需固定个报告值。DB22 可先对一批不同小框的试验取最小值，再对报告平均。全程不按首分量定试表。最后给正表反查。在两轴热传递都是秩一、具有方框全部轴对称、单块开积分对两口完全可分的情形，整圆的两口仍能有 \(5/9\) 的质量逃向无穷。

**对称试律的反查。** 选 PA45 的一个指定底边项，\(\mathcal G\) 是方框的八元对称群。对同一只普通圆，先按 DB32 由两对径整墙的联合密度恢复 \(S\)。把真半周按 DB46 的 \(S^{2j-1}(X,Y)/S(X,Y)\) 重权、归一，投影到框再作八元平均，记为 \(\widehat P_j\)。每个预定 \(j\ge1\) 必须满足
\[
 \liminf_*\inf_{\nu\ {\cal G}\text{ 不变}}
  \left[D(\nu\|\widehat P_j)+\tfrac13 I_\nu(l:r\mid z)\right]
       \ \ge\ -\log(1-p_{\rm vis}(4j))
       \ \ge\ -\log(1-1/\lim_* Z_{4j}).
\]
见 DB28、47–48、63。左侧只算同一条边的两段。给一份对称试律就有上端，也可按 DB31 迭代取最优。\(j=1\) 时无需重权。后一个门槛只含普通核的偶次迹，前一个更强的常数由 DB59–62 从单墙比值求出。小框版直接用 WC4 一项，去掉对称约束，系数可改成一。DB66–68 还可只按单墙比值平方重权，此时给该墙后的条件律完全不动。

**若沿真实桥核继续。** 取长二的 WC18，未解释核为 \(N\)。DB49–50 给 \(N+\psi(S-N)\) 的换号和余谱界。DB55–65 只用真墙边缘开方列 \(w\) 和普通传递，筛掉不贡献的奇根并给出最优余部常数 \(\lambda_0\)。特别，对任意固定 \(t\ge1\)，
\[
        \limsup_* \|N+t(S-N)\|_{\rm op}\le \max(1,t\lambda_0),
        \qquad \lambda_0\le\lambda_w\le\lambda_*<1 .
\]
任何充分小的严格加权都须保住范数一。给定桥两端后先拟合的 WC18，与直接投影到框再拟合的 DB24 是两种实验。上述门槛都尚待原 Wilson 的相反估计。

## 1　所用原场和下端

四维各向同性基本表示 \(SU(2)\) Wilson，正边取概率 Haar，反边取逆，每张正面一次实半迹，保留真实时键、点规、全 Gauss 迹、通量动量及原有重数。同一裸历史、指定支撑相、共同四体积扣除。用 \(u_m=2^m u_0\) 量长。普通 S1 下标准空间 \(u_m(4,8,32)\) 单位热长的概率权 \(p_{mi}\) 满足 \(X_m=1/\sum_i p_{mi}^2\) 有界且 \(X_m\sum_i p_{mi}(X_mp_{mi}-1)^2=O(1)\)。在 \(u_m^4P(\infty,u_m,u_m,u_m)\) 的正峰共同提取上，下端另用 [BU28](../physical-bulk201/README.md) 的每个换轴首分量单片消失。星限 \(*\) 先定有限菜单、固定正物理宽度和间隔、门槛、相容整步，再取原外盒、各盒充分细格，最后增层。强迫开段发散用到的辅助长管在相应星限后才增长。本轮反查始终在 \(t=x=4,\ y=8,\ z_{\rm 轴}=32\) 的一只圆。下文 \(z\) 单独出现表示公开资料。

以 \(P\) 表该圆真律及其指定投影，\(p\) 为密度。框围住 \([0,2]_x\times[0,2]_t\)，绕满横向。两私口取 \(0<x<1/4\)、\(3/4<x<2\) 的底边内部 \(y,z_{\rm 轴}\) 原键。全框其余资料包括所有直键、四角交线以及切线均在公共条件中。也可在边内居中缩放，取整按 PA45，反射点由一次取整给出。令
\[
 J=\log \frac{p(z,l,r)p(z)}{p(z,l)p(z,r)},\quad A_d=\{J>d\},
 \qquad \delta=p_{\rm vis}(4)/8 .
\]
仅在物理下端使用 \(\liminf_*P(A_d)\ge\delta\) 对每个固定 \(d>0\)。下列有限式并不需要压力、消失或首列假设。转到极限只需相应普通正宽热迹有上端及所引用的概率下端。

**对 PA 的核对。** PA34 的两行须分别给整张对行，整体交叉只出现一次。PA40 的 \(-i(1:3)\) 用的是未读中段的边缘，扣它时只能用真负尾。两条中间公共段之间要有第三处正宽内口。四角原来可分给两底，但要让两轴的 \(U_x,U_t\) 真正转成对方，宜从两向 PA12 开始就把角线全放入条件。漏列时角落仍可各归相邻一头。这样 PA34 的大交叉正好受对轴的条件信息及两次负尾支付。原归边约定做 PA36 也能保留同一对 \(U\)，其轴对称不能另行默认。PA45 八个末端试验已把角全部放回条件，使用无标记的对称性无碍。参见 [EB1–4](../physical-isobox214/README.md) 的交叉核算。PA46 只用固定两份真补全，同一位的费用有上界 \(\log 2\)。它大并不蕴含 \(J\) 上尾不紧。DB7 的 \(s\) 是范数指数，和 PA46 的补全数无关。

## 2　把四块回程换到两道端权

沿 \(x\) 的普通归首核记 \(S_g\)，\(B=S_1,\ S=S_2=B^2,\ Z_g=\operatorname{Tr}S_g\)。在 \(x=0,2\) 的两张完整墙分别写
\(X=(a,a'),\ Y=(c,c')\)，各自还带该墙两条角线。撇号表示另一时间臂反射对齐。水平两底的私边合为 \(w\)，另一半周反射对齐的为 \(w'\)。写 \(e=(a,c), e'=(a',c')\)。四角横键记 \(k\)，各自只计一次。给 \(k\) 记单个 \(2\times2\) 方块开积分为 \(Q_k(e,w)\)。沿各切面分半权，两切面交处四分之一，跨切面原键按相接格实际归属保留。归首因子分到两臂使
\[
 S(X,Y)=\int Q_k(e,w)Q_k(e',w)\,dw.
\]
反射保持正边 Haar 及面权，法向键反向取逆。整圈有四个因子 \(Q_k(e,w) Q_k(e',w) Q_k(e,w') Q_k(e',w')\)，相对 \(dk\,de\,de'\,dw\,dw'\) 的归一分母为 \(Z_4\)。从而
\[
 \begin{split}
 p(k,e,w)&=\frac{Q_k(e,w)}{Z_4}\int Q_k(e',w) S(X,Y)\,de'\\
          &=\frac{Q_k(e,w)(Q_kQ_k^*Q_k)(e,w)}{Z_4}.
 \end{split}                                                      \tag{DB2}
\]
第一行把 \(X,Y\) 各自当作一张完整墙，第二行按两私墙合成 \(e\) 重排。两种矩阵指标不同。等式也可沿 \(t\) 写。见 [DR14](../physical-cross209/README.md) 的桥核。同一乘积底下 \(k,e,w\) 重新编为 \(z,l,r\)，全部条件分母都以 DB2 为准。

对任意非负单位端列 \(u\in L^2(dX)\) 设
\[
 \boxed{\qquad
 F_u(k,e,w)=\frac{Z_2}{Z_4}Q_k(e,w)
     \int Q_k(e',w)u(X)u(Y)\,de',\qquad
 M_u=\int F_u=\frac{Z_2}{Z_4}\langle u,S u\rangle .
 \qquad}                                                         \tag{DB3}
\]
只有两个方块。两头用可分的端权，同头的两臂仍共用 \(u\)。一切数值检验可直接取首根尚未归零的核，须同步把 \(S,Z_2,Z_4,Q\) 乘上 \(b,b,b^2,\sqrt b\) 的相应倍数。DB2–3 及 \(C\) 均不变。在证明用 \(\|S\|_{\rm op}=1\) 的地方仍按归首读。

记左半周 \([0,2]_x\) 的真实开路径积分核为 \(\mathsf T\)，积分掉路径给 \(S\)。在这整段上先比较
\(dP=S(X,Y)d\mathsf T/Z_4\)，
\(d\Phi_u=Z_2u(X)u(Y)d\mathsf T/Z_4\)。
严格正核给出
\[
 \int (d\Phi_u/dP)^2\,dP=C^2,\qquad
 \int F_u^2/p\le C^2,\qquad M_u\le Z_2/Z_4\le C .               \tag{DB4}
\]
确实前式先积尽内部，分母上的一份 \(S\) 精确抵消，再积分 \((u(X)u(Y))^2\)。投影用条件 Jensen。这是 [RN9](../physical-rim202/README.md) 的二阶矩在此处的尺度。正半定给
\(S(X,Y)\le\sqrt{S(X,X)S(Y,Y)}\)，故 \(p\le F_{u_\Delta}\)。没有将条件律逐个用 \(F_{u_\Delta}\) 的归一化结果支配。

### 2.1　框外截面只给部分资料

在 \(x=3\) 处放一张完整墙 \(H\)。以下的辅助底、单位列及其二阶矩为
\[
 d(H)=S(H,H),\quad d\rho(H)=d(H)\,dH/Z_2,\qquad
 n_H(X)=B(X,H)/\sqrt{d(H)},\quad
 \|n_H\|_2=1,\qquad Z_2 E_\rho[n_H\otimes n_H]=S .             \tag{DB5}
\]
最后一式是核恒等式。由此 \(E_\rho F_{n_H}=p\)。在周长四的真实圆上，\(H\) 与框的联合正是 \(d\rho(H)\,F_{n_H}\)，所以 \(H\) 的真实边缘为 \(M_{n_H}\rho\)。辅助底本身不必另开一只圆采样。

允许 \(H\) 只给任意报告 \(Y_0\)，从完整读数到常数都可以，也可按外加的独立币删采。以下对报告取辅助底期望，定义
\[
 b_y(X)=\sqrt{E_\rho[n_H(X)^2\mid Y_0=y]},\qquad
 \bar F=E_y F_{b_y},\qquad \bar M=\int\bar F .
\]
先对各端列平方再分别条件平均。由 \(\|b_y\|_2=1\) 和 Cauchy，
\[
  S\ \le_{\rm 点}\ Z_2 E_y[b_y\otimes b_y]\
       \le_{\rm 点}\ Z_2 u_\Delta\otimes u_\Delta,\qquad
  p\le\bar F\le F_{u_\Delta},\qquad
  P(A)\le\bar F(A)\le C\sqrt{P(A)} .                           \tag{DB6}
\]
\(A\) 可用框上任意读数。第一处 Cauchy 在各报告内，第二处在报告间。完整报告取左端等号，常数报告取右端等号。逐点支配只在平均后使用。特别地，一个指定的 \(H\) 或任意一根首列没有此保证。


## 3　两口只算正核的最大值

用任一正有限测度的密度 \(F_z(l,r)\)，总量记 \(M\)。公共底仍为 \(dz\)，私底为 \(dl,dr\)。整数 \(s\ge2\)，\(\eta=1/s,\ q=1/(1-\eta)\)。定义
\[
 \begin{split}
 K_{s,z}(l,r)&=F_z(l,r)^{1-\eta},\qquad
 \sigma_s(z)=\| K_{s,z}:L^s(dr)\longrightarrow L^q(dl)\|,\\
 \mathcal D_s(F)&= M-\int \sigma_s(z)^q\,dz,\qquad
 D_s(Y_0)=E_y\mathcal D_s(F_{b_y}).
 \end{split}                                                      \tag{DB7}
\]
幂逐元取。共同报告平均在整个范数计算之外。常数报告时就是一张表，\(s=2\) 即 DB1。任取单位非负函数 \(a_z(l),c_z(r)\)，单位指 \(L^s\)。把 \(\sigma_s\) 换成 \(\int a_z K_{s,z}c_z\) 会给出 \(\mathcal D_s\) 的上界。

令 \(Q^\circ\) 跑过全部密度为 \(\lambda(z)f_z(l)g_z(r)\) 的概率，\(\lambda,f_z,g_z\) 各自积分一。这里 \(Q^\circ\) 仅是积试表。由正性、对偶和两次 Hölder，
\[
  \big(M-\mathcal D_s(F)\big)^{1/q}
   =\sup_{Q^\circ}\int F^{1-\eta}(Q^\circ)^\eta,\qquad
  0\le\mathcal D_s(F)\le M .                                   \tag{DB8}
\]
先在每个 \(z\) 取 \(a=f_z^\eta,c=g_z^\eta\)，再对 \(\lambda^\eta\) 取上确界。在有限格可用固定可数稠密试向量求逐 \(z\) 的值，按取到指定误差的第一对选取。DB8 左端取 \(q\) 次方后，对固定 \(Q^\circ>0\) 右端是 \(F/Q^\circ\) 在 \(Q^\circ\) 下的 \(1-\eta\) 次幂平均。试表可逼近为严格正表，故 \(\mathcal D_s\) 随 \(s\) 递减。每张固定裸格上 \(s\to\infty\) 总会给零，必须先作物理提取。

### 3.1　有限格上端和反向

设 \(c_s=\min(1/s,1/(2q))\)。对 \(d,v>0\) 有
\[
 \boxed{\quad
 \bar F(A_d)- q C e^{-c_s d}
      \ \le\ D_s(Y_0)\
      \le\ \bar F(A_d)+C^2 e^{-v}
                +\frac{\bar M(d+v)+1/e_{\rm nat}}{s-1}.
 \quad}                                                        \tag{DB9}
\]
此处 \(e_{\rm nat}=\exp(1)\)。特别
\[
 P(J>d)\le D_s(Y_0)+qC e^{-c_s d},\quad
 D_s(Y_0)\le C\sqrt{P(J>d)}+C^2e^{-v}
                       +\frac{C(d+v)+1/e_{\rm nat}}{s-1}.       \tag{DB10}
\]
\(s=2\) 时第一项误差 \(2Ce^{-d/4}\)，\(s\ge3\) 时为 \(q C e^{-d/s}\)。下端在代入 PA45 后不损热迹常数。

**证明。** 先逐一固定 \(u\)，写 \(F=F_u\)，\(M=M_u\)。令
\(R=p(z)p(l\mid z)p(r\mid z)\)，所以 \(J=\log(p/R)\)。对 DB8 的任一 \(Q^\circ\)，
\[
 E_p\sqrt{Q^\circ/R}\le1,\qquad
 \int_{A_d}p^{1-h}(Q^\circ)^h\le e^{-d\min(h,1-h)}
          \quad(0<h<1).                                      \tag{DB11}
\]
第一项给 \(z\) 后分别用两真边缘和 Cauchy，再对 \(z\) 用一次。\(h\le1/2\) 时第二项提出 \(e^{-dh}\)，对 \(Q^\circ/R\) 用 \(1/2\) 次矩。\(h>1/2\) 时把 \(h=1/2\) 与 \(1\) 用 Hölder 插值即可。

在 \(A_d\) 上把 \(F^{1-\eta}(Q^\circ)^\eta\) 分为 \((F^2/p)^{(1-\eta)/2}\) 与余项。对二者用 Hölder，余项取 \(2/(1+\eta)\) 次方后是 DB11 的 \(h=2\eta/(1+\eta)\)。故
\[
 \int_{A_d} F^{1-\eta}(Q^\circ)^\eta\le
       C^{1-\eta}e^{-c_s d}.
\]
在补集上只付 \(F(A_d^c)^{1-\eta}\)。若 \(x=M-\mathcal D_s(F)\)，\(y=F(A_d^c)\)，则由加权算几
\[
 (1-\eta)(x-y)\le x^\eta(x^{1-\eta}-y^{1-\eta})
                  \le C e^{-c_s d}.
\]
这里 \(x\le M\le C\)。得到
\(F(A_d)\le \mathcal D_s(F)+q C e^{-c_s d}\)。

反向只用试表 \(R\)。在 \(A_d^c\) 且 \(F\le e^v p\) 的集合上，\(R\ge e^{-d-v}F\)。该集合的 \(F\) 质量记 \(t\)。由 DB4，\(M-t\le F(A_d)+C^2 e^{-v}\)。DB8 给
\(M-\mathcal D_s(F)\ge t\exp[(\log t-d-v)/(s-1)]\)。
用 \(\exp a\ge1+a,\ -t\log t\le1/e_{\rm nat}\) 即得，\(t=0\) 按连续延拓。最后两向都按 \(y\) 平均。证明也适用于非负 \(F\) 的零边缘，真 \(p\) 只须在所用乘积底上严格正。

**与直接幂读数的核对。** 给 \(M>0\) 作 \(\pi=F/M\)，真条件分数记为 \(J_\pi\)。令 \(A=E_\pi e^{-J_\pi/s}\)。对 \(s\ge3\)，有
\[
 A^{s/(s-1)}\le 1-\mathcal D_s(F)/M
       \le A^{s(s-3)/(s-1)^2}.                                \tag{DB12}
\]
左边代入 \(\pi\) 的条件边缘积 \(R_\pi\)。右边对
\(e^{-J_\pi/s},e^{-J_\pi},\sqrt{Q^\circ/R_\pi}\)
用权 \((s-3)/(s-1),\ 2/[s(s-1)],\ 2/s\) 的 Hölder。其加权乘积恰为 \((Q^\circ/\pi)^{1/s}\)，后二者均值至多一。故大 \(s\) 时优化对每单位质量至多改动 \(O(1/s)\)，无需对数矩。直接数 \(1-A\) 对应 [ER1](../physical-hinge213/README.md) 在这张表上的几何平均差。DB7 可只算未归一开积分，用过的 \(F_{b_y}\) 一般不同于 PA46 的真补全律。

### 3.2　精确量词和一份不需知道首簇的门槛

对任意一族逐格定的报告 \(Y_0\)，令 \(\mathfrak L\) 分别取 \(\liminf_*\) 或 \(\limsup_*\)。则
\[
 \boxed{\quad
   \lim_{s\to\infty}\mathfrak L D_s(Y_0)
       =\lim_{d\to\infty}\mathfrak L\,\bar F(A_d).
 \quad}                                                        \tag{DB13}
\]
第一方向固定 \(s\) 送 \(d\) 大，第二方向固定 \(d,v\) 送 \(s\) 大，再放宽 \(v,d\)。固定形状的 \(C\) 由普通正长热迹控制。完整报告的右端就是 \(P\) 的逃逸质量。其余报告由 DB6 夹住，故对任一报告方案，左端的上极限版本为零当且仅当 \(J\) 上尾紧。要排 PA45 的合取，更弱的一个固定 \(s\) 就可能够。

事实上每个固定 \(s\ge2\) 和每份报告都有
\[
 \boxed{\qquad
 \liminf_* D_s(Y_0)\ \ge\delta,\qquad
 \liminf_* 8C^2 D_s(Y_0)\ \ge1 .
 \qquad}                                                       \tag{DB14}
\]
前者由 DB10 与 PA45，或用 EB4 的 \((p_\cup+p_2)/8\) 加强。归首下 \(Z_2\ge Z_4\ge1\)，所以 \(C^2\ge Z_4\)。同一提取中 \(\delta\ge r/(8\lim_* Z_4)\)，而首簇数 \(r\ge1\)，即得后者。只需 \(C^2=(\operatorname{Tr}S)^2/\operatorname{Tr}S^2\)，未用哪个首列可见、哪一簇反射固定或首根绝对归一。热迹允许按同一只普通圆的开核求出。没有把增 \(T\) 的物理长管价格改作本圆的门槛。


## 4　不用多次奇异值截断

这一节在一张固定 \(z\) 的表 \(K=K_{s,z}\) 上说明如何夹住 \(\sigma_s\)。只需严格正连续核和紧底，有限正矩阵包含在内。\(s=2\) 是普通最大奇异值。\(s>2\) 取两张正试列 \(a,c\)，各自 \(s\) 范数为一。写
\[
 \lambda=\langle a,Kc\rangle,\qquad
 r_a=\sup_l \frac{(Kc)(l)}{a(l)^{s-1}},\qquad
 r_c=\sup_r \frac{(K^*a)(r)}{c(r)^{s-1}}.
\]
则
\[
 \boxed{\quad
 \lambda\le \sigma_s\le \lambda^{1-2/s}(r_a r_c)^{1/s},\quad
 \sigma_s=\inf_{A,D}\|A^{-1} K D^{-1}\|_{2\to2},\quad
 \|A\|_{2s/(s-2)}=\|D\|_{2s/(s-2)}=1 .
 \quad}                                                        \tag{DB15}
\]
后式 \(A,D\) 为严格正连续乘子。前式取总质量 \(\lambda\) 的底 \(a(l)K(l,r)c(r)\)，对任意一对非负单位试列 \(\tilde a,\tilde c\) 的比 \(\tilde a/a,\tilde c/c\) 用指数 \(s,s\) 和常数一的 Hölder。两个 \(s\) 次方积分分别至多 \(r_a,r_c\)。后式先用 \(\|A\tilde a\|_2\le1,\|D\tilde c\|_2\le1\) 得一个方向。

取任意严格正连续初值，不作归一，同时迭代
\[
 (a_+,c_+)=\big((Kc)^{1/(s-1)},(K^*a)^{1/(s-1)}\big).        \tag{DB16}
\]
在两份对数的一致范数的最大者下，正核保持上下常倍率，故压缩率至多 \(1/(s-1)\)。到极限的不动点距离至多为本次步长乘 \((s-1)/(s-2)\)。不动点两列的 \(s\) 次方积分相同，均等于它们同 \(K\) 的配对 \(h\)。共同除以 \(h^{1/s}\) 后，DB15 的 \(\lambda=r_a=r_c=\sigma_s=h^{(s-2)/s}\)。以下的 \(a,c\) 取这对单位列。选 \(A=a^{(s-2)/2},D=c^{(s-2)/2}\)。缩放后的核将 \(c^{s/2}\) 送到 \(\sigma_s a^{s/2}\)，伴随的关系也成立。两者都是严格正的二范单位列。正核的 Schur 估计给算子范数至多 \(\sigma_s\)。具体对底 \(aKc\) 用 Cauchy，两侧试列分别除以 \(a^{s/2}\) 和 \(c^{s/2}\)，因为该底两边缘恰为 \(\sigma_s a^s,\sigma_s c^s\)。这证明 DB15 取等。上述结论不要求跨裸格存在共同的核最大最小比，压缩率也不给跨格一致的初始误差。

与 [CL11–14](../physical-collar212/README.md) 的有限秩试验相比，此处只需要一个最大的值，可改变幂。固定 \(s=2\) 的残量大本身不说明有逃逸。令 \(n\) 为二幂，取两侧均匀的 \((i,\sigma),(j,\tau)\)，\(i,j\) 为 \(\log_2 n\) 位字，\(\sigma,\tau=\pm1\)。令
\[
 F=1+\alpha\, \sigma\tau(-1)^{i\cdot j},\qquad 0<\alpha<1 .
\]
真边缘均匀，\(J_F\le\log(1+\alpha)\)。每一行、列各半正负，故 DB15 或常数向量直接给
\[
 \mathcal D_s
  =1-\left(\frac{(1+\alpha)^{1-1/s}+(1-\alpha)^{1-1/s}}2
         \right)^{s/(s-1)} .                                  \tag{DB17}
\]
每个有限 \(s\) 都是正数，但末后趋零。开方表在常数方向外还有 \(n\) 个相等的非零奇异值，平方和恰为 \(\mathcal D_2\)，由符号矩阵的行正交立即得到。只看固定秩谱尾会多要求消去这一笔。

## 5　公开多少框外资料

### 5.1　有限个地址足够任意精度

完整报告可用 DB5 给的实截面。要把外墙报告压小，记 \(m_y=E_\rho[n_H\mid y]\) 和
\(\varepsilon=E_\rho\|n_H-m_{Y_0}\|_2^2=1-E_y\|m_y\|_2^2\)。按投影均值的正性，\(0\le m_y\le b_y\)，故
\(E_y\|b_y-m_y\|_2^2\le\varepsilon\)。由 \(S\) 正半定，
\[
 0\le\bar M-1
   =\frac{Z_2}{Z_4}E_\rho
       [\langle b_{Y_0},S b_{Y_0}\rangle-\langle n_H,S n_H\rangle]
   \le 2\frac{Z_2}{Z_4}\sqrt\varepsilon .                      \tag{DB18}
\]
最后一项先以 \(m_{Y_0}\) 代被减的 \(n_H\)，用算子范数一及两列范数之和至多二。因平均后有点值支配，任何原事件上的增量至多 \(\bar M-1\)。

取 \(B=S_1\) 的前 \(j\) 个谱方向，把 \(n_H\) 在这些方向上的投影分成直径至多 \(b\) 的箱，报告箱号。单位球用网格可取至多 \((1+2\sqrt j/b)^j\) 个箱。记 \(B\) 的奇异值为 \(\lambda_i\)，DB5 给
\[
 \varepsilon\le b^2+\sum_{i>j}\lambda_i^2/Z_2
        \le b^2+\frac{Z_1^2}{(j+1)Z_2}.                        \tag{DB19}
\]
前 \(j\) 维的均方误差不超过箱径平方，垂直部分用零作估计。尾部每个值至多 \(Z_1/(j+1)\)。只需固定正宽热迹，不假定每个奇异函数的上确界有共同上端。先按所需精度定 \(j,b\)，再用逐格指定的谱方向。结合 DB13、18，完整报告的逃逸质量能由固定有限报告任意逼近。若只验紧性或 DB14，连箱号也不用。

### 5.2　只忘记两臂朝向

用 \(\mathcal R\) 表墙上的时间反射，固定 \(t=0,2\)，交换相对齐的两臂。全热核与它对易。把 \(H,\mathcal RH\) 视为同一报告，保留其余原值。以 \(\pm\) 表反射奇偶投影，定义
\[
  Z_g^\pm=\operatorname{Tr}\big[S_g(1\pm\mathcal R)/2\big],\qquad
  \vartheta=\operatorname{Tr}(S_4\mathcal R)/Z_4 .
\]
\(0\le\vartheta\le1\)，因为对角换向后的核仍逐点非负。两元轨道平均允许有不动点。对该报告有
\[
 \boxed{\quad 0\le\bar M-1\le
 \min\left\{\vartheta,\ \frac{2\sqrt{Z_2^- Z_6^+}}{Z_4}\right\}.
 \quad}                                                        \tag{DB20}
\]
式中 \(Z_6^+\) 可直接用 \(S^3\) 求迹。不是在长度六的另一个样本上取条件概率。

确实，将 \(B(X,H),B(X,\mathcal RH)\) 记为 \(a,b\)，将右端 \(Y\) 的对应项记为 \(c,d\)。此处临时省去 \(d(H)\) 的归一，它由 \(\rho\) 抵掉。新端权在积分前为 \(f=\sqrt{(a^2+b^2)(c^2+d^2)}/2\)。旧端权成对平均为 \((ac+bd)/2\)。新权至多 \((ac+bd+ad+bc)/2\)。多出的交叉积分为 \(S(X,\mathcal RY)\)，与正段的 \(S(X,Y)\) 配对即得第一项。再令 \(e=(a+b)/2,o=(a-b)/2\)，右端同样取 \(e',o'\)。两向量 Cauchy 的余量满足
\[
 0\le f-ee'-oo'\le|eo'-oe'|\le e\,|o'|+|o|\,e'.
\]
这是二阶 Gram 行列式，旧内积非负。第二项积分
\(\int S(X,Y)|o(X,H)|e'(Y,H)\,dX\,dY\,dH\)
等于 \(\langle |B^-|,S_3^+\rangle_{\rm HS}\)，绝对值逐点取，\(B^\pm=B(1\pm\mathcal R)/2\)。首项同值。HS Cauchy 得 DB20 的第二项。由 \( (Z_2^-)^3\le (Z_1^-)^2 Z_4^-\) 可把次项改用 \(Z_4^-\) 和普通迹，此不等式对奇谱用两次 Cauchy。故在 \(\vartheta\) 趋零或趋一时，忘掉朝向仍精确保持逃逸质量。一般情形只用 DB6、10 即可。没有假定无奇根。


## 6　小框和原方框的不同量词

[WC4、13–14](../physical-windowcut214/README.md) 给出了更少公开资料的实用摆法。在 \(0<x<2\) 选固定小底，宽 \(l<2\)，左右空出 \(b,b'>0,\ b+l+b'=2\)。底内仅留有两边正余量的一处横键口 \(G\)，其余记 \(L_0\)。朝一个时间方向围高 \(0<a<1\) 的小框，两短墙、顶边记为 \(Y',H'\)，角交线归两底。以下两个三元组按公共、左私、右私排序，
\[
 (L_0,G,(Y',H')),\qquad ((L_0,H'),G,Y') .
\]
第一个只给一条直线上的键。各自的真分数为 WC4 的 \(M_0,M_1\)。允许在同一 \(x\) 带内同时使用任意预定有限批 \(j\)，不要求小框之间不交。

对小框用 DB3 的路径版。两张整墙现在位于小底两端，\(e\) 为小框短墙，\(e'\) 为同两张整墙的补部，\(w\) 为两底私边，\(k\) 仍为四角。写 \(X',Y''\) 为这对整墙。投影为
\[
 F_u^{(j)}=\frac{Z_2}{Z_4}Q_{l,a;k}(e,w)
     \int Q_{l,4-a;k}(e',w)(S_bu)(X')(S_{b'}u)(Y'')\,de'.
                                                                  \tag{DB21}
\]
\(Q\) 是相应矩形的开积分，归一常数只要求两臂合起来给归首的 \(S_l\)。两臂高度不同，不许以相同的 \(Q_{l,a;k}\) 代补部。\(b,b'\) 按整格实长读。投影只重排三元组，不需要第二次条件化。

由 WC14，每个固定 \(d\)，\(P\{\min_j M_j>d\}\) 下极限至少 \(p_{\rm vis}(4)\)。把同一事件下放到 DB4 的整段，在每对端权上先用 DB9 第一向，再取最小值，末后平均。对每一报告、固定 \(s\ge2\)，
\[
 \boxed{\quad
 L_s= E_y\min_j\mathcal D_s(F_{b_y}^{(j)}),\qquad
 \liminf_* L_s\ge p_{\rm vis}(4),\qquad \liminf_* C^2 L_s\ge1 .
 \quad}                                                        \tag{DB22}
\]
并集开销不随菜单在这里再付。完整报告时，按 \(H\) 的真实边缘 \(M_{n_H}\rho\)，归一残量 \(\min_j\mathcal D_s(F_{n_H}^{(j)})/M_{n_H}\) 大于 \(t\in[0,1)\) 的概率下极限至少 \((p_{\rm vis}(4)-t)/(1-t)\)。因为这个数位于 \([0,1]\)，其真实均值就是 \(L_s\)。常数报告时 DB22 只需验一个小框。

### 6.1　开段上概率趋一的是哪一个事件

以下统一使用两种预定布局。每个布局都在同一长二开段上保留一份完整框表。
* 方框版 \(\mathcal I\) 取 PA45 的八种切分。每项用到的三组量合起来都是同一个完整方框。记 \(J_i\) 为各自的真分数。
* 小框版 \(\mathcal I\) 只放 WC4 的某一张指定表，任选 \(M_0\) 或 \(M_1\)。此时只有一项。可对 DB22 的所有 \(j\) 逐个用，以下所有一致式均可对有限个 \(j\) 取最大值。

置 \(W=\max_{i\in\mathcal I}J_i,\ E_d=\{W\le d\}\)，各分母仍用 \(P=P_4\)。\(Q_{\rm 开}\) 表 [RN1](../physical-rim202/README.md) 的长二开段等权首分量混合。两种布局都有
\[
 Q_{\rm 开}(E_d)=o_*(1),\qquad
 \limsup_* P(E_d)\le 1-p_{\rm vis}(4)
           \qquad(d>0\text{ 固定}).                             \tag{DB23}
\]
方框版第一式由 [EV20](../physical-reflect209/README.md) 的 \(U_x\) 开段结论和 PA41 得到。确实 PA41 的坏事件在真底至多 \(48e^{-v}\)，给开段以 RN9 或 DB4 换底至多常数乘其平方根。固定 \(v\) 令 \(U_x\) 超过 \(4d+C_*+28v\)，末后送 \(v\) 大。第二式即 PA41 的可见结论。小框版第一式来自 WC13 后四个分母换回的证明，第二式是 WC14。**方框版不能把最大值改成任一预定项。** 这也是 DB14 和 DB22 门槛不同的缘故。

## 7　同一份试律控制所有切分

这一节给方框版去掉 \(1/8\) 的一种办法，最终只需算试律在一条边上的条件互信息。\(N=|\mathcal I|\)，\(F\) 表上述框上任意正密度，可不归一。设 \(\nu\) 跑过该框上的概率密度，
\[
 I_i(\nu)=E_\nu J_i^\nu,\quad
 R_i(\nu)=\nu(z_i)\nu(l_i\mid z_i)\nu(r_i\mid z_i),\quad
 D(\nu\|F)=\int \nu\log(\nu/F).
\]
右端各条件量在 \(\nu\) 自己的边缘下求。若 \(F\) 是质量 \(M\) 的测度，\(D(\nu\|F)=D(\nu\|F/M)-\log M\)。定义
\[
 \boxed{\quad
 g_s(F)=\exp\left[-\inf_\nu
   \left\{D(\nu\|F)+\frac1{N(s-1)}\sum_{i\in\mathcal I} I_i(\nu)\right\}\right].
 \quad}                                                        \tag{DB24}
\]
它在 \(F\) 上一次齐次，\(0\le g_s(F)\le M\)。\(N=1\) 时恰等于 \(M-\mathcal D_s(F)\)。事实上对任意 \(N\)，
\[
 g_s(F)^{1/q}=\sup_{R_1,\ldots,R_N}
       \int F^{1-\eta}\prod_{i=1}^N R_i^{\eta/N}.                \tag{DB25}
\]
每个 \(R_i\) 只要求在第 \(i\) 种分割上是条件积概率。对固定 \(R_i\)，把被积式归一，用对数和相对熵非负，得到右端取对数的变分式为
\(-\inf_\nu[(1-\eta)D(\nu\|F)+(\eta/N)\sum D(\nu\|R_i)]\)。
再对每个 \(R_i\) 分别最小化，由熵链式恰取 \(R_i(\nu)\)。这样原先的八份积密度在最优时共用一张 \(\nu\)。零集上按相对熵惯例解释。这里用到每种切分读完同一张表。

### 7.1　有限误差与精确极限

记 \(\int F^2/p\le B_0^2\)，故 \(M\le B_0\)。对 \(v,d>0,\ t=(F(E_d)-B_0^2 e^{-v})_+\)，
\[
 \boxed{\quad
 t^{q}e^{-(d+v)/(s-1)}
 \ \le\ g_s(F)\
 \le\ F(E_d)+qN B_0 e^{-c_s d/N}.
 \quad}                                                        \tag{DB26}
\]
下端把所有 \(R_i\) 取成 \(R_i(P)\)，在 \(E_d\cap\{F\le e^v p\}\) 上均不小于 \(Fe^{-d-v}\)。上端在任一 \(J_i>d\) 上，对 DB25 的被积式用 \(N\) 份等权 Hölder。第 \(i\) 份按 DB11 后的比较付 \(B_0^{1-\eta}e^{-c_s d}\)，其它每份至多 \(M^{1-\eta}\)。取并、补集上付 \(F(E_d)^{1-\eta}\)，再用 DB9 的加权算几。不要求这些条件积密度彼此独立。

若 \(\mathfrak L\) 为沿星限的上或下极限，\(B_0\) 有统一上端，则
\[
 \lim_{s\to\infty}\mathfrak L\,g_s(F)
   =\lim_{d\to\infty}\mathfrak L\,F(E_d).
 \qquad
 g_{s_0}(F)\to0\quad\Longleftrightarrow\quad
 F(E_d)\to0\ \ (\text{每个固定 }d).
                                                                  \tag{DB27}
\]
后式任取一个固定 \(s_0\ge2\) 就够。第一式用 \(g_s\) 随 \(s\) 递增和 DB26，第二式用其下端，先固定 \(v\) 后增 \(v\)。这不同于要证上尾**紧**的 DB13。

### 7.2　底边一处条件互信息的对称试验

在方框版取 \(F=p\)，令 \(\mathcal G\) 为该框的八元对称群，作用在真原边上，方向翻转伴以群逆。选一个固定底边项 \(i=1\)。有
\[
 \boxed{\quad -\log g_s(p)=
       \inf_{\nu\ {\cal G}\text{ 不变}}
          \left\{D(\nu\|P)+I_1(\nu)/(s-1)\right\}.
 \quad}                                                        \tag{DB28}
\]
证明需控制平均试律时条件互信息可能上升的量。给混合号 \(L\)，令 \(\nu\) 为混合律，\(\nu_L\) 为各分律，\(\omega\) 表整框。对每项
\[
 \begin{split}
 E_L D(\nu_L\|p)-D(\nu\|p)&=I(L:\omega),\\
 I_i(\nu)-E_L I_i(\nu_L)
   &=I(L:l_i\mid z_i)-I(L:l_i\mid r_i,z_i)\le I(L:\omega).
 \end{split}
\]
因此 DB24 的目标在 \(s\ge2\) 下凸，\(s>2\) 时严格凸。将试律的八个镜像等权混合，则真底 \(P\) 不变，各项轮换，所得目标不增。新试律所有 \(I_i\) 相同，即 DB28。也可以直接在周期原场上给一份对称试律，其全场相对熵是框上代价的上界。反过来把试框用真条件补全，保持对称和代价。

令 \(p_{\rm v}=p_{\rm vis}(4)\)。DB23、26、28 给每个固定 \(s\ge2\)
\[
 \liminf_*\,\inf_{\nu\ {\cal G}\text{ 不变}}
  [D(\nu\|P)+I_1(\nu)/(s-1)]\ \ge\ -\log(1-p_{\rm v}) .
                                                                  \tag{DB29}
\]
\(p_{\rm v}=1\) 时右侧为正无穷。特别，对任意这样的逐格试律，若 \(I_1(\nu)\) 一致有界，末后令 \(s\to\infty\)，则 \(\liminf_*D(\nu\|P)\ge-\log(1-p_{\rm v})\)。不用选 \(s\) 时，可直接用下面的等价式，
\[
 \lim_{A\to\infty}\liminf_* \inf_{\substack{\nu\ {\cal G}\text{ 不变}\\I_1(\nu)\le A}}
 D(\nu\|P)
     =-\log\!\left(\lim_{d\to\infty}\limsup_*P(E_d)\right).       \tag{DB30}
\]
一向由 DB27–28。反向若右端括号内为 \(\alpha>0\)，固定 \(d\) 取 \(P(E_d)\) 接近上极限的子列，令 \(\nu=P(\cdot\mid E_d)\)。事件对称，\(I_1(\nu)\le D(\nu\|R_1(P))\le d-\log P(E_d)\)，而真代价恰为 \(-\log P(E_d)\)。先取星下极限再放宽 \(A\) 即可。括号为零时第一向已给结论。小框版只须删去所有对称限制，证明相同。这种试验允许保留原场所有坐标，也允许只在框上给试分布。一个足以反查的门槛可换成 \(-\log(1-1/\lim_*Z_4)\)。

### 7.3　固定四次指数的求法

对正连续的有限格表，\(s>3\) 时可以不作全局搜索。令 \(h\) 从任一正连续表开始，直接迭代
\[
 h_+=F^{1-\eta}\prod_i
     \left(\frac{h(z_i,l_i)h(z_i,r_i)}{h(z_i)}\right)^{\eta/N}.
                                                                  \tag{DB31}
\]
括号用 \(h\) 的**未归一**边缘。在对数一致范数下每一边缘保留上下常倍率，故压缩率至多 \(3/s\)。收敛于唯一正不动点 \(h_*\)，且 \(g_s(F)=\int h_*\)。事实上令 \(\nu=h_*/\int h_*\)。把该式取对数代入 DB24，\(\nu\) 处的值是 \(-\log\int h_*\)。任意有限代价试律 \(\tau\) 的目标减去该值，等于
\[
 qD(\tau\|\nu)-
 \frac1{N(s-1)}\sum_i\left[
 D(\tau_{z_i l_i}\|\nu_{z_i l_i})
 +D(\tau_{z_i r_i}\|\nu_{z_i r_i})
 -D(\tau_{z_i}\|\nu_{z_i})\right]
 \ \ge\ \frac{s-2}{s-1}D(\tau\|\nu).
\]
所以不动点确为全局最优。若本次对数步长不大于 \(b\)，则 \(\log\int h\) 与最优 \(\log g_s(F)\) 的差不超过 \(s b/(s-3)\)。在 \(F=p\) 的方框版从对称表开始，每一步只算底边一个分割的三张边缘，其余由换轴反射得到。单项 \(s=2\) 用 DB1，八项共用时固定 \(s=4\) 即可用 DB31。


## 8　把开段结论变成普通传递的严格上端

这里让两张端列分别变化。\(S\) 仍是归首的长二传递，\(u,v\) 是任意非负 \(L^2\) 单位列，允许范数小于一。以
\[
 d\Psi_{u,v}=u(X)v(Y)d\mathsf T,\quad m(u,v)=\langle u,Sv\rangle,
 \qquad G_s(u,v)=g_s(\Psi_{u,v}|_{\rm 框})
\]
记未归一开积分、质量、DB24 的值。计算投影时用 DB3 或 DB21，删去 \(Z_2/Z_4\)，右端列换成 \(v\)。因 DB4 的抵消，DB26 可取 \(B_0=\sqrt{Z_4}\)。下文均可直接从同一周长四的普通概率求得，甚至无需知道传递核的绝对归一。确实令 \(K(X,Y)=\sqrt{p_{XY}(X,Y)}\) 是对径两整墙联合密度的逐点开方，则
\[
 S=K/\|K\|_{\rm op},\quad Z_4=\|K\|_{\rm op}^{-2},\quad
 d\Psi_{u,v}=\sqrt{Z_4}\,\frac{u(X)v(Y)}{K(X,Y)}\,dP .          \tag{DB32}
\]
末式在半周开路径上用，因 \(p_{XY}=S(X,Y)^2/Z_4\)。插入不改变两墙给定后的内部条件律。

用 [BU3–5](../physical-bulk201/README.md) 的首簇投影 \(\Pi\)，设
\[
 D(X)=\sqrt{\sum_{i\le r}\phi_i(X)^2},\qquad
 \lambda_*=\limsup_* \lambda_{r+1}(S)\le e^{-4\kappa}<1 .
\]
\(\Pi,D\) 只在证明中出现。若希望纯用普通迹表示常数，
\[
 \lambda_*=\lim_{j\to\infty}
     \left[\limsup_* \operatorname{Tr}\big(S^j-S^{j+1}\big)\right]^{1/j}.
                                                                  \tag{DB33}
\]
首簇每项按固定 \(j\) 先趋零。余部和至多 \(Z_2\lambda_{r+1}^{j-1}\)，至少含 \(\lambda_{r+1}^j(1-\lambda_{r+1})\)。约定无余根时为零。这里得到的间隔只在固定横形成立。

### 8.1　插入低分条件的核

设 \(T_d=\mathsf T[1_{E_d}]\)。只知道 \(0\le T_d\le S\) 逐点，未要求自伴或正半定。一般也不能据此断言 \(T_d\) 在算子序下受 \(S\) 支配。DB23 的开段结论等价于
\[
 \langle D,T_d D\rangle=o_*(1)\qquad(d>0\text{ 固定}).           \tag{DB34}
\]
由 BU5、7、8，\(D(X)\mathsf T D(Y)\) 的总量趋于 \(r\)，归一后与 \(Q_{\rm 开}\) 的 TV 差趋零。还可由总量夹在首簇热和与 \(r\) 之间，得 \(\|(S-I)D\|=o_*(1)\)。

下面的严格估计是从均匀首簇到**任意端列**的关键。写 \(\beta_d=\|T_dD\|+\|T_d^*D\|\)，\(\lambda=\lambda_{r+1}(S)\)。任意 \(n>0\)，
\[
 \boxed{\quad
 \|T_d\Pi\|+\|\Pi T_d\|\le\beta_d=o_*(1),\qquad
 \|T_d\|\le\lambda+n^{-2}+n\beta_d .
 \quad}                                                        \tag{DB35}
\]
先用 \(|\Pi f|\le D\) 对所有单位列成立。逐点正性给
\(\|T_d D\|^2\le\langle SD,T_dD\rangle
\le\langle D,T_dD\rangle+\|(S-I)D\|\sqrt r\)。
伴随同理。取非负单位试列 \(f,h\)，令 \(f'=(f-nD)_+,\ h'=(h-nD)_+\)。由于 \(0\le f-f'\le nD\) 及 \(nDf'\le f^2\)，
\[
 \|\Pi f'\|\le\int D f'\le 1/n,\quad
 \langle f,T_d h\rangle
 \le\langle f',S h'\rangle+n\beta_d\le \lambda+n^{-2}+n\beta_d .
\]
非负核的范数可用非负试列逼近。先取星限再增 \(n\)，得 \(\limsup_*\|T_d\|\le\lambda_*\)。这里把两试列都截过才在完整 \(S\) 上用谱间隔。把 \(1-\Pi\) 两侧的变号列直接代入逐点界是不成立的。

### 8.2　严格界、一段取等区间和一头反复作用

任取固定 \(s\ge2\)。DB26 给
\(G_s(u,v)\le \langle u,T_d v\rangle+qN\sqrt{Z_4}\exp(-c_s d/N)\)。
先用 DB35 消去碰到 \(\Pi\) 的两项，余项受 \(\|T_d\|\) 控制。先取星限，再增 \(n,d\)，得到一致式
\[
 \boxed{\quad
 G_s(u,v)\le\lambda_* \|(1-\Pi)u\|\|(1-\Pi)v\|+o_*(1).
 \quad}                                                        \tag{DB36}
\]
即正部误差的上确界趋零。免去 \(\Pi\) 的两种写法为
\[
 \begin{split}
 \limsup_*\sup_{u,v}G_s(S^k u,S^\ell v)&\le \lambda_*^{\,k+\ell+1},\\
 \lim_*\sup_{u,v}\big[m(u,v)+tG_s(u,v)\big]&=1
           \qquad(t\ge0,\ (1+t)\lambda_*\le1).
 \end{split}                                                     \tag{DB37}
\]
\(k,\ell\) 是任意预定非负整数。首行用谱间隔。次行写 \(a=\|\Pi u\|,\ c=\|(1-\Pi)u\|\)，\(v\) 对应 \(b,e\)。质量至多 \(ab+\lambda ce\)，故加上 \(tG_s\) 后至多 \(ab+ce+o_*(1)\le1+o_*(1)\)。下端用正首列。也就是说，若沿任意非负端列 \(m\to1\)，则其 \(G_s\to0\)。固定原场上若能证明加上任意小固定正倍的 \(G_s\) 就有严格超一的极限上确界，已足反查。

用一张实墙的真实边缘设
\[
 w=\sqrt{p_X}=\sqrt{S^2(X,X)/Z_4},\qquad
 g_k=G_s(S^k w,w).
\]
在无额外物理假设、只保留上述紧横形谱性质时，对同一个布局有下列**等价检验**，
\[
 \boxed{\quad
 \begin{aligned}
 Q_{\rm 开}(E_d)\to0\ (\forall d>0)
 &\ \Longleftrightarrow\
 \exists t>0:\ \limsup_* \sup_{u,v}[m(u,v)+tG_s(u,v)]=1\\
 &\ \Longleftrightarrow\
 \liminf_{k\to\infty}\limsup_* g_k=0 .
 \end{aligned}\quad}                                             \tag{DB38}
\]
成立时 \(\limsup_*g_k\le\lambda_*^{k+1}\)，且
\(m(S^k w,w)\ge1/Z_4\) 对所有 \(k\) 逐格成立。最后一项因为 \(w\ge|\phi_1|/\sqrt{Z_4}\) 并可选非负首列。故也可验 \(g_k/m\)，没有把总质量滤成零。

证明两个反向。若有某个正 \(t\) 取等，代 \(u=v=D/\sqrt r\)，其 \(m\to1\)，故 \(G_s\to0\)。DB27 即 DB34。若用最后一项，逐点 \(w\ge\lambda_r(S)D/\sqrt{Z_4}\)。对每个固定 \(k,d\)，
\[
 \begin{split}
 \Psi_{S^k w,w}(E_d)
 &\ge\frac{\lambda_r(S)^2}{Z_4}
       \langle S^k D,T_d D\rangle\\
 &=\frac{\lambda_r(S)^2}{Z_4}\langle D,T_d D\rangle+o_*(1),\\
 \Psi_{S^k w,w}(E_d)&\le Z_4 e^{-v_0}+
                    e^{(d+v_0)/s}\,g_k^{1/q}
                         \qquad(v_0>0).
 \end{split}                                                     \tag{DB39}
\]
用到 \(\|(S^k-I)D\|\to0\) 以及 DB26 下端。先取星上极限，再取使 \(g_k\) 小的 \(k\)，末后放宽 \(v_0\)。这证明 DB34。**实际检验中一头始终只用真墙边缘开方，另一头只乘 DB32 的普通核。** 未按首分量出题。小框版可用 \(s=2\)，各公共资料下仅需求一次最大奇异值。PA45 方框版可用 \(s=4\) 的 DB31，一样只用一个标量。非对称端权下八项不再由同一底边互换，须共同参与迭代。核幂取在数值表上，增 \(k\) 在每个固定 \(k\) 的物理限之后。

### 8.3　真墙开方在单项也足够

在原 PA45 的一个指定底边上，令 \(F=\Psi_{w,w}\) 投影到框，\(N=1\)。这一项不用 DB23。DB32 在整路径上给
\[
 \int F^2/p\le Z_4,\qquad \int p^2/F\le Z_2/Z_4,\qquad
 P(J>d)^2\le (Z_2/Z_4)F(J>d).                                 \tag{DB40}
\]
第二式在投影前左边为
\[
 \frac1{Z_4}\int
 \frac{S(X,Y)^3}{\sqrt{S^2(X,X)S^2(Y,Y)}}\,dX\,dY .
\]
分子拿出一个 \(S(X,Y)\le\sqrt{S(X,X)S(Y,Y)}\)，另两份作为底。Cauchy 后左右因子各为 \(\sqrt{Z_2}\)。投影均用条件 Jensen。故 DB13 的紧性等价对这张表仍成立，单项下端变为 \(\liminf_* (Z_2/Z_4)\mathcal D_s(F)\ge\delta^2\)。使用这个端权的好处是整张表只由普通圆概率的两个边缘及一份按 DB32 重权的投影决定。

## 9　不给端列的路径代价

给半周路径任意概率试律 \(\nu\)，\(\nu_X,\nu_Y\) 为两端密度。定义
\[
 \begin{split}
 \mathcal E(\nu)
 &=D\!\left(\nu\ \middle\|\ \sqrt{\nu_X(X)\nu_Y(Y)}\,\mathsf T\right)\\
 &=D(\nu\|P)-\tfrac12 D(\nu_{XY}\|P_{XY})
           +\tfrac12 I_\nu(X:Y)-\tfrac12\log Z_4\ \ge 0 .
 \end{split}                                                     \tag{DB41}
\]
第二行来自 DB32，\(P\) 取真半周边缘，先在 \(D(\nu\|P)\) 有限时使用。第一行参考量的总质量至多一。若改用任意非负单位列 \(u,v\)，代价恰多
\(\tfrac12[D(\nu_X\|u^2)+D(\nu_Y\|v^2)]\)。因此 DB24 中先按框上试律最优补回半周路径，再交换两次下确界，就得
\[
 \boxed{\quad -\log\sup_{u,v} G_s(u,v)
  =\inf_\nu\Big[\mathcal E(\nu)+
           \frac1{N(s-1)}\sum_{i\in\mathcal I} I_i(\nu|_{\rm 框})\Big].
 \quad}                                                        \tag{DB42}
\]
补回时用固定端权的真实条件，最小化端列时取边缘开方。可先对有界正的密度和端列计算。一般端列由截断并加正常数在 \(L^2\) 逼近，路径在 \(L^1\) 收敛，DB25 的 \(1/q\) 次幂由 Hölder 至多改动 \(L^1\) 距离的 \(1/q\) 次方。一般有限代价试律按 DB24 的相对熵链式直接给下界，零格按绝对连续解释。

由 DB37，右端星下极限至少 \(-\log\lambda_*\ge4\kappa\)。若试律在指定布局的所有 \(I_i\) 有界，则
\[
             \liminf_*\mathcal E(\nu)\ \ge -\log\lambda_* .       \tag{DB43}
\]
若另有 \(m(\sqrt{\nu_X},\sqrt{\nu_Y})\to1\)，则代价必须趋于正无穷，由 DB36 对这两列和 DB24 得到。小框版只须给一个 \(I_i\) 上端。方框版若试框分布有八元对称也只须一个。任一代价更低的可验试律都是反查。这个代价只用本圆相对熵、两端的互信息及普通谱。没有证明真 Wilson 中存在这种试律。


## 10　相关端权、全偶次迹和恢复方框对称

DB35 用了截幅。若愿意计算偶次迹，还有一个同时保留全部余谱的上端，并能把方框版恢复到 DB28 的底边单项。

### 10.1　低分插入的 Schatten 上端

令 \(a=2j,\ j=1,2,\ldots,\ a'=a/(a-1)\)，\(\|\cdot\|_a\) 记 Schatten 范数。\(T=T_d,\ S_\perp=S(1-\Pi)\)。每个固定 \(d>0\)，
\[
 \boxed{\quad
 \big(\|T\|_a-\|S_\perp\|_a\big)_+^a\le r\|T\Pi\|,\qquad
 \|T\|_a^a\le \operatorname{Tr}S^a-r+o_*(1).
 \quad}                                                        \tag{DB44}
\]
证明取 \(W=T(T^*T)^{j-1}\)。因为 \(j\) 是整数，核 \(W\) 逐点非负，且
\(\|W\|_{a'}=\|T\|_a^{a-1}\)，\(\|W\Pi\|\le\|T\Pi\|\)，后式用 \(\|T\|\le1\)。于是
\[
 \|T\|_a^a=\langle W,T\rangle_{\rm HS}
 \le\langle W,S\rangle_{\rm HS}
 \le r\|T\Pi\|+\|T\|_a^{a-1}\|S_\perp\|_a .
\]
移项再用 \((x-y)_+^a\le x^{a-1}(x-y)_+\)。第二式由 DB35 及 \(\|T\|_a\le\|T\|_2\le\sqrt{Z_4}\)。这里 \(\|\cdot\|_2\) 在核上专指 HS。全偶次上端还能重得 DB35 的范数极限，先取星限，再让 \(j\to\infty\)。未声称 \(T\) 的每一根奇异值逐根受余谱控制。

对任一逐点非负端核 \(R\)，令 \(d\Psi_R=R(X,Y)d\mathsf T\)。若 \(\|R\|_{a'}\le1\)，则
\(\int(d\Psi_R/dP)^2dP=Z_4\|R\|_2^2\le Z_4\)。不再要求两端独立。定义
\[
 C_{a,s}=\sup_{\substack{R\ge0\ {\rm 逐点}\\\|R\|_{a'}\le1}}
                         g_s(\Psi_R|_{\rm 框}).
\]
则
\[
 \boxed{\quad
 \limsup_*\big[C_{a,s}^a-\operatorname{Tr}S^a+r\big]\le0,\qquad
 \lim_{s\to\infty}\mathfrak L\, C_{a,s}
      =\lim_{d\to\infty}\mathfrak L\,\|T_d\|_a .
 \quad}                                                        \tag{DB45}
\]
由 Schatten 对偶，\(\sup_R\Psi_R(E_d)=\|T_d\|_a\)，非零时直接用上面的 \(W/\|W\|_{a'}\) 取等。因此 DB26 两向对 \(R\) 取上确界即可。首式用 DB44，固定 \(s\) 后放宽 \(d\)。第二式次序和 DB27 相同。\(a=2\) 时
\[
 \|T_d\|_2^2/Z_4=P(E_d\cap E'_d)
\]
是本圆同一对整墙给定后两半周独立内场都低分的概率。\(E'_d\) 是另一半周经 \(x\) 反射的读法，各分母均为普通 \(P_4\)。于是 \(\|T_d\|_2^2\) 可以从实圆上直接核算。另由 \(\langle S,T_d\rangle=Z_4 P(E_d)\)，去掉 \(\Pi\) 后用 HS 的 Cauchy，得 \(P(E_d)^2\le(1-r/Z_4)P(E_d\cap E'_d)+o_*(1)\)。

### 10.2　对称试框只取一处条件互信息

对每个预定正整数 \(j\)，按真半周的普通概率作一次重权，
\[
 \boxed{\quad dP^{(j)}=
 \frac{Z_4}{\operatorname{Tr} S^{2j}}
            \frac{S^{\,2j-1}(X,Y)}{S(X,Y)}\,dP .
 \quad}                                                        \tag{DB46}
\]
幂指核合成，非逐元幂。\(\operatorname{Tr}S^{2j}=Z_{4j}\)。DB32 中的 \(K\) 可直接代入 DB46，核整体倍率抵消。\(P^{(j)}\) 质量一，\(P^{(1)}=P\)。方框版取该框投影的八元对称平均，得 \(\widehat P_j\)。小框版直接投影，不做对称平均。所有 \(E_d\) 仍用原 \(P\) 的分数作事件。方框的 \(E_d\) 对称，故平均不改其概率。投影和取平均后
\(\int\widehat p_j^2/p\le Z_4\operatorname{Tr}(S^{4j-2})/Z_{4j}^2\le Z_4^2\)。
只须投影上的 \(p\) 与旋转后的 \(p\) 相同，不要求首簇标记也固定。

此处比一般 DB37 的常数更精确，
\[
 \boxed{\quad
 \limsup_*
 \left[g_s(\widehat p_j)-1+\frac{r}{\operatorname{Tr}S^{2j}}\right]\le0,
 \qquad
 Q_{\rm 开}(E_d)\to0\ (\forall d>0)
 \ \Longleftrightarrow\
 \liminf_{j\to\infty}\limsup_*g_s(\widehat p_j)=0 .
 \quad}                                                        \tag{DB47}
\]
给定右侧等价式的开段结论，固定 \(j,d\) 时
\[
 \begin{split}
 Z_{4j}\widehat P_j(E_d)
 &=\langle S^{2j-1},T_d\rangle_{\rm HS}\\
 &\le o_*(1)+\|S_\perp\|_{2j}^{\,2j-1}\|T_d\|_{2j}\\
 &\le \operatorname{Tr}S^{2j}-r+o_*(1).
 \end{split}
\]
先用 DB35 对首簇，余项用 DB44。DB26 上端即给 DB47 首式。固定 \(s\)，末后增 \(j\)，余量至多 \(\limsup_* Z_2\cdot\lambda_*^{2j-1}\)。若只要一个无需知道 \(r\) 的固定门槛，第一式把 \(r\) 换成一即可。

反向，逐点 \(D(X)D(Y)-\Pi(X,Y)\ge0\)，与 \(S\) 配对为
\(\langle D,S D\rangle-\operatorname{Tr}(S\Pi)=o_*(1)\)，故与 \(T_d\) 配对也是 \(o_*(1)\)。固定 \(j\)，以 \(S^{2j-1}\Pi\) 替 \(\Pi\) 的迹范数误差趋零。于是
\[
 \langle D,T_dD\rangle\le
       Z_{4j}\widehat P_j(E_d)+\sum_{i>r}\lambda_i(S)^{2j-1}+o_*(1).
\]
第二项先取星限再增 \(j\) 趋零。第一项在 DB26 下端用 \(B_0=Z_4\)，沿右式的 \(j\) 取上极限后也能对任意固定 \(d\) 压低。最后放宽 \(v\)，得 DB34。

**这就是一张保持对称的单项检验。** 对 PA45 原方框，不用在格上决定哪一边高。由 DB28，
\[
 -\log g_s(\widehat p_j)=
      \inf_{\nu\ {\cal G}\text{ 不变}}
        \left[D(\nu\|\widehat P_j)+\frac{I_1(\nu)}{s-1}\right].
                                                                  \tag{DB48}
\]
直接算可固定 \(s=4\)，用 DB31 的一处底边边缘。作反查时只须一份对称试律给上式上端。若对固定 \(j,s\)，代价能沿某子列严格低于 \(-\log(1-r/\lim_* Z_{4j})\)，已得矛盾。另一种充分反查是给任意大的预定 \(j\) 一族对称试律，使代价在先取的星限后为 \(o(j)\)。DB47 要求其下极限至少按 \(8\kappa j-O(1)\) 增长。\(j=1\) 时还可直接用 DB29 的可见常数。小框版无对称限制，\(s=2\) 即可。全部反查在一只普通圆上用 DB32、46 的重权完成。没有把另一只长圆的分数或不同长度下的条件概率当作本圆的分母。


### 10.3　逐端对换号，余部仍有严格谱隙

还可直接接主控 [WC18–26](../physical-windowcut214/README.md)。本节的 \(S\) 可取任一固定正长 \(\ell\) 的归首传递，\(D,\Pi,r\) 如前，\(\lambda_*=\limsup_*\lambda_{r+1}(S)<1\) 相应改按该长度。设
\[
 0\le A\le S\ {\rm 逐点},\quad B=S-A,\qquad
                   \langle D,A D\rangle=o_*(1).
\]
有两种用法。其一 \(A=T_d\) 为 DB34 的低分插入，其二 \(B=N\) 是 WC19 的未解释部分，\(A=S-N\) 为拟合到的部分，末个假设由 WC20 和 BU5、8 成立。两者读数不同，后者**先给完整端片**。这节只用上述三个条件。\(A\) 也可以是逐元更小的非负试核。

任取固定 \(t\ge0\)，允许按端对、按格任意取复数 \(\psi(X,Y)\)，\(|\psi|\le t\)。定义
\(L=B+\psi A\)，乘法逐点，\(L_\perp=(1-\Pi)L(1-\Pi)\)。则每个固定整数 \(j\ge1\)，一致地
\[
 \boxed{\quad
 \begin{split}
 \|L-\Pi-L_\perp\|_{\rm HS}&=o_*(1),\\
 \|L_\perp\|_{2j}^{2j}&\le
       \max(1,t)^{2j}\sum_{i>r}\lambda_i(S)^{2j}+o_*(1),\\
 \|L_\perp\|&\le\max(1,t)\lambda_*+o_*(1).
 \end{split}\quad}                                               \tag{DB49}
\]
尤其若 \(t\lambda_*<1\)，恰有首 \(r\) 个奇异值趋一，余下奇异值和非自伴迭代在补空间上都有严格压缩。无须 \(\psi\) 与时间翻转对易。取 \(t=1\) 可以只在某个奇偶类上换号。

**证明。** \(|L-S|\le(1+t)A\) 逐点，故 DB35 的首簇证明给 \(\|(L-S)\Pi\|+\|\Pi(L-S)\|\to0\)，固定 \(r\) 即得首行。令 \(a=2j\)。由偶次迹交替展开，\(\|L\|_a^a\le\|B+tA\|_a^a\)。\(t\le1\) 时再逐元用 \(S\)。\(t>1\) 时把每条边写成 \(S+(t-1)A\)，纯 \(S\) 项为 \(\operatorname{Tr}S^a\)。其它项至少有一处 \(A\)，只保留其中一处，其余用 \(S\) 逐点上估。积分均为 \(\langle S^{a-1},A\rangle_{\rm HS}\)，由 DB44 及 DB47 的同一上端至多 \(\sum_{i>r}\lambda_i^a+o_*(1)\)。非空项的总系数为 \(t^a-1\)。故 \(\|L\|_a^a\) 至多 \(r+\max(1,t)^a\sum_{i>r}\lambda_i^a+o_*(1)\)。首行允许在此范数中以 \(\Pi+L_\perp\) 替 \(L\)，前 \(r\) 维贡献恰为 \(r\)。末行先取星限再增 \(j\)。没有把复核的逐点绝对值当作算子绝对值。

**符号反查。** 对任意实单位列 \(f,h\perp\Pi\)，选 \(\psi\) 的符号使 \(A\) 上每点与总配对 \(\langle f,Bh\rangle\) 同号。取 \(t=1\) 得
\[
 |\langle f,Bh\rangle|+\langle |f|,A|h|\rangle
       \le\lambda_{r+1}(S)+o_*(1).                               \tag{DB50}
\]
这里可以沿任一子列再取 \(\lambda_{r+1}\) 收敛，故写逐格值。若 \(f=h\) 是下一根的任意实单位本征列，\(|\langle f,Bf\rangle|\ge\lambda_{r+1}-\langle f,Af\rangle\)。因此
\[
 \int_{f(X)f(Y)<0}
         |f(X)|A(X,Y)|f(Y)|\,dX\,dY=o_*(1).
\]
用 WC18 的一对试向量给 \(A\) 下界时仍成立。任一此类反号质量有正的上极限，就已违背该支。这个末项需要定位下一根。免选谱列的办法是直接比 \(B+tA\) 的最大奇异值，\(t>1\) 充分近一时 DB49 要求极限为一。反之**任一**固定 \(t>1\) 的极限为一，代两端 \(D/\sqrt r\) 即迫使 \(\langle D,A D\rangle\to0\)。此反向只针对代入的那一份 \(A\)，试核取小后不可反推原拟合量。


### 10.4　只取一张真墙的普通矩，去掉奇根等不贡献的谱

现在把 DB35–49 中的余谱上端进一步降低。\(S\) 仍可取任一固定正长，记 \(Z=\operatorname{Tr} S^2\) 及 \(w(X)=\sqrt{S^2(X,X)/Z}\)。原长度二的读法直接用 DB32。定义
\[
 b_j=\langle w,S^j w\rangle,\qquad
 \lambda_w=\lim_{k\to\infty}
           \big[\limsup_*(b_{2k}-b_{2k+1})\big]^{1/(2k)}\le\lambda_* .
                                                                  \tag{DB55}
\]
这里仅用一根真墙边缘列。极限存在，因为每格 \(b_l-b_{l+1}\) 是质量至多一的非负谱测度的 \(l\) 阶矩，取 \(l\) 次根单调不降。固定 \(k\) 先取星限，首簇对差值没有贡献，余谱给上端。若某方向的时间反射、切片平移、允许的中心换元等保持底和传递，\(w\) 同时不变，所有这些对称性下非平凡表示的根都不进入 DB55。**没有用删根后的传递给原场加权。** 实测仍取全迹，\(A\) 也不必具备那些对称性。

对任意 \(\lambda_w<\theta<1\)，令 \(P_\theta=1_{(\theta,1]}(S)\) 为证明中的投影。DB49 的同一假设给
\[
 \boxed{\quad
 \|A P_\theta\|+\|P_\theta A\|=o_*(1).
 \quad}                                                        \tag{DB56}
\]
确实，对其任一单位列 \(f=\sum_{\lambda_i>\theta} c_i\phi_i\)，以
\(v=\sum c_i(\theta/\lambda_i)^{k+1}\phi_i\) 作试列。则 \(\|v\|\le1\)，逐点 \(|S v|\le\sqrt Z\,w\)，所以
\[
 \theta^{k+1}|f|=|S^{k+1}v|\le\sqrt Z\,S^k w.
\]
又有 \(|\Pi S^k w|\le D\) 及
\[
 \|(1-\Pi)S^k w\|^2
 \le (b_{2k}-b_{2k+1})/(1-\lambda_{r+1}(S)).
\]
故 \(\theta^{k+1}\|A P_\theta\|\le
\sqrt Z(\|A D\|+\|(1-\Pi)S^k w\|)\)，伴随同理。**先固定 \(k\) 取星上极限，后增 \(k\)**，由 DB55 与 \(\theta>\lambda_w\) 得 DB56。同一证明还给 \(\sup_{f\in{\rm ran} P_\theta,\|f\|=1}\|A|f|\|\to0\)。特别，若下一根为奇列且其极限严格高于 DB55 的常数，DB50 可以去掉反号限制，整个绝对权都趋零。即使对称群随细化扩大，本证明也没有群阶常数。

将 DB44 的证明中 \(\Pi\) 改为 \(P_\theta\)，其秩至多 \(Z/\theta^2\)。因而
\[
 \|A\|_{2j}^{2j}\le\sum_{\lambda_i\le\theta}\lambda_i^{2j}+o_*(1),
 \qquad
 \limsup_*\|A\|\le\lambda_w .                                   \tag{DB57}
\]
第二式先取星限，再增 \(j\)，末后降 \(\theta\)。在 DB36–38、43 中可把 \(\lambda_*\) 换成 \(\lambda_w\)。确切地，先在 DB36 取 \(1-P_\theta\) 的两列，乘 \(\theta\) 作上端。DB37 后式中大于 \(\theta\) 的部分只付 \(m\)，其余部分付 \((1+t)\theta\) 倍，末后送 \(\theta\downarrow\lambda_w\)。DB49 的分块改为 \(P_\theta S\) 与其正交补，首块按本身所有根计费，余块上端 \(\max(1,t)\theta\)。故 \(\limsup_*\|L\|\le\max(1,t\lambda_w)\)。DB47 更可写成
\[
 \limsup_*\left[g_s(\widehat p_j)-
        \frac{\sum_{\lambda_i\le\theta}\lambda_i^{2j}}
             {\operatorname{Tr}S^{2j}}\right]\le0 .
                                                                  \tag{DB58}
\]
这也从上面一次插入与 \(S^{2j-1}\) 的配对得到。若 \(\lambda_w=0\)，则任一固定 \(j\) 都有 \(g_s(\widehat p_j)\to0\)，因余和至多 \(\theta^{2j-1}\operatorname{Tr}S\)。

### 10.5　用普通核本身作一张墙的筛选

还有一项只用单墙比值的筛选。固定 \(k\) 和 \(b>0\)，按单墙可读的比值
\[
 h_k=S^k w,\qquad
 \chi=\chi_{k,b}=1_{\{h_k(X)\le b w(X)\}},\qquad H=1-\chi
                                                                  \tag{DB59}
\]
作筛选。仍按星限、增 \(k\)、降 \(b\) 的次序。对任一 \(0\le A\le S\) 逐点，有
\[
 \boxed{\quad
 \langle D,A D\rangle\to0
 \quad\Longleftrightarrow\quad
 \limsup_{k\to\infty}\limsup_*\|H A\|_{\rm HS}=0
                 \quad\text{对每个固定 }b>0 .
 \quad}                                                        \tag{DB60}
\]
右端可用 \(A H\) 替换，也可两者同用。特别 \(A=T_d\) 时可把右端换成
\[
 \limsup_{k\to\infty}\limsup_* P\big(E_d,\ h_k(X)>b w(X)\big)=0
                 \qquad(d,b>0\text{ 固定}).                    \tag{DB61}
\]
先作各投影的原 \(P\) 计算，筛选后只数事件。

证明第一向。由 DB56 证明中 \(h_k\) 的两部分及 DB35，
\(\lim_{k\to\infty}\limsup_*(\|A h_k\|+\|A^*h_k\|)=0\)。
任一非负单位列 \(f\)，把 \(H f\) 在 \(f\le n w\) 与其余处分开。前一份至多 \(n h_k/b\)，后一份用
\(\|1_{\{f>nw\}} S\|_{\rm HS}^2=Z\int_{\{f>nw\}} w^2\le Z/n^2\)。故
\[
 \|H A\|\le(n/b)\|A^*h_k\|+\sqrt Z/n,\qquad
 \|H A\|_{\rm HS}^2\le\langle H A,S\rangle_{\rm HS}
                  \le\|H A\|\operatorname{Tr}S .
\]
先固定 \(b,n,k\)，依次取星限、增 \(k\)、增 \(n\)。中间配对在 \(A=T_d\) 时就是 DB61 概率乘 \(Z\)。反向，只须
\(\|H A\|_{\rm HS}\to0\)。逐点 \(w\ge\lambda_r D/\sqrt Z\)，故按每个固定 \(k\)
\[
 \|\chi D\|\le\|D-S^kD\|+\sqrt Z\, b/\lambda_r,\qquad
 \langle D,A D\rangle\le\sqrt r\|\chi D\|+r\|H A\|_{\rm HS}.
\]
取上述限序再降 \(b\)，得 DB60。DB61 反推用平方范数至多中间配对。此法只需一个完整实墙及原框表，没有用 \(\xi_i\) 或其个数作筛选。

**筛选的精度。** 对任意固定 \(j\)，令 \(P_X^{(j)}\) 为 DB46 在该墙的边缘，密度 \(S^{2j}(X,X)/\operatorname{Tr}S^{2j}\)。在 [EA4–6](../physical-arms204/README.md) 的标记提取中，有
\[
 \lim_{b\downarrow0}\limsup_{k\to\infty}\limsup_*
  \left|P_X^{(j)}(H)-p_{\rm vis}(4j)\right|=0                  \tag{DB62}
\]
（这里回到长二）。确实，\(P_X^{(j)}\le Z w^2\)。记 \(V_\epsilon\) 为一张墙非零标记，尺度按 EA4。由 BU7，固定 \(\epsilon\) 下
\(\|(1-V_\epsilon)\Pi\|\le\sqrt{r\epsilon}+o_*(1)\)，因为每个 \(\xi_i\) 在落选处的二次质量至多 \(\epsilon\)。于是
\[
 P_X^{(j)}(H\setminus V_\epsilon)
 \le Z b^{-2}\big[\sqrt{r\epsilon}+\|(1-\Pi)h_k\|+o_*(1)\big]^2.
\]
先固定 \(b\)，增 \(k\) 后令 \(\epsilon\downarrow0\)，给 DB62 的上端。另一向固定 \(\epsilon\)，在 \(V_\epsilon\) 上用
\(w^2\le (Z_1/Z)\sum_i\xi_i^2/\epsilon\)，由 \(S_4(X,X)\le S_1(X,X)\) 及 EA4。又
\(\int\chi\sum_i\xi_i^2=\|\chi D\|^2+o_*(1)\)，直接由 BU7 的迹范数。取星限、增 \(k\)、降 \(b\)，再令 \(\epsilon\downarrow0\) 给下端。两向辅助参数次序不同。

于是 DB47 首式还可提高为
\[
       \limsup_* g_s(\widehat p_j)\le1-p_{\rm vis}(4j).          \tag{DB63}
\]
确实 \(P^{(j)}(E_d,H)\) 由 \(\|H T_d\|_{\rm HS}\|S^{2j-1}\|_{\rm HS}/Z_{4j}\) 控制，剩余至多 \(P_X^{(j)}(\chi)\)。用 DB60、62，再用 DB26。也可由 EV20 在长 \(4j\) 的补弧截断直接得到，这里的低分事件仍是按周长四的分母算的。DB62 给出完全从同一张普通核回收这一常数的办法。

### 10.6　只根据低分插入假设所能得到的最佳常数

对可数个固定的整数幂作共同的进一步提取，保留同一标记及普通迹，记 \(Z_{4j}^*=\lim_* Z_{4j}\)，令
\[
 a_j= Z_{4j}^*(1-p_{\rm vis}(4j)),\qquad
 \lambda_0=\lim_{j\to\infty}a_j^{1/(2j)} .
\]
DB62 给出 \(a_j\) 的普通核求法。在下列式子里，“依次取限”指固定 \(j,b,k\) 取星限，再增 \(k\)，最后降 \(b\)。若有上下极限，结论指其差也趋零。DB62 给 \(\operatorname{Tr}(\chi S^{2j})\) 依次趋于 \(a_j\)。存在 \(\lambda_0\)，因为
\(\operatorname{Tr}(\chi S^{2j})/Z_4\) 是总质量至多一的正谱测度的 \(2j-2\) 阶矩。故 \((a_j/Z_4^*)^{1/(2j-2)}\) 在 \(j\ge2\) 单调不降。零量照常解释。

实际有
\[
 \boxed{\quad
 \lambda_0\le\lambda_w,\qquad
 \lim_{b\downarrow0}\limsup_{k\to\infty}\limsup_*
               \|\chi S\chi\|=\lambda_0 .
 \quad}                                                        \tag{DB64}
\]
第一向，固定 \(\theta>\lambda_w\)，DB56 中 \(|f|\) 的控制可另取任一固定幂 \(l\)，得
\[
 \theta^{l+1}\|\chi P_\theta\|
 \le\sqrt{Z_4}\big[\|\chi D\|+\|(1-\Pi)S^l w\|\big].
\]
先对 \(\chi\) 依次取限，后增 \(l\)，故 \(\|\chi P_\theta\|\) 依次趋零。秩有固定上端，余项给 \(a_j\le Z_4^*\theta^{2j-2}\)。令 \(j\to\infty\) 再降 \(\theta\)。

对第二式，DB62 的证明还给 \(H\) 与 EA4 的非零标记的错分概率可任意小。具体地，对固定小 \(b\) 先用 \(\epsilon\downarrow0\) 控制 \(H\setminus V_\epsilon\)，再用 \(P_X(V_\epsilon)-P_X(H)\) 控制另一向。EA6 保证两张整墙的这个标记相同至小误差，故
\(\|H S\chi\|_{\rm HS}^2=Z_4 P(H(X),\chi(Y))\) 依次趋零。于是 \(\operatorname{Tr}(\chi S\chi)^{2j}\) 与 \(\operatorname{Tr}(\chi S^{2j})\) 之差依次趋零。按两分块展开，每个额外项至少穿越两次，付两份趋零的 HS 范数，其余均为压缩。记 \(R=\chi S\chi\)，用
\(\|R\|^{2j}\le\operatorname{Tr}R^{2j}\le Z_4\|R\|^{2j-2}\)
夹住，末后增 \(j\) 即 DB64。

任何 DB49 所说的 \(A\) 都满足
\[
 \limsup_*\|A\|_{2j}^{2j}\le a_j,\qquad
 \limsup_*\|A\|\le\lambda_0,\qquad
 \|A P_\theta\|+\|P_\theta A\|\to0\quad(\theta>\lambda_0).        \tag{DB65}
\]
首式用 DB60 的 \(A-\chi A\chi\) 依次在 HS 上趋零及 \(\chi A\chi\le\chi S\chi\) 逐点。末式因
\(\|\chi P_\theta\|^2\le\theta^{-2j}\operatorname{Tr}(\chi S^{2j})\)，先依次取限再增 \(j\)。故 DB55–58 中所有适用的上端还可从 \(\lambda_w\) 换成 \(\lambda_0\)，DB43 的下端提高为 \(-\log\lambda_0\)。这里的最优只在正核类 \(0\le A\le S,\ \langle D,A D\rangle\to0\) 中说，因为实候选 \(R=\chi S\chi\) 本身就有 \(\langle D,R D\rangle\le\|\chi D\|^2\) 依次趋零且范数依次达到 DB64。没有声称它来自 Wilson 的那一项低分事件。依次取限的表述也不要求任何已知的格距收敛率。

### 10.7　只给一张整墙重权的等价检验

DB46 需要用一对墙的比。若已由 DB32 得到普通核，实际重权还可以只依赖一张墙，给它后仍按真 \(P_4\) 条件取场。记
\[
 \boxed{\quad
    r_k(X)=\frac{(S^k w)(X)}{w(X)},\qquad
    dP_{[k]}=\frac{r_k(X)^2}{b_{2k}}\,dP,\qquad k=0,1,2,\ldots
 \quad}                                                        \tag{DB66}
\]
\(b_{2k}\) 沿用 DB55，\(b_0=1\)。方框版按 DB46 一样投影后作八元对称平均，小框版直接投影，取相应框密度记成 \(p_{[k]}\)。由 \(w\ge|\phi_1|/\sqrt{Z_4}\)，\(1/Z_4\le b_{2k}\le1\)。单步行二范给 \(0\le r_k\le\sqrt{Z_4}\)，\(k=0\) 也成立。将普通核乘任意正常数，DB66 的分子分母同倍变动，实际重权不变。仍按归首核作证明。投影后 DB26 的 \(B_0\) 可统一取 \(Z_4\)。对固定 \(s\ge2\)，
\[
 \boxed{\quad
 Q_{\rm 开}(E_d)\to0\ (\forall d>0)\quad\Longleftrightarrow\quad
 \liminf_{k\to\infty}\limsup_* g_s(p_{[k]})=0 .
 \quad}                                                        \tag{DB67}
\]
并且成立时，每个固定 \(k\) 都有
\[
 \limsup_* b_{2k}g_s(p_{[k]})
 \ \le\ \min\left\{
 (1-p_{\rm vis}(4))\lambda_0^{2k},\
 \limsup_* b_{2k}-\lim_{l\to\infty}\limsup_* b_{2l}
                 \right\}.                                    \tag{DB68}
\]
第二项按所有 \(b_j\) 已共同收敛的进一步提取读，\(\lambda_0^0=1\)。

证明反向。每个固定 \(b,d,v>0\)，按 DB26 下端
\[
 P(E_d,r_k>b)\le b^{-2} b_{2k}
      \big[Z_4^2 e^{-v}+e^{(d+v)/s}g_s(p_{[k]})^{1/q}\big].
\]
因此沿使右端小的 \(k\) 先取星上极限再增 \(k\)，最后增 \(v\)。DB60 的反向只需这样一列 \(k\)，因为固定 \(k\) 时 \(\|D-S^kD\|\to0\)，\(\langle D,T_dD\rangle\) 又与 \(k\) 无关。故 DB34 成立。

证明正向和 DB68。另用独立参数 \(l,b\) 作 DB59 的筛选 \(\chi_{l,b}\)，依次取限。给定固定 \(k,d\)，在 \(H\) 上 \(r_k^2\) 有统一上端，DB61 给 \(E_P[r_k^2 1_{E_d}H]\) 依次趋零。余项至多 \(\|\chi S^k w\|^2\)。由 DB64 的跨块 HS 估计，固定 \(k\) 时
\(\chi S^k w=(\chi S\chi)^k\chi w+o(1)\) 依次成立，其二范平方上端为 \(\lambda_0^{2k}(1-p_{\rm vis}(4))\)。也可去掉 \(\Pi S^k w\)，该部分乘 \(\chi\) 后受 \(\|\chi D\|\) 控制。剩余二范平方至多 \(b_{2k}-\|\Pi S^k w\|^2\)，而首簇项的星限恰为 \(\lim_{l\to\infty}\lim_* b_{2l}\)。再按 DB26 放宽 \(d\)。这给 DB68。特别，可全用一根初值 \(w\) 的普通矩和单墙重权。方框上用 DB28、31 的一处底边分割，小框上用 DB1 即可。

## 11　为什么不能连另一臂也丢掉

这是一个仅针对 DB2–3 化简的严格正表。两轴完全对称，普通整墙传递均秩一，单个方块的开积分给其它边后，两处私口也可分。真正四块返回后，同一条边的两口却有 \(5/9\) 的质量逃向无穷。

取 \(k\to\infty,\ n=k^2,\ \epsilon=k^{-4}\)，此节 \(k\) 不指角线。每条边 \(e\) 有靠两个端点 \(i,j\) 的两处私口。靠 \(i\) 的私口有 \([n]\) 的一个均匀 \(k\) 元子集 \(s_{e,i}\)，还带两个各在 \([n]\) 上均匀的字母，分别指定给角 \(i,j\)。靠 \(j\) 的私口也如此。乘积底下所有坐标独立。记 \(Z_{e,i}\) 为两处私口中分别指定给 \(i\) 的两个字母组成的有序对。中间和角线无字母。记
\[
 h_s(x)=1_{\{x\in s\}}+\epsilon,\qquad
 C(s,(x,y))=h_s(x)h_s(y),\qquad
 Q=\prod_{i=(e,f)}
           C(s_{e,i},Z_{f,i})\,C(s_{f,i},Z_{e,i}).             \tag{DB51}
\]
乘遍四个角，交换一对中的字母不改因子。显然八元作用保持 \(Q\) 不变。其余三边固定时，\(s_{e,i}\) 只来自一口，\(Z_{e,i}\) 的两个字母在 \(C\) 中是乘积，故单块开积分在这两口为秩一。

将上下两臂按 DB2 对齐，积分掉水平边。水平边的两个 \(s\) 和两对 \(Z\) 各自独立，每个角单独贡献一份积分，故结果为左墙因子乘右墙相同因子。沿另一轴同理。归首后两轴整墙传递都是秩一正半定，所有正整数次的迹等于一。此时 DB3 用 \(u_\Delta\) 完全重得 \(p\)。但删掉 DB3 中对面臂的积分只留 \(Q\) 会得到错误结果。

四块回程显式分为互相独立的角因子。每个有向关联在四块上给出
\[
 C(s,Z)C(s',Z)C(s,Z')C(s',Z'),                               \tag{DB52}
\]
\(s,Z\) 可见，\(s',Z'\) 隐去。对选定底边的一个角，邻边公共资料固定 \(s\)，底边两口分别提供 \(Z=(x,y)\)。反向关联中的可见 \(Z\) 已给，所余子集只在一个私口，故对两口的条件相关倍率无贡献。两个端点的因子相互独立。

固定 \(s\)，在原均匀子集底对 \(s'\) 平均。\(I=|s\cap s'|\)，
\[
 \begin{split}
 A&=\sum_x h_s(x)h_{s'}(x)=I+2k\epsilon+n\epsilon^2,\\
 B&=\sum_x h_s(x)^2h_{s'}(x)^2
     =(1+2\epsilon)^2 I+2k\epsilon^2(1+2\epsilon)+n\epsilon^4,\\
 P(x=y\mid s)&=\frac{E[A^2 B]}{E[A^4]}\ \longrightarrow\ \frac5{15}=\frac13 .
 \end{split}                                                     \tag{DB53}
\]
确实 \(Z'\) 积分给 \(A^2\)，另一个 \(Z\) 在对角线上给 \(B\)，无约束给 \(A^2\)。在 \(j=1,\ldots,4\) 阶，下降阶乘矩 \(E(I)_j=(k)_j^2/(n)_j\to1\)，故 \(EI^3\to5,\ EI^4\to15\)。\(x\) 出 \(s\) 的概率至多 \((k\epsilon+n\epsilon^2)EA^3/EA^4\to0\)，\(y\) 同样。由 \(s\) 内置换对称，对角线内每个单元相对两边缘积的倍率为 \((1/3+o(1))k\)，两字母不同且都在 \(s\) 时倍率趋 \(2/3\)。两端各一对，故对每个固定 \(d>0\)
\[
 P(J>d)\ \longrightarrow\ 1-(1-1/3)^2=5/9 .                 \tag{DB54}
\]
这里 \(U_x,U_t\) 都为零，给另一对边后两个端各自可分。本例不满足 PA1 的开段下端，也未实现相容逐步原格、局域 Wilson 面、点规、压力或消失合取。它仅堵住因单块秩一或整墙热谱简单而删掉另一臂的推法。四维逐格可换轴但不具原 Wilson 作用的另一个对照见 [EB5 及后文](../physical-isobox214/README.md)。

## 12　复算、物理边界和剩余问题

在本目录离线运行

~~~sh
python3 -IB check.py
python3 -IB check.py --lean
~~~

[check.py](check.py) 用固定种子和正表逐项核算。896 组变分界、两组 \(8\times4\) 及一组 \(8\times8\) 周期 Ising 条带检查四块与两臂的下标、全墙对角、按截面报告和时间反射奇偶的费用。另有 10 组符号表检验 DB17，9,216 个角配置用整数权重重算 DB53，交集阶乘矩用有理数。八项共用的变分式和迭代用 65,536 个状态，40 组非对称插入检查剪裁、端核重权、路径熵、偶次迹和复相位。另有 60 组单墙筛选和重权及一个三维奇偶对照。该对照中反射奇根为 0.8，单墙筛选后的余部范数为 0.3。浮点误差容许量见脚本。这些仅为有限核查。

[Audit.lean](Audit.lean) 用现有项目缓存的 Lean 4.32.0 独立运行，警告作错，106 条有限和或标量引理逐名查证，许可公理限标准三项。覆盖权重抵消、投影二次矩、Gram 余量、Hölder 权重、Schur 上端、共同报告、熵目标的系数、截幅、偶次迹移项、反号质量、单墙筛选及重权。未形式化 Haar 拼接、一般紧算子谱论或物理极限。没有改动公共底座。

* 紧致阿贝尔的全圈也有正核拼接，仍须保留平坦连接、绕数与电磁通量。不能由 DB2 的角处理或正核压缩给这些方向造隙。三色自由 Maxwell 去常数后，格距 \(a_{\rm lat}\) 的首个纵向非零动量模给 \(E=2a_{\rm lat}^{-1}\operatorname{arsinh}\sin(\pi a_{\rm lat}/x)\)。立方 \(x=Y\) 时 \(YE\to2\pi\)，固定 \(Y\) 先长 \(x\) 则 \(YE\to0\)。固定横形的 \(\lambda_*<1\) 与此相容。
* 固定形状有限热迹也容许共形窗口。Banks–Zaks 或热边界的 \(\mathcal N=4\) 要另查物质、费米边界、平坦方向及两轴互换，不能只按热秩排除。固定物理临界厚度 \(Z_c=1/T_c\) 在增层后 \(Z_c/u_m\to0\)，不属于 WC4 固定正宽菜单。
* 裸格上 \(O(1/\beta)\) 的质量平方换物理单位还要乘 \(a_{\rm lat}^{-2}\)。DB16、31 的迭代步、范数指数、报告箱数及 PA46 的热噪时间均不代表物理传播时间。DB37、47 的核幂限序也不能沿格距同步放大。

**尚缺实际反向。** 本轮的严格上端约束的是在 PA1 合取下能由条件积试表解释的质量。要推翻这支，仍需给出原 Wilson 对 DB1、DB29、DB43、DB47 或 DB50 之一的相反严格估计。没有在给定任意原边后使用反射正性，没有把框外与私口全删后的单块分数当成真分数。即便这支被排除，普通 S1、其它压力或非消失分支以及从原盒到指定相物理隙的缺口仍在。无新生产链。

