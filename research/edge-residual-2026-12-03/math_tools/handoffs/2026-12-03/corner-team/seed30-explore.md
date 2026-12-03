# 第 30 轮　两个正时距及任意有限时间表扣净整条 x 线后的双面响应

固定四维普通各向同性纯 SU(2) Wilson 和有限 \(\beta\ge2\)。在普通偶空间盒先取时间真空，随后三个空间周期发散，取任一所得局域聚点。记 B 为原点 yz 面半迹，\(B'=\tau_z^2 B\)，
\[
 F(v)=v\quad\text{或}\quad v+T_{12}(v)/44,\qquad
 U=\tau_x,\quad V=\tau_y .
\]
P 为正规化时间转移。以下旧表 \(\mathcal L\) 是同一个 \(F(B)\) 逐相中心化后沿 x 的全部平移闭线性包。原始未中心化旧表在 x 奇空间给出同一投影。单面位置及方向全部开放的旧表记为 \(\mathcal A\)，两者分别计费。

## 1　单张有限表的严格净收益

令 \(S b=\sum_x b_x U^xF^\circ\)，\(F^\circ=F(B)-E[F(B)\mid\mathcal I]\)，\(\mathcal I\) 为平移不变域。取任意 \(h\ge1\)，任意非空有限 \(I\subset\{1,2,\ldots\}\)，\(T=\max I\)。记
\[
 Wp=\sum_{j\in I}p_jP^j(U^h-U^{-h})F(B),\quad
 \ell(p)=\tfrac12\sum_{j\in I}p_j(e_{h+j}-e_{-h-j}),\quad
 Lp=S\ell(p),\quad Q=1-\Pi_{\mathcal L}.
\]
其中 \(e_x\) 为位置单位列。用[第 28 轮证明 (3)、(6)](seed28-proof.md)的 \(A_0,N,\gamma,\rho\)，置
\[
 \lambda=\frac{\gamma^4(1-\rho^4)\rho^{4T}}{2A_0^6},\quad
 \Lambda=\sqrt{1/\gamma+2/\lambda},\qquad
 R=\left\lceil\frac{8N}{\sqrt{\gamma\lambda}}\right\rceil .
\]
定义 \(C(r)=E[F(B)\,U^r F(B)]\)。只需下面有限张等时差相关，
\[
 b_x(p)=\mathbf1_{|x|\le h+T+R}\,\frac{\beta^2}{2}
 \sum_{j\in I}p_j\{C(x-h-j)-C(x+h+j)\}.                         \tag{1}
\]
原始表也可直接使用该区间全部 x 位置，每列内部系数的存在性由 (1) 保证。

选用[第 28 轮探索 §3–4](seed28-explore.md)的 \(Y=G(B)B'\) 和接触下端 \(\delta=3^{-B_*}/16\)，\(B_*\ge\beta\) 为整数。也可用下文 §3 同时去掉两个常数分量的版本，将 \(\delta\) 减半。两版均按实际所选多项式计算 \(M_F,M_Y,C_Y\)。置
\[
 n=\left\lceil\sqrt{\frac{80M_F M_Y N\Lambda}{\delta\sqrt\lambda}}\right\rceil,\qquad
 Q_n(z)=\frac{1-T_n(1-2z)}{2n^2 z},\qquad D_n(z)=(1-z)Q_n(z),
\]
在零点作多项式延拓。定义时零双面表
\[
 Zp=-D_n(V)\sum_x b_x(p)U^xY,\qquad \mathcal E=\operatorname{ran}(QZ).
\]
则对同一张表的全部实、复 p 有
\[
 \boxed{\begin{aligned}
 \Re\langle QZp,QWp\rangle&\ge\frac{\delta\beta^2}{8\sqrt2}\|Wp\|^2,\\
 \|QZp\|&\le\frac{N C_Y |Q_n|_1}{\sqrt{2\lambda}}\,\beta\|Wp\|,\\
 W^*\Pi_{\mathcal E}W&\succeq
 \left(\frac{\delta\beta\sqrt\lambda}{8N C_Y |Q_n|_1}\right)^2 W^*W.
 \end{aligned}}                                                     \tag{2}
\]
这里 \(|\cdot|_1\) 为幂系数绝对和。最后一式给旧表之外的净增加，以未扣旧的原目标平方为分母。由于 \(W^*W\succeq\lambda I/\beta^2\)，取 \(I=\{j,k\},\ 1\le j<k\) 时，任何慢 Ritz 方向及两个方向的任意相消都被这两列捕获。计算联合收益时，\(\mathcal L\) 与 \(\mathcal E\) 的投影平方可以相加。两列之间仍须保留交叉。对原始全位置表同样成立，因为投影范围更大。

## 2　为什么没有时零源也能读到接触项

**旧线投影留下可读的系数。** 由[第 27 轮探索 (2)、(4)](seed27-explore.md)，
\[
 D=\beta^2 S^*S,\qquad \gamma I\preceq D\preceq NI .
\]
这保证旧投影写成 \(\Pi_{\mathcal L}Wp=Sc\) 且 c 唯一。旧表用原始 F 时，x 反射的奇、偶部分正交，奇部生成元是面差，常数均消掉。中心化表的奇部正好相同。以下 \(X=\beta\|Wp\|\)，则
\[
 \|c\|_2\le X/\sqrt\gamma,\quad
 \|\ell(p)\|_2=|p|_2/\sqrt2\le X/\sqrt{2\lambda},\quad
 \Re\langle D\ell(p),c\rangle
 =\beta^2\Re\langle Lp,Wp\rangle\ge X^2/(2\sqrt2).                 \tag{3}
\]
末步是[斜反射扇形配对 (1)](../radial-contrast/SECTOR.md)，用的是未扣旧的源。这一步防止两列相消把整个旧投影同时消掉。直接拿 \(\ell\) 代替 \(D\ell\) 会改变内积，(3) 没有给出那种改换的符号。

**有限化。** 换轴后 \(D_{x0}=\beta^2\langle F^\circ,P^{|x|} F^\circ\rangle\)。基本面和十二次面在 t、x 交换下保持。逐相中心化只在协方差中减去同一个不变分量平方。由[第 29 轮证明 §3 的单点估计](seed29-proof.md)，
\[
 0\le D_{x0}\le N/|x|^2\quad(x\ne0).
\]
也可从三动量逆权和锥直接积分，右端可取 \(3\sqrt2 N/(8|x|^2)\)。在 \(|x|>h+T+R\) 区间，\(D\ell\) 只用 \(|r|>R\) 的卷积核。其一范数至多 \(2N/R\)。式 (1) 正是把 \(D\ell\) 截到余下区间，逐相常数逐对精确抵消。因此
\[
 \|b\|_2\le NX/\sqrt{2\lambda},\qquad
 \Re\langle b,c\rangle
 \ge X^2/(2\sqrt2)-\frac{2N X^2}{R\sqrt{2\lambda\gamma}}
 \ge X^2/(4\sqrt2).                                               \tag{4}
\]
若支付全部 x 平移，直接用 \(b=D\ell\) 即可省去截断。

**读取扣旧余项。** 写 \(QWp=\sum_{j=0}^T P^j S a_j\)。因为所有 j 严格为正，
\[
 a_0=-c,\quad a_j=p_j(e_h-e_{-h})\quad (j\in I),\qquad
 \|a\|^2=\|c\|_2^2+2|p|_2^2\le\Lambda^2 X^2 ,
\]
空位补零。[第 28 轮探索 (6)–(8)](seed28-explore.md)在面内 y 方向给
\[
 \left|\langle Zp,QWp\rangle-\mathcal N(Y,F)\langle b,c\rangle\right|
 \le\frac{10 M_F M_Y}{n^2}\|b\|_2\|a\|,\qquad
 \|Zp\|\le C_Y |Q_n|_1\|b\|_2 .                                   \tag{5}
\]
真实同层相遇仅在 \(j=0\) 且同 x，即旧投影所带的那一项。两个负号相消。其余 y 转移谱由 \(D_n(0)=1,\ D_n(1)=0,\ |D_n(s)|\le n^{-2}(s^{-1}-s)\) 控制。把 (4) 和 \(\mathcal N(Y,F)\ge\delta\) 代入，误差至多 \(\delta X^2/(8\sqrt2)\)。再扣旧不改配对且只会减少成本，故 (2) 成立。对某个 p 的最小平方保证已经可以用这一列组合实现，无需把不同 p 的成绩相加。

## 3　可选的纯双面多项式

前稿的 G 可能含有常数。这里给一个同时没有零次绕行及平凡角色的选择。分别记 \(\omega,\nu\) 为半迹变量的反正弦律和 Haar 律，即 \(v=\cos\theta,\ 0\le\theta\le\pi\) 下的 \(d\theta/\pi,\ 2\sin^2\theta\,d\theta/\pi\)。令 \(G_0\) 为原稿的 G，\(\delta_0=3^{-B_*}/16\)，取 \(U_0\ge |G_0|_1\)，例如原稿 §3 的 \(3^{B_*}A\)。写 \(m=1,12\)，相应 \(D_F^0=1,1+3^{12}/44\)。这里 \(D_F^0\) 是乘子估计常数。

取正偶数 q。偶数角色 \(\chi_q(\cos\theta)=1+2\sum_{i=1}^{q/2}\cos(2i\theta)\) 在反正弦律下均值一，在 Haar 下均值零。取
\[
 G_1=G_0-\int G_0\,d\nu,\qquad G=G_1-\left(\int G_1\,d\omega\right)\chi_q .
\]
两种均值都严格为零。B' 自身也有这两个零均值。用 SU(2) 半迹乘法公式把两面基点接起来，只需各自非零次绕行的闭路。

**可停的选阶式。** 置 \(b_*=B_*,\ A_i'=(i+1)[(5b_*/2)^i/(i+1)!]^4\)。选最小正偶 q，使某个整数 \(k\ge6b_*\)、\(u=q-k-m\ge 5b_*/2\) 满足
\[
 3^{2b_*}\{2+D_F^0(1+(q+k)/2)^m\} A_u'
 +2\cdot3^{b_*}(2+D_F^0)(q+k+1)^{m+1}\frac{b_*^k}{k!}
 \le\frac{\delta_0}{4U_0}.                                      \tag{6}
\]
例如令 \(k=q/2\) 递增，两项均由阶乘控制而趋零。下证左侧上控 \(|\mathcal N(\chi_q B',F)|\)。将[原稿 (3)、(4)](seed28-explore.md)中的 \(e^{\beta v}\chi_q\) 展成 \(\sum_{i\ge0}\beta^i v^i\chi_q/i!\)。每个 \(v^i\chi_q\) 是非负角色组合，总系数至多一，指标在 \([\max(0,q-i),q+i]\)，由 \(2v\chi_j=\chi_{j+1}+\chi_{j-1}\) 及 \(\chi_{-1}=0\) 得到。删面归一比至多 \(3^{b_*}\)。

* 当 \(i<k\)，指标 j 满足 \(j-m>u\)。角色行只读 \(j,j\pm m\) 及可能的 \(j\pm1\)。删面矩 \(|E_-[B'\chi_l(B)]|\le A_l'\)，且 \(A_l'\) 在 \(l\ge u\) 递减。行系数绝对和至多 \(2+D_F^0(1+(q+k)/2)^m\)。对 i 的指数和至多 \(3^{b_*}\)，得到第一项。
* 当 \(i\ge k\)，直接界 \(|E_-[B'(F(B)-f_j)\chi_j(B)]|\le(2+D_F^0)(q+i+1)^{m+1}\)，用了 \(|f_j|\le D_F^0(1+j/2)^m\) 及 \(|\chi_j|\le j+1\)。乘 \(b_*^i/i!\) 后相邻比至多 \(3b_* /(i+1)\le1/2\)，由 \(m+1\le q+i+1\) 即知。于是有第二项，也保证角色级数可逐项计算。

常数乘 B' 与 F 的接触为零，因为电边不同。又 \(|\int G_1\,d\omega|\le2U_0\)，故新 \(\mathcal N(Y,F)\ge\delta_0/2\)。在 \(2\le\beta\le3,\ b_*=3\)，基本面取 \((q,k)=(224,147)\)，十二次面取 \((284,182)\)。两版仍分别只需 241、289 次以内。

计算费用时可以用 \(r=\max(\deg G_0,q)\)，\(\bar U=2U_0(1+3^q)\) 代替 G 的次数与系数一范数。对任意次数上界 r 和系数一范数上界 u 置
\[
 M(r,u)=3^{4b_*}u\prod_{i=0}^{\lceil r/2\rceil-1}
         [1+2(2i+5b_*)^2+3(2i+5b_*)].
\]
于是可取 \(M_F=M(m,D_F^0),\ M_Y=M(r,\bar U)M(1,1),\ C_Y^2=2\bar U^2+10 M_Y^2\)。当 n 极大，费用可用 \(|Q_n|_1=(T_n(3)-1)/(2n^2)\le6^n\)。此等式由 \(T_n(1-2z)\) 的根全正、系数交替得出。所有支架和常数均有限，保证值可以极小。

## 4　严格分离、反查和适用范围

即使在 \(\mathcal A\) 下也能单独给新表的距离付费。取 b 平方质量较大的一个 x 奇偶类，在这些 x 的 \(y=0\) 处各选两张面的起点 z 边。没有一张作用面会同时读两根选边。给定其余全部原链接，选边条件独立，各自相对 Haar 的密度至少为 \(e^{-12\beta}\)。正 y 平移后的两张面都漏掉所有选边，未平移项在 \(D_n\) 中的系数为一。和[第 29 轮探索 (3)](seed29-explore.md)一样，把两个因子分别减去条件均值再相乘，得到正交于所有单面函数的分量。用 \(\operatorname{Var}_\nu(v)=1/4\) 得
\[
 \|(1-\Pi_{\mathcal A})Zp\|^2
 \ge \tfrac18 e^{-24\beta}\operatorname{Var}_\nu(G)\|b(p)\|_2^2,\qquad
 \|b(p)\|_2\ge \sqrt\gamma\, X/(4\sqrt2).                           \tag{7}
\]
第二式由 (4) 和 (3) 得出。接触严格为正排除了 G 为常数。这里旧线与全部单面表的奇部有包含关系，故给 \(QZp\) 再扣 \(\mathcal A\) 也有相同距离。

**边界。** (2) 的净配对只扣 \(\mathcal L\)。(7) 不能将其提升到扣净 \(\mathcal A\) 的配对。取三维正交基，旧线为第一轴，全部旧表为前两轴，目标 \(e_1+e_2\)，新词 \(e_2+e_3\)。扣线后配对为一，离前两轴的距离为一，扣前两轴后配对却为零。真实问题中，扩大旧表会在 (5) 中引入别的 y 位置和面方向，尚未控制它们的配对。此处的固定阶双面词随 y 展开，和[双面高阶障碍](../sparse-time/NET.md)的升阶极限相容。

若 I 含零且允许只取零层，\(QWp=0\)，严格净下端立即失败。若每个时距都可自行改选 x 模板，(3) 中的同一扇形配对也不能直接使用。本稿没有表长一致的正份额、未计算有限盒起效阈值，也没有把空间捕获计作时间损失或物理质量下端。有限支架仅指扣旧前的输入，旧投影本身仍按整线闭包定义。

**复算。** 从项目根运行标准库脚本，无文件写入。

    python3 -B math_tools/handoffs/2026-12-03/corner-team/seed30-explore.py

核对两种常数消去、角色尾预算、支架与卷积截断、配对误差、含交叉的净投影及分离的反例。算例核算有限代数，原作用下端依赖文中链接的原格证明。外部来源由本轮资料侧统一登记。
