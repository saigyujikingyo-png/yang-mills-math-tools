# 第 200 轮附记　Chat 侧 Wilson 稿的复核与可优化测试

2026-12-21。研究笔记，不修改所引分支。本页的 \(m\) 是端臂格步数，与主稿中的物理层标不同。

## 1　固定所读版本

|稿与固定树|本地复算|本页使用的内容|
|---|---:|---|
|[WS434–451](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/bcc729afc3c23ebc184f9b04110e8bc927e5405d/research/wilson-schur-2026-12-21)|1 项|逐边确定乘子、固定程 Schur 校正的限序|
|[WS452–469](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/52e4ef479be4807e06b5f21ddcdd66ec321d09bb/research/wilson-filling-2026-12-21)|2 项|附录 HF1 的有限格有序边对与预解项|
|[WS470–490](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/0c664f0ca296d01a14b5ba4f5b6dfcbe19002c1b/research/wilson-ward-2026-12-21)|6 项|带根的局部作用输入 (474) 和同源好根估计 (479)|
|[WS491–507](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/85c92a6ba8e3828fe0a41599f13fb9525e3118c0/research/wilson-vertex-2026-12-21)|6 项|有序构型 Hessian 真实时间位移及 (507) 的证明|

按入口与相对链接取 41 份文件，核对 Git blob 指纹。15 个 Python 程序在隔离解释器下分别通过。程序核对其中的有限计算。下面的新推论条件使用所列解析步骤，未将限序或动力学前提算作程序验证。特别地，(474) 需要带根的控制，用无权真场的高概率替代可能漏掉大响应。

## 2　从有限格原式抽出可测的三对角型

沿 [WS491](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/85c92a6ba8e3828fe0a41599f13fb9525e3118c0/research/wilson-vertex-2026-12-21/Wilson_Vertex_20261221.md) 的后验。长 \(3m\)，固定两端空间片，\(j_e\) 是边的两个端点到两墙距离的最小值。用 \(W\) 表示正向面半迹之和，\(H=\operatorname{Hess}W\)，
\[
 f=(\sigma+\delta_\rho d)^{-1} G_b,\quad h=df,\quad
 T_{ef}=\nabla_f h_e,\quad
 D_m=\|\Pi(G_b-\sigma f)\|^2>0,\quad M_m=m^2D_m/\beta .
 \tag{AW1}
\]
在 \(T_{ef}\) 下标中 \(f\) 代表输入边。源导数在 \(j>b+1\) 消失，\(\Pi\) 读两处 \(j=m\) 空间片。本节只需有限格。取实斜率列 \(d=(d_i)\)，只在 \(b+1\le i<m\) 的一段上非零。令 \(\phi_e=\sum_{i<j_e}d_i,\ I=\sum_i d_i\)。设
\[
 c_i=\frac{\beta}{D_m}E\sum_{j_e=i,\ j_f=i+1} H_{ef}(h_e,h_f),
 \qquad q_j=\frac{\sigma}{D_m}E\sum_{j_e=j}|h_e|^2,\qquad
 Q_{il}=\sum_{j>\max(i,l)}q_j .
 \tag{AW2}
\]
同一电面的两个边号相差至多一，磁面均同层。故 [HF1](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/52e4ef479be4807e06b5f21ddcdd66ec321d09bb/research/wilson-filling-2026-12-21/Schur_Hessian.md) 给
\[
 \begin{aligned}
 A&=\operatorname{diag}c-Q,\qquad S=A-\mathbf1\mathbf1^\top,\\
 d^\top S d&\ge \mathcal H_m(d)
 =\frac1{2D_m}E\sum_{e,f}|\phi_e-\phi_f|^2\|T_{ef}\|_{\rm HS}^2\ge0 .
 \end{aligned}\tag{AW3}
\]
第一项合并了两个次序，最后一项仍按有序边对。右端非局部，不能把 \(T\) 也限制为相邻层。远端之后的所有 \(q_j\) 都在 \(Q\) 中。单步测试给 \(c_i\ge 1+Q_{ii}\)。\(Q_{il}\ge0\)，故
\[
 d^\top A d\ \ge\ |d|^\top A |d|\ \ge\ \|d\|_1^2 .
 \tag{AW4}
\]
各层本身的 \(H_{ef}\) 不要求正号。式 (AW4) 排除了以相反符号在两个不交的斜率段上减免原式成本的做法。

## 3　逐层消元与放大后的余量

可取 \(k\) 个非负斜率，每个积分归一并自行放在互不相交、按时间排列的一个子段。用它们的列阵 \(B\) 计算 \(A_B=B^\top A B\)，令 \(Q_i'=(B^\top Q B)_{ii}\)，\(t_i=\sum_jq_j\phi_j^{(i)}\)，其中 \(\phi^{(i)}\) 为第 \(i\) 段自身的累积函数。令 \(a_i=(A_B)_{ii}\)。每个先段在每个后段开始后已升至一，故非对角元完全确定，
\[
 (A_B)_{il}=-t_l\quad(i<l),\qquad
 a_i=\sum_jc_j B_{ji}^2-Q'_i\ge1 .
 \tag{AW5}
\]
特别是逐格原斜率也可作列。固定总升幅一的最小成本及最优系数为
\[
 z_k=(\mathbf1^\top A_B^{-1}\mathbf1)^{-1},\qquad
 d_*'=z_k A_B^{-1}\mathbf1,\qquad d_*'>0 .
 \tag{AW6}
\]
\(A_B\) 由 (AW4) 正定。最小者可选非负，因为取绝对值再归一不会增加成本。若某分量为零，它在 \(A_Bd_*'=z_k\mathbf1\) 中的左端非正而右端为正。对前 \(i\) 段的最小成本 \(z_i\)，加下一段时只需在
\(z_i(1-s)^2-2t_{i+1}s(1-s)+a_{i+1}s^2\)
上取最小，故
\[
 z_1=a_1,\qquad
 z_{i+1}=\frac{z_i a_{i+1}-t_{i+1}^2}{z_i+a_{i+1}+2t_{i+1}},
 \qquad z_k\ge1 .
 \tag{AW7}
\]
这是对分段确定性测试的精确消元。亦可在累计变量下直接三对角消元。每一步新系数 \(s=(z_i+t_{i+1})/(z_i+a_{i+1}+2t_{i+1})\) 介于零一。\(z_i\) 严降。还可从对角读数作必要筛查，\(\sum_i1/a_i\le 1/z_k\)，因为按 \(1/a_i\) 配比会得到不超过调和合成值的总价。

**保留真实 Hessian 的版本。** 对斜率 \(d\)，差 \(\phi_e-\phi_f\) 等于一段斜率和乘同一个符号。因此 \(\mathcal H_m(d)=d^\top U d\)，其中
\[
 U_{il}=D_m^{-1}E\sum_{j_e\le\min(i,l),\,j_f>\max(i,l)}
                   \|T_{ef}\|^2_{\rm HS}.
 \tag{AW8}
\]
\(U\) 半正定且逐元非负。取 \(\widetilde A=A-U\) 仍有 (AW4)，且在斜率空间
\[
 \boxed{\quad
 \big(\mathbf1^\top A_B^{-1}\mathbf1\big)^{-1}-1
       \ge \mathcal H_m(Bd_*') .
 \quad}\tag{AW9}
\]
一般 \(U\) 的非对角元要看两端，(AW7) 不能直接用于 \(\widetilde A\)。只删去 \(U\) 中某些完整边对的贡献可作同样下界。对任意不交的边对分组，这些余量可在同一最优系数上相加。若每个局部核都另选最优系数再改用它们各自的对角响应，需重新证明这种合并。

## 4　固定批量内允许逐格选择系数

沿 (491) 的所有假设，特别 \(Q_\tau(G_b)\le K_*d_m,\ D_m\ge\delta d_m>0\)，三空间周长随格增长，(474) 的**同一带根控制**成立。\(R\to\infty,\ R^3=o(W_0)\)，记
\[
 \kappa=\begin{cases}
  7/(6\pi^2),&\log(2+\beta)=o(R),\\
  1/(12\pi^2),&\text{不加该半径条件}.
 \end{cases}
\]
这里 \(R\) 为 WS 的盒半径，不能替换为整臂长度。取有限个固定、在 \(L^1\) 中线性独立的连续实函数 \(\psi_i\)，紧支于 \((a,1)\)，\(a=\lim b/m\)。也允许固定有限个断点，各边单侧连续延伸。用真实格步积分
\[
 B_{ji}=\int_{j/m}^{(j+1)/m}\psi_i(t)\,dt,\qquad
 v_i=\int\psi_i,\qquad \mathcal N(c)=\|\textstyle\sum_i c_i\psi_i\|_{L^1}.
\]
系数未必非负，也可以是用实际期望重新选出的确定性向量。在这些假设和 WS507 证明中所用的局部配对估计下，
\[
 \boxed{\quad
 c^\top(A_B-vv^\top)c\ \ge\
  (\kappa-o(1))\frac{\log R}{\beta}\mathcal N(c)^2
 \quad\text{对所有 }c\text{ 同时}.\quad}
 \tag{AW10}
\]
余差对给定有限组一致。证明取 \(\mathcal N(c_m)=1\)，若失败则取一条有界放大费用的子列，\(c_m\to c\)。**不能**把 (507) 的极限直接代入变化的最优向量。回到 (AW3) 下端，记 \(\psi=\sum c_i\psi_i\)。在避开断点和零点的有限个闭内段上，给定紧支光滑帽 \(0\le\chi<|\psi|\) 且在支撑上有正余量。大格时各段连同稍大的缓冲都保留固定正下端与相同符号，故距离至多 \(R\) 的配对上有
\(m|\phi_e-\phi_f|\ge\chi(j_x/m)|j_e-j_f|\)。
整个缓冲还可用较小正常数替换 \(\chi\)。于是 [WS507 §7](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/85c92a6ba8e3828fe0a41599f13fb9525e3118c0/research/wilson-vertex-2026-12-21/Wilson_Vertex_20261221.md) 对 (497)–(500) 的调用只需这个**固定帽**，缓冲内所需的单轴位移矩上端由该子列的 (AW3) 给出。两臂仍按其各自朝内的时间正向表示，在 Cauchy 前合并所有段和两臂。得到下极限至少 \(\kappa(\int\chi)^2\)。内部逼近使 \(\int\chi\to1\)，矛盾。此论证也适用于有共同紧内支撑、在固定有限段上分片一致预紧且 \(L^1\) 范数为一的一族斜率。

对不交非负单位列，\(\mathcal N(c)=\|c\|_1\)，最优系数自动处在概率单纯形。故特别有
\[
 \liminf \frac{\beta}{\log R}(z_k-1)\ge\kappa,\qquad
 \liminf \frac{\beta}{\log R}
      \left(1-\sum_{i=1}^k\frac1{a_i}\right)\ge\kappa .
 \tag{AW11}
\]
后式用 \(\sum1/a_i\le1/z_k\) 和 \(\log R=o(\beta)\)。可只用每段确定性测试的一次测量。若任一段组合已使左端严格小于相应常数，就能排除同一源上列明的分支。结论没有给出实现这一点的 Wilson 上端。一般重叠列也有
\[
 \sup_{|\xi|\le1} \ell_\xi^\top(A_B-vv^\top)^{-1}\ell_\xi
        \le (\kappa^{-1}+o(1))\,\beta/\log R,\qquad
 (\ell_\xi)_i=\int\xi\psi_i .
 \tag{AW12}
\]
由 (AW10) 及 \(L^1\) 对偶，放回任意 \(c\) 即可。分段常数列只需试各段符号。

**不能直接增加分段数。** 取 \(k\) 个等分格，形式上 \(q=0,\ c_i=2k\) 于偶号、\(c_i=2k/3\) 于奇号，\(k\) 偶。每个固定连续斜率的对角费用趋于 \(4\int\psi^2/3\)，总升幅一时有固定正余量。逐格最优却有 \(z_k=1\)。这是标量条件的反查，未给这些系数配上 Wilson 源。若不控制细格重排，不得把 (AW11) 用在无界批量。整个推导也未处理 [Schur 稿](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/bcc729afc3c23ebc184f9b04110e8bc927e5405d/research/wilson-schur-2026-12-21/Wilson_Schur_20261221.md) 指明的另一源分支 (426)，未将后验的 Hessian 代价当作物理谱隙。

## 5　随后出现的 WS508–524 改变了小量目标

补读 [WS508–524 固定分支](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/c148fd90d9caeb531abfbe4e5f63d25ee82de49f/research/wilson-feedback-2026-12-21)。19 个文件核对 Git blob，七个验证入口分别通过，含程序导入的 score_profile。WS 的 \(A_i,B_{ij},C_{ij}\) 在 FB1 中恰是本页指标平移一格后的 \(c_i,Q_{ij},U_{ij}\)。FB2 还给出 (AW3) 中未取到的散度投影余量。**停止以固定紧支斜率压小原余量。** [FB4](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/c148fd90d9caeb531abfbe4e5f63d25ee82de49f/research/wilson-feedback-2026-12-21/Feedback_balance.md) 成立，取斜率绝对值后与未用段上的单位均匀斜率作 \(S\) 的交叉，绝对值至少为总变差，后者自身成本至多 \(C m^2K/\#U^2\)。因此在固定正比例的空档下，(AW11) 用于原 \(S\) 时会有发散的放大下端。全臂无正比例空档时可用 (AW7)，并保留 [FK1](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/c148fd90d9caeb531abfbe4e5f63d25ee82de49f/research/wilson-feedback-2026-12-21/Feedback_kato.md) 的额外输入。上面的振荡例只限标量信息。

所幸 (AW10) 的证明全部使用 \(\mathcal H_m\)，所以对整层跳跃另有可用的量。记
\[
 R_i^\circ=(C_i-\mathfrak B_i)/D_m,\qquad
 \mathfrak B_i=A_i+\gamma_i
\]
采用 [FI7](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/c148fd90d9caeb531abfbe4e5f63d25ee82de49f/research/wilson-feedback-2026-12-21/Feedback_innovation.md) 的记号，\(A_i\) 改指尾图范数平方，\(C_i\) 是未归一整层成本。该式的其余项给 \(\sum R_i^\circ d_{i-1}^2\ge\mathcal H_m(d)\)。于是不交非负单位列 \(B\) 与同一固定逐段假设给
\[
 \boxed{\quad
 \limsup \frac{\log R}{\beta}\sum_{l=1}^k
       \frac{1}{\sum_i R_i^\circ B_{i-1,l}^2}\le\kappa^{-1}.
 \quad}\tag{AW13}
\]
证明用 (AW10) 的外微分下端，以分母倒数正比作系数。这里没有再减去 \(\mathbf1\mathbf1^\top\)，也没有把 (FB4) 加到 (523) 的最后两项上。下节以后只用 (508)–(509)，与 (474) 的增长条件无关。

## 6　把 WS509 半格常数从 3/2 降到 5/4

以下在 [WS508–522 原布局](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/c148fd90d9caeb531abfbe4e5f63d25ee82de49f/research/wilson-feedback-2026-12-21/Wilson_Feedback_20261221.md) 有限格成立。 \(h\) 先取在自由顶点水平的一形式，即每个这样的顶点按出边计的李代数速度之和为零。特别，内部点规不变近端源的预解梯度满足此条件。取任意跳跃子集 \(J\subset\{b+3,\ldots,m\}\)，仍用该稿半格权 \(\ell_j\)。有
\[
 \boxed{\quad\sum_{j\in J}C_j^\circ
       \ \le\ \tfrac54\beta\,E\sum_e|h_e|^2 .\quad}\tag{AW14}
\]
下面给逐场纯平方式，完全保留垂直时间键的作用。允许两臂只用其中一臂或任取完整层。证明不要求小曲率或弱裸耦合。

将选中电层按真实时间从下向上定向。深度反向时半格权改成一减原值，所有平方差不变。记 \(T_t=\sum_x|z_{t,x}|^2\)，\(z\) 是时间键 \(C_x\) 的左乘速度。\(S_t\) 是该时刻片内正空间边速度平方和。以下 \(C_x\) 表示时间键，不能与 WS 的费用 \(C_j^\circ\) 混淆。在选中层，每条有向空间边 \(e:x\to y\) 写
\[
 A=U_{t,e},\quad B=C_x U_{t+1,e} C_y^{-1},\quad
 u=\dot U_{t,e},\quad v=C_x\dot U_{t+1,e}C_y^{-1},\quad
 a=uA^{-1},\quad b'=vB^{-1}.
\]
反读边同时反向 \(A,B\)，速度取相应逆映射的导数。面半迹为实四元数内积 \(A\cdot B\)。两根空间边的混合二次项为 \(u\cdot v\)。在 \(x\) 端的时间键与两根空间边的交叉之和为
\[
             M_{x,e}=u\cdot(z_{t,x} B)-v\cdot(z_{t,x} A) .
 \tag{AW15}
\]
因为左乘虚四元数是反对称算子。另一端按反读边再算一次。每张面两个交叉组各有权 \(1/4\)。同层两根时间键无费用，两个空间端权差平方为一。

设 \(D_t=\sum_{e>0}|u-v|^2\)，同面反读给同一范数。写 \(z=z_{t,x}\)，定义非负量
\[
 E_t=\sum_{x,e:x\to y}
 \left(|2u-v-zB|^2+|u-2v-zA|^2\right),
 \quad G_t=\sum_{x,e:x\to y} z\cdot(b'-a).
 \tag{AW16}
\]
此处有向边每个顶点六条。逐项展开有
\[
 |2u-v-zB|^2+|u-2v-zA|^2
 = |u|^2+|v|^2+4|u-v|^2+2|z|^2
     -4M_{x,e}+2z\cdot(b'-a).
\]
因此该层费用去掉期望和 \(\beta\) 后为
\[
 \sum_{e>0}u\cdot v+\tfrac14\sum_{x,e}M_{x,e}
   =\tfrac58(S_t+S_{t+1})+\tfrac34 T_t+\tfrac18 G_t-\tfrac1{16} E_t .
 \tag{AW17}
\]
这里空间间的 \(-D_t/2\) 与交叉中 \(+D_t/2\) 恰好消去。将上下两道顶点水平恒等式搬回 \(t\) 层，得
\[
 \sum_{e:x\to y}a=\operatorname{Ad}_{C_{t-1,x}^{-1}} z_{t-1,x}-z_{t,x},
 \qquad
 \sum_{e:x\to y}b'=z_{t,x}-\operatorname{Ad}_{C_{t,x}}z_{t+1,x}.
\]
故 \(G_t\le3T_t+(T_{t-1}+T_{t+1})/2\)。在选中层求和，右端至多 \(4\sum_tT_t\)，两端插值都在自由顶点内，不得将未选中的邻层 \(T\) 先置零。空间项每层最多出现两次。代回得 (AW14)，并可另扣 \(\beta E\sum E_t/16\) 以及 \(G_t\) 所用的平方余项。

### 6.1　任意短臂源的适用条件

(509) 的逐点费用改进要求端点水平。对 (521) 这一最终不等式，源无需先满足水平。令 \(R_\partial\) 表示只在两端深度恰 \(b+2\) 的所有顶点作规范平均。则 \(R_\partial G\) 仍只读 \(j_e\le b+1\) 的边，在深度至少 \(b+2\) 的顶点都规范不变。群作用不换边，端点壁不动，它与构型拉普拉斯交换，故预解梯度水平，且
\[
 Q_s(R_\partial G)\le Q_s(G),\qquad
 P_v R_\partial G=P_v G\quad(v\ge b+3).
 \tag{AW18}
\]
第二式用的是 \(X_v\) 在该群作用下逐坐标固定，甚至不用 \(a_i(X_v)\) 是规范不变词。由 WS509 的恒等式与 (AW14) 先对平均源做 WS510–521。记 \(k_i=v_i-u_i\)，\((u_i,v_i]\) 不交，即得原源的
\[
 \boxed{
 |\langle G,\sum_i a_i\rangle|^2
 \le Q_s(G)\left[\|\sum_i a_i\|^2+
 \tfrac54\beta s\sum_i k_i^{-2}
 \|a_i-E[a_i\mid X_{u_i}]\|^2\right].}
 \tag{AW19}
\]
具体地，\(h=d(s^{-1}+L)^{-1}R_\partial G\)，每段取单位总和的等系数跳跃，在 WS509 的左端舍掉外微分平方。分部时跳跃乘子在 \(u_i\) 的空间边为零，在 \(v_i\) 为一。对各段误差作 Cauchy，再把 \(s^{-1}(s^{-1}+L)^{-1}R_\partial G\) 的配对加回，使用 WS511 后的范数等式。由此无须假定 \(P_{b+2}R_\partial G=P_{b+2}G\)。做 WS513 的最末标量化时，直接以原 \(S_u,S_v\) 做 \(\|K_{uv}^*S_v\|^2\ge d_v^2/d_u\)。故 WS512–517 也可用 \(5/4\)。没有改未平均源的内部能量等式。

### 6.2　逐场水平估计已取到上确界

取各空间周期为偶数，时间键全一。\(i\) 是固定单位纯虚四元数。记 \(\epsilon_x=(-1)^{x_1+x_2+x_3}\)，给每条**正向**空间边 \(e=(x,\mu)\) 标 \(\sigma_e=\epsilon_x\)，反向沿用该标。每星正负各三。令 \(A_{t,e}=1\) 于偶层，奇层取 \(\sigma_e\)。这只指定裸构型，没有用其 Wilson 概率质量。给一条臂内连续 \(n\) 道选中电层设 \(z_{t,x}=(-1)^t\epsilon_x i\)，其余为零。各空间边用
\[
 a_{t,e}=\frac{2\sigma_e-1}{3}z_{t,x}
              +\frac{z_{t-1,x}+z_{t,x}}6 ,
 \qquad u_{t,e}=a_{t,e}A_{t,e}.
 \tag{AW20}
\]
按反读定义，负边满足同式。六项和为 \(z_{t-1,x}-z_{t,x}\)，在两端缓冲也精确水平。若 \(t\) 的两个邻层都选中，由 \(B=\sigma_e A\) 得
\(2u-v=zB,\ u-2v=zA\)，\(E_t=0,\ G_t=4T_t\)。
按每空间顶点平均计，内部 \(T_t=1,\ S_t=5/3\)。两端空间片上的系数分别变成 \((4\sigma_e-1)/6\) 与 \(1/6\)。设第一道选中电层为 1，最后一道为 \(n\)，则
\[
 S_1=17/12,\quad S_{n+1}=1/12,\quad
 \sum_t(S_t+T_t)=(16n-1)/6 .
 \tag{AW21}
\]
式中均按每顶点平均。首尾合计是 \(3/2\)。首道和末道以外的每个选中层费用均为 \(10/3\)，边界两层费用有一致界。因此
\[
 \lim_{n\to\infty}
 \frac{\sum_{t\ {\rm 选中}}(\sum_{e>0}u\cdot v+\tfrac14\sum_{x,e}M_{x,e})}
      {\sum_t(S_t+T_t)}=\frac54 .
 \tag{AW22}
\]
费用中分子分母用同一体积归一。精算 \(n\ge2\) 时分子是 \((10n-7)/3\)，差为 \(51/[4(16n-1)]\)。若在整偶周期取交错场，整圈分子分母之比恰为 \(5/4\)，因两端的修正都消失。一般的整圈余量为 \(\sum_t E_t/16+\sum_{t,x}|z_{t,x}+\operatorname{Ad}_{C_{t,x}}z_{t+1,x}|^2/8\)，由 (AW17) 对 \(G_t\) 求和即得。故单靠 (AW14) 的逐场水平性和半格几何，\(5/4\) 已经最小。这个例子允许半迹为 \(-1\) 的电面，且没有要求 \(h\) 来自某个短臂源的预解。它不阻止用真实源的局部作用尾或未舍弃的平方继续改进。

## 7　WS525–556。两张远片各自失去空间原点

[固定 3f99bf5d](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/3f99bf5d18cd011ed239f9643f24301bf3adfd70/research/wilson-sector-2026-12-21)。另核 20 份文件的 Git blob 和八个隔离入口。以下直接审查 [SQ (546)–(556)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/3f99bf5d18cd011ed239f9643f24301bf3adfd70/research/wilson-sector-2026-12-21/Sector_quotient.md) 与 [输入 (50)、(59)–(62)、(240)–(253)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/3f99bf5d18cd011ed239f9643f24301bf3adfd70/research/wilson-sector-2026-12-21/Sector_inputs.md)。从这里重新采用该稿记号。下界仅在同一普通 S1 无界支、该稿的长臂假设及同一历史成立，和 ME3 的有限平台分开。沿用 [B1、B2、B11–12](../physical-bands140/README.md) 及 [CIRCLE §3](../physical-label118/CIRCLE.md) 的有限原格零动量选择。保留各有限物理分点先取原限、再增长层号的顺序。

### 7.1　要保留的量

令 \(U\) 为真正的四分转移（含该稿给定的整体因子），\(\|U\|=\Lambda\in[1+c_b,C]\)，\(\operatorname{Tr}U^4=X\)，\(\ell=\log X\)。规范商下取单片。远片为 \(w=(w_0,w_1)\)。固定外端 \((a,b)\sim\pi\)，用
\[
 \begin{aligned}
 \pi(z)&=U(x,y)U^3(x,y)/X,\quad z=(x,y),\\
 q(z)&=U^r(a,x)U(x,y)U^l(y,b)/U^{r+1+l}(a,b),\\
 K_z(w)&=U(x,w_0)U(w_0,w_1)U(w_1,y)/U^3(x,y),\\
 \mu_s&\propto\pi^{1-s}q^s,\qquad g_s=\partial_s\log\mu_s.
 \end{aligned}\tag{AW23}
\]
这里 \(l,r\) 为 SQ 中相差至多一、\(\Lambda^r,\Lambda^l\asymp X^{1/8}\) 的两段。上标代表算子幂，\(\circ\) 表示核逐点乘。只在真步上用逐点正性。式 (50)、(59) 的概率与包络输入原样保留。

令 \(\mathcal T\) 为全部三维空间平移群，\(\mathcal C\) 为三向中心翻转群。穿缝位置移动相差一个规变，在片商上二群可交换。把 \(w\) 的观测换成
\[
 [w]_\#=(w_0,w_1)/(\mathcal T^2\times\operatorname{diag}\mathcal C),
 \quad
 K_z^\#(w)=\mathop{\rm avg}_{t,t',c}K_z(ctw_0,ct'w_1),
 \quad I^\#_z=E_{K_z^\#}(d_z\log K_z^\#)^{\otimes2}.
 \tag{AW24}
\]
特别地，每片连相对空间平移也不报告。仍可看到相对中心。仅对 \(z\) 用同时的 \(\mathcal T\times\mathcal C\) 平均 \(\bar\mu_s\)，\(\bar g_s\bar\mu_s=\partial_s\bar\mu_s\)。以下在先做几何插值的这条真曲线上证明
\[
 \boxed{\displaystyle
 \int_{D_0}\inf_{\delta_{\bar\mu_s}V=\bar g_s}
       \int_{E^\#} I_z^\#(V,V)\,d\bar\mu_s\,ds
   =\Omega_{\mathbb P}(X^{13/14}\ell^{\,1+7/48}).}
 \tag{AW25}
\]
\(D_0\) 是 (548) 的早段，\(E^\#\) 在下文用新观测定义。右端的比较常数依赖上游。取无水平要求的平方可积速度，负散度按弱配对理解。此处关键困难是 \(K_z\) 对两个独立平移并不等变。由 Fisher 的数据加工只能推出删读后费用不增，不能从 (556) 直接取得 (AW25)。

### 7.2　仅对远端试验换代表

\(P\) 表示单片的平移平均，\(P^\perp=I-P\)。B1 的低窗 \(P_{\rm low}\) 按 CIRCLE 选在 \(P\) 内，只损失 \(O(1)\) 维。故 \(U_1=P^\perp U=UP^\perp\) 的 HS 范数有界。置 \(U_0=PUP\)，是真实核在两边分别取平均，严格正。对 B11 号 \(J_i\)，设 \(M_i=U\circ J_i,\ V_i=U^{v_0}\circ J_i,\ v_0=1/64\)。用 (240) 的双短弧命中读数 \(H_i\) 及其中完全相同的放置平均。记
\[
 \begin{aligned}
 D_i&=U\circ H_i
 =\mathop{\rm avg}_{p,t} U^{p-1}V_i^2U^{t-1},
       \quad p+t=3-2v_0,\quad 1\le t,p\le 2-2v_0,\\
 H'_i&=(PD_iP)/U_0,\qquad D'_i=U\circ H'_i=PD_iP+U_1\circ H'_i .
 \end{aligned}\tag{AW26}
\]
最后的商逐点取。同一位置平均包含反向与端点原子。若外幂为零取恒等。\(H'_i\) 读两张各自无原点的片，\(0\le H'_i,\ \sum_iH'_i\le1\)。因 \(H'_i\) 分别不变，
\(P(U_1\circ H'_i)=(U_1\circ H'_i)P=0\)。所以 **\(P(D'_i-D_i)P=0\) 精确成立**。若先等权平均 \(H_i\)，这一等式一般失败。

B2 和 B11 给 \(\sum_i\|P^\perp M_i\|_{\rm HS}^2\le C\)。互斥性给 \(\sum_i\|V_i-M_i\|_{\rm HS}^2\le\|U^{v_0}-U\|_{\rm HS}^2\le C\)，且 \(\|V_i\|_{\rm op}\le\Lambda^{v_0}\)。由 (AW26) 及 \(\sum_i\|U_1\circ H'_i\|_{\rm HS}^2\le\|U_1\|_{\rm HS}^2\)，
\[
 \sum_i\bigl(\|P^\perp D_i\|_{\rm HS}^2+
      \|D'_i-D_i\|_{\rm HS}^2+
      \|UM_iU-PUM_iUP\|_{\rm HS}^2\bigr)\le C .
 \tag{AW27}
\]
右乘的误差由对称性给出。于是
\[
 \begin{aligned}
 X\sum_i E_\pi J_i(KH'_i-KH_i)
   &=\sum_i\langle UM_iU-PUM_iUP,D'_i-D_i\rangle_{\rm HS}=O(1),\\
 \sum_iE_\pi |J_i-KH'_i|&=O(1/X),\\
 \sum_i\int U(x,y)^2\,|J_i-KH'_i|\,dxdy&=O(1).
 \end{aligned}\tag{AW28}
\]
第二行用原 B11–12 给 \(\sum_iE_\pi J_i KH_i\ge1-C/X\)，另用 \(J_i\) 是指示及 \(\sum_i KH'_i\le1\)。第三行在第二行中把 \(U^3\) 换成 \(U\)，由 Cauchy 付 \(\|U^3-U\|_{\rm HS}\) 乘第三行左边的平方根再乘 \(\sqrt2\)。这就给出了 (550) 中读数误差的两项。由 \(i\) 的权重至多 \(C/X\) 转为 \(O_{\mathbb P}\)。若采用没有精确零压缩的平均，(AW27) 与 Cauchy 在首行至多直接给 \(O(\sqrt X)\)，不能用于这个稀有集。

### 7.3　角带中不能损失那半个幂

\(f\) 表示 \(V_i\) 的非负单位首向量，首根 \(\lambda'\)，\(e\) 为 \(M_i\) 的相应向量。以下各式选同一个外端典型号。由 (241)、(AW27) 的证明及 \(\lambda'\to1\)，可取
\[
 F=Pf/\|Pf\|,\quad
 \|F-f\|+\|F-e\|+\|(U-I)F\|=O_{\mathbb P}(X^{-1/2}),
 \qquad U^{v_0}F\ge\lambda' F .
 \tag{AW29}
\]
最后一条用 \(P\) 保正且与谱幂交换。任一中心变换 \(g\) 后记 \(F_g=F\circ g\)。下文 \(G\) 用原 (62)，无需对它取群平均。由 \(UG\ge(1+\Lambda)G/2\) 有 \(\sqrt X\langle F_g,G\rangle=O_{\mathbb P}(1)\)。

还要一个不同的正包络
\[
 G_1(x)=\|U_1(x,\cdot)\|_2,\qquad
 \|G_1\|_2\le C,\quad
 \sqrt X\,\langle F_g,G_1\rangle=O_{\mathbb P}(1).
 \tag{AW30}
\]
\(G_1\) 在中心下不变。B2 给 \(\sum_i\|M_i G_1\|_2^2\le C\)，典型号上 \(\|M_i G_1\|\ge\lambda_i|\langle e,G_1\rangle|\)，再用 (AW29)。因此即使 \(G_1\) 向稀有构型集中也足够。

将 \(\zeta'_k(z)=K(H'_i\circ k)(z)\)，此处 \(k\) 是中心群元素。写
\(h_g=\sqrt X U^3(x,y)/(F_g(x)G(y))\)，\(d\eta_g=F_g(x)^2G(y)^2dxdy\)。
由 (AW26)，分子 \(U^3\zeta'_k\) 中的非零动量项为 \(U_1 (U_1\circ(H'_i\circ k)) U_1\)。其贡献满足
\[
 \sqrt X\int F_g(x)G(y)
 \left|[U_1 (U_1\circ(H'_i\circ k)) U_1]\,(x,y)\right|dxdy
 \le \sqrt X\,\|U_1\circ H'_i\|_{\rm op}
 \langle F_g,G_1\rangle\langle G,G_1\rangle
 =O_{\mathbb P}(X^{-1/2}).
 \tag{AW31}
\]
这里中间算子的范数由 (AW27) 前的平方总和控制。若只在整个乘积上用 HS，右端会停在常数阶。

零动量项为 \(U(PD_iP)U\) 的同时中心变换。用
\(\|V_i^2-(\lambda')^2 f\otimes f\|_{\rm HS}=O_{\mathbb P}(X^{-1})\)
和 \(\lambda_F^2=(\lambda')^2\|Pf\|^2\)，得到
\[
 \left\|\zeta'_k h_g-
 \lambda_F^2\mathop{\rm avg}_{p,t}
 \frac{U^p F_k(x)}{F_g(x)}
 \frac{\sqrt X U^t F_k(y)}{G(y)}
 \right\|_{L^1(\eta_g)}=O_{\mathbb P}(X^{-1/2}).
 \tag{AW32}
\]
比值在相应支撑上取。若 \(f_k\) 与 \(f_g\) 近重合，(549)、(AW29) 及谱差商允许把第一因子换为 1，代价仍为同阶。否则两者重叠为 \(O_{\mathbb P}(X^{-1/2})\)，保正性使整个主项在同一范数下至多同阶。两种估计都用 \(\sqrt X\langle U^t F_k,G\rangle=O_{\mathbb P}(1)\)。这一步保留了**右侧全部真时间位置**，不能将 \(U^t F_k\) 直接换成 \(F_k\)。

### 7.4　把两道阈值接回原区间

仍按 \(f\) 定义 (547) 的 \(L\subset\mathcal C\)，\(n=8/|L|\)。由 (549) 及 (AW29)，改用 \(F\) 作 \(1/2\) 判别在好事件上相同。设
\[
 \begin{aligned}
 H^\#&=\min(1,\ |L|^{-1}\sum_{g\in\mathcal C}H'_i\circ g),\qquad
 \theta^\#=2\arcsin\sqrt{K H^\#},\\
 E^\#&=\{\delta<\theta^\#<2\delta\},\qquad
 \delta=\ell^{-49/768},\quad a_0\asymp\ell^{-21/64},\\
 p(s)&=\mu_s\{\log(q/\pi)\ge\ell-1\},\quad
 \alpha=p(4/7),\quad D_0=[p^{-1}(\alpha/(8n)),p^{-1}(\alpha/4)] .
 \end{aligned}\tag{AW33}
\]
这里 \(K H^\#=K^\# H^\#\)。以下给出沿用 SQ 的各项核对，尤其区分信号的上、下阈值。

* (AW28) 给 (550) 的 \(d_g\) 项，原 \(J_g\) 的不一致项不变。因而 (551) 保留，\(R=n\delta^{-2}\)。在 (62) 的两混合项中将 \(e\) 换成 \(F\) 的 \(L^1(E^\#)\) 误差至多 \(O_{\mathbb P}(R^{1/2}X^{-11/8})\)。按 (552)，对至少半数 \(g\in L\) 有 \(\zeta'_g\le2\delta^2\)，指逐点比例。换 \(F_g\) 的代价 \(O_{\mathbb P}(R X^{-s/2})\)。
* 在这些上阈值集上，(AW32) 的 \(k=g\) 项和端点原子给出 (243)。把 \(f_g\) 换成 \(F_g\) 后，(244) 的真网格单向比较仍成立，由 (AW29) 最后一式逐步向右移。解析有界性只用 (AW29) 的谱近似。故 (245) 照旧，\(h_g\le 2m_3\) 上的主费用为 \(O_{\mathbb P}(\delta^{2+(8/5)(2-s)})\)，其中 \(m_t=\sqrt X U^tF_g/G\)。
* 对其余部分，从 \(K H^\#\gtrsim\delta^2\) 和 (AW32) 的**全组**计算得 (553)，仅留 \(kg^{-1}\in L\) 的主项，误差有 \(L^1(\eta_g)\) 上端 \(O_{\mathbb P}(n/\sqrt X)\)。在 (250)–(251) 令 \(p_0=F_g\mathbf1_{S_0}\)，\(S_0=\{G\le X^{1/8}F_g/\sqrt X\}\)。遮住两端的 \(U^{a_0}\circ J_g\) 仍距 \(p_0\otimes p_0\) 至多 \(O_{\mathbb P}(X^{-1/2+o(1)})\)（HS）。需特别核对
\[
 0\le (U^{v_0}-V_{i,g})p_0\le(U^{v_0}-V_{i,g})F_g,\qquad
 \|(U^{v_0}-V_{i,g})F_g\|_2=O_{\mathbb P}(X^{-1/2}),
\]
其中 \(V_{i,g}\) 是 \(V_i\) 的变换。末式用 (AW29) 与 \(V_{i,g}\) 在 \(f_g\) 的秩一近似，无须 \(F_g\) 恰为 \(V_{i,g}\) 的本征向量。所以 (251) 的 \(a_0\) 因子仍在。按 \(X^{-1/32}\) 删误差，(554) 给 \(O_{\mathbb P}(a_0\delta^{-2(1-s)})\)。反向项同理。
* 两个主费用在 \(s=4/7\) 处均为 \(\ell^{-35/128}\)。在 \([1/2,4/7]\) 用 \(X^{-1+s/8}\) 积掉其余对数幂，另得 \(1/\ell\)，在 \(s<1/2\) 用 \(R X^{-15/16}\)。先对整个确定区间积分，再按原外端好集用 Markov 和总变差转移。按照 (555) 的 \(t,D_1,D_2\) 控制，(AW28) 保留早窗两端的斜坡期望差。因此对斜坡 \(\Phi\) 有
\[
 \int_0^{4/7}\mu_s(E^\#)\,ds
 =O_{\mathbb P}(X^{-13/14}\ell^{-1-35/128}),\quad
 [E_{\mu_s}\Phi]_{\partial D_0}\ge\alpha/8-o_{\mathbb P}(1).
 \tag{AW34}
\]
这里 \(\alpha=\Omega_{\mathbb P}(1)\)。同变换 \(z\) 不改斜坡与占用。利用 \(|d\theta^\#[V]|^2\le I^\#_z(V,V)\)、斜坡导数界 \(2/\delta\) 和时间 Cauchy，得到 (AW25)，因 \(35/128-98/768=7/48\)。

**适用边界。** 以上可以用另一组和中心可交换、保全部真实转移的单片对称，只要相应的 \(P\) 同时满足 (AW27) 推导中对 \(P^\perp U,P^\perp M_i\) 的两个平方总量界。一般中心奇谱未给这样的总量控制。单独抹除两个中心号、把 \(z\) 也按两个独立平移取商、放松 (50) 真实条件，均需要另证。(AW25) 给出待矛盾的下界，原 Wilson 速度的相反上界尚缺。

## 8　单片中心商的真桥，原似然不换

还有一种检验也能抹去两远片的相对中心。要改变的是**桥**。把长三段弧的两个端片各钉到自己的中心轨道，按该弧的真实权重重抽相对中心。外端和插值始终用 (AW23)。在这条新桥上可以同时用 §7 的独立平移。

### 8.1　投影后重新造号

用 \(P_c\) 表示阶 \(d=8\) 的单片中心平均。记 \(U_c=P_cU\)，同时用这个符号表示在商空间上的核，积分底是单片推前概率。取
\[
 X_c=\operatorname{Tr}U_c^4,\quad
 \pi_c=U_c\circ U_c^3/X_c,\quad q_c,K^c
  \ \text{按 (AW23) 逐一用 }U_c\text{ 代入}.
 \tag{AW35}
\]
固定端片而只读两张商片的原条件律一般与 \(K^c\) 不同。具体地，从 \(z=(x,y)\) 先按 \(\Pr(g\mid z)=U^3(x,gy)/(d\,U_c^3(x,y))\) 选取 \(g\)，再从 \(K_{x,gy}\) 重抽并把两远片分别送到商上，就得到 \(K^c\)。将三段传递之间的两次 Haar 平均展开即可核对。此公式也解释了商 Fisher 中包含相对中心的重抽权导数。

所有真时长 \(U^a\le d\,U_c^a\) **逐点**，\(\operatorname{Tr}(gU^4)\ge0\)。故
\[
 X/d\le X_c\le X,\qquad \pi\le d^2\pi_c.
 \tag{AW36}
\]
归一化常数的谱移有必要重算。以原单位时间写 \(H_t=\operatorname{Tr}(P_c W_t)\)。B1 的低窗与 \(P_c\) 对易，投影不增平方偏差，故对 \(t=1,2,3\)
\[
 H_t=m_c+t b_c+O(1),\quad m_c=\operatorname{Tr}(P_cP_{\rm low}),
 \quad b_c=\sum_{\rm 窗内中性}\lambda_j=O(\sqrt X).
\]
这里 \(e^{t\lambda_j}\) 为 \(W_t\) 的特征值，余项用原窗内平方和及窗外正迹，删掉的有界个动量根照计。因 \(H_1=X_c\)，有
\[
 \widehat X=H_1^2/H_2=m_c+O(1)\asymp X,\qquad
 H_1 H_3/H_2^2=1+O(1/X),\qquad
 \widehat W_t=e^{t\log(H_1/H_2)}P_cW_t .
 \tag{AW37}
\]
故 \(\widehat W_t\) 的低窗同时满足 B1 的平方和、**有符号和**及短时尾的同阶界。后者在窗外直接按原上界，窗内用 \(\log(H_1/H_2)=O(X^{-1/2})\)。低窗边缘移动仅涉及有界个方向。首根仍与一分离（严格正原核的首向量中性）。真步保正，B11 重配所需的无原子坐标仍可用空间磁面半迹之和。由此 [B1–12](../physical-bands140/README.md) 的分割论证在商上逐步适用。按 \(\widehat W_t\) 造 \(J_i^c\)，无需假设 \(J_i\) 受中心精确置换。各固定时长恢复 \(U_c^a\) 时只差 \(1+O(X^{-1/2})\)，而 (AW35) 的概率完全不变。

### 8.2　从商上的试验回到原端片曲线

将原外端 \((a,b)\) 取商，读 \(i_c=J^c(a,b)\)。用 (AW26) 在商上构造 \(\widehat H\)，仅消平移，记 \(\widehat\Phi,\widehat E\) 为 \(K^c\widehat H\) 的同一斜坡与角带。格上全平移与中心在规商下交换，所以 (AW29) 适用。定义 \(\widehat I\) 为 \(K^c\) 中远端再分别消平移的 Fisher 型。以下都在原曲线上计费。下标 \(c\) 的核或事件按商映射拉回，不改变底的归一。

有一处似然分母不能直接丢掉。另须注意 (61) 在真实格时长上使用的点态下端。若 \(k\) 并非整四分步数，取 \(U^k\ge M_i U^{k-1}\)，其中 \(M_i=U\circ J_i\)。由 (59) 及 \(\Lambda^k=O(X^{1/4})\)，后者距 \(e_i\otimes e_i\) 的 HS 误差为 \(O_{\mathbb P}(\ell X^{-1/4})\)。确实，先以 \(e_i\otimes e_i\) 换掉 \(M_i\)，再用 (59) 控制 \(U^{k-1}e_i-e_i\)。在 \(e_i^2\otimes e_i^2\) 下核比误差的二阶矩由这个 HS 误差的平方控制。商上同法。这里不需要任意实幂的逐元正性。

记 \(k=r+1+l\)，原 B11 标签为 \(i\)。按 (61) 的端片好集，
\(U^k(a,b)\ge e_i(a)e_i(b)/2\) 依概率成立，外端给定 \(i\) 可用 \(e_i^2\otimes e_i^2\) 做高概率比较。又
\[
 \int e_i^2(a)e_i^2(b)\frac{U_c^k(a,b)}{e_i(a)e_i(b)}\,da\,db
 \le\langle e_i,U^k e_i\rangle
 =\langle U^r e_i,U^{l+1}e_i\rangle=O_{\mathbb P}(1).
\]
首步按正半定序，零分母略掉。末步用 (59) 的谱差商和 \(\Lambda^r,\Lambda^l\asymp X^{1/8}\)。仅对外端应用 Markov，再用 (61) 的总变差转移，得
\[
 q\le d^3\frac{U_c^k(a,b)}{U^k(a,b)}q_c
       \le O_{\mathbb P}(1)\,q_c \qquad\text{对全部 }z.
 \tag{AW38}
\]
常数只需对任意指定外端失率有限。没有把未归一权的有序性误作两概率的有序性。

在商外端按 \(\pi_c\) 抽样时，(59) 及 (241) 的前置谱估计由商的 B1–12 给出，\(\Lambda_c\) 代换后指数只差 \(O(\ell/\sqrt X)\)。式 (61) 的分母好集也成立，因 \(U_c\ge U_c\circ J_{i_c}^c\) 逐点。外端产品抽样仍有
\[
 \overline{q_c}\le 2U_c\circ[(U_c^r e_c)\otimes(U_c^l e_c)] .
\]
不需要外加商上的 (50)。由 (AW28) 对 \(d_c=|J_{i_c}^c-K^c\widehat H|\) 的估计，
\[
 \int q_c d_c=o_{\mathbb P}(1),\qquad \pi_c(d_c)=O_{\mathbb P}(X^{-2}).
\]
第一式可只取 Cauchy，因 \(\|U_c\circ d_c\|_{\rm HS}=O_{\mathbb P}(X^{-1/2})\) 且两个长腿范数有界。还需 \(q_c\{J_{i_c}^c=0\}=o_{\mathbb P}(1)\)。在上式的产品平均上将两腿替换成 \(e_c\)，由正核的算子范数及 (59) 误差 \(o_{\mathbb P}(1)\)。剩余积分
\(\langle e_c,(U_c-U_c\circ J_{i_c}^c)e_c\rangle=o_{\mathbb P}(1)\)。
按 (AW36) 换回原外端，再用 (AW38) 得 \(E_q(1-\widehat\Phi)=o_{\mathbb P}(1)\)。此处首个 Cauchy 实有 \(O_{\mathbb P}(X^{-1/2})\)，斜坡即使付 \(\delta^{-2}\) 也足够。

最后，原 \(p(s)\) 仍用 (AW33)。一方面 \(E_q(1-\widehat\Phi)=o_{\mathbb P}(1)\) 和原 (50) 意味着 \(E_{\pi_i}(1-\widehat\Phi)=o_{\mathbb P}(1)\)，\(\pi_i=\pi(\cdot\mid J_i=1)\)。在 \(J_i\) 上将 Hölder 用于 \(1-\widehat\Phi\)，再用 (51)，得
\(E_{\mu_s}\widehat\Phi\ge p(s)-o_{\mathbb P}(1)\) 一致于 \(s\le4/7\)。
另一方面 \(\pi(\widehat\Phi)\le d^2\pi_c(J^c_{i_c})+O_{\mathbb P}(\delta^{-2}X^{-2})\le 2d^3/X\) 在好集上成立。Hölder 及 (50)–(51) 给
\[
 E_{\mu_s}\widehat\Phi\le (2d^3)^{1-s}
     (1+o_{\mathbb P}(1))(p(s)+O_{\mathbb P}(X^{-3/4})).
 \tag{AW39}
\]
取 \(D_c\) 为 \(p\) 从 \(\alpha/(16d^3)\) 至 \(\alpha/4\) 的早段。净增量仍至少 \(\alpha/8-o_{\mathbb P}(1)\)。

角带占用只须在高概率外端上控制，其上由 (50)、(AW36)、(AW38)，
\[
 \mu_s(\widehat E)\le O_{\mathbb P}(1)
   X^{1-s}\int_{\widehat E}\pi_c^{1-s}q_c^s .
\]
右端除紧常数后只读商外端。按 \(\pi_c\) 和商端产品好集用 §7.3–4 的 (61) 以后各步，积分到 \(4/7\) 得到 (AW34) 第一式的原阶，再由 (AW36) 转回。这里始终用未归一的几何乘积，避免把两种似然的归一常数相混。现在 \(\widehat\Phi,\widehat E,\widehat I\) 对 \(z\) 的**两个独立中心**和**同时平移**不变。以波浪线记对这个群作原插值后的平均，则
\[
 \boxed{\displaystyle\int_{D_c}\inf_{\delta_{\widetilde\mu_s}V=\widetilde g_s}
 \int_{\widehat E}\widehat I_z(V,V)d\widetilde\mu_s\,ds
 =\Omega_{\mathbb P}(X^{13/14}\ell^{1+7/48}).}
 \tag{AW40}
\]
同一 \(K^c\) 也是首末端各自在两个中心轨道、段间只作普通传递的桥。原固定 \(z\) 的 \(K_z\) 上没有免费移除相对中心。相对中心的条件分布既可能随 \(z\) 变化，又可能改变对数导数，故未对两种 Fisher 型下逐点次序判断。
